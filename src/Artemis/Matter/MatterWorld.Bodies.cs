using System;
using System.Collections.Generic;
using Quaternion = System.Numerics.Quaternion;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter
{
    // Creating, joining and removing bodies.
    public sealed partial class MatterWorld
    {
        private sealed class BodyRecord
        {
            public readonly List<int> Particles = new List<int>();
            public bool Together;   // sleeps and wakes as a whole
            public bool Anchored;
            public bool Rope;
            public int Awake, Quiet;
                    }

        private const int TogetherLimit = 3000;

        private readonly List<BodyRecord> _bodies = new List<BodyRecord>();

        private static readonly int[] Fcc =
        {
            1, 1, 0, 1, -1, 0, -1, 1, 0, -1, -1, 0, 1, 0, 1, 1, 0, -1,
            -1, 0, 1, -1, 0, -1, 0, 1, 1, 0, 1, -1, 0, -1, 1, 0, -1, -1,
        };
        private static readonly int[] Hex = { 1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1, 0, 1, -1, 0, -1, 1, 0 };

        /// <summary>
        /// How close to existing matter a particle of a new body may be made, in spacings (0.7 to 1). Contacts
        /// begin at 1: what is made closer is pushed apart, which can throw small loose bodies.
        /// </summary>
        public float SpawnClearance
        {
            get => _spawnClearance;
            set => _spawnClearance = Math.Min(1f, Math.Max(0.7f, value));
        }

        private float _spawnClearance = 0.7f;

        /// <summary>
        /// Bodies that lie in another plane than the one being added: its particles may be made over theirs.
        /// The caller must then let the two pass through each other with <see cref="SetCollision"/>.
        /// </summary>
#if NETSTANDARD2_1
        public ISet<int>? SpawnThrough { get; set; } // .NET Standard 2.1 has no IReadOnlySet
#else
        public IReadOnlySet<int>? SpawnThrough { get; set; }
#endif

        /// <summary>Number of body ids handed out.</summary>
        public int BodyCount => _bodies.Count;

        /// <summary>
        /// Fills a shape with particles of one material, bonded on the lattice.
        /// Returns the body id, or -1 if nothing could be added (no capacity, empty
        /// shape, or overlap with <paramref name="overlap"/> set to reject).
        /// </summary>
        public int AddBody(IMatterShape shape, MatterMaterial material, Vector3 position, Quaternion rotation, Vector3 velocity,
            bool anchored = false, MatterOverlap overlap = MatterOverlap.Reject)
        {
            if (material == null) throw new ArgumentNullException(nameof(material));
            return AddBody(shape, _ => material, position, rotation, velocity, anchored, overlap);
        }

        /// <summary>
        /// Composite body: <paramref name="selector"/> gives the material at each
        /// point of the local frame, or null to leave it empty.
        /// </summary>
        public int AddBody(IMatterShape shape, Func<Vector3, MatterMaterial?> selector, Vector3 position, Quaternion rotation,
            Vector3 velocity, bool anchored = false, MatterOverlap overlap = MatterOverlap.Reject)
        {
            if (shape == null) throw new ArgumentNullException(nameof(shape));
            if (selector == null) throw new ArgumentNullException(nameof(selector));
            if (!Finite(position) || !Finite(velocity)) return -1;
            if (!(rotation.LengthSquared() > 1e-6f)) rotation = Quaternion.Identity;
            rotation = Quaternion.Normalize(rotation);

            var sites = new List<(int i, int j, int k)>();
            var points = new List<Vector3>();
            var materials = new List<MatterMaterial>();
            Vector3 half = shape.HalfExtents;
            float limit = Settings.Capacity;

            if (_dim == 2)
            {
                float row = _h * (float)Math.Sqrt(3) / 2;
                int rows = Math.Max(1, (int)Math.Round(2 * half.Y / row));
                int columns = Math.Max(1, (int)Math.Round(2 * half.X / _h));
                if ((double)rows * columns > 4.0 * limit) return -1;
                float y0 = -(rows - 1) * row / 2;
                float x0 = -(columns - 1) * _h / 2 - _h / 4;
                for (int r = 0; r < rows; r++)
                    for (int c = 0; c <= columns; c++)
                    {
                        var p = new Vector3(x0 + c * _h + ((r & 1) != 0 ? _h / 2 : 0), y0 + r * row, 0);
                        if (!shape.Contains(p)) continue;
                        MatterMaterial? m = selector(p);
                        if (m == null) continue;
                        sites.Add((c - r / 2, r, 0));
                        points.Add(p);
                        materials.Add(m);
                    }
            }
            else
            {
                float a = _h / (float)Math.Sqrt(2);
                int nx = Math.Max(1, (int)Math.Round(2 * half.X / a));
                int ny = Math.Max(1, (int)Math.Round(2 * half.Y / a));
                int nz = Math.Max(1, (int)Math.Round(2 * half.Z / a));
                if ((double)nx * ny * nz > 8.0 * limit) return -1;
                for (int k = 0; k < nz; k++)
                    for (int j = 0; j < ny; j++)
                        for (int i = (j + k) & 1; i < nx; i += 2)
                        {
                            var p = new Vector3((i - (nx - 1) / 2f) * a, (j - (ny - 1) / 2f) * a, (k - (nz - 1) / 2f) * a);
                            if (!shape.Contains(p)) continue;
                            MatterMaterial? m = selector(p);
                            if (m == null) continue;
                            sites.Add((i, j, k));
                            points.Add(p);
                            materials.Add(m);
                        }
            }

            var world = new Vector3[points.Count];
            for (int n = 0; n < world.Length; n++)
            {
                world[n] = position + Vector3.Transform(points[n], rotation);
                if (_dim == 2) world[n].Z = 0;
            }

            // A body that pokes into the floor or a wall is moved out whole. Left there, the
            // boundary would clamp its outer particles one by one and crush it against itself.
            if (!anchored && world.Length > 0)
            {
                Vector3 min = world[0], max = world[0];
                foreach (Vector3 p in world) { min = Vector3.Min(min, p); max = Vector3.Max(max, p); }
                Vector3 inward = InsideBounds(min, max);
                if (inward != Vector3.Zero)
                    for (int n = 0; n < world.Length; n++) world[n] += inward;
            }

            var keep = new int[world.Length];
            int total = 0;
            for (int n = 0; n < world.Length; n++)
            {
                if (Occupied(world[n], _spawnClearance * _h))
                {
                    if (overlap == MatterOverlap.Reject) return -1;
                    keep[n] = -1;
                }
                else total++;
            }
            if (total == 0 || total > _capacity - _count + _free.Count) return -1;

            int body = _bodies.Count;
            var record = new BodyRecord { Anchored = anchored, Together = total <= TogetherLimit };
            _bodies.Add(record);
            var lookup = new Dictionary<(int, int, int), int>(total);
            for (int n = 0; n < world.Length; n++)
            {
                if (keep[n] < 0) continue;
                int local = Use(materials[n]);
                int index = Allocate(local, world[n], velocity, body, anchored);
                keep[n] = index;
                lookup[sites[n]] = index;
            }

            int[] offsets = _dim == 2 ? Hex : Fcc;
            for (int n = 0; n < world.Length; n++)
            {
                int i = keep[n];
                if (i < 0 || !_info[_mx[i]].Bonded) continue;
                for (int o = 0; o < offsets.Length; o += 3)
                {
                    var key = (sites[n].i + offsets[o], sites[n].j + offsets[o + 1], sites[n].k + offsets[o + 2]);
                    if (!lookup.TryGetValue(key, out int j) || j < i && j >= 0 && Bonded(i, j) || !_info[_mx[j]].Bonded) continue;
                    AddBond(i, j, _h, 1f);
                }
            }
            HashSet<int>? stiffened = null;
            if (shape is ISlenderShape slender)
                for (int n = 0; n < points.Count; n++)
                    if (keep[n] >= 0 && slender.Stiffened(points[n])) (stiffened ??= new HashSet<int>()).Add(keep[n]);
            StiffenSlender(record.Particles, lookup, stiffened);
            DivideIntoBlocks(record.Particles, keep, points, shape as ITimberShape);
            foreach (int i in record.Particles) _nBonds0[i] = CloseBonds(i);
            _listDirty = true;
            return body;
        }

        // Along x, along the diagonals and across the rows; and along the axes of the cube.
        private static readonly int[] HexFibres = { 3, 0, 0, 0, 3, 0, 3, -3, 0, -2, 4, 0 };
        private static readonly int[] FccFibres = { 4, 0, 0, 0, 4, 0, 0, 0, 4 };

        // Also the parts a shape asks for (imported members drawn two particles thick, see ISlenderShape).
        // The lattice is hundreds of times softer than wood, and a pole two or three particles thick
        // would coil up before it broke. Long fibres along its faces stiffen it: a bond three times as
        // long is nine times as stiff against stretching the body, at no cost in time step. Stiffer, it
        // needs less strain to carry its loads, so the fibres tear at a smaller strain than the lattice.
        private void StiffenSlender(List<int> particles, Dictionary<(int i, int j, int k), int> lookup, HashSet<int>? stiffened)
        {
            bool any = stiffened != null;
            foreach (int i in particles) any |= _info[_mx[i]].Splinters;
            if (!any) return;
            // How many layers of particles cover each one, up to two; then the most nearby.
            const int most = 2;
            var depth = new Dictionary<int, int>(particles.Count);
            foreach (int i in particles) depth[i] = _nBonds[i] < FullBonds ? 0 : most;
            void Spread(bool deepest)
            {
                var next = new List<(int, int)>();
                foreach (int i in particles)
                {
                    int found = depth[i];
                    for (int s = 0; s < _nBonds[i]; s++)
                    {
                        if (!depth.TryGetValue(_bonds[i * _slots + s].J, out int other)) continue;
                        found = deepest ? Math.Max(found, other) : Math.Min(found, other + 1);
                    }
                    if (found != depth[i]) next.Add((i, found));
                }
                foreach (var (i, found) in next) depth[i] = found;
            }
            var surface = new HashSet<int>();
            foreach (int i in particles)
                if (_nBonds[i] < FullBonds) surface.Add(i);
            for (int k = 0; k < most; k++) Spread(false);
            for (int k = 0; k < most; k++) Spread(true);
            bool Slender(int i) => (_info[_mx[i]].Splinters || stiffened != null && stiffened.Contains(i)) && depth[i] < most;

            int[] fibres = _dim == 2 ? HexFibres : FccFibres;
            int limit = _dim == 2 ? 2 : 4;
            var fibre = new Dictionary<int, int>();
            for (int o = 0; o < fibres.Length; o += 3)
            {
                int x = fibres[o], y = fibres[o + 1], z = fibres[o + 2];
                float rest = _dim == 2 ? o == 9 ? 2f * (float)Math.Sqrt(3) * _h : 3f * _h : 2f * (float)Math.Sqrt(2) * _h;
                int parts = o == 9 || _dim == 3 ? 2 : 3;
                foreach (var ((si, sj, sk), i) in lookup)
                {
                    if (!Slender(i) || !surface.Contains(i)) continue;
                    if (!lookup.TryGetValue((si + x, sj + y, sk + z), out int j) || !Slender(j) || !surface.Contains(j) || _mx[i] != _mx[j]) continue;
                    // Through wood all the way, not across a gap.
                    bool whole = true;
                    for (int part = 1; part < parts; part++)
                        whole &= lookup.TryGetValue((si + x * part / parts, sj + y * part / parts, sk + z * part / parts), out int between) && _mx[between] == _mx[i];
                    fibre.TryGetValue(i, out int a);
                    fibre.TryGetValue(j, out int b);
                    if (!whole || a >= limit || b >= limit || !AddBond(i, j, rest, FibreSnap)) continue;
                    fibre[i] = a + 1;
                    fibre[j] = b + 1;
                }
            }
        }

        /// <summary>
        /// Adds unbonded particles (sand, water, debris). Points that overlap existing
        /// particles are skipped. Returns the body id or -1.
        /// </summary>
        public int AddLoose(ReadOnlySpan<Vector3> points, MatterMaterial material, Vector3 velocity)
        {
            if (material == null) throw new ArgumentNullException(nameof(material));
            int body = _bodies.Count;
            var record = new BodyRecord();
            int local = -1;
            foreach (Vector3 raw in points)
            {
                Vector3 p = raw;
                if (_dim == 2) p.Z = 0;
                if (!Finite(p) || Occupied(p, 0.7f * _h) || _count - _free.Count >= _capacity) continue;
                if (local < 0) { local = Use(material); _bodies.Add(record); }
                Allocate(local, p, velocity, body, false);
                GridUpdate(record.Particles[record.Particles.Count - 1]);
            }
            if (local < 0) return -1;
            _listDirty = true;
            return body;
        }

        /// <summary>Whether a body was made, or set, anchored as a whole.</summary>
        public bool IsAnchored(int body) => ValidBody(body) && _bodies[body].Anchored;

        /// <summary>Whether a body was made by <see cref="AddRope"/>.</summary>
        public bool IsRope(int body) => ValidBody(body) && _bodies[body].Rope;

        private static bool Finite(Vector3 v) => v.LengthSquared() < 1e20f;

        /// <summary>
        /// The translation that brings particles spanning <paramref name="min"/> to
        /// <paramref name="max"/> (their centres) inside the solid bounds; zero when they are
        /// already clear. Apply it to a whole object, all its bodies and joints together.
        /// </summary>
        public Vector3 InsideBounds(Vector3 min, Vector3 max) => InsideBounds(min, max, _h);

        /// <summary>The same for particles of another size, see <see cref="AddCluster"/>.</summary>
        public Vector3 InsideBounds(Vector3 min, Vector3 max, float size)
        {
            float half = 0.5f * (size > 0 && size < _h ? size : _h), slack = 1e-3f * _h;
            var bmin = Settings.BoundsMin;
            var bmax = Settings.BoundsMax;
            var solid = Settings.SolidBounds;
            float Axis(float lo, float hi, float wallLo, float wallHi, MatterBounds low, MatterBounds high)
            {
                if ((solid & low) != 0 && lo < wallLo + half - slack) return wallLo + half - lo;
                if ((solid & high) != 0 && hi > wallHi - half + slack) return wallHi - half - hi;
                return 0;
            }
            return new Vector3(
                Axis(min.X, max.X, bmin.X, bmax.X, MatterBounds.MinX, MatterBounds.MaxX),
                Axis(min.Y, max.Y, bmin.Y, bmax.Y, MatterBounds.MinY, MatterBounds.MaxY),
                _dim == 3 ? Axis(min.Z, max.Z, bmin.Z, bmax.Z, MatterBounds.MinZ, MatterBounds.MaxZ) : 0);
        }

        private bool Occupied(Vector3 p, float radius)
        {
            int cx = CellOf(p.X), cy = CellOf(p.Y), cz = _dim == 3 ? CellOf(p.Z) : 0;
            int reachZ = _dim == 3 ? 1 : 0;
            for (int dz = -reachZ; dz <= reachZ; dz++)
                for (int dy = -1; dy <= 1; dy++)
                    for (int dx = -1; dx <= 1; dx++)
                    {
                        long key = Key(cx + dx, cy + dy, cz + dz);
                        for (int j = _head[Hash(cx + dx, cy + dy, cz + dz)]; j >= 0; j = _gridNext[j])
                            if (_cell[j] == key && (_state[j] & GasBit) == 0 && Vector3.DistanceSquared(Position(j), p) < radius * radius
                                && (SpawnThrough == null || !SpawnThrough.Contains(_body[j])))
                                return true;
                    }
            return false;
        }

        /// <summary>Whether a shape placed here would overlap existing particles.</summary>
        public bool Overlaps(IMatterShape shape, Vector3 position, Quaternion rotation)
        {
            var inverse = Quaternion.Conjugate(Quaternion.Normalize(rotation));
            float reach = shape.HalfExtents.Length() + _h;
            for (int i = 0; i < _count; i++)
            {
                if (!Alive(i) || (_state[i] & GasBit) != 0) continue;
                Vector3 d = Position(i) - position;
                if (d.LengthSquared() <= reach * reach && shape.Contains(Vector3.Transform(d, inverse))) return true;
            }
            return false;
        }

        private int Allocate(int local, Vector3 position, Vector3 velocity, int body, bool anchored)
        {
            int i = _free.Count > 0 ? _free.Pop() : _count++;
            ref MaterialInfo m = ref _info[local];
            float temperature = m.SpawnTemperature > 0 ? m.SpawnTemperature : Settings.AmbientTemperature;
            _node[i] = new Node { X = position.X, Y = position.Y, Z = position.Z, T = temperature, VX = velocity.X, VY = velocity.Y, VZ = _dim == 3 ? velocity.Z : 0 };
            if (anchored) _node[i].VX = _node[i].VY = _node[i].VZ = 0;
            _mx[i] = (ushort)local;
            _mat[i] = (ushort)_used[local];
            _body[i] = body;
            _uid[i] = _nextUid++;
            _nBonds[i] = _nBonds0[i] = 0;
            _quiet[i] = 0;
            _cracked[i] = false;
            _size[i] = 0;
            _contactCount[i] = 0;
            _mass[i] = m.Mass;
            _invMass[i] = 1f / m.Mass;
            _heatCapacity[i] = m.HeatCapacity;
            _soft[i] = 1f;
            _detTime[i] = float.MaxValue;
            _fuel[i] = 0;
            _age[i] = 0;
            _refX[i] = position.X; _refY[i] = position.Y; _refZ[i] = position.Z;
            byte state = AliveBit;
            if (anchored) state |= (byte)MatterState.Fixed;
            if (m.Liquid || temperature > m.Melting) state |= LiquidBit;
            _state[i] = 0;
            SetState(i, state);
            _bodies[body].Particles.Add(i);
            GridUpdate(i);
            _ledger.MassAdded += m.Mass;
            if (!anchored)
                _ledger.MomentumAdded.Add((double)m.Mass * velocity.X, (double)m.Mass * velocity.Y, _dim == 3 ? (double)m.Mass * velocity.Z : 0);
            return i;
        }

        // The strength factor of a bond: a spread that depends only on which two particles it joins.
        private static float BondStrength(int uidA, int uidB, float variation, float glue)
        {
            int low = Math.Min(uidA, uidB), high = Math.Max(uidA, uidB);
            uint hash = unchecked((uint)low * 2654435761u ^ (uint)high * 2246822519u);
            hash ^= hash >> 15;
            hash = unchecked(hash * 3266489917u);
            hash ^= hash >> 16;
            float random = (hash & 0xFFFF) / 32767.5f - 1f;
            return Math.Max(0.02f, (1f + random * variation) * glue);
        }

        // Adds the same bond to both ends.
        private bool AddBond(int i, int j, float rest, float glue)
        {
            if (i == j || _nBonds[i] >= _slots || _nBonds[j] >= _slots || Bonded(i, j)) return false;
            ref MaterialInfo a = ref _info[_mx[i]];
            ref MaterialInfo b = ref _info[_mx[j]];
            float strength = BondStrength(_uid[i], _uid[j], Math.Max(a.Variation, b.Variation), glue);
            _bonds[i * _slots + _nBonds[i]++] = new Bond { J = j, Rest = rest, Strength = strength };
            _bonds[j * _slots + _nBonds[j]++] = new Bond { J = i, Rest = rest, Strength = strength };
            Dirty(i);
            Dirty(j);
            return true;
        }

        /// <summary>
        /// Bonds the touching particles of two bodies (closer than 1.2 h). The weld is
        /// as strong as the weaker side, or less with a <paramref name="glue"/> weaker
        /// than that. Returns the number of bonds made.
        /// </summary>
        public int Weld(int bodyA, int bodyB, MatterMaterial? glue = null)
        {
            if (!ValidBody(bodyA) || !ValidBody(bodyB) || bodyA == bodyB) return 0;
            float reach = 1.2f * _h;
            int made = 0;
            foreach (int i in _bodies[bodyA].Particles)
            {
                if (!Alive(i) || _body[i] != bodyA) continue;
                int cx = CellOf(_node[i].X), cy = CellOf(_node[i].Y), cz = _dim == 3 ? CellOf(_node[i].Z) : 0;
                int reachZ = _dim == 3 ? 1 : 0;
                for (int dz = -reachZ; dz <= reachZ; dz++)
                    for (int dy = -1; dy <= 1; dy++)
                        for (int dx = -1; dx <= 1; dx++)
                        {
                            long key = Key(cx + dx, cy + dy, cz + dz);
                            for (int j = _head[Hash(cx + dx, cy + dy, cz + dz)]; j >= 0; j = _gridNext[j])
                            {
                                if (_cell[j] != key || !Alive(j) || _body[j] != bodyB) continue;
                                float d = Vector3.Distance(Position(i), Position(j));
                                if (d > reach) continue;
                                float strength = 1f;
                                if (glue != null)
                                {
                                    float weakest = Math.Min(_info[_mx[i]].TensileStress, _info[_mx[j]].TensileStress);
                                    if (weakest > 0) strength = Math.Min(1f, glue.TensileStrength / weakest);
                                }
                                if (!AddBond(i, j, d, strength)) continue;
                                _nBonds0[i]++;
                                _nBonds0[j]++;
                                made++;
                            }
                        }
            }
            _listDirty = true;
            return made;
        }

        /// <summary>
        /// Adds a rope or chain: a strand of particles whose bonds resist only
        /// stretching. Returns its body id, or -1.
        /// </summary>
        public int AddRope(Vector3 from, Vector3 to, MatterMaterial material)
        {
            if (material == null) throw new ArgumentNullException(nameof(material));
            if (_dim == 2) from.Z = to.Z = 0;
            float length = Vector3.Distance(from, to);
            if (!Finite(from) || !Finite(to) || !(length > 0)) return -1;
            int segments = Math.Max(1, (int)Math.Round(length / _h));
            if (segments + 1 > _capacity - _count + _free.Count) return -1;
            float rest = length / segments;
            int body = _bodies.Count;
            var record = new BodyRecord { Together = segments < TogetherLimit, Rope = true };
            _bodies.Add(record);
            int local = Use(material);
            for (int s = 0; s <= segments; s++)
            {
                int i = Allocate(local, Vector3.Lerp(from, to, s / (float)segments), Vector3.Zero, body, false);
                if (s == 0) continue;
                int previous = record.Particles[s - 1];
                AddBond(previous, i, rest, 1f);
                _bonds[previous * _slots + _nBonds[previous] - 1].Strength *= -1;
                _bonds[i * _slots + _nBonds[i] - 1].Strength *= -1;
            }
            foreach (int i in record.Particles) _nBonds0[i] = _nBonds[i];
            _listDirty = true;
            return body;
        }

        private bool ValidBody(int id) => id >= 0 && id < _bodies.Count;

        // Removes one particle and its bonds; its mass goes to a ledger account.
        private void Kill(int i, ref double account)
        {
            if (!Alive(i)) return;
            int first = i * _slots;
            for (int s = 0; s < _nBonds[i]; s++)
            {
                int j = _bonds[first + s].J;
                if (j < 0) continue;
                RemoveSlot(j, i);
                WakeOne(j);
            }
            _nBonds[i] = 0;
            double m = _mass[i];
            account += m;
            if ((_state[i] & (byte)MatterState.Fixed) == 0)
                _ledger.MomentumRemoved.Add(m * _node[i].VX, m * _node[i].VY, m * _node[i].VZ);
            if ((_state[i] & GasBit) != 0) _gasCount--;
            SetState(i, 0);
            _node[i].VX = _node[i].VY = _node[i].VZ = 0;
            _node[i].Gas = 0;
            _next[i] = _node[i];
            GridRemove(i);
            _contactCount[i] = 0;
            _free.Push(i);
            if (_gasCount == 0) _gasSpeed = 0;
        }

        /// <summary>Removes a whole body.</summary>
        public void RemoveBody(int id)
        {
            if (!ValidBody(id)) return;
            foreach (int i in _bodies[id].Particles.ToArray())
                if (_body[i] == id) Kill(i, ref _ledger.MassErased);
            _bodies[id].Particles.Clear();
            // The id is never handed out again: keep nothing for it but the record that holds its place.
            _bodies[id].Particles.TrimExcess();
            _ignored.RemoveWhere(pair => (int)(pair >> 32) == id || (int)pair == id);
        }

        /// <summary>Removes every particle within a radius.</summary>
        public int RemoveInRadius(Vector3 center, float radius)
        {
            int removed = 0;
            for (int i = 0; i < _count; i++)
            {
                if (!Within(i, center, radius)) continue;
                Kill(i, ref _ledger.MassErased);
                removed++;
            }
            WakeRadius(center, radius + 3 * _h);
            return removed;
        }

        /// <summary>
        /// Puts a body to sleep where it is, as if it had already settled: for scenes that start
        /// at rest, which then cost nothing until something moves them, wakes them or changes their
        /// supports. Its particles lose their velocity. Does nothing when
        /// <see cref="MatterWorldSettings.AllowSleeping"/> is off, and leaves burning matter and gas awake.
        /// </summary>
        public void Rest(int body)
        {
            if (!Settings.AllowSleeping || !ValidBody(body)) return;
            foreach (int i in _bodies[body].Particles)
                if (_body[i] == body && (_state[i] & (GasBit | (byte)MatterState.Burning)) == 0) PutToSleep(i);
        }

        /// <summary>
        /// Wakes a body together with everything that could move because it does: the bodies joined to
        /// it by joints or ropes and those touching it, and so on from each of those. Fixed matter is
        /// not followed: it stays where it is.
        /// </summary>
        public void WakeConnected(int body)
        {
            if (!ValidBody(body)) return;
            var found = new HashSet<int> { body };
            var queue = new Queue<int>();
            queue.Enqueue(body);
            void Add(int b)
            {
                if (ValidBody(b) && found.Add(b)) queue.Enqueue(b);
            }
            float reach = _h * (1f + SkinFactor);
            while (queue.Count > 0)
            {
                int b = queue.Dequeue();
                foreach (JointData j in _joints)
                {
                    if (j.Joint.Broken) continue;
                    if (j.A.Body == b) Add(j.B.Body);
                    if (j.B.Body == b) Add(j.A.Body);
                }
                foreach (int i in _bodies[b].Particles)
                {
                    if (_body[i] != b || !Alive(i)) continue;
                    Wake(i);
                    int cx = CellOf(_node[i].X), cy = CellOf(_node[i].Y), cz = _dim == 3 ? CellOf(_node[i].Z) : 0;
                    for (int dz = _dim == 3 ? -1 : 0; dz <= (_dim == 3 ? 1 : 0); dz++)
                        for (int dy = -1; dy <= 1; dy++)
                            for (int dx = -1; dx <= 1; dx++)
                            {
                                long key = Key(cx + dx, cy + dy, cz + dz);
                                for (int n = _head[Hash(cx + dx, cy + dy, cz + dz)]; n >= 0; n = _gridNext[n])
                                    if (_cell[n] == key && _body[n] != b && (_state[n] & (byte)MatterState.Fixed) == 0
                                        && Vector3.DistanceSquared(Position(i), Position(n)) < reach * reach)
                                        Add(_body[n]);
                            }
                }
            }
        }

        // Puts small bodies to sleep as a whole, which stops them jittering.
        private void RestBodies()
        {
            if (!Settings.AllowSleeping) return;
            float limit = SleepSpeed * SleepSpeed;
            for (int b = 0; b < _bodies.Count; b++)
            {
                BodyRecord body = _bodies[b];
                if (!body.Together || body.Awake <= 0) continue;
                float sum = 0, largest = 0;
                int n = 0;
                bool busy = false;
                foreach (int i in body.Particles)
                {
                    if (_body[i] != b || !IsAwake(_state[i])) continue;
                    if ((_state[i] & (GasBit | (byte)MatterState.Burning)) != 0) { busy = true; break; }
                    ref Node p = ref _node[i];
                    float v2 = p.VX * p.VX + p.VY * p.VY + p.VZ * p.VZ;
                    sum += v2;
                    largest = Math.Max(largest, v2);
                    n++;
                }
                if (busy || n == 0 || sum / n > limit || largest > 16 * limit) { body.Quiet = 0; continue; }
                body.Quiet += 32;
                if (body.Quiet < _sleepSteps) continue;
                body.Quiet = 0;
                foreach (int i in body.Particles)
                    if (_body[i] == b) PutToSleep(i);
            }
        }

        // Wakes a particle, and all of its body if the body sleeps as a whole.
        private void Wake(int i)
        {
            if ((_state[i] & SleepBit) == 0) { WakeOne(i); return; }
            int b = _body[i];
            if (b >= 0 && _bodies[b].Together)
            {
                _bodies[b].Quiet = 0;
                foreach (int j in _bodies[b].Particles)
                    if (_body[j] == b && Alive(j)) WakeOne(j);
            }
            else WakeOne(i);
        }
    }
}
