using System;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter
{
    /// <summary>
    /// Where a small hard thing struck: a spot far smaller than a particle, for the surfaces to show.
    /// </summary>
    public struct MatterMark
    {
        /// <summary>The particle struck.</summary>
        public int Uid;
        /// <summary>The point of contact from the centre of that particle, and the way the blow went, as they were then.</summary>
        public Vector3 Offset, Direction;
        /// <summary>Joules of the hardest blow on the spot.</summary>
        public float Energy;
        /// <summary>World time of the first blow, seconds.</summary>
        public float Time;
    }

    // Small things in a world of coarse particles. A particle may have a contact size of its
    // own, smaller than the spacing; 0 means the spacing. Everything else about it is ordinary.
    public sealed partial class MatterWorld
    {
        private readonly float[] _size;
        private bool _anySized;

        /// <summary>The contact size of a particle, metres: the spacing unless it was made smaller.</summary>
        public float SizeOf(int i) => _anySized && _size[i] > 0 ? _size[i] : _h;

        // How close two particles come before they push each other. Against a particle of the
        // full spacing the distance never goes below the radius of the holes between the sites of
        // a 3D lattice (0.707 h in a one layer wall), with some to spare, so that a small thing cannot slip through.
        private float Reach(float a, float b)
        {
            if (a == 0 && b == 0) return _h;
            float touch = 0.5f * ((a > 0 ? a : _h) + (b > 0 ? b : _h));
            if (_dim == 3 && (a == 0 || b == 0)) touch = Math.Max(touch, 0.76f * _h);
            return touch;
        }

        // The particles of a small thing are set closer than their size where its shape asks for it:
        // they do not push each other, or one that broke would fly apart like a charge.
        private bool OfOne(int i, int j) =>
            _size[i] > 0 && _size[j] > 0 && _body[i] == _body[j] && !_info[_mx[i]].Cullet && !_info[_mx[j]].Cullet;

        // A fast small thing aimed at a hole of a lattice would be through before the little it
        // overlaps the sites around can stop it: it meets them sooner, more the faster it is.
        private float Braced(float touch, float vx, float vy, float vz)
        {
            float squared = vx * vx + vy * vy + vz * vz;
            if (squared <= 900f) return touch;
            return Math.Max(touch, _h * Math.Min(0.86f, 0.76f + 0.002f * ((float)Math.Sqrt(squared) - 30f)));
        }

        // Broken glass is finer than a particle can say: it goes between those of standing glass
        // and out of the way of the small thing that broke it, so both leave the pane.
        private bool Passes(int a, int b, float sizeA, float sizeB)
        {
            bool one = _info[a].Cullet, other = _info[b].Cullet;
            return one != other && (one ? _info[b].Crumbles || sizeB > 0 : _info[a].Crumbles || sizeA > 0);
        }

        // A small hard thing puts its whole blow on a spot far smaller than a world particle. The
        // lattice cannot show that: its particle is stretched as a whole and by a blow that would
        // crack a real pane it barely moves. So a blow above the energy a material takes on a
        // spot does it directly: what is brittle breaks away from its neighbours, wood loses a
        // few bonds (a chip, which shows). Glass cracks in its pattern and the particle hit turns
        // into broken glass: the same mass, loose and small, so it falls out and leaves the hole.
        private const float StrikeSpeed = 2f;
        private const float MarkEnergy = 4f;
        /// <summary>Joules on a spot that break a rib or a skull.</summary>
        public const float InjuryEnergy = 60f;
        private const int MarkLimit = 64;
        private readonly System.Collections.Generic.List<MatterMark> _marks = new System.Collections.Generic.List<MatterMark>();

        /// <summary>The marks left by small hard things, oldest first.</summary>
        public System.Collections.Generic.IReadOnlyList<MatterMark> Marks => _marks;

        // One mark to a spot: the particles beside it feel the same blow.
        private void Mark(int by, int on, float energy)
        {
            if (energy < MarkEnergy) return;
            var way = Velocity(by);
            way = way.LengthSquared() > 1e-6f ? Vector3.Normalize(way) : Vector3.Normalize(Position(on) - Position(by));
            var point = Position(by) + way * (0.5f * _size[by]);
            for (int k = _marks.Count - 1; k >= 0; k--)
            {
                MatterMark mark = _marks[k];
                if (Time - mark.Time > 0.1f) break;
                if (_body[on] < 0 || !MarkedNear(mark, point)) continue;
                mark.Energy = Math.Max(mark.Energy, energy);
                _marks[k] = mark;
                return;
            }
            if (_marks.Count >= MarkLimit) _marks.RemoveAt(0);
            _marks.Add(new MatterMark { Uid = _uid[on], Offset = point - Position(on), Direction = way, Energy = energy, Time = Time });
        }

        private bool MarkedNear(in MatterMark mark, Vector3 point)
        {
            for (int i = 0; i < _count; i++)
                if (_uid[i] == mark.Uid) return Vector3.Distance(Position(i) + mark.Offset, point) < 0.6f * _h;
            return false;
        }
        private const int ChipBonds = 3;

        private static void StrikeEnergies(MatterMaterial m, out float shatters, out float chips)
        {
            shatters = chips = float.PositiveInfinity;
            if (m.Phase == MatterPhase.Granular) return;
            float strength = m.TensileStrength;
            switch (m.Category)
            {
                // A window breaks under a few joules, tempered and armoured glass need more as the square of their strength.
                case MatterCategory.Glass: shatters = 4f * (strength / 45e6f) * (strength / 45e6f); break;
                case MatterCategory.Ceramic: shatters = 3f; break;
                // Masonry and stone: a brick takes some 40 J.
                case MatterCategory.Rock:
                case MatterCategory.Construction: shatters = 40f * Math.Max(0.25f, strength / 3e6f); break;
                case MatterCategory.Wood: chips = 20f; break;
                // Flesh and bone: a few joules bruise (a mark only), a hard blow breaks what is under it.
                case MatterCategory.Organic: chips = InjuryEnergy; break;
            }
        }

        private void Strike(int by, int on, float speed)
        {
            if (!Alive(on) || !Alive(by) || _size[on] > 0) return;
            int n = _nBonds[on];
            ref MaterialInfo m = ref _info[_mx[on]];
            float mass = 0;
            foreach (int i in _bodies[_body[by]].Particles)
                if (_body[i] == _body[by] && Alive(i)) mass += _mass[i];
            float energy = 0.5f * mass * speed * speed;
            if (!m.Crumbles) Mark(by, on, energy);
            int take;
            if (energy >= m.Shatters) take = n;
            // One chip to a particle: a second blow on the same spot finds it already marked.
            else if (energy >= m.Chips && CloseBonds(on) == _nBonds0[on]) take = Math.Min(ChipBonds, n);
            else return;
            if (n == 0 && !m.Crumbles) return;
            bool crumbles = m.Crumbles;
            float cost = m.Shatters;
            if (crumbles && take == n)
            {
                // The rim of a hole already made only loses what is struck.
                bool whole = CloseBonds(on) == _nBonds0[on];
                var way = Velocity(by);
                MatterVector lost = Slow(_body[by], (float)Math.Sqrt(Math.Max(0f, 1f - cost / energy)));
                Emit(new MatterEvent { Kind = MatterEventKind.BondBroken, Position = Position(on), Velocity = way, Intensity = 1f, Material = _mat[on] });
                Smash(on, way, whole ? energy : 0, lost);
                return;
            }
            var at = Position(by);
            var partners = new (float Distance, int J)[n];
            for (int s = 0; s < n; s++)
            {
                int j = _bonds[on * _slots + s].J;
                partners[s] = (Vector3.DistanceSquared(Position(j), at), j);
            }
            Array.Sort(partners, (a, b) => a.Distance != b.Distance ? a.Distance.CompareTo(b.Distance) : a.J.CompareTo(b.J));
            for (int k = 0; k < take; k++)
            {
                int j = partners[k].J;
                for (int s = 0; s < _nBonds[on]; s++)
                    if (_bonds[on * _slots + s].J == j) _bonds[on * _slots + s].J = ~j;
                for (int s = 0; s < _nBonds[j]; s++)
                    if (_bonds[j * _slots + s].J == on) _bonds[j * _slots + s].J = ~on;
                CompactBonds(j);
                Wake(j);
            }
            CompactBonds(on);
            Wake(on);
            Emit(new MatterEvent { Kind = MatterEventKind.BondBroken, Position = Position(on), Velocity = Velocity(by), Intensity = 1f, Material = _mat[on] });
        }

        // A small thing through a sheet of glass: what is within reach of the blow breaks to
        // pieces, more of it the harder the blow, with a ragged edge; short cracks run on from
        // there, and whatever nothing holds any more goes with the rest. The sheet around stays.
        private void Smash(int on, Vector3 way, float energy, MatterVector momentum)
        {
            int material = _mx[on];
            way = way.LengthSquared() > 1e-6f ? Vector3.Normalize(way) : Vector3.UnitX;
            Vector3 centre = Position(on);
            float radius = energy <= 0 ? 0 : _h * Math.Max(1f, Math.Min(3f, (float)Math.Sqrt(energy / 32f)));
            var u = _dim == 2 ? Vector3.UnitZ : Vector3.Normalize(Vector3.Cross(way, Math.Abs(way.Y) < 0.8f ? Vector3.UnitY : Vector3.UnitX));
            var v = Vector3.Cross(way, u);
            var random = new Random(_uid[on]);
            float phase = (float)(random.NextDouble() * 2 * Math.PI);

            // The sheet around the blow, followed along its bonds, in the order it is found.
            var near = new System.Collections.Generic.List<int> { on };
            var seen = new System.Collections.Generic.HashSet<int> { on };
            for (int k = 0; k < near.Count; k++)
            {
                int i = near[k];
                for (int s = 0; s < _nBonds[i]; s++)
                {
                    int j = _bonds[i * _slots + s].J;
                    if (j >= 0 && _mx[j] == material && Vector3.Distance(Position(j), centre) < 2.5f * radius + _h && seen.Add(j)) near.Add(j);
                }
            }

            // Where each lies on the sheet: distance from the blow and angle around it.
            void Place(int i, out float r, out float angle)
            {
                Vector3 d = Position(i) - centre;
                d -= way * Vector3.Dot(d, way);
                r = d.Length();
                angle = (float)Math.Atan2(Vector3.Dot(d, u), Vector3.Dot(d, v));
            }

            // This part of the sheet counts as cracked: the jolt of losing a piece of it must not
            // run a crack pattern over all the rest.
            foreach (int i in near) _cracked[i] = true;

            var gone = new System.Collections.Generic.List<int>();
            foreach (int i in near)
            {
                Place(i, out float r, out float angle);
                float ragged = radius * (1f + 0.25f * (float)Math.Sin(5 * angle + phase) + 0.15f * (float)Math.Sin(9 * angle - phase));
                if (i == on || r < ragged) gone.Add(i);
            }

            // Cracks: the bonds across a few radii, out to twice the hole.
            int Sector(float angle) => (int)Math.Floor((angle + phase + 0.3f * Math.Sin(3 * angle)) / (2 * Math.PI) * 7 + 14) % 7;
            foreach (int i in near)
            {
                Place(i, out float r, out float angle);
                if (r > 2f * radius) continue;
                for (int s = 0; s < _nBonds[i]; s++)
                {
                    int j = _bonds[i * _slots + s].J;
                    if (j < 0 || j < i || _mx[j] != material) continue;
                    Place(j, out float other, out float there);
                    if (other > 2f * radius || Sector(angle) == Sector(there)) continue;
                    _bonds[i * _slots + s--] = _bonds[i * _slots + --_nBonds[i]];
                    RemoveSlot(j, i);
                    AddContact(i, j);
                    AddContact(j, i);
                    Dirty(i);
                    Dirty(j);
                    Wake(i);
                }
            }

            var rim = new System.Collections.Generic.List<int>();
            foreach (int i in gone) Sever(i, rim);
            foreach (int i in gone) Crumble(i, i == on ? momentum : default);

            // Pieces cut off all around: not one of them reaches the frame or the rest of the sheet.
            var held = new System.Collections.Generic.HashSet<int>();
            foreach (int i in near)
                if (_mx[i] == material) rim.Add(i);
            var piece = new System.Collections.Generic.List<int>();
            var taken = new System.Collections.Generic.HashSet<int>();
            foreach (int seed in rim)
            {
                if (_mx[seed] != material || held.Contains(seed) || !Alive(seed)) continue;
                piece.Clear();
                piece.Add(seed);
                taken.Clear();
                taken.Add(seed);
                bool holds = false;
                for (int k = 0; k < piece.Count && !holds; k++)
                {
                    int i = piece[k];
                    holds = (_state[i] & (byte)MatterState.Fixed) != 0 || piece.Count > 12;
                    for (int s = 0; s < _nBonds[i] && !holds; s++)
                    {
                        int j = _bonds[i * _slots + s].J;
                        if (j < 0) continue;
                        holds = _mx[j] != material || held.Contains(j);
                        if (taken.Add(j)) piece.Add(j);
                    }
                }
                if (holds) held.UnionWith(piece);
                else
                    foreach (int i in piece)
                    {
                        Sever(i, null);
                        Crumble(i, default);
                    }
            }
        }

        // Breaks every bond of a particle.
        private void Sever(int i, System.Collections.Generic.List<int>? freed)
        {
            for (int s = 0; s < _nBonds[i]; s++)
            {
                int j = _bonds[i * _slots + s].J;
                if (j < 0) continue;
                RemoveSlot(j, i);
                Dirty(j);
                Wake(j);
                freed?.Add(j);
            }
            _nBonds[i] = 0;
            Dirty(i);
            Wake(i);
        }

        // Broken glass keeps the mass of what it was and takes the momentum the striker lost.
        private void Crumble(int i, MatterVector momentum)
        {
            int local = Use(MatterMaterials.ById("glass_shards"));
            _mx[i] = (ushort)local;
            _mat[i] = (ushort)_used[local];
            _size[i] = 0.4f * _h;
            _anySized = true;
            SetState(i, (byte)(_state[i] & ~(byte)MatterState.Fixed));
            _invMass[i] = 1f / _mass[i];
            ref Node node = ref _node[i];
            node.VX += (float)(momentum.X / _mass[i]);
            node.VY += (float)(momentum.Y / _mass[i]);
            if (_dim == 3) node.VZ += (float)(momentum.Z / _mass[i]);
            Dirty(i);
            _listDirty = true;
        }

        // Scales the velocity of a whole body: the energy that breaking something took from it.
        // Returns the momentum the body lost.
        private MatterVector Slow(int body, float keep)
        {
            var given = new MatterVector();
            foreach (int i in _bodies[body].Particles)
            {
                if (_body[i] != body || !Alive(i) || (_state[i] & (byte)MatterState.Fixed) != 0) continue;
                ref Node n = ref _node[i];
                double lost = _mass[i] * (keep - 1.0);
                given.Add(-lost * n.VX, -lost * n.VY, -lost * n.VZ);
                n.VX *= keep; n.VY *= keep; n.VZ *= keep;
            }
            return given;
        }

        private void FindSized()
        {
            _anySized = false;
            for (int i = 0; i < _count && !_anySized; i++) _anySized = _size[i] > 0;
        }

        /// <summary>
        /// Adds a small thing made of particles of their own contact <paramref name="size"/> at
        /// the given world points; every two of them closer than <paramref name="reach"/> are
        /// bonded at the distance they have. <paramref name="masses"/> gives the mass of each, or
        /// is empty to take that of its material. The springs are those of the material, so its
        /// density should suit the mass (mass over the volume of one world particle): a mass far
        /// below that is raised to half of it, for the time step. Points too close to existing
        /// matter are left out. Returns the body id, or -1 if nothing could be added.
        /// </summary>
        public int AddCluster(ReadOnlySpan<Vector3> points, ReadOnlySpan<MatterMaterial> materials, ReadOnlySpan<float> masses,
            float size, float reach, Vector3 velocity, bool anchored = false)
        {
            if (materials.Length != points.Length || masses.Length != 0 && masses.Length != points.Length)
                throw new ArgumentException("One material, and one mass or none, for each point.");
            if (!(size > 0 && size < _h) || !Finite(velocity)) return -1;
            float clear = 0.7f * Reach(size, 0);
            int room = _capacity - _count + _free.Count;
            var keep = new int[points.Length];
            int total = 0;
            for (int n = 0; n < points.Length; n++)
            {
                keep[n] = -1;
                if (total < room && Finite(points[n]) && !Occupied(points[n], clear)) { keep[n] = 0; total++; }
            }
            if (total == 0) return -1;
            int body = _bodies.Count;
            var record = new BodyRecord { Anchored = anchored, Together = total <= TogetherLimit };
            _bodies.Add(record);
            _anySized = true;
            for (int n = 0; n < points.Length; n++)
            {
                if (keep[n] < 0) continue;
                Vector3 at = points[n];
                if (_dim == 2) at.Z = 0;
                int local = Use(materials[n]);
                int i = keep[n] = Allocate(local, at, velocity, body, anchored);
                _size[i] = size;
                if (masses.Length == 0 || !(masses[n] > 0)) continue;
                float own = _info[local].Mass, mass = Math.Max(masses[n], 0.5f * own), more = mass - own;
                _mass[i] = mass;
                _invMass[i] = 1f / mass;
                _heatCapacity[i] = _info[local].HeatCapacity * (mass / own);
                _ledger.MassAdded += more;
                if (!anchored)
                    _ledger.MomentumAdded.Add((double)more * velocity.X, (double)more * velocity.Y, _dim == 3 ? (double)more * velocity.Z : 0);
            }
            // The nearest pairs first: a particle has only so many bonds.
            var pairs = new System.Collections.Generic.List<(float Length, int A, int B)>();
            for (int a = 0; a < points.Length; a++)
                for (int b = a + 1; b < points.Length; b++)
                {
                    if (keep[a] < 0 || keep[b] < 0 || !_info[_mx[keep[a]]].Bonded || !_info[_mx[keep[b]]].Bonded) continue;
                    float length = Vector3.Distance(Position(keep[a]), Position(keep[b]));
                    if (length <= reach && length > 1e-3f * size) pairs.Add((length, a, b));
                }
            pairs.Sort((x, y) => x.Length != y.Length ? x.Length.CompareTo(y.Length) : x.A != y.A ? x.A.CompareTo(y.A) : x.B.CompareTo(y.B));
            // Bonds shorter than the lattice's strain more at the same blow: a thrown stone's
            // are held stronger, or it would shatter where a real one only bounces.
            float stone = 4f * (_h / size) * (_h / size);
            foreach (var (length, a, b) in pairs) AddBond(keep[a], keep[b], length, materials[a].Category == MatterCategory.Rock && materials[b].Category == MatterCategory.Rock ? stone : 1f);
            foreach (int i in record.Particles) _nBonds0[i] = CloseBonds(i);
            _listDirty = true;
            return body;
        }
    }
}
