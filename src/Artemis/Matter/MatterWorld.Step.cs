using System;
using System.Collections.Generic;
using System.Runtime.CompilerServices;
#if NET7_0_OR_GREATER
using System.Runtime.Intrinsics;
#endif
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter
{
    // Time integration. One parallel pass per substep over the chunks that hold awake
    // particles reads the previous state and writes the next one; everything that
    // changes topology is queued per chunk and applied serially in chunk order.
    public sealed partial class MatterWorld
    {
        private sealed class Chunk
        {
            public readonly List<int> Broken = new List<int>(64);   // particles holding broken slots
            public readonly List<int> Wake = new List<int>(64);
            public readonly List<int> Sleep = new List<int>(64);
            public readonly List<int> Kill = new List<int>(8);
            public readonly List<int> Trigger = new List<int>(8);
            public readonly List<(int By, int On, float Speed)> Strikes = new List<(int, int, float)>();
            public readonly List<Scrape> Scrapes = new List<Scrape>();   // fast contacts, for their traces
            public readonly MatterEvent[] Events = new MatterEvent[8];
            public int EventCount;
            public float MaxSpeed2;
            public readonly BondSum[] Bonded = new BondSum[ChunkSize];
            public bool Moved;
            public double GX, GY, GZ, BX, BY, BZ, SX, SY, SZ, DX, DY, DZ;
        }

        private readonly Chunk[] _chunks;
        private readonly Action<int> _stepChunk;
        private float _dt;
        private float _maxSpeed;
        private int _gasCount;
        private float _gasSpeed;
        private int _sleepSteps;
        private const float SleepSpeed = 0.03f;
        private const float FreeWay = 2f;
        // What a wall gives back of the blast that meets it: it is gas, not lumps of explosive that stop there.
        private const float BlastReflection = 0.9f;

        /// <summary>The largest stable substep for the current state, seconds.</summary>
        public float StableTimeStep
        {
            get
            {
                float dt = 0.3f * _h / _c;
                float fastest = _gasCount > 0 ? Math.Max(_maxSpeed, _gasSpeed) : _maxSpeed;
                if (fastest * dt > 0.25f * _h) dt = 0.25f * _h / fastest;
                return dt;
            }
        }

        /// <summary>
        /// Advances by up to <paramref name="simSeconds"/> using at most
        /// <paramref name="maxSubSteps"/> substeps and returns the time really simulated.
        /// </summary>
        public float Advance(float simSeconds, int maxSubSteps)
        {
            if (!(simSeconds > 0) || maxSubSteps <= 0)
                return 0f;
            double done = 0;
            for (int s = 0; s < maxSubSteps; s++)
            {
                double left = simSeconds - done;
                if (left <= simSeconds * 1e-6) break;
                if (_awakeCount == 0 && _flows.Length > 0) WakeFlows();
                // Nothing moving and nothing pending: time just passes.
                if (_awakeCount == 0 && _detonations.Count == 0)
                {
                    _time += left;
                    return simSeconds;
                }
                if (_useGpu && TryGpuBatch((float)left, maxSubSteps - s, out int ran, out double simulated))
                {
                    done += simulated;
                    s += ran - 1;
                    continue;
                }
                float dt = StableTimeStep;
                if (dt > left) dt = (float)left;
                LastStepOnGpu = false;
                done += Step(dt);
            }
            return (float)done;
        }

        // Waking a thread only pays when there is enough for it to do. The caller never
        // waits for a thread that has not woken, so a busy machine loses little.
        private const int ParticlesPerThread = 1000;
        private int Helpers => _awakeCount / ParticlesPerThread - 1;

        // Returns the time it took: less than asked for when something goes off in it.
        private float Step(float dt)
        {
            _dt = dt;
            _sleepSteps = (int)Math.Min(4000, Math.Max(400, 0.2f / (0.3f * _h / _c)));
            ProcessDetonations();
            // The gas just born is much faster than what the step was chosen for.
            _dt = dt = Math.Min(dt, StableTimeStep);
            if (_flows.Length > 0 && (_steps & 63) == 0) WakeFlows();
            if ((_steps & 15) == 0) SlowPass(dt * 16);

            _activeCount = 0;
            int chunks = (_count + ChunkSize - 1) >> ChunkShift;
            for (int c = 0; c < chunks; c++)
                if (_chunkAwake[c] > 0)
                {
                    _activeChunks[_activeCount++] = c;
                    if (_chunks[c] == null) _chunks[c] = new Chunk();
                }

            if (_listDirty) RebuildNeighbours();
            else if (_exposed.Count > 0) FindExposed();
            if (_fresh.Count > 0)
            {
                foreach (int i in _fresh) if (IsAwake(_state[i])) GridUpdate(i);
                foreach (int i in _fresh)
                {
                    if (!IsAwake(_state[i])) continue;
                    _refX[i] = (float)_node[i].X; _refY[i] = (float)_node[i].Y; _refZ[i] = (float)_node[i].Z;
                    FindContacts(i);
                }
                _fresh.Clear();
            }

            _workers.Run(_stepChunk, _activeCount, Helpers);

            var t = _node; _node = _next; _next = t;
            _time += dt;
            _steps++;
            ApplyQueued();
            StepJoints(dt);
            if ((_steps & 31) == 0) RestBodies();
            return dt;
        }

        private void ApplyQueued()
        {
            float max = 0;
            for (int a = 0; a < _activeCount; a++)
            {
                int c = _activeChunks[a];
                Chunk q = _chunks[c];
                _viewDirty[c] = true;
                _anyViewDirty = true;
                if (q.MaxSpeed2 > max) max = q.MaxSpeed2;
                if (q.Scrapes.Count > 0) ApplyScrapes(q);
                if (q.Moved) _listDirty = true;
                _ledger.ImpulseGravity.Add(q.GX, q.GY, q.GZ);
                _ledger.ImpulseBounds.Add(q.BX, q.BY, q.BZ);
                _ledger.ImpulseSupports.Add(q.SX, q.SY, q.SZ);
                _ledger.ImpulseDrag.Add(q.DX, q.DY, q.DZ);
                for (int k = 0; k < q.EventCount; k++) Emit(q.Events[k]);
                foreach (int i in q.Broken) CompactBonds(i);
            }
            if (_anySized)
                for (int a = 0; a < _activeCount; a++)
                    foreach (var (by, on, speed) in _chunks[_activeChunks[a]].Strikes) Strike(by, on, speed);
            // Only once every broken slot is gone, so that the pattern sees clean bonds.
            foreach (int i in _shatter) Shatter(i);
            _shatter.Clear();
            _maxSpeed = (float)Math.Sqrt(max);
            // Sleeping decisions first, then wake ups override them.
            for (int a = 0; a < _activeCount; a++)
                foreach (int i in _chunks[_activeChunks[a]].Sleep) PutToSleep(i);
            for (int a = 0; a < _activeCount; a++)
            {
                Chunk q = _chunks[_activeChunks[a]];
                foreach (int i in q.Wake) Wake(i);
                foreach (int i in q.Trigger) Initiate(i, (float)_time);
                foreach (int i in q.Kill) Kill(i, ref _ledger.MassOutOfBounds);
            }
        }

        private void PutToSleep(int i)
        {
            if (!IsAwake(_state[i])) return;
            ref Node n = ref _node[i];
            double m = _mass[i];
            _ledger.ImpulseDrag.Add(-m * n.VX, -m * n.VY, -m * n.VZ);
            n.VX = n.VY = n.VZ = 0;
            GridUpdate(i);
            SetState(i, (byte)(_state[i] | SleepBit));
        }

        private void WakeOne(int i)
        {
            _quiet[i] = 0;
            if ((_state[i] & SleepBit) == 0) return;
            SetState(i, (byte)(_state[i] & ~SleepBit));
            _fresh.Add(i);
        }

        // The first crack through a notch-sensitive particle weakens what still holds
        // it, so that the crack runs on. Both ends of each bond change together.
        private void Crack(int i)
        {
            _cracked[i] = true;
            float keep = _info[_mx[i]].Notch;
            bool splinters = _info[_mx[i]].Splinters;
            int first = i * _slots;
            for (int s = 0; s < _nBonds[i]; s++)
            {
                ref Bond b = ref _bonds[first + s];
                if (b.J < 0 || _cracked[b.J]) continue;   // already weakened from that side
                if (splinters && b.Strength > SplinterHolds) continue;
                b.Strength *= keep;
                int other = b.J * _slots;
                for (int t = 0; t < _nBonds[b.J]; t++)
                    if (_bonds[other + t].J == i) _bonds[other + t].Strength = b.Strength;
            }
        }

        // Removes slots marked as broken and turns those pairs into contacts.
        private void CompactBonds(int i)
        {
            int first = i * _slots;
            int n = _nBonds[i];
            bool removed = false;
            for (int s = 0; s < n; s++)
            {
                if (_bonds[first + s].J >= 0) continue;
                removed = true;
                int j = ~_bonds[first + s].J;
                _bonds[first + s] = _bonds[first + --n];
                s--;
                AddContact(i, j);
                if (((_uid[i] + _uid[j]) & 7) == 0 && _uid[i] < _uid[j])
                    Emit(new MatterEvent { Kind = MatterEventKind.BondBroken, Position = Position(i), Velocity = Velocity(i), Intensity = 1f, Material = _mat[i] });
            }
            bool wasInterior = _nBonds[i] >= FullBonds;
            _nBonds[i] = n;
            if (removed && !_cracked[i])
            {
                if (_info[_mx[i]].Shard > 0 || _info[_mx[i]].Dice > 0) _shatter.Add(i);
                else if (_info[_mx[i]].Notch < 1f) Crack(i);
            }
            Dirty(i);
            if (wasInterior && (n < FullBonds || _info[_mx[i]].Splinters)) _exposed.Add(i);
        }

#if NET5_0_OR_GREATER
        [MethodImpl(MethodImplOptions.AggressiveOptimization)]
#endif
        private void StepChunk(int activeIndex)
        {
            int index = _activeChunks[activeIndex];
            Chunk q = _chunks[index];
            q.Broken.Clear(); q.Wake.Clear(); q.Sleep.Clear(); q.Kill.Clear(); q.Trigger.Clear(); q.Strikes.Clear();
            q.EventCount = 0;
            q.Moved = false;
            int start = index << ChunkShift;
            int end = Math.Min(_count, start + ChunkSize);

            float dt = _dt, h = _h, invDt = 1f / dt;
            var node = _node;
            var next = _next;
            var state = _state;
            var mats = _mx;
            var pairs = _pairs;
            var softness = _soft;
            int nm = _used.Count, slots = _slots, maxContacts = _maxContacts;
            Vector3 g = Settings.Gravity;
            Vector3 wind = Settings.Wind;
            if (_dim == 2) { g.Z = 0; wind.Z = 0; }
            float gLength = g.Length();
            bool damper = gLength > 0;
            float air = Math.Max(0, Settings.AirDensity);
            bool allowSleep = Settings.AllowSleeping;
            FlowSlot[] flows = _flows;
            int fullBonds = _dim == 2 ? 6 : 12;
            float wake2 = 4 * SleepSpeed * SleepSpeed, sleep2 = SleepSpeed * SleepSpeed;
            float quietAcceleration = 2f * gLength + 0.02f * SleepSpeed * invDt;
            float thermal = MathF.Min(dt * Settings.ThermalRateScale, 0.04f / _maxDiffusion);
            // Fresh gas is about to go as fast as its energy takes it, and the time step already allows for that:
            // held back to the speed of what still lies there, a charge lost energy and pushed to one side.
            float maxDv = MathF.Max(_c, _gasCount > 0 ? MathF.Max(_maxSpeed, _gasSpeed) : _maxSpeed) * 0.5f;
            float moved2 = SkinFactor * h * 0.5f;
            moved2 *= moved2;
            var bmin = Settings.BoundsMin;
            var bmax = Settings.BoundsMax;
            var solid = Settings.SolidBounds;
            float half = 0.5f * h, mu = Settings.GroundFriction;
            float gasRange = _gasRange * h, gasSolidRange = GasSolidRange * h;

            bool anySoft = _anySoft;
            bool sized = _anySized;
            var size = _size;
            bool anySkipped = _count - _free.Count != _awakeCount;
            float maxSpeed2 = 0;
#if NET7_0_OR_GREATER
            bool simd = Settings.UseSimd && VectorBondsSupported;
#endif
            double gx = 0, gy = 0, gz = 0, bx = 0, by = 0, bz = 0, sx = 0, sy = 0, sz = 0, dx0 = 0, dy0 = 0, dz0 = 0;

            // Bonds first, for the whole chunk: in a tight loop of its own the processor overlaps
            // the loads of one particle with the arithmetic of the one before.
            var sums = q.Bonded;
            for (int i = start; i < end; i++)
            {
                ref BondSum b = ref sums[i - start];
                b = default;
                int bondCount = _nBonds[i];
                if (bondCount == 0 || (state[i] & AliveBit) == 0 || (state[i] & SkipBits) != 0) continue;
                ref Node a = ref node[i];
                bool moving = a.VX * a.VX + a.VY * a.VY + a.VZ * a.VZ > wake2;
#if NET7_0_OR_GREATER
                if (simd) SumBondsWide(i, bondCount, in a, softness[i], moving, anySoft, anySkipped, q, ref b);
                else
#endif
                SumBonds(i, 0, bondCount, in a, softness[i], moving, anySoft, anySkipped, q, ref b);
            }

            for (int i = start; i < end; i++)
            {
                byte st = state[i];
                Node a = node[i];
                if ((st & AliveBit) == 0 || (st & SkipBits) != 0)
                {
                    next[i] = a;
                    continue;
                }

                int mi = mats[i];
                int row = mi * nm;
                bool isGas = (st & GasBit) != 0;
                bool moving = a.VX * a.VX + a.VY * a.VY + a.VZ * a.VZ > wake2;
                float fx = 0, fy = 0, fz = 0, heat = 0, conduction = 0, gasDelta = 0;
                float soft = softness[i];
                float mass = _mass[i];

                int count = _nBonds[i];
                if (count > 0)
                {
                    ref BondSum bonded = ref sums[i - start];
                    fx = bonded.FX; fy = bonded.FY; fz = bonded.FZ;
                    heat = bonded.Heat; conduction = bonded.Conduction;
                    sx += bonded.SX; sy += bonded.SY; sz += bonded.SZ;
                }

                int cStart = i * maxContacts;
                int cEnd = cStart + _contactCount[i];
                bool touching = count > 0;
                for (int s = cStart; s < cEnd; s++)
                {
                    int j = _contacts[s];
                    byte sj = state[j];
                    if ((sj & AliveBit) == 0) continue;
                    ref Node n = ref At(node, j);
                    float dx = (float)(n.X - a.X), dy = (float)(n.Y - a.Y), dz = (float)(n.Z - a.Z);
                    float r2 = dx * dx + dy * dy + dz * dz;
                    bool otherGas = (sj & GasBit) != 0;
                    ref Pair p = ref At(pairs, row + mats[j]);
                    bool fluid = ((st | sj) & LiquidBit) != 0;
                    float touch = sized ? Reach(size[i], size[j]) : h;
                    if (sized && _dim == 3 && (size[i] > 0) != (size[j] > 0)) touch = Braced(touch, a.VX - n.VX, a.VY - n.VY, a.VZ - n.VZ);
                    float range = touch;
                    bool soft2 = false;
                    if (isGas || otherGas) range = isGas && otherGas ? gasRange : gasSolidRange;
                    else if (p.Cohesion > 0 || p.Viscous > 0) { range = 1.25f * touch; soft2 = true; }
                    if (r2 >= range * range) continue;
                    if (sized && (Passes(mi, mats[j], size[i], size[j]) || OfOne(i, j))) continue;

                    float r = MathF.Sqrt(r2);
                    float ux, uy, uz;
                    if (r > 1e-6f * h) { float inv = 1f / r; ux = dx * inv; uy = dy * inv; uz = dz * inv; }
                    else { ux = _uid[i] < _uid[j] ? 1f : -1f; uy = uz = 0; }
                    float rvx = n.VX - a.VX, rvy = n.VY - a.VY, rvz = n.VZ - a.VZ;
                    float vn = rvx * ux + rvy * uy + rvz * uz; // positive when separating
                    float push = 0;      // repulsive force magnitude
                    float tx = 0, ty = 0, tz = 0;

                    if (isGas || otherGas)
                    {
                        float energy = isGas && otherGas ? 0.5f * (a.Gas + n.Gas) : isGas ? a.Gas : n.Gas;
                        float gasForce = 0.5f * energy / h * (1f - r / range);
                        push += gasForce;
                        if (isGas) gasDelta -= (otherGas ? 0.5f : 1f) * gasForce * vn * dt;
                    }

                    float overlap = touch - r;
                    if (overlap > 0 && !(isGas && otherGas))
                    {
                        float x = overlap / touch;
                        float k = p.ContactK * MathF.Min(4f, 1f + 6f * x * x);
                        // A small thing has soft springs for its little weight and a short way to go: its
                        // contacts grow much firmer with depth, well within what the time step takes.
                        if (sized && (size[i] > 0 || size[j] > 0)) k = p.ContactK * MathF.Min(12f, 1f + 30f * x * x);
                        // Faster than the wave speed: stiffen so that nothing tunnels through.
                        if (-vn > _c) k *= MathF.Min(64f, vn * vn / (_c * _c));
                        float normal = k * overlap - p.ContactDamp * vn;
                        if (normal < 0) normal = 0;
                        push += normal;
                        heat += 0.5f * p.ContactDamp * vn * vn * dt;

                        float ex = rvx - vn * ux, ey = rvy - vn * uy, ez = rvz - vn * uz;
                        float slide = MathF.Sqrt(ex * ex + ey * ey + ez * ez);
                        if (slide > 1e-9f && p.Friction > 0 && !fluid)
                        {
                            // Regularised Coulomb friction, stiff enough to hold a heap.
                            float viscous = 0.12f * MathF.Min(mass, _mass[j]) * invDt;
                            float friction = MathF.Min(p.Friction * normal, viscous * slide) / slide;
                            tx = friction * ex; ty = friction * ey; tz = friction * ez;
                            heat += 0.5f * friction * slide * slide * dt;
                        }
                        // Fast contacts between two things are followed for the trace they leave (MatterWorld.Scrape.cs).
                        if (vn * vn + slide * slide > ScrapeSpeed2 && !fluid && !isGas && !otherGas && _body[i] != _body[j]
                            && (_uid[i] < _uid[j] || (sj & SkipBits) != 0) && q.Scrapes.Count < ScrapeLimit)
                        {
                            float work = MathF.Sqrt(tx * tx + ty * ty + tz * tz) * slide * dt;
                            q.Scrapes.Add(new Scrape(i, j, normal, work, new Vector3(rvx, rvy, rvz)));
                        }

                        if (-vn > 30f && _uid[i] < _uid[j] && q.EventCount < q.Events.Length && ((_uid[i] + _steps) & 7) == 0)
                        {
                            bool spark = -vn > 150f && Sparking(MatterMaterials.ByIndex(_mat[i]), MatterMaterials.ByIndex(_mat[j])) != null;
                            q.Events[q.EventCount++] = new MatterEvent
                            {
                                Kind = spark ? MatterEventKind.Spark : MatterEventKind.Impact,
                                Position = new Vector3((float)a.X + 0.5f * dx, (float)a.Y + 0.5f * dy, (float)a.Z + 0.5f * dz),
                                Velocity = new Vector3(a.VX, a.VY, a.VZ), Intensity = -vn, Material = _mat[i],
                            };
                        }
                        // What crumbles also goes where the thing only scrapes it, at the rim of its hole.
                        if (sized && vn < 0 && size[i] > 0 && size[j] == 0 && _info[mi].Hard)
                        {
                            bool crumbles = _info[mats[j]].Crumbles;
                            float blow = crumbles ? MathF.Sqrt(rvx * rvx + rvy * rvy + rvz * rvz) : -vn;
                            if (blow > StrikeSpeed && (crumbles || _nBonds[j] > 0)) q.Strikes.Add((i, j, blow));
                        }
                        float trigger = _info[mi].Trigger;
                        if (trigger > 0 && !isGas && -vn > trigger && _detTime[i] == float.MaxValue) q.Trigger.Add(i);
                        touching = true;
                    }

                    if (soft2 && p.Cohesion > 0 && overlap <= 0)
                    {
                        float t = -overlap / (0.25f * h);
                        push -= p.Cohesion * 4f * t * (1f - t);
                    }
                    if (soft2 && p.Viscous > 0 && fluid)
                    {
                        float coefficient = MathF.Min(p.Viscous * (1f - 0.5f * r / range), 0.06f * MathF.Min(mass, _mass[j]) * invDt);
                        tx += coefficient * rvx; ty += coefficient * rvy; tz += coefficient * rvz;
                    }

                    if (otherGas && !isGas && n.Gas > 0 && overlap > -0.3f * h && _info[mi].Explosive && _detTime[i] == float.MaxValue)
                        q.Trigger.Add(i);

                    float px = -push * ux + tx, py = -push * uy + ty, pz = -push * uz + tz;
                    fx += px; fy += py; fz += pz;
                    if (overlap > 0) conduction += p.Conduction * (n.T - a.T);
                    if ((sj & SkipBits) != 0)
                    {
                        sx += px * dt; sy += py * dt; sz += pz * dt;
                        if (moving && push != 0 && (sj & SleepBit) != 0) q.Wake.Add(j);
                    }
                }

                float invMass = _invMass[i];
                float dvx = fx * invMass * dt, dvy = fy * invMass * dt, dvz = fz * invMass * dt;
                float dv2 = dvx * dvx + dvy * dvy + dvz * dvz;
                if (dv2 > maxDv * maxDv)
                {
                    float s = maxDv / MathF.Sqrt(dv2);
                    dx0 += (double)mass * dvx * (s - 1); dy0 += (double)mass * dvy * (s - 1); dz0 += (double)mass * dvz * (s - 1);
                    dvx *= s; dvy *= s; dvz *= s;
                }
                // The work above is that of the speed before the step; the gas pays for the rest of it too.
                if (isGas && (st & (byte)MatterState.Detonated) != 0) gasDelta -= 0.5f * mass * (dvx * dvx + dvy * dvy + dvz * dvz);
                float vx = a.VX + dvx + g.X * dt, vy = a.VY + dvy + g.Y * dt, vz = a.VZ + dvz + g.Z * dt;
                gx += mass * g.X * dt; gy += mass * g.Y * dt; gz += mass * g.Z * dt;

                // Air drag on exposed particles; gas also mixes with the air.
                float airHeat = 0, airHeating = 0, burner = 0;
                float exposed = count >= fullBonds || !(air > 0) ? 0f : 1f - count / (float)fullBonds;
                // A particle of its own size has its own face to the air, and is never walled in.
                float face = h;
                if (sized && size[i] > 0) { face = size[i]; exposed = air > 0 ? 1f : 0f; }
                if (isGas || exposed > 0)
                {
                    float wx = vx - wind.X, wy = vy - wind.Y, wz = vz - wind.Z;
                    float boost = 1, grip = 0;
                    if (flows.Length > 0 && FlowAt(flows, in a, _body[i], count == 0 && !isGas, mi, mass,
                        out Vector3 stream, out boost, out grip, out airHeat, out airHeating, out burner))
                    {
                        wx -= stream.X; wy -= stream.Y; wz -= _dim == 3 ? stream.Z : 0;
                    }
                    float speed = MathF.Sqrt(wx * wx + wy * wy + wz * wz);
                    float rate = 0.25f * air * face * face * exposed * invMass * speed;
                    // The gas of a charge goes its first metres nearly unhindered: there is too little air there to stop it.
                    if (isGas) rate += speed / (60f * h) * ((st & (byte)MatterState.Detonated) != 0 && _dim == 3 ? MathF.Min(1f, speed * _age[i] / FreeWay) : 1f);
                    rate = rate * boost + grip;
                    float lose = rate * dt / (1f + rate * dt);
                    dx0 -= (double)mass * wx * lose; dy0 -= (double)mass * wy * lose; dz0 -= (double)mass * wz * lose;
                    vx -= wx * lose; vy -= wy * lose; vz -= wz * lose;
                }
                if (damper && touching && !isGas && (st & LiquidBit) == 0 && vx * vx + vy * vy + vz * vz < 0.04f)
                {
                    // Lets structures and heaps under gravity settle.
                    float keep = 1f - MathF.Min(0.5f, 5f * dt);
                    dx0 += (double)mass * vx * (keep - 1); dy0 += (double)mass * vy * (keep - 1); dz0 += (double)mass * vz * (keep - 1);
                    vx *= keep; vy *= keep; vz *= keep;
                }

                double nx = a.X + vx * dt, ny = a.Y + vy * dt, nz = a.Z + vz * dt;

                float ox = vx, oy = vy, oz = vz;
                float margin = sized && size[i] > 0 ? 0.5f * size[i] : half;
                bool outside = false;
                int wall = (st & (GasBit | (byte)MatterState.Detonated)) == (GasBit | (byte)MatterState.Detonated) ? -1 : mi;
                if (ny < bmin.Y + margin) Boundary((solid & MatterBounds.MinY) != 0, bmin.Y, bmin.Y + margin, 1f, ref ny, ref vy, ref vx, ref vz, mu, wall, a.VY, ref outside);
                else if (ny > bmax.Y - margin) Boundary((solid & MatterBounds.MaxY) != 0, bmax.Y, bmax.Y - margin, -1f, ref ny, ref vy, ref vx, ref vz, mu, wall, a.VY, ref outside);
                if (nx < bmin.X + margin) Boundary((solid & MatterBounds.MinX) != 0, bmin.X, bmin.X + margin, 1f, ref nx, ref vx, ref vy, ref vz, mu, wall, a.VX, ref outside);
                else if (nx > bmax.X - margin) Boundary((solid & MatterBounds.MaxX) != 0, bmax.X, bmax.X - margin, -1f, ref nx, ref vx, ref vy, ref vz, mu, wall, a.VX, ref outside);
                if (_dim == 3)
                {
                    if (nz < bmin.Z + margin) Boundary((solid & MatterBounds.MinZ) != 0, bmin.Z, bmin.Z + margin, 1f, ref nz, ref vz, ref vx, ref vy, mu, wall, a.VZ, ref outside);
                    else if (nz > bmax.Z - margin) Boundary((solid & MatterBounds.MaxZ) != 0, bmax.Z, bmax.Z - margin, -1f, ref nz, ref vz, ref vx, ref vy, mu, wall, a.VZ, ref outside);
                }
                else
                {
                    nz = 0; vz = 0;
                }
                bx += mass * (vx - ox); by += mass * (vy - oy); bz += mass * (vz - oz);
                // Skidding fast on the floor: the work friction took there.
                if (vy != oy && ox * ox + oz * oz + oy * oy > ScrapeSpeed2 && ny < bmin.Y + h && !isGas && q.Scrapes.Count < ScrapeLimit)
                    q.Scrapes.Add(new Scrape(i, -1, mass * MathF.Abs(vy - oy) * invDt,
                        MathF.Max(0f, 0.5f * mass * (ox * ox + oz * oz - vx * vx - vz * vz)), new Vector3(ox, oy, oz)));

                float speed2 = vx * vx + vy * vy + vz * vz;
                // Rejects NaN and runaway values: the particle is removed, not propagated.
                if (!(speed2 < 1e11f) || !(nx * nx + ny * ny + nz * nz < 1e20f))
                {
                    nx = a.X; ny = a.Y; nz = a.Z;
                    vx = vy = vz = 0; speed2 = 0;
                    heat = conduction = gasDelta = 0;
                    q.Kill.Add(i);
                }
                if (outside) q.Kill.Add(i);

                float temperature = a.T + heat / _heatCapacity[i] + conduction * thermal;
                if (!(temperature > 1f)) temperature = a.T;
                else if (temperature > 1e5f) temperature = 1e5f;
                if (airHeat > temperature) temperature += (airHeat - temperature) * MathF.Min(1f, airHeating * exposed * dt);
                if (burner > temperature) temperature = burner;
                Node o;
                o.X = nx; o.Y = ny; o.Z = nz; o.T = temperature; o.Padding = 0;
                o.VX = vx; o.VY = vy; o.VZ = vz; o.Gas = MathF.Max(0f, a.Gas + gasDelta);
                next[i] = o;

                if (speed2 > maxSpeed2) maxSpeed2 = speed2;
                float mx = (float)(nx - _refX[i]), my = (float)(ny - _refY[i]), mz = (float)(nz - _refZ[i]);
                if (mx * mx + my * my + mz * mz > moved2) q.Moved = true;

                if (allowSleep && !isGas)
                {
                    float ax = (vx - a.VX) * invDt, ay = (vy - a.VY) * invDt, az = (vz - a.VZ) * invDt;
                    if (speed2 < sleep2 && ax * ax + ay * ay + az * az <= quietAcceleration * quietAcceleration && (touching || !damper))
                    {
                        if (++_quiet[i] >= _sleepSteps && !_bodies[_body[i]].Together) q.Sleep.Add(i);
                    }
                    else _quiet[i] = 0;
                }
            }

            q.MaxSpeed2 = maxSpeed2;
            q.GX = gx; q.GY = gy; q.GZ = gz;
            q.BX = bx; q.BY = by; q.BZ = bz;
            q.SX = sx; q.SY = sy; q.SZ = sz;
            q.DX = dx0; q.DY = dy0; q.DZ = dz0;
        }

        private struct BondSum
        {
            public float FX, FY, FZ, Heat, Conduction, SX, SY, SZ;
        }

        // The hot loop, kept in its own method so that its few locals stay in registers.
#if NET5_0_OR_GREATER
        [MethodImpl(MethodImplOptions.AggressiveOptimization | MethodImplOptions.NoInlining)]
#endif
        private void SumBonds(int i, int from, int to, in Node a, float soft, bool moving, bool anySoft, bool anySkipped, Chunk q, ref BondSum sum)
        {
            float dt = _dt;
            var node = _node;
            var state = _state;
            var mats = _mx;
            var pairs = _pairs;
            var softness = _soft;
            var bonds = _bonds;
            int first = i * _slots;
            int row = mats[i] * _used.Count;
            float fx = 0, fy = 0, fz = 0, heat = 0, conduction = 0, sx = 0, sy = 0, sz = 0;
                for (int s = from; s < to; s++)
                {
                    ref Bond b = ref At(bonds, first + s);
                    int j = b.J;
                    ref Node n = ref At(node, j);
                    float dx = (float)(n.X - a.X), dy = (float)(n.Y - a.Y), dz = (float)(n.Z - a.Z);
                    float r2 = dx * dx + dy * dy + dz * dz;
                    if (!(r2 > 1e-20f)) continue;
#if NET7_0_OR_GREATER
                    float r, inv;
                    if (System.Runtime.Intrinsics.X86.Sse.IsSupported)
                    {
                        // Estimate plus one Newton step: cheaper than a square root and a
                        // division, and both ends of the bond still get identical values.
                        // The instruction is named: MathF's estimate becomes a more precise
                        // one on AVX-512 machines and would not match the vector loop.
                        inv = System.Runtime.Intrinsics.X86.Sse.ReciprocalSqrtScalar(Vector128.CreateScalarUnsafe(r2)).ToScalar();
                        inv *= 1.5f - 0.5f * r2 * inv * inv;
                        r = r2 * inv;
                    }
                    else
                    {
                        // Elsewhere the estimate is much coarser (Arm64: 8 bits), which would
                        // leave every bond slightly short of its true length.
                        r = MathF.Sqrt(r2);
                        inv = 1f / r;
                    }
#else
                    float r = MathF.Sqrt(r2);
                    float inv = 1f / r;
#endif
                    ref Pair p = ref At(pairs, row + At(mats, j));
                    float rest = b.Rest;
                    float extension = r - rest;
                    float strength = b.Strength;
                    bool cord = strength < 0;
                    if (cord) strength = -strength;
                    if (anySoft) strength *= MathF.Min(soft, At(softness, j));
                    float vn = ((n.VX - a.VX) * dx + (n.VY - a.VY) * dy + (n.VZ - a.VZ) * dz) * inv;
                    byte sj = anySkipped ? At(state, j) : (byte)0;
                    float force;

                    float scaled = strength * rest;
                    if (extension < p.LimitT * scaled && extension > -p.LimitC * scaled && b.Plastic == 0f)
                    {
                        force = p.K * extension;
                    }
                    else if (cord && extension < 0)
                    {
                        force = 0;
                    }
                    else
                    {
                        Bond updated = b;
                        force = Overload(ref p, ref updated, r, extension / rest, strength, MathF.Abs(vn) / rest, ref heat, out bool broke);
                        if (broke)
                        {
                            updated.J = ~j;
                            b = updated;
                            q.Broken.Add(i);
                            if ((sj & SkipBits) != 0) { MirrorBond(j, i, ref updated); q.Broken.Add(j); q.Wake.Add(j); }
                            continue;
                        }
                        bool changed = updated.Plastic != b.Plastic || updated.Rest != b.Rest;
                        b = updated;
                        if (changed && (sj & SkipBits) != 0) MirrorBond(j, i, ref updated);
                    }

                    if (extension < -0.2f * rest) force *= MathF.Min(4f, 1f + 10f * (-extension / rest - 0.2f));
                    float damping = p.Damp * vn;
                    if (cord && extension < 0) { force = 0; damping = 0; }
                    heat += 0.5f * damping * vn * dt;
                    force = (force + damping) * inv;
                    float px = force * dx, py = force * dy, pz = force * dz;
                    fx += px; fy += py; fz += pz;
                    conduction += p.Conduction * (n.T - a.T);
                    if ((sj & SkipBits) != 0)
                    {
                        sx += px * dt; sy += py * dt; sz += pz * dt;
                        if (moving && (sj & SleepBit) != 0) q.Wake.Add(j);
                    }
                }
            sum.FX += fx; sum.FY += fy; sum.FZ += fz; sum.Heat += heat; sum.Conduction += conduction;
            sum.SX += sx; sum.SY += sy; sum.SZ += sz;
        }

        private void Boundary(bool solid, float plane, float limit, float sign, ref double x, ref float vn, ref float t1, ref float t2,
            float friction, int material, float arrival, ref bool outside)
        {
            if (!solid)
            {
                if ((x - plane) * sign < 0) outside = true;
                return;
            }
            x = limit;
            float into = vn * sign;
            if (into >= 0) return;
            // Only a particle that arrived fast bounces. Force pressing it into the wall
            // during this substep must not: a squeezed particle would hop for ever.
            float bounce = arrival * sign < -0.5f ? material < 0 ? BlastReflection : _info[material].Restitution : 0f;
            float impulse = -into * (1 + bounce);
            vn = -into * bounce * sign;
            if (material < 0) return;
            float slide = MathF.Sqrt(t1 * t1 + t2 * t2);
            if (slide > 0)
            {
                float keep = MathF.Max(0, slide - friction * impulse) / slide;
                t1 *= keep; t2 *= keep;
            }
        }

        // Copies the state of a bond to the partner slot; used when the partner is not
        // being integrated, so that both ends stay identical.
        private void MirrorBond(int owner, int partner, ref Bond source)
        {
            int first = owner * _slots;
            for (int s = 0; s < _nBonds[owner]; s++)
            {
                ref Bond b = ref _bonds[first + s];
                if (b.J != partner) continue;
                b.Rest = source.Rest;
                b.Plastic = source.Plastic;
                if (source.J < 0) b.J = ~partner;
                return;
            }
        }

        // Bond beyond its elastic limit: strain rate raises the limit, ductile bonds
        // flow and harden, brittle ones break.
        private float Overload(ref Pair p, ref Bond b, float r, float strain, float strength, float rate, ref float heat, out bool broke)
        {
            broke = false;
            float factor = rate > 1f ? strength * (1f + p.Rate * MathF.Log(rate)) : strength;
            float force = p.K * (r - b.Rest);
            bool tension = strain > 0;

            if (p.Ductility <= 0f)
            {
                if (!tension)
                {
                    if (-strain > p.LimitC * factor * p.Softening)
                    {
                        broke = true;
                        return 0f;
                    }
                    return force;
                }
                // Linear softening: Plastic remembers the largest tensile strain.
                float onset = p.LimitT * strength;
                float failure = onset * p.Softening;
                float reached = MathF.Max(b.Plastic, strain / (rate > 1f ? 1f + p.Rate * MathF.Log(rate) : 1f));
                if (reached <= onset) return force;
                if (reached >= failure)
                {
                    broke = true;
                    return 0f;
                }
                b.Plastic = reached;
                return force * (onset * (failure - reached) / (reached * (failure - onset)));
            }

            float hardening = MathF.Min(1f, b.Plastic / p.Ductility);
            float yield = (p.Yield + (p.Ultimate - p.Yield) * hardening) * factor;
            float excess = MathF.Abs(strain) - (tension ? yield : yield * p.LimitC / p.Yield);
            if (excess <= 0f) return force;

            float rest = b.Rest;
            float newRest = rest + (tension ? excess : -excess) * rest;
            float shortest = 0.7f * _h;
            if (newRest < shortest) newRest = MathF.Min(rest, shortest);
            float flow = MathF.Abs(newRest - rest) / rest;
            if (flow > 0f)
            {
                b.Rest = newRest;
                b.Plastic += tension ? flow : flow * p.InvCf * 0.5f;
                heat += 0.45f * p.K * yield * newRest * flow * newRest; // half of the plastic work, 90% to heat
                if (b.Plastic > p.Ductility * (strength > 1f ? strength : 1f))
                {
                    broke = true;
                    return 0f;
                }
            }
            return p.K * (r - b.Rest);
        }
    }
}
