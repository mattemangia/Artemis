using System;
using System.Collections.Generic;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter
{
    // Changes of phase: detonation, heat softening, melting, freezing, burning.
    public sealed partial class MatterWorld
    {
        private struct Detonation
        {
            public int Index, Uid;
            public float Time;
        }

        private readonly List<Detonation> _detonations = new List<Detonation>();
        private readonly Queue<int> _front = new Queue<int>();
        private float _nextDetonation = float.MaxValue;
        private bool _anySoft;   // whether any particle has ever been weakened by heat

        // Starts a detonation at a particle: the front reaches every connected
        // explosive particle at its distance divided by the detonation velocity.
        private void Initiate(int seed, float time)
        {
            if (!Alive(seed) || _detTime[seed] != float.MaxValue || !_info[_mx[seed]].Explosive) return;
            Vector3 origin = Position(seed);
            float reach = 1.5f * _h;
            _detTime[seed] = time;
            _front.Clear();
            _front.Enqueue(seed);
            while (_front.Count > 0)
            {
                int i = _front.Dequeue();
                float speed = Math.Max(1f, _dim == 2 ? Math.Min(_c, _info[_mx[i]].DetonationVelocity) : _info[_mx[i]].DetonationVelocity);
                _detTime[i] = time + Vector3.Distance(Position(i), origin) / speed;
                _detonations.Add(new Detonation { Index = i, Uid = _uid[i], Time = _detTime[i] });
                _nextDetonation = Math.Min(_nextDetonation, _detTime[i]);
                WakeOne(i);

                int cx = CellOf(_node[i].X), cy = CellOf(_node[i].Y), cz = _dim == 3 ? CellOf(_node[i].Z) : 0;
                int reachZ = _dim == 3 ? 2 : 0;
                for (int dz = -reachZ; dz <= reachZ; dz++)
                    for (int dy = -2; dy <= 2; dy++)
                        for (int dx = -2; dx <= 2; dx++)
                        {
                            long key = Key(cx + dx, cy + dy, cz + dz);
                            for (int j = _head[Hash(cx + dx, cy + dy, cz + dz)]; j >= 0; j = _gridNext[j])
                            {
                                if (_cell[j] != key || _detTime[j] != float.MaxValue || !Alive(j) || !_info[_mx[j]].Explosive) continue;
                                if (Vector3.DistanceSquared(Position(j), Position(i)) > reach * reach) continue;
                                _detTime[j] = 0;
                                _front.Enqueue(j);
                            }
                        }
            }
        }

        private void ProcessDetonations()
        {
            if (_detonations.Count == 0 || _nextDetonation > _time + _dt * 0.5) return;
            float next = float.MaxValue;
            int kept = 0;
            for (int k = 0; k < _detonations.Count; k++)
            {
                Detonation d = _detonations[k];
                if (!Alive(d.Index) || _uid[d.Index] != d.Uid) continue;
                if (d.Time <= _time + _dt * 0.5) Explode(d.Index);
                else
                {
                    next = Math.Min(next, d.Time);
                    _detonations[kept++] = d;
                }
            }
            _detonations.RemoveRange(kept, _detonations.Count - kept);
            _nextDetonation = next;
        }

        private void Explode(int i)
        {
            float energy = _info[_mx[i]].Energy;
            if (!(energy > 0)) return;
            Unbond(i);
            WakeOne(i);
            _node[i].Gas = energy;
            _node[i].T = 3500f;
            _age[i] = 0;
            SetState(i, (byte)((_state[i] | GasBit | (byte)MatterState.Detonated) & ~(byte)(MatterState.Fixed | MatterState.Sleeping)));
            _gasCount++;
            _gasSpeed = Math.Max(_gasSpeed, (float)Math.Sqrt(energy * _invMass[i]));
            _listDirty = true;
            Emit(new MatterEvent { Kind = MatterEventKind.Detonation, Position = Position(i), Velocity = Velocity(i), Intensity = energy, Material = _mat[i] });
        }

        // Breaks every bond of a particle on both ends.
        private void Unbond(int i)
        {
            int first = i * _slots;
            for (int s = 0; s < _nBonds[i]; s++)
            {
                int j = _bonds[first + s].J;
                if (j < 0) continue;
                RemoveSlot(j, i);
                AddContact(i, j);
                AddContact(j, i);
                WakeOne(j);
            }
            if (_nBonds[i] >= FullBonds) _exposed.Add(i);
            _nBonds[i] = 0;
            Dirty(i);
        }

        private void RemoveSlot(int owner, int partner)
        {
            int first = owner * _slots;
            for (int s = 0; s < _nBonds[owner]; s++)
            {
                if (_bonds[first + s].J != partner) continue;
                if (_nBonds[owner] == FullBonds || _nBonds[owner] > FullBonds && _info[_mx[owner]].Splinters) _exposed.Add(owner);
                _bonds[first + s] = _bonds[first + --_nBonds[owner]];
                Dirty(owner);
                return;
            }
        }

        // Every few substeps, for awake particles only: softening, melting,
        // freezing, burning, cooling and the end of detonation gas.
        private void SlowPass(float dt)
        {
            float ambient = Settings.AmbientTemperature;
            float rate = Math.Max(0, Settings.ThermalRateScale);
            float cooling = Math.Min(1f, dt * rate * 0.002f);
            int chunks = (_count + ChunkSize - 1) >> ChunkShift;
            for (int c = 0; c < chunks; c++)
            {
                if (_chunkAwake[c] == 0) continue;
                int end = Math.Min(_count, (c + 1) << ChunkShift);
                for (int i = c << ChunkShift; i < end; i++)
                {
                    if (!IsAwake(_state[i])) continue;
                    if ((_state[i] & GasBit) != 0) { AgeGas(i, dt); continue; }
                    float t = _node[i].T;
                    bool burning = (_state[i] & (byte)MatterState.Burning) != 0;
                    if ((_state[i] & LiquidBit) != 0) Overturn(i, dt);
                    if (t == ambient && !burning) { _soft[i] = 1f; continue; }

                    ref MaterialInfo m = ref _info[_mx[i]];
                    if (!burning && Math.Abs(t - ambient) > 0.01f)
                    {
                        // Newton cooling of exposed particles plus radiation.
                        float exposed = Math.Max(0f, 1f - CloseBonds(i) / (_dim == 2 ? 6f : 12f));
                        if (exposed > 0)
                        {
                            float face = _anySized && _size[i] > 0 ? _size[i] : _h;
                            float radiation = 5.67e-8f * (float)(Math.Pow(Math.Min(t, 6000f), 4) - Math.Pow(ambient, 4)) * face * face * exposed;
                            float change = radiation * dt * rate / _heatCapacity[i] + (t - ambient) * cooling * exposed;
                            if (Math.Abs(change) > Math.Abs(t - ambient)) change = t - ambient;
                            t -= change;
                            _ledger.EnergyRadiated += change * _heatCapacity[i];
                        }
                        SetTemperature(i, t);
                    }
                    Soften(i);
                    Transition(i, ref m, dt * rate);
                }
            }
            if (_gasCount > 0) SpreadGas();
        }

        // Equal sized soft spheres crystallise and hold a denser layer on top of a
        // lighter one for ever. This stands in for the unresolved eddies: touching
        // liquid particles with the heavier one above trade places at the rate a
        // parcel one spacing across would rise, slowed by viscosity. Each particle
        // keeps its mass, velocity and body.
        private void Overturn(int i, float dt)
        {
            Vector3 g = Settings.Gravity;
            if (_dim == 2) g.Z = 0;
            float gravity = g.Length();
            if (!(gravity > 0) || _nBonds[i] != 0) return;
            Vector3 down = g / gravity;
            Vector3 p = Position(i);
            int first = i * _maxContacts;
            for (int s = 0; s < _contactCount[i]; s++)
            {
                int j = _contacts[first + s];
                if (!Alive(j) || (_state[j] & (LiquidBit | GasBit)) != LiquidBit || _nBonds[j] != 0) continue;
                if (_mass[i] < 1.03f * _mass[j]) continue;   // i is the denser one
                Vector3 d = Position(j) - p;
                if (d.LengthSquared() > 1.44f * _h * _h || Vector3.Dot(d, down) < 0.4f * _h) continue;
                _quiet[i] = 0;
                Wake(j);
                float contrast = 1f - _mass[j] / _mass[i];
                float speed = (float)Math.Sqrt(gravity * _h * contrast);
                float viscosity = Math.Max(_info[_mx[i]].Viscosity, _info[_mx[j]].Viscosity);
                if (viscosity > 0)
                {
                    float densityDifference = (_mass[i] - _mass[j]) / _cellVolume;
                    speed = Math.Min(speed, densityDifference * gravity * _h * _h / (18f * viscosity));
                }
                uint hash = unchecked((uint)_uid[i] * 2654435761u ^ (uint)_uid[j] * 2246822519u ^ (uint)_steps * 3266489917u);
                hash ^= hash >> 15;
                hash = unchecked(hash * 668265263u);
                hash ^= hash >> 13;
                if ((hash & 0xFFFFFF) >= speed * dt / _h * 16777216f) continue;

                Node a = _node[i], b = _node[j];
                (a.X, b.X) = (b.X, a.X);
                (a.Y, b.Y) = (b.Y, a.Y);
                (a.Z, b.Z) = (b.Z, a.Z);
                _node[i] = _next[i] = a;
                _node[j] = _next[j] = b;
                GridUpdate(i);
                GridUpdate(j);
                Dirty(i);
                Dirty(j);
                _listDirty = true;
                return;
            }
        }

        private void SetTemperature(int i, float t)
        {
            _node[i].T = t;
            _next[i].T = t;
            Dirty(i);
        }

        // Johnson-Cook thermal softening.
        private void Soften(int i)
        {
            ref MaterialInfo m = ref _info[_mx[i]];
            float ambient = Settings.AmbientTemperature;
            float homologous = (_node[i].T - ambient) / Math.Max(1f, m.Melting - ambient);
            if (homologous <= 0) _soft[i] = 1f;
            else
            {
                _soft[i] = Math.Max(0.05f, 1f - (float)Math.Pow(Math.Min(1f, homologous), m.SofteningExponent));
                _anySoft = true;
            }
        }

        private void Transition(int i, ref MaterialInfo m, float dt)
        {
            float t = _node[i].T;
            byte state = _state[i];
            if ((state & LiquidBit) == 0)
            {
                if (t > m.Melting)
                {
                    Unbond(i);
                    SetState(i, (byte)(_state[i] | LiquidBit));
                    _listDirty = true;
                }
            }
            else if (!m.Liquid && t < m.Melting - 20f)
            {
                SetState(i, (byte)(state & ~LiquidBit));
                Freeze(i);
            }

            if (m.Explosive && m.Ignition > 0 && t > m.Ignition) Initiate(i, (float)_time);
            if ((_state[i] & (byte)MatterState.Burning) != 0) Burn(i, ref m, dt);
            else if (m.Combustion > 0 && m.Ignition > 0 && t >= m.Ignition && (_state[i] & (byte)MatterState.Burnt) == 0)
            {
                _fuel[i] = 1f;
                SetState(i, (byte)(_state[i] | (byte)MatterState.Burning));
            }
        }

        // A melted particle that solidifies bonds again with solid neighbours.
        private void Freeze(int i)
        {
            float reach = 1.15f * _h;
            int cx = CellOf(_node[i].X), cy = CellOf(_node[i].Y), cz = _dim == 3 ? CellOf(_node[i].Z) : 0;
            int reachZ = _dim == 3 ? 1 : 0;
            for (int dz = -reachZ; dz <= reachZ; dz++)
                for (int dy = -1; dy <= 1; dy++)
                    for (int dx = -1; dx <= 1; dx++)
                    {
                        long key = Key(cx + dx, cy + dy, cz + dz);
                        for (int j = _head[Hash(cx + dx, cy + dy, cz + dz)]; j >= 0; j = _gridNext[j])
                        {
                            if (_cell[j] != key || j == i || !Alive(j) || (_state[j] & (GasBit | LiquidBit)) != 0) continue;
                            if (!_info[_mx[j]].Bonded && _used[_mx[j]] != _used[_mx[i]]) continue;
                            float d = Vector3.Distance(Position(i), Position(j));
                            if (d > reach || d < 0.5f * _h) continue;
                            AddBond(i, j, Math.Max(0.85f * _h, d), 1f);
                        }
                    }
            _listDirty = true;
        }

        private void Burn(int i, ref MaterialInfo m, float dt)
        {
            MatterMaterial material = MatterMaterials.ByIndex(_mat[i]);
            float step = Math.Min(_fuel[i], dt / m.BurnTime);
            _fuel[i] -= step;
            float burned = step * m.Mass * (1f - m.AshFraction);
            float mass = Math.Max(0.02f * m.Mass, _mass[i] - burned);
            burned = _mass[i] - mass;
            _ledger.MassBurned += burned;
            _ledger.MomentumRemoved.Add((double)burned * _node[i].VX, (double)burned * _node[i].VY, (double)burned * _node[i].VZ);
            _ledger.EnergyCombustion += (double)burned * m.Combustion;
            SetMass(i, mass);
            SetTemperature(i, Math.Max(_node[i].T, m.BurnTemperature));
            Soften(i);

            // The flame heats what surrounds it, mostly upwards.
            float spread = Math.Min(0.5f, dt * 1.5f);
            float reach = 2.2f * _h;
            int cx = CellOf(_node[i].X), cy = CellOf(_node[i].Y), cz = _dim == 3 ? CellOf(_node[i].Z) : 0;
            int reachZ = _dim == 3 ? 2 : 0;
            for (int dz = -reachZ; dz <= reachZ; dz++)
                for (int dy = -2; dy <= 2; dy++)
                    for (int dx = -2; dx <= 2; dx++)
                    {
                        long key = Key(cx + dx, cy + dy, cz + dz);
                        for (int j = _head[Hash(cx + dx, cy + dy, cz + dz)]; j >= 0; j = _gridNext[j])
                        {
                            if (_cell[j] != key || j == i || !Alive(j) || (_state[j] & GasBit) != 0) continue;
                            Vector3 d = Position(j) - Position(i);
                            float r = d.Length();
                            if (r > reach || _node[j].T >= m.BurnTemperature) continue;
                            float bias = d.Y > 0 ? 1.5f : 1f;
                            float heated = _node[j].T + (m.BurnTemperature - _node[j].T) * Math.Min(1f, spread * bias * (1f - r / (reach * 1.2f)));
                            WakeOne(j);
                            SetTemperature(j, heated);
                        }
                    }

            if (_fuel[i] > 1e-4f) return;
            // Burnt out: what is left becomes the residue.
            byte state = (byte)((_state[i] & ~(byte)MatterState.Burning) | (byte)MatterState.Burnt);
            Unbond(i);
            if (MatterMaterials.TryGet(material.Residue, out MatterMaterial residue))
            {
                int local = Use(residue);
                _mx[i] = (ushort)local;
                _mat[i] = (ushort)_used[local];
                _heatCapacity[i] = _mass[i] * Math.Max(1f, residue.SpecificHeat);
                if (_info[local].Liquid) state |= LiquidBit;
            }
            SetState(i, state);
            _listDirty = true;
        }

        private void SetMass(int i, float mass)
        {
            float ratio = mass / _mass[i];
            _mass[i] = mass;
            _invMass[i] = 1f / mass;
            _heatCapacity[i] *= ratio;
        }

        private void AgeGas(int i, float dt)
        {
            _age[i] += dt;
            if ((_state[i] & (byte)MatterState.Detonated) == 0) { AgeVapour(i, dt); return; }
            ref MaterialInfo m = ref _info[_mx[i]];
            float energy = _node[i].Gas, whole = Math.Max(1e-9f, _size[i] > 0 ? m.Energy : m.Energy * _mass[i] / m.Mass);
            float lost = energy * Math.Min(1f, dt / (0.1f * _h));
            _node[i].Gas -= lost;
            _next[i].Gas = _node[i].Gas;
            _ledger.EnergyRadiated += lost;
            SetTemperature(i, Settings.AmbientTemperature + 3200f * _node[i].Gas / whole);
            // A part of a grain that was spread is out there for the way it still goes.
            bool spent = _node[i].Gas < 0.03f * whole && (_mass[i] > 0.9f * m.Mass || _size[i] > 0 || Velocity(i).LengthSquared() < 100f * 100f) || _age[i] > 0.4f * _h;
            if (spent && Settings.VentSpentGas) Kill(i, ref _ledger.MassVented);
        }

        // How many grains of gas it takes to go in every direction.
        private int GasGrains => _dim == 2 ? 48 : 900;
        private readonly List<int> _spreading = new List<int>();

        // A small charge is a handful of particles, and its gas as many heavy grains that go past whatever stands
        // between them. Out in the open each becomes a sheaf of lighter ones around its way, with the same mass and
        // momentum, until there are enough for every side; what they gain across it their pressure pays.
        private void SpreadGas()
        {
            if (_gasCount >= GasGrains || _detonations.Count > 0) return;
            _spreading.Clear();
            int chunks = (_count + ChunkSize - 1) >> ChunkShift, grains = 0;
            for (int c = 0; c < chunks; c++)
            {
                if (_chunkAwake[c] == 0) continue;
                int end = Math.Min(_count, (c + 1) << ChunkShift);
                for (int i = c << ChunkShift; i < end; i++)
                {
                    if ((_state[i] & (GasBit | (byte)MatterState.Detonated)) != (GasBit | (byte)MatterState.Detonated)) continue;
                    grains++;
                    if (_size[i] == 0 && _mass[i] > _info[_mx[i]].Mass * (_dim == 2 ? 0.3f : 0.1f) && Velocity(i).LengthSquared() > 100f * 100f && InTheOpen(i)) _spreading.Add(i);
                }
            }
            int around = _dim == 2 ? 2 : 6;
            if (_spreading.Count == 0 || grains >= GasGrains || _capacity - _count + _free.Count < around * _spreading.Count) return;
            // The angle between a grain and the next, and how far out of its way a part has to go to fill it.
            float between = _dim == 2 ? 2 * (float)Math.PI / grains : (float)Math.Sqrt(4 * Math.PI / grains);
            float slant = _dim == 2 ? Math.Min(0.35f, 0.33f * between) : Math.Min(0.55f, 0.55f * between);
            foreach (int i in _spreading) Spread(i, around, slant);
            _listDirty = true;
        }

        private bool InTheOpen(int i)
        {
            int first = i * _maxContacts;
            for (int s = 0; s < _contactCount[i]; s++)
                if (Alive(_contacts[first + s]) && (_state[_contacts[first + s]] & GasBit) == 0) return false;
            return true;
        }

        private void Spread(int i, int around, float slant)
        {
            int local = _mx[i];
            float share = 1f / (around + 1), mass = _mass[i] * share, gas = _node[i].Gas * share, t = _node[i].T;
            Vector3 p = Position(i), v = Velocity(i), way = Vector3.Normalize(v);
            // Turning the parts aside takes energy, which the gas has to have.
            float aside = Math.Min(slant * v.Length(), (float)Math.Sqrt(gas / mass));
            gas -= 0.5f * mass * aside * aside * around * share;
            Vector3 a = _dim == 2 ? new Vector3(-way.Y, way.X, 0) : Vector3.Normalize(Vector3.Cross(way, Math.Abs(way.Y) < 0.8f ? Vector3.UnitY : Vector3.UnitX));
            Vector3 b = _dim == 2 ? Vector3.Zero : Vector3.Cross(way, a);
            float turn = (_uid[i] & 15) * 0.41f;
            for (int k = 0; k < around; k++)
            {
                double angle = _dim == 2 ? k * Math.PI : turn + k * 2 * Math.PI / around;
                Vector3 side = a * (float)Math.Cos(angle) + b * (float)Math.Sin(angle);
                int j = Allocate(local, p + side * (0.3f * _h), v + side * aside, _body[i], false);
                // It was here already.
                float added = _info[local].Mass;
                _ledger.MassAdded -= added;
                _ledger.MomentumAdded.Add(-(double)added * _node[j].VX, -(double)added * _node[j].VY, -(double)added * _node[j].VZ);
                _detTime[j] = _detTime[i];
                _age[j] = _age[i];
                Lighten(j, mass, gas, t);
                SetState(j, _state[i]);
                _gasCount++;
            }
            Lighten(i, mass, gas, t);
        }

        private void Lighten(int i, float mass, float gas, float t)
        {
            _mass[i] = mass;
            _invMass[i] = 1f / mass;
            _heatCapacity[i] = _info[_mx[i]].HeatCapacity * mass / _info[_mx[i]].Mass;
            _node[i].Gas = _next[i].Gas = gas;
            _node[i].T = _next[i].T = t;
        }
    }
}
