using System;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter
{
    // Tools an editor applies to a running world.
    public sealed partial class MatterWorld
    {
        private bool Within(int i, Vector3 center, float radius)
        {
            if (!Alive(i)) return false;
            if (_dim == 2) center.Z = 0;
            return Vector3.DistanceSquared(Position(i), center) <= radius * radius;
        }

        // Changes a velocity on behalf of the user and books the impulse.
        private void Kick(int i, Vector3 velocity)
        {
            if ((_state[i] & (byte)MatterState.Fixed) != 0 || !Finite(velocity)) return;
            if (_dim == 2) velocity.Z = 0;
            Wake(i);
            ref Node n = ref _node[i];
            double m = _mass[i];
            _ledger.ImpulseUser.Add(m * (velocity.X - n.VX), m * (velocity.Y - n.VY), m * (velocity.Z - n.VZ));
            n.VX = velocity.X; n.VY = velocity.Y; n.VZ = velocity.Z;
            _maxSpeed = Math.Max(_maxSpeed, velocity.Length());
            Dirty(i);
        }

        /// <summary>Wakes every particle, for example after changing gravity.</summary>
        public void WakeAll()
        {
            for (int i = 0; i < _count; i++)
                if (Alive(i)) WakeOne(i);
        }

        private void WakeRadius(Vector3 center, float radius)
        {
            for (int i = 0; i < _count; i++)
                if (Within(i, center, radius)) Wake(i);
        }

        /// <summary>Gives a total impulse (N s) to the particles within a radius, shared by mass.</summary>
        public void ApplyImpulse(Vector3 center, float radius, Vector3 impulse)
        {
            double mass = 0;
            for (int i = 0; i < _count; i++)
                if (Within(i, center, radius) && (_state[i] & (byte)MatterState.Fixed) == 0) mass += _mass[i];
            if (!(mass > 0) || !Finite(impulse)) return;
            Vector3 dv = impulse / (float)mass;
            for (int i = 0; i < _count; i++)
                if (Within(i, center, radius)) Kick(i, Velocity(i) + dv);
        }

        /// <summary>Pushes particles outwards adding about <paramref name="energyJ"/> of kinetic energy.</summary>
        public void ApplyExplosion(Vector3 center, float energyJ, float radius)
        {
            if (!(energyJ > 0) || !(radius > 0)) return;
            double weight = 0;
            for (int i = 0; i < _count; i++)
            {
                if (!Within(i, center, radius) || (_state[i] & (byte)MatterState.Fixed) != 0) continue;
                float w = 1f - 0.8f * Vector3.Distance(Position(i), center) / radius;
                weight += 0.5 * _mass[i] * w * w;
            }
            if (!(weight > 0)) return;
            float speed = (float)Math.Sqrt(energyJ / weight);
            for (int i = 0; i < _count; i++)
            {
                if (!Within(i, center, radius)) continue;
                Vector3 d = Position(i) - center;
                if (_dim == 2) d.Z = 0;
                float r = d.Length();
                if (r > 1e-6f) Kick(i, Velocity(i) + d * (speed * (1f - 0.8f * r / radius) / r));
            }
        }

        /// <summary>Changes the temperature of the particles within a radius by <paramref name="deltaT"/> kelvin.</summary>
        public void Heat(Vector3 center, float radius, float deltaT)
        {
            for (int i = 0; i < _count; i++)
            {
                if (!Within(i, center, radius)) continue;
                Wake(i);
                SetTemperature(i, Math.Max(1f, Math.Min(1e5f, _node[i].T + deltaT)));
                Soften(i);
            }
        }

        /// <summary>Sets the temperature of a body.</summary>
        public void SetBodyTemperature(int id, float kelvin)
        {
            if (!ValidBody(id)) return;
            foreach (int i in _bodies[id].Particles)
            {
                if (_body[i] != id || !Alive(i)) continue;
                Wake(i);
                SetTemperature(i, Math.Max(1f, Math.Min(1e5f, kelvin)));
                Soften(i);
            }
        }

        /// <summary>Sets off the explosive particles of a body.</summary>
        public void Detonate(int bodyId)
        {
            if (!ValidBody(bodyId)) return;
            foreach (int i in _bodies[bodyId].Particles)
                if (_body[i] == bodyId && Alive(i)) Initiate(i, (float)_time);
        }

        /// <summary>Sets off the explosive particles within a radius.</summary>
        public void Detonate(Vector3 center, float radius)
        {
            for (int i = 0; i < _count; i++)
                if (Within(i, center, radius)) Initiate(i, (float)_time);
        }

        /// <summary>Sets off explosives starting at the explosive particle of a body nearest to a point.</summary>
        public void DetonateAt(int bodyId, Vector3 point)
        {
            if (!ValidBody(bodyId)) return;
            int best = -1;
            float distance = float.MaxValue;
            foreach (int i in _bodies[bodyId].Particles)
            {
                if (_body[i] != bodyId || !Alive(i) || !_info[_mx[i]].Explosive) continue;
                float d = Vector3.DistanceSquared(Position(i), point);
                if (d < distance) { distance = d; best = i; }
            }
            if (best >= 0) Initiate(best, (float)_time);
        }

        /// <summary>
        /// Mouse drag: nudges the particles within a radius towards a target. Call it
        /// once per frame; <paramref name="strength"/> is a rate in 1/s, up to about 30.
        /// </summary>
        public void PullTowards(Vector3 center, float radius, Vector3 target, float strength)
        {
            float s = Math.Max(0f, Math.Min(100f, strength));
            Vector3 wanted = (target - center) * s;
            for (int i = 0; i < _count; i++)
                if (Within(i, center, radius)) Kick(i, Vector3.Lerp(Velocity(i), wanted, Math.Min(1f, s / 60f)));
        }

        /// <summary>Anchors or releases a body.</summary>
        public void SetAnchored(int id, bool anchored)
        {
            if (!ValidBody(id)) return;
            _bodies[id].Anchored = anchored;
            foreach (int i in _bodies[id].Particles)
                if (_body[i] == id && Alive(i)) Anchor(i, anchored);
        }

        /// <summary>Anchors or releases the particles within a radius.</summary>
        public void SetAnchored(Vector3 center, float radius, bool anchored)
        {
            for (int i = 0; i < _count; i++)
                if (Within(i, center, radius)) Anchor(i, anchored);
        }

        private void Anchor(int i, bool anchored)
        {
            bool now = (_state[i] & (byte)MatterState.Fixed) != 0;
            if (now == anchored) return;
            if (anchored)
            {
                Kick(i, Vector3.Zero);
                SetState(i, (byte)((_state[i] | (byte)MatterState.Fixed) & ~SleepBit));
            }
            else
            {
                _quiet[i] = 0;
                SetState(i, (byte)(_state[i] & ~(byte)(MatterState.Fixed | MatterState.Sleeping)));
                _fresh.Add(i);
            }
        }

        /// <summary>Gives every free particle of a body the same velocity.</summary>
        public void SetVelocity(int id, Vector3 velocity)
        {
            if (!ValidBody(id)) return;
            foreach (int i in _bodies[id].Particles)
                if (_body[i] == id && Alive(i)) Kick(i, velocity);
        }

        /// <summary>Changes the material of the particles within a radius (bonds keep their geometry).</summary>
        public void Paint(Vector3 center, float radius, MatterMaterial material)
        {
            if (material == null) throw new ArgumentNullException(nameof(material));
            int local = Use(material);
            for (int i = 0; i < _count; i++)
            {
                if (!Within(i, center, radius) || (_state[i] & GasBit) != 0) continue;
                Wake(i);
                MaterialInfo m = _info[local];
                float change = m.Mass - _mass[i];
                if (change > 0) _ledger.MassAdded += change; else _ledger.MassErased -= change;
                _ledger.ImpulseUser.Add((double)change * _node[i].VX, (double)change * _node[i].VY, (double)change * _node[i].VZ);
                _mx[i] = (ushort)local;
                _mat[i] = (ushort)_used[local];
                _mass[i] = m.Mass;
                _invMass[i] = 1f / m.Mass;
                _heatCapacity[i] = m.HeatCapacity;
                byte state = (byte)(_state[i] & ~(byte)(MatterState.Liquid | MatterState.Burning | MatterState.Burnt));
                if (m.Liquid) state |= LiquidBit;
                if (!m.Bonded) Unbond(i);
                SetState(i, state);
                Soften(i);
            }
            _listDirty = true;
        }
    }
}
