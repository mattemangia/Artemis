using System;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter
{
    // Actions on single particles for effects computed outside the solver: vapour, radiant heat, blast loads.
    public sealed partial class MatterWorld
    {
        // Seconds a puff of vapour lasts before it has mixed into the air.
        private const float VapourLife = 0.12f;

        private bool Usable(int index) => index >= 0 && index < _count && Alive(index);

        /// <summary>
        /// Boils a particle away: it leaves its bonds and supports and is a hot gas for a moment, holding
        /// <paramref name="gasEnergy"/> J of expansion energy, then vents (<see cref="MatterLedger.MassVented"/>).
        /// </summary>
        public void Vaporise(int index, float kelvin, float gasEnergy)
        {
            if (!Usable(index) || (_state[index] & GasBit) != 0) return;
            Unbond(index);
            WakeOne(index);
            _node[index].Gas = Math.Max(0f, gasEnergy);
            _node[index].T = kelvin;
            _age[index] = 0;
            SetState(index, (byte)((_state[index] | GasBit)
                & ~(byte)(MatterState.Fixed | MatterState.Sleeping | MatterState.Liquid | MatterState.Burning | MatterState.Detonated)));
            _gasCount++;
            _gasSpeed = Math.Max(_gasSpeed, (float)Math.Sqrt(Math.Max(0f, gasEnergy) * _invMass[index]));
            SetTemperature(index, kelvin);
            _listDirty = true;
        }

        /// <summary>Removes a particle at once into the air (<see cref="MatterLedger.MassVented"/>).</summary>
        public void Vent(int index)
        {
            if (Usable(index)) Kill(index, ref _ledger.MassVented);
        }

        // Vapour of a boiled particle: it cools, gives up its push and goes into the air.
        private void AgeVapour(int i, float dt)
        {
            float lost = _node[i].Gas * Math.Min(1f, dt / (0.3f * VapourLife));
            _node[i].Gas -= lost;
            _next[i].Gas = _node[i].Gas;
            _ledger.EnergyRadiated += lost;
            SetTemperature(i, Math.Max(Settings.AmbientTemperature, _node[i].T * (1f - Math.Min(1f, dt / VapourLife))));
            if (_age[i] > VapourLife && Settings.VentSpentGas) Kill(i, ref _ledger.MassVented);
        }

        /// <summary>Sets the temperature of one particle.</summary>
        public void SetParticleTemperature(int index, float kelvin)
        {
            if (!Usable(index) || !(kelvin > 0)) return;
            Wake(index);
            SetTemperature(index, Math.Min(1e5f, kelvin));
            Soften(index);
        }

        /// <summary>Adds to the velocity of one particle; the impulse is booked as the user's.</summary>
        public void PushParticle(int index, Vector3 change)
        {
            if (Usable(index)) Kick(index, Velocity(index) + change);
        }

        /// <summary>
        /// Lets the bonds of a particle take the set they are bent to: the lengths they have now become their
        /// rest, as in a ductile metal loaded past yield, so that nothing springs back.
        /// </summary>
        public void YieldBonds(int index)
        {
            if (!Usable(index)) return;
            int first = index * _slots;
            for (int s = 0; s < _nBonds[index]; s++)
            {
                int j = _bonds[first + s].J;
                if (j < 0) continue;
                float length = Vector3.Distance(Position(index), Position(j));
                if (!(length > 0)) continue;
                _bonds[first + s].Rest = length;
                int other = j * _slots;
                for (int k = 0; k < _nBonds[j]; k++)
                    if (_bonds[other + k].J == index) _bonds[other + k].Rest = length;
            }
        }

        /// <summary>
        /// Breaks a share of the bonds of a particle, chosen from the two identities and the seed, so that
        /// the same load breaks the same bonds.
        /// </summary>
        public void BreakBonds(int index, float share, int seed)
        {
            if (!Usable(index) || !(share > 0)) return;
            int first = index * _slots;
            for (int s = _nBonds[index] - 1; s >= 0; s--)
            {
                int j = _bonds[first + s].J;
                if (j < 0) continue;
                int a = Math.Min(_uid[index], _uid[j]), b = Math.Max(_uid[index], _uid[j]);
                uint hash = unchecked((uint)a * 0x9E3779B1u ^ (uint)b * 0x85EBCA6Bu ^ (uint)seed * 0xC2B2AE35u);
                hash ^= hash >> 15;
                hash = unchecked(hash * 0x2C1B3C6Du);
                hash ^= hash >> 12;
                if ((hash & 0xFFFFFF) >= share * 16777216f) continue;
                RemoveSlot(index, j);
                RemoveSlot(j, index);
                AddContact(index, j);
                AddContact(j, index);
                Wake(index);
                Wake(j);
                _listDirty = true;
            }
        }
    }
}
