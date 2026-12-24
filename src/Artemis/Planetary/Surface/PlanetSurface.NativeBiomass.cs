// Vegetation a world has had since it was made (the forests of the Earth). It burns and grows back like any other,
// but it is part of the body's own look and albedo: only what differs from it changes either.
using System;
using System.Numerics;

namespace Artemis.Planetary.Surface
{
    public sealed partial class PlanetSurface
    {
        // Biomass per cell that counts as the body's own, kg/m²; null when the world has none.
        private float[]? _nativeBiomass;

        /// <summary>Vegetation that is part of the body's own surface, kg/m² per cell; empty when there is none.</summary>
        public ReadOnlySpan<float> NativeBiomass => _nativeBiomass;

        /// <summary>
        /// Plants the body's own vegetation: <paramref name="density"/> gives the kg/m² for the direction of a dry cell.
        /// The air is left as it is.
        /// </summary>
        public void SeedNativeBiomass(Func<Vector3, double> density)
        {
            if (density == null) throw new ArgumentNullException(nameof(density));
            var own = new float[_n];
            bool any = false;
            for (int k = 0; k < _n; k++)
            {
                if (_water[k] > 1 || _ice[k] >= 0.5 || _lava[k] > 0) continue;
                double b = Finite(density(CellDirection(k)), 0, 10);
                _biomass[k] = own[k] = (float)b;
                any |= b > 0;
            }
            _nativeBiomass = any ? own : null;
            RefreshGlobals(false);
        }

        /// <summary>Forgets which vegetation was the body's own (a state saved without it is loaded).</summary>
        public void ClearNativeBiomass() => _nativeBiomass = null;

        // What has grown beyond the body's own vegetation.
        private float Grown(float[] biomass, int k) => _nativeBiomass == null ? biomass[k] : Math.Max(0, biomass[k] - _nativeBiomass[k]);

        /// <summary>Writes the native vegetation of a snapshot, apart from <see cref="WriteSnapshot"/>.</summary>
        public static void WriteNativeBiomass(StateWriter w, Snapshot s)
        {
            w.Bool(s.NativeBiomass != null);
            if (s.NativeBiomass != null) w.Array(s.NativeBiomass, s.NativeBiomass.Length);
        }

        /// <summary>Reads what <see cref="WriteNativeBiomass"/> wrote into the snapshot just read.</summary>
        public static void ReadNativeBiomass(StateReader r, Snapshot s)
        {
            if (r.Bool()) s.NativeBiomass = r.Floats(s.Theta.Length, 0);
        }
    }
}
