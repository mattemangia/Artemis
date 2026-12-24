// Ice that a world has had since it was made (Europa's crust, the caps of Mars). It is ice like any other to the
// model, but it is the body's own look: it is not painted white and keeps the albedo of the ground, also when it
// has melted and frozen again. Only ice beyond it (comets, frost gathered from elsewhere) is white.
using System;

namespace Artemis.Planetary.Surface
{
    public sealed partial class PlanetSurface
    {
        // Ice depth per cell that counts as the body's own surface, m.
        private readonly float[] _native;

        /// <summary>Ice that is part of the body's own surface, m per cell.</summary>
        public ReadOnlySpan<float> NativeIce => _native;

        /// <summary>Declares the ice now present, up to <paramref name="depth"/> metres a cell, the body's own surface.</summary>
        public void SetIceNative(double depth = double.MaxValue)
        {
            for (int k = 0; k < _n; k++) _native[k] = (float)Math.Max(0, Math.Min(_ice[k], depth));
            RefreshGlobals(false);
        }

        // Share of the globe under ice that is not its own; worked out with the other globals.
        private double _freshIce;

        private double FreshIce(int k) => Math.Max(0, _ice[k] - _native[k]);

        /// <summary>Writes the native ice of a snapshot, apart from <see cref="WriteSnapshot"/> like the sea waves.</summary>
        public static void WriteNativeIce(StateWriter w, Snapshot s)
        {
            bool any = s.Native != null && Array.Exists(s.Native, v => v > 0);
            w.Bool(any);
            if (any) w.Array(s.Native!, s.Native!.Length);
        }

        /// <summary>Reads what <see cref="WriteNativeIce"/> wrote into the snapshot just read.</summary>
        public static void ReadNativeIce(StateReader r, Snapshot s)
        {
            if (r.Bool()) s.Native = r.Floats(s.Theta.Length, 0);
        }
    }
}
