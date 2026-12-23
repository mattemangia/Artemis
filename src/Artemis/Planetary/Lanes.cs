using System.Numerics;
using System.Runtime.CompilerServices;
#if NET
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.Arm;
#endif

namespace Artemis.Planetary
{
    /// <summary>Vector operations with a direct NEON form where the general one costs a division or a root.</summary>
    internal static class Lanes
    {
        /// <summary>AggressiveOptimization, which .NET Standard 2.1 has no name for (and ignores).</summary>
        public const MethodImplOptions Optimized = (MethodImplOptions)512;

        /// <summary>1/sqrt(x) for positive x, to within a few units of the last place.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Vector<float> InverseRoot(Vector<float> x)
        {
#if NET
            if (AdvSimd.IsSupported && Vector<float>.Count == 4)
            {
                // Two Newton steps bring the 8 bit estimate to single precision.
                var v = x.AsVector128();
                var e = AdvSimd.ReciprocalSquareRootEstimate(v);
                e *= AdvSimd.ReciprocalSquareRootStep(v * e, e);
                e *= AdvSimd.ReciprocalSquareRootStep(v * e, e);
                return e.AsVector();
            }
#endif
            return Vector<float>.One / Vector.SquareRoot(x);
        }

        /// <summary>The same to about five digits: plenty where the terms are themselves approximate.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Vector<float> InverseRootFast(Vector<float> x)
        {
#if NET
            if (AdvSimd.IsSupported && Vector<float>.Count == 4)
            {
                var v = x.AsVector128();
                var e = AdvSimd.ReciprocalSquareRootEstimate(v);
                e *= AdvSimd.ReciprocalSquareRootStep(v * e, e);
                return e.AsVector();
            }
#endif
            return Vector<float>.One / Vector.SquareRoot(x);
        }

        /// <summary>a * b + c in one instruction where there is one.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Vector<float> MulAdd(Vector<float> a, Vector<float> b, Vector<float> c)
        {
#if NET9_0_OR_GREATER
            return Vector.MultiplyAddEstimate(a, b, c);
#else
            return a * b + c;
#endif
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static float Sum(Vector<float> v) => Vector.Dot(v, Vector<float>.One);

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static float Largest(Vector<float> v)
        {
            float m = v[0];
            for (int i = 1; i < Vector<float>.Count; i++) if (v[i] > m) m = v[i];
            return m;
        }
    }
}
