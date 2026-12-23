using System;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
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

        /// <summary>
        /// Notes the vectors of candidates that hold one within the mean of the two reaches, four vectors at a
        /// time. Returns the number of vectors looked at; the rest is left to the caller.
        /// </summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static int Within(float[] x, float[] y, float[] z, float[] h, int count, Vector<float> px, Vector<float> py,
            Vector<float> pz, Vector<float> reach, Span<ushort> blocks, ref int used)
        {
#if NET
            if (AdvSimd.Arm64.IsSupported && Vector<float>.Count == 4)
            {
                ref float rx = ref MemoryMarshal.GetArrayDataReference(x), ry = ref MemoryMarshal.GetArrayDataReference(y);
                ref float rz = ref MemoryMarshal.GetArrayDataReference(z), rh = ref MemoryMarshal.GetArrayDataReference(h);
                ref ushort to = ref MemoryMarshal.GetReference(blocks);
                Vector128<float> vx = px.AsVector128(), vy = py.AsVector128(), vz = pz.AsVector128(), vh = reach.AsVector128();
                int n = used, b = 0, end = count / 16 * 4;
                for (; b < end; b += 4)
                {
                    nuint k = (nuint)b * 4;
                    var a0 = Near(ref rx, ref ry, ref rz, ref rh, k, vx, vy, vz, vh);
                    var a1 = Near(ref rx, ref ry, ref rz, ref rh, k + 4, vx, vy, vz, vh);
                    var a2 = Near(ref rx, ref ry, ref rz, ref rh, k + 8, vx, vy, vz, vh);
                    var a3 = Near(ref rx, ref ry, ref rz, ref rh, k + 12, vx, vy, vz, vh);
                    // One lane per vector: all ones if any of its four is near.
                    var any = AdvSimd.Arm64.MaxPairwise(AdvSimd.Arm64.MaxPairwise(a0, a1), AdvSimd.Arm64.MaxPairwise(a2, a3));
                    ulong bits = AdvSimd.ExtractNarrowingLower(any).AsUInt64().ToScalar();
                    if (bits == 0) continue;
                    Unsafe.Add(ref to, n) = (ushort)b; n += (int)(bits & 1);
                    Unsafe.Add(ref to, n) = (ushort)(b + 1); n += (int)(bits >> 16 & 1);
                    Unsafe.Add(ref to, n) = (ushort)(b + 2); n += (int)(bits >> 32 & 1);
                    Unsafe.Add(ref to, n) = (ushort)(b + 3); n += (int)(bits >> 48 & 1);
                }
                used = n;
                return b;
            }
#endif
            return 0;
        }

#if NET
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static Vector128<uint> Near(ref float x, ref float y, ref float z, ref float h, nuint k,
            Vector128<float> px, Vector128<float> py, Vector128<float> pz, Vector128<float> reach)
        {
            var dx = Vector128.LoadUnsafe(ref x, k) - px;
            var dy = Vector128.LoadUnsafe(ref y, k) - py;
            var dz = Vector128.LoadUnsafe(ref z, k) - pz;
            var r2 = AdvSimd.FusedMultiplyAdd(AdvSimd.FusedMultiplyAdd(dz * dz, dy, dy), dx, dx);
            // The squares of twice the distance and of the sum of the reaches.
            var sum = Vector128.LoadUnsafe(ref h, k) + reach;
            return AdvSimd.CompareLessThan(r2 * 4f, sum * sum).AsUInt32();
        }
#endif

        /// <summary>A vector from an array, without a check: for loops over work lists, which end in spare room.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static Vector<float> At(float[] a, int k)
        {
#if NET
            return Vector.LoadUnsafe(ref MemoryMarshal.GetArrayDataReference(a), (nuint)k);
#else
            return new Vector<float>(a, k);
#endif
        }

#if NET
        // For every set of lanes to keep, the bytes that move them to the front.
        private static readonly Vector128<byte>[] Front = MakeFront();

        private static Vector128<byte>[] MakeFront()
        {
            var table = new Vector128<byte>[16];
            Span<byte> bytes = stackalloc byte[16];
            for (int set = 0; set < 16; set++)
            {
                bytes.Fill(255);
                int to = 0;
                for (int lane = 0; lane < 4; lane++)
                    if ((set >> lane & 1) != 0)
                        for (int i = 0; i < 4; i++) bytes[to++] = (byte)(4 * lane + i);
                table[set] = Vector128.Create<byte>(bytes);
            }
            return table;
        }
#endif

        /// <summary>
        /// Copies the points of a range within a distance of a box, with their places, to the end of the lists; four at a
        /// time, so both sides need room for a whole vector more. Returns the new length, or -1 where there is no
        /// such instruction.
        /// </summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static int Near(float[] x, float[] y, float[] z, int start, int count, Vector3 min, Vector3 max, float distance2,
            float[] toX, float[] toY, float[] toZ, int[] toIndex, int length)
        {
#if NET
            if (AdvSimd.Arm64.IsSupported)
            {
                ref float rx = ref MemoryMarshal.GetArrayDataReference(x), ry = ref MemoryMarshal.GetArrayDataReference(y);
                ref float rz = ref MemoryMarshal.GetArrayDataReference(z);
                ref float tx = ref MemoryMarshal.GetArrayDataReference(toX), ty = ref MemoryMarshal.GetArrayDataReference(toY);
                ref float tz = ref MemoryMarshal.GetArrayDataReference(toZ);
                ref int ti = ref MemoryMarshal.GetArrayDataReference(toIndex);
                ref var front = ref MemoryMarshal.GetArrayDataReference(Front);
                Vector128<float> minX = Vector128.Create(min.X), minY = Vector128.Create(min.Y), minZ = Vector128.Create(min.Z);
                Vector128<float> maxX = Vector128.Create(max.X), maxY = Vector128.Create(max.Y), maxZ = Vector128.Create(max.Z);
                var limit = Vector128.Create(distance2);
                var lane = Vector128.Create(0, 1, 2, 3);
                var bit = Vector128.Create(1u, 2u, 4u, 8u);
                for (int s = 0; s < count; s += 4)
                {
                    nuint k = (nuint)(start + s);
                    Vector128<float> px = Vector128.LoadUnsafe(ref rx, k), py = Vector128.LoadUnsafe(ref ry, k), pz = Vector128.LoadUnsafe(ref rz, k);
                    // Distance to the box along each axis, by clamping the point into it.
                    var dx = px - AdvSimd.Min(AdvSimd.Max(px, minX), maxX);
                    var dy = py - AdvSimd.Min(AdvSimd.Max(py, minY), maxY);
                    var dz = pz - AdvSimd.Min(AdvSimd.Max(pz, minZ), maxZ);
                    var d2 = AdvSimd.FusedMultiplyAdd(AdvSimd.FusedMultiplyAdd(dz * dz, dy, dy), dx, dx);
                    var kept = AdvSimd.CompareLessThanOrEqual(d2, limit).AsUInt32() & bit;
                    // The last vector may reach past the range.
                    if (count - s < 4) kept &= Vector128.LessThan(lane, Vector128.Create(count - s)).AsUInt32();
                    uint set = AdvSimd.Arm64.AddAcross(kept).ToScalar();
                    var move = Unsafe.Add(ref front, set);
                    nuint to = (nuint)length;
                    AdvSimd.Arm64.VectorTableLookup(px.AsByte(), move).AsSingle().StoreUnsafe(ref tx, to);
                    AdvSimd.Arm64.VectorTableLookup(py.AsByte(), move).AsSingle().StoreUnsafe(ref ty, to);
                    AdvSimd.Arm64.VectorTableLookup(pz.AsByte(), move).AsSingle().StoreUnsafe(ref tz, to);
                    AdvSimd.Arm64.VectorTableLookup((lane + Vector128.Create(start + s)).AsByte(), move).AsInt32().StoreUnsafe(ref ti, to);
                    length += System.Numerics.BitOperations.PopCount(set);
                }
                return length;
            }
#endif
            return -1;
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
