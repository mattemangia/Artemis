#if NET7_0_OR_GREATER
using System.Runtime.CompilerServices;
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.Arm;
using System.Runtime.Intrinsics.X86;

namespace Artemis.Matter
{
    // The bond loop four at a time. A group takes this path when all four bonds are
    // in the plain elastic range, whatever their materials; anything else goes
    // through the scalar loop. Both paths round each bond identically, so the two ends of a
    // bond never disagree on whether it has yielded.
    //
    // One method serves AVX and Arm64 NEON: the arithmetic is on four floats, and only
    // loading the positions (doubles) and inverting the length differ. The branches on
    // IsSupported are constants to the JIT.
    public sealed partial class MatterWorld
    {
        private static bool VectorBondsSupported => Avx.IsSupported || AdvSimd.Arm64.IsSupported;

        // Two-register shuffles. (a0 b0 a1 b1), (a2 b2 a3 b3), (a0 a1 b0 b1), (a2 a3 b2 b3).
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static Vector128<float> UnpackLow(Vector128<float> a, Vector128<float> b) =>
            Sse.IsSupported ? Sse.UnpackLow(a, b) : AdvSimd.Arm64.ZipLow(a, b);

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static Vector128<float> UnpackHigh(Vector128<float> a, Vector128<float> b) =>
            Sse.IsSupported ? Sse.UnpackHigh(a, b) : AdvSimd.Arm64.ZipHigh(a, b);

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static Vector128<float> LowHalves(Vector128<float> a, Vector128<float> b) =>
            Sse.IsSupported ? Sse.MoveLowToHigh(a, b) : AdvSimd.Arm64.ZipLow(a.AsDouble(), b.AsDouble()).AsSingle();

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static Vector128<float> HighHalves(Vector128<float> a, Vector128<float> b) =>
            Sse.IsSupported ? Sse.MoveHighToLow(b, a) : AdvSimd.Arm64.ZipHigh(a.AsDouble(), b.AsDouble()).AsSingle();

        // (float)a0, (float)a1, (float)b0, (float)b1, rounded as a C# cast rounds.
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static Vector128<float> Narrow(Vector128<double> a, Vector128<double> b) =>
            AdvSimd.Arm64.ConvertToSingleUpper(AdvSimd.Arm64.ConvertToSingleLower(a), b);

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static bool AllLanes(Vector128<float> mask) =>
            Sse.IsSupported ? Sse.MoveMask(mask) == 0xF : AdvSimd.Arm64.MinAcross(mask.AsUInt32()).ToScalar() == uint.MaxValue;

        [MethodImpl(MethodImplOptions.AggressiveOptimization | MethodImplOptions.NoInlining)]
        private void SumBondsWide(int i, int count, in Node a, float soft, bool moving, bool anySoft, bool anySkipped, Chunk q, ref BondSum sum)
        {
            if (count < 3 || soft != 1f)
            {
                SumBonds(i, 0, count, in a, soft, moving, anySoft, anySkipped, q, ref sum);
                return;
            }
            var node = _node;
            var state = _state;
            var mats = _mx;
            var bonds = _bonds;
            var softness = _soft;
            int first = i * _slots;
            int mi = mats[i];
            var pairs = _pairs;
            int row = mi * _used.Count;
            ref Pair p = ref At(pairs, row + mi);

            Vector256<double> ax = default, ay = default, az = default;      // AVX
            Vector128<double> nax = default, nay = default, naz = default;   // Arm64
            if (Avx.IsSupported)
            {
                ax = Vector256.Create(a.X); ay = Vector256.Create(a.Y); az = Vector256.Create(a.Z);
            }
            else
            {
                nax = Vector128.Create(a.X); nay = Vector128.Create(a.Y); naz = Vector128.Create(a.Z);
            }
            Vector128<float> avx = Vector128.Create(a.VX), avy = Vector128.Create(a.VY), avz = Vector128.Create(a.VZ);
            Vector128<float> aT = Vector128.Create(a.T);
            Vector128<float> sameK = Vector128.Create(p.K), sameDamp = Vector128.Create(p.Damp), sameConductance = Vector128.Create(p.Conduction);
            Vector128<float> sameT = Vector128.Create(p.LimitT), sameC = Vector128.Create(p.LimitC);
            Vector128<float> half = Vector128.Create(0.5f), threeHalves = Vector128.Create(1.5f), dt = Vector128.Create(_dt);
            Vector128<float> fx = default, fy = default, fz = default, heat = default, conduction = default;

            int from = 0;
            for (; from + 1 < count; from += 4)
            {
                int lanes = count - from < 4 ? count - from : 4;
                // A short last group repeats its last bond and masks the copies out.
                ref Bond b0 = ref At(bonds, first + from);
                ref Bond b1 = ref At(bonds, first + from + 1);
                ref Bond b2 = ref At(bonds, first + from + (lanes > 2 ? 2 : 1));
                ref Bond b3 = ref At(bonds, first + from + (lanes > 3 ? 3 : lanes - 1));
                int j0 = b0.J, j1 = b1.J, j2 = b2.J, j3 = b3.J;
                if (anySkipped && ((state[j0] | state[j1] | state[j2] | state[j3]) & SkipBits) != 0
                    || anySoft && (softness[j0] != 1f || softness[j1] != 1f || softness[j2] != 1f || softness[j3] != 1f))
                {
                    SumBonds(i, from, from + lanes, in a, soft, moving, anySoft, anySkipped, q, ref sum);
                    continue;
                }

                // Pair constants: the same for all in a plain body, per bond in a composite one.
                Vector128<float> k = sameK, damp = sameDamp, limitT = sameT, limitC = sameC, conductance = sameConductance;
                int m0 = mats[j0], m1 = mats[j1], m2 = mats[j2], m3 = mats[j3];
                if (((m0 ^ mi) | (m1 ^ mi) | (m2 ^ mi) | (m3 ^ mi)) != 0)
                {
                    ref Pair p0 = ref At(pairs, row + m0);
                    ref Pair p1 = ref At(pairs, row + m1);
                    ref Pair p2 = ref At(pairs, row + m2);
                    ref Pair p3 = ref At(pairs, row + m3);
                    Vector128<float> c0 = Vector128.LoadUnsafe(ref p0.K), c1 = Vector128.LoadUnsafe(ref p1.K);
                    Vector128<float> c2 = Vector128.LoadUnsafe(ref p2.K), c3 = Vector128.LoadUnsafe(ref p3.K);
                    Vector128<float> a0 = UnpackLow(c0, c1), a1 = UnpackHigh(c0, c1);
                    Vector128<float> a2 = UnpackLow(c2, c3), a3 = UnpackHigh(c2, c3);
                    k = LowHalves(a0, a2);
                    damp = HighHalves(a0, a2);
                    limitT = LowHalves(a1, a3);
                    limitC = HighHalves(a1, a3);
                    conductance = Vector128.Create(p0.Conduction, p1.Conduction, p2.Conduction, p3.Conduction);
                }

                ref Node n0 = ref At(node, j0);
                ref Node n1 = ref At(node, j1);
                ref Node n2 = ref At(node, j2);
                ref Node n3 = ref At(node, j3);

                // Positions: four (x, y, z, temperature|gas) rows into offsets from this
                // particle (subtracted in double) and the neighbours' temperatures.
                Vector128<float> dx, dy, dz, temperature;
                if (Avx.IsSupported)
                {
                    Vector256<double> r0 = Vector256.LoadUnsafe(ref n0.X), r1 = Vector256.LoadUnsafe(ref n1.X);
                    Vector256<double> r2 = Vector256.LoadUnsafe(ref n2.X), r3 = Vector256.LoadUnsafe(ref n3.X);
                    Vector256<double> t0 = Avx.UnpackLow(r0, r1), t1 = Avx.UnpackHigh(r0, r1);
                    Vector256<double> t2 = Avx.UnpackLow(r2, r3), t3 = Avx.UnpackHigh(r2, r3);
                    dx = Avx.ConvertToVector128Single(Avx.Subtract(Avx.Permute2x128(t0, t2, 0x20), ax));
                    dy = Avx.ConvertToVector128Single(Avx.Subtract(Avx.Permute2x128(t1, t3, 0x20), ay));
                    dz = Avx.ConvertToVector128Single(Avx.Subtract(Avx.Permute2x128(t0, t2, 0x31), az));
                    Vector256<float> packed = Avx.Permute2x128(t1, t3, 0x31).AsSingle();
                    temperature = Sse.Shuffle(packed.GetLower(), packed.GetUpper(), 0x88);
                }
                else
                {
                    // Two doubles a register: particles 0, 1 and 2, 3 separately.
                    Vector128<double> xy0 = Vector128.LoadUnsafe(ref n0.X), xy1 = Vector128.LoadUnsafe(ref n1.X);
                    Vector128<double> xy2 = Vector128.LoadUnsafe(ref n2.X), xy3 = Vector128.LoadUnsafe(ref n3.X);
                    Vector128<double> zt0 = Vector128.LoadUnsafe(ref n0.Z), zt1 = Vector128.LoadUnsafe(ref n1.Z);
                    Vector128<double> zt2 = Vector128.LoadUnsafe(ref n2.Z), zt3 = Vector128.LoadUnsafe(ref n3.Z);
                    dx = Narrow(AdvSimd.Arm64.ZipLow(xy0, xy1) - nax, AdvSimd.Arm64.ZipLow(xy2, xy3) - nax);
                    dy = Narrow(AdvSimd.Arm64.ZipHigh(xy0, xy1) - nay, AdvSimd.Arm64.ZipHigh(xy2, xy3) - nay);
                    dz = Narrow(AdvSimd.Arm64.ZipLow(zt0, zt1) - naz, AdvSimd.Arm64.ZipLow(zt2, zt3) - naz);
                    temperature = LowHalves(UnpackHigh(zt0.AsSingle(), zt1.AsSingle()), UnpackHigh(zt2.AsSingle(), zt3.AsSingle()));
                }

                Vector128<float> length2 = dx * dx + dy * dy + dz * dz;
                // The same two steps as the scalar loop on each architecture: an estimate
                // and a Newton step on x86; a true root on Arm64, whose estimate is too coarse.
                Vector128<float> inv, length;
                if (Sse.IsSupported)
                {
                    inv = Sse.ReciprocalSqrt(length2);
                    inv *= threeHalves - half * length2 * inv * inv;
                    length = length2 * inv;
                }
                else
                {
                    length = Vector128.Sqrt(length2);
                    inv = Vector128.Create(1f) / length;
                }

                // Bonds: four (partner, rest, strength, plastic) rows into columns.
                Vector128<float> s0 = Vector128.LoadUnsafe(ref Unsafe.As<Bond, float>(ref b0));
                Vector128<float> s1 = Vector128.LoadUnsafe(ref Unsafe.As<Bond, float>(ref b1));
                Vector128<float> s2 = Vector128.LoadUnsafe(ref Unsafe.As<Bond, float>(ref b2));
                Vector128<float> s3 = Vector128.LoadUnsafe(ref Unsafe.As<Bond, float>(ref b3));
                Vector128<float> u0 = UnpackLow(s0, s1), u1 = UnpackHigh(s0, s1);
                Vector128<float> u2 = UnpackLow(s2, s3), u3 = UnpackHigh(s2, s3);
                Vector128<float> rest = HighHalves(u0, u2);
                Vector128<float> strength = LowHalves(u1, u3);
                Vector128<float> plastic = HighHalves(u1, u3);

                Vector128<float> extension = length - rest;
                Vector128<float> scaled = strength * rest;
                Vector128<float> elastic =
                    Vector128.LessThan(extension, limitT * scaled) & Vector128.GreaterThan(extension, Vector128<float>.Zero - limitC * scaled)
                    & Vector128.Equals(plastic, Vector128<float>.Zero) & Vector128.GreaterThan(extension, Vector128.Create(-0.2f) * rest);
                if (!AllLanes(elastic) || !AllLanes(Vector128.GreaterThan(length2, Vector128.Create(1e-20f))))
                {
                    SumBonds(i, from, from + lanes, in a, soft, moving, anySoft, anySkipped, q, ref sum);
                    continue;
                }

                // Velocities.
                Vector128<float> v0 = Vector128.LoadUnsafe(ref n0.VX), v1 = Vector128.LoadUnsafe(ref n1.VX);
                Vector128<float> v2 = Vector128.LoadUnsafe(ref n2.VX), v3 = Vector128.LoadUnsafe(ref n3.VX);
                Vector128<float> w0 = UnpackLow(v0, v1), w1 = UnpackHigh(v0, v1);
                Vector128<float> w2 = UnpackLow(v2, v3), w3 = UnpackHigh(v2, v3);
                Vector128<float> vx = LowHalves(w0, w2) - avx;
                Vector128<float> vy = HighHalves(w0, w2) - avy;
                Vector128<float> vz = LowHalves(w1, w3) - avz;
                Vector128<float> vn = (vx * dx + vy * dy + vz * dz) * inv;

                Vector128<float> damping = damp * vn;
                Vector128<float> force = (k * extension + damping) * inv;
                Vector128<float> used = Vector128.GreaterThan(Vector128.Create(lanes), Vector128.Create(0, 1, 2, 3)).AsSingle();
                force &= used;
                fx += force * dx;
                fy += force * dy;
                fz += force * dz;
                heat += used & (half * damping * vn * dt);
                conduction += used & (conductance * (temperature - aT));
            }
            if (from < count) SumBonds(i, from, count, in a, soft, moving, anySoft, anySkipped, q, ref sum);

            sum.FX += Vector128.Sum(fx); sum.FY += Vector128.Sum(fy); sum.FZ += Vector128.Sum(fz);
            sum.Heat += Vector128.Sum(heat); sum.Conduction += Vector128.Sum(conduction);
        }
    }
}
#endif
