#if NET7_0_OR_GREATER
using System.Runtime.CompilerServices;
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.X86;

namespace Artemis.Matter
{
    // The bond loop four at a time. A group takes this path when all four bonds are
    // in the plain elastic range, whatever their materials; anything else goes
    // through the scalar loop. Both paths round each bond identically, so the two ends of a
    // bond never disagree on whether it has yielded.
    public sealed partial class MatterWorld
    {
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

            Vector256<double> ax = Vector256.Create(a.X), ay = Vector256.Create(a.Y), az = Vector256.Create(a.Z);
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
                    Vector128<float> a0 = Sse.UnpackLow(c0, c1), a1 = Sse.UnpackHigh(c0, c1);
                    Vector128<float> a2 = Sse.UnpackLow(c2, c3), a3 = Sse.UnpackHigh(c2, c3);
                    k = Sse.MoveLowToHigh(a0, a2);
                    damp = Sse.MoveHighToLow(a2, a0);
                    limitT = Sse.MoveLowToHigh(a1, a3);
                    limitC = Sse.MoveHighToLow(a3, a1);
                    conductance = Vector128.Create(p0.Conduction, p1.Conduction, p2.Conduction, p3.Conduction);
                }

                ref Node n0 = ref At(node, j0);
                ref Node n1 = ref At(node, j1);
                ref Node n2 = ref At(node, j2);
                ref Node n3 = ref At(node, j3);

                // Positions: four (x, y, z, temperature|gas) rows into columns.
                Vector256<double> r0 = Vector256.LoadUnsafe(ref n0.X), r1 = Vector256.LoadUnsafe(ref n1.X);
                Vector256<double> r2 = Vector256.LoadUnsafe(ref n2.X), r3 = Vector256.LoadUnsafe(ref n3.X);
                Vector256<double> t0 = Avx.UnpackLow(r0, r1), t1 = Avx.UnpackHigh(r0, r1);
                Vector256<double> t2 = Avx.UnpackLow(r2, r3), t3 = Avx.UnpackHigh(r2, r3);
                Vector128<float> dx = Avx.ConvertToVector128Single(Avx.Subtract(Avx.Permute2x128(t0, t2, 0x20), ax));
                Vector128<float> dy = Avx.ConvertToVector128Single(Avx.Subtract(Avx.Permute2x128(t1, t3, 0x20), ay));
                Vector128<float> dz = Avx.ConvertToVector128Single(Avx.Subtract(Avx.Permute2x128(t0, t2, 0x31), az));
                Vector256<float> packed = Avx.Permute2x128(t1, t3, 0x31).AsSingle();
                Vector128<float> temperature = Sse.Shuffle(packed.GetLower(), packed.GetUpper(), 0x88);

                Vector128<float> length2 = Sse.Add(Sse.Add(Sse.Multiply(dx, dx), Sse.Multiply(dy, dy)), Sse.Multiply(dz, dz));
                Vector128<float> inv = Sse.ReciprocalSqrt(length2);
                inv = Sse.Multiply(inv, Sse.Subtract(threeHalves, Sse.Multiply(Sse.Multiply(Sse.Multiply(half, length2), inv), inv)));
                Vector128<float> length = Sse.Multiply(length2, inv);

                // Bonds: four (partner, rest, strength, plastic) rows into columns.
                Vector128<float> s0 = Vector128.LoadUnsafe(ref Unsafe.As<Bond, float>(ref b0));
                Vector128<float> s1 = Vector128.LoadUnsafe(ref Unsafe.As<Bond, float>(ref b1));
                Vector128<float> s2 = Vector128.LoadUnsafe(ref Unsafe.As<Bond, float>(ref b2));
                Vector128<float> s3 = Vector128.LoadUnsafe(ref Unsafe.As<Bond, float>(ref b3));
                Vector128<float> u0 = Sse.UnpackLow(s0, s1), u1 = Sse.UnpackHigh(s0, s1);
                Vector128<float> u2 = Sse.UnpackLow(s2, s3), u3 = Sse.UnpackHigh(s2, s3);
                Vector128<float> rest = Sse.MoveHighToLow(u2, u0);
                Vector128<float> strength = Sse.MoveLowToHigh(u1, u3);
                Vector128<float> plastic = Sse.MoveHighToLow(u3, u1);

                Vector128<float> extension = Sse.Subtract(length, rest);
                Vector128<float> scaled = Sse.Multiply(strength, rest);
                Vector128<float> elastic = Sse.And(
                    Sse.And(Sse.CompareLessThan(extension, Sse.Multiply(limitT, scaled)), Sse.CompareGreaterThan(extension, Sse.Subtract(Vector128<float>.Zero, Sse.Multiply(limitC, scaled)))),
                    Sse.And(Sse.CompareEqual(plastic, Vector128<float>.Zero), Sse.CompareGreaterThan(extension, Sse.Multiply(Vector128.Create(-0.2f), rest))));
                if (Sse.MoveMask(elastic) != 0xF || Sse.MoveMask(Sse.CompareGreaterThan(length2, Vector128.Create(1e-20f))) != 0xF)
                {
                    SumBonds(i, from, from + lanes, in a, soft, moving, anySoft, anySkipped, q, ref sum);
                    continue;
                }

                // Velocities.
                Vector128<float> v0 = Vector128.LoadUnsafe(ref n0.VX), v1 = Vector128.LoadUnsafe(ref n1.VX);
                Vector128<float> v2 = Vector128.LoadUnsafe(ref n2.VX), v3 = Vector128.LoadUnsafe(ref n3.VX);
                Vector128<float> w0 = Sse.UnpackLow(v0, v1), w1 = Sse.UnpackHigh(v0, v1);
                Vector128<float> w2 = Sse.UnpackLow(v2, v3), w3 = Sse.UnpackHigh(v2, v3);
                Vector128<float> vx = Sse.Subtract(Sse.MoveLowToHigh(w0, w2), avx);
                Vector128<float> vy = Sse.Subtract(Sse.MoveHighToLow(w2, w0), avy);
                Vector128<float> vz = Sse.Subtract(Sse.MoveLowToHigh(w1, w3), avz);
                Vector128<float> vn = Sse.Multiply(Sse.Add(Sse.Add(Sse.Multiply(vx, dx), Sse.Multiply(vy, dy)), Sse.Multiply(vz, dz)), inv);

                Vector128<float> damping = Sse.Multiply(damp, vn);
                Vector128<float> force = Sse.Multiply(Sse.Add(Sse.Multiply(k, extension), damping), inv);
                Vector128<float> used = Sse2.CompareGreaterThan(Vector128.Create(lanes), Vector128.Create(0, 1, 2, 3)).AsSingle();
                force = Sse.And(force, used);
                fx = Sse.Add(fx, Sse.Multiply(force, dx));
                fy = Sse.Add(fy, Sse.Multiply(force, dy));
                fz = Sse.Add(fz, Sse.Multiply(force, dz));
                heat = Sse.Add(heat, Sse.And(used, Sse.Multiply(Sse.Multiply(Sse.Multiply(half, damping), vn), dt)));
                conduction = Sse.Add(conduction, Sse.And(used, Sse.Multiply(conductance, Sse.Subtract(temperature, aT))));
            }
            if (from < count) SumBonds(i, from, count, in a, soft, moving, anySoft, anySkipped, q, ref sum);

            sum.FX += Vector128.Sum(fx); sum.FY += Vector128.Sum(fy); sum.FZ += Vector128.Sum(fz);
            sum.Heat += Vector128.Sum(heat); sum.Conduction += Vector128.Sum(conduction);
        }
    }
}
#endif
