// Ported from SimPlanet (MIT): PerlinNoise.cs (3D gradient noise), sampled here on the unit sphere.
using System;

namespace Artemis.Planetary.Surface
{
    /// <summary>Seeded 3D gradient noise.</summary>
    internal sealed class SphereNoise
    {
        private readonly int[] _p = new int[512];

        public SphereNoise(int seed)
        {
            var random = new DeterministicRandom(seed);
            var p = new int[256];
            for (int i = 0; i < 256; i++) p[i] = i;
            for (int i = 255; i > 0; i--)
            {
                int j = random.Next(i + 1);
                (p[i], p[j]) = (p[j], p[i]);
            }
            for (int i = 0; i < 512; i++) _p[i] = p[i & 255];
        }

        public float Noise(float x, float y, float z)
        {
            int fx = x >= 0 ? (int)x : (int)x - 1, fy = y >= 0 ? (int)y : (int)y - 1, fz = z >= 0 ? (int)z : (int)z - 1;
            x -= fx; y -= fy; z -= fz;
            int xi = fx & 255, yi = fy & 255, zi = fz & 255;
            float u = Fade(x), v = Fade(y), w = Fade(z);
            var p = _p;
            int a = p[xi] + yi, b = p[xi + 1] + yi;
            int aa = p[a] + zi, ab = p[a + 1] + zi, ba = p[b] + zi, bb = p[b + 1] + zi;
            float y1 = Lerp(Lerp(Grad(p[aa], x, y, z), Grad(p[ba], x - 1, y, z), u),
                            Lerp(Grad(p[ab], x, y - 1, z), Grad(p[bb], x - 1, y - 1, z), u), v);
            float y2 = Lerp(Lerp(Grad(p[aa + 1], x, y, z - 1), Grad(p[ba + 1], x - 1, y, z - 1), u),
                            Lerp(Grad(p[ab + 1], x, y - 1, z - 1), Grad(p[bb + 1], x - 1, y - 1, z - 1), u), v);
            return Lerp(y1, y2, w);
        }

        public float Fractal(float x, float y, float z, int octaves, float gain = 0.5f)
        {
            float total = 0, amplitude = 1, max = 0, f = 1;
            for (int i = 0; i < octaves; i++)
            {
                total += Noise(x * f, y * f, z * f) * amplitude;
                max += amplitude;
                amplitude *= gain;
                f *= 2.03f;
            }
            return total / max;
        }

        /// <summary>Ridged multifractal in 0..1 with sharp crests.</summary>
        public float Ridged(float x, float y, float z, int octaves)
        {
            float total = 0, amplitude = 0.5f, weight = 1, f = 1;
            for (int i = 0; i < octaves; i++)
            {
                float n = 1 - Math.Abs(Noise(x * f, y * f, z * f));
                n *= n;
                total += n * amplitude * weight;
                weight = Math.Min(1f, n * 1.6f);
                amplitude *= 0.5f;
                f *= 2.07f;
            }
            return total;
        }

        private static float Fade(float t) => t * t * t * (t * (t * 6 - 15) + 10);

        private static float Lerp(float a, float b, float t) => a + t * (b - a);

        // The classic sixteen edge gradients as a table: no branches to mispredict.
        private static readonly float[] Gradients =
        {
            1, 1, 0, 0,  -1, 1, 0, 0,  1, -1, 0, 0,  -1, -1, 0, 0,
            1, 0, 1, 0,  -1, 0, 1, 0,  1, 0, -1, 0,  -1, 0, -1, 0,
            0, 1, 1, 0,  0, -1, 1, 0,  0, 1, -1, 0,  0, -1, -1, 0,
            1, 1, 0, 0,  0, -1, 1, 0,  -1, 1, 0, 0,  0, -1, -1, 0
        };

        private static float Grad(int hash, float x, float y, float z)
        {
            int h = (hash & 15) << 2;
            var g = Gradients;
            return g[h] * x + g[h + 1] * y + g[h + 2] * z;
        }
    }

    /// <summary>SplitMix64: identical sequences on every runtime, unlike <see cref="Random"/>.</summary>
    internal struct DeterministicRandom
    {
        private ulong _state;

        public DeterministicRandom(long seed) => _state = unchecked((ulong)seed * 0x9E3779B97F4A7C15UL + 0x632BE59BD9B4E019UL);

        public ulong NextULong()
        {
            unchecked
            {
                ulong z = _state += 0x9E3779B97F4A7C15UL;
                z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL;
                z = (z ^ (z >> 27)) * 0x94D049BB133111EBUL;
                return z ^ (z >> 31);
            }
        }

        public double NextDouble() => (NextULong() >> 11) * (1.0 / (1UL << 53));

        public int Next(int exclusive) => exclusive <= 1 ? 0 : (int)(NextULong() % (ulong)exclusive);

        public double Range(double a, double b) => a + (b - a) * NextDouble();

        public double LogRange(double a, double b) => a * Math.Pow(b / a, NextDouble());

        public double Gaussian() => Math.Sqrt(-2 * Math.Log(1 - NextDouble())) * Math.Cos(2 * Math.PI * NextDouble());

        public System.Numerics.Vector3 Direction()
        {
            double y = NextDouble() * 2 - 1, a = NextDouble() * 2 * Math.PI, r = Math.Sqrt(Math.Max(0, 1 - y * y));
            return new System.Numerics.Vector3((float)(r * Math.Cos(a)), (float)y, (float)(r * Math.Sin(a)));
        }
    }
}
