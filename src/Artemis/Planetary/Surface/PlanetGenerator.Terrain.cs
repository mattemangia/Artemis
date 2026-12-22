// Height synthesis: continents and plates evolved from SimPlanet (MIT) PlanetMap and tectonics, sampled on
// the sphere so there is no seam or polar pinching.
using System;
using System.Collections.Generic;
using System.Numerics;
using System.Threading.Tasks;

namespace Artemis.Planetary.Surface
{
    public static partial class PlanetGenerator
    {
        private sealed class Grid
        {
            public readonly int W, H;
            public readonly float[] CosLat, SinLat, CosLon, SinLon;

            public Grid(int w, int h)
            {
                W = w; H = h;
                CosLat = new float[h]; SinLat = new float[h]; CosLon = new float[w]; SinLon = new float[w];
                for (int j = 0; j < h; j++)
                {
                    double lat = Math.PI / 2 - (j + 0.5) * Math.PI / h;
                    CosLat[j] = (float)Math.Cos(lat);
                    SinLat[j] = (float)Math.Sin(lat);
                }
                for (int i = 0; i < w; i++)
                {
                    double lon = -Math.PI + (i + 0.5) * 2 * Math.PI / w;
                    CosLon[i] = (float)Math.Cos(lon);
                    SinLon[i] = (float)Math.Sin(lon);
                }
            }

            public Vector3 Direction(int i, int j) => new Vector3(CosLat[j] * CosLon[i], SinLat[j], -CosLat[j] * SinLon[i]);
        }

        private struct Crater
        {
            public Vector3 Centre;
            public float Radius, Depth, Freshness; // radius in radians
        }

        private static float Fbm(SphereNoise n, Vector3 p, float frequency, int octaves, float offset, float gain = 0.5f) =>
            n.Fractal(p.X * frequency + offset, p.Y * frequency + offset * 1.7f, p.Z * frequency - offset, octaves, gain);

        private static float Ridge(SphereNoise n, Vector3 p, float frequency, int octaves, float offset) =>
            n.Ridged(p.X * frequency + offset, p.Y * frequency - offset, p.Z * frequency + offset * 0.6f, octaves);

        private static Vector3 Warp(SphereNoise n, Vector3 p, float amount, float frequency) => p + new Vector3(
            Fbm(n, p, frequency, 3, 3.1f), Fbm(n, p, frequency, 3, 17.9f), Fbm(n, p, frequency, 3, 41.3f)) * amount;

        // Low-frequency domain warps are smooth, so they are evaluated on a coarser grid and interpolated.
        private sealed class WarpField
        {
            private readonly Vector3[] _v;
            private readonly int _w, _h, _fullW, _fullH;

            public WarpField(SphereNoise n, Grid full, float frequency, ParallelOptions parallel)
            {
                _fullW = full.W; _fullH = full.H;
                _w = Math.Max(8, Math.Min(384, full.W / 2));
                _h = Math.Max(4, _w / 2);
                _v = new Vector3[_w * _h];
                var coarse = new Grid(_w, _h);
                Parallel.For(0, _h, parallel, j =>
                {
                    for (int i = 0; i < _w; i++) _v[j * _w + i] = Warp(n, coarse.Direction(i, j), 1, frequency) - coarse.Direction(i, j);
                });
            }

            public Vector3 At(int i, int j, Vector3 direction, float amount)
            {
                float x = (i + 0.5f) * _w / _fullW - 0.5f, y = (j + 0.5f) * _h / _fullH - 0.5f;
                int x0 = x >= 0 ? (int)x : -1, y0 = y >= 0 ? (int)y : -1;
                float tx = x - x0, ty = y - y0;
                int xa = (x0 + _w) % _w, xb = (x0 + 1) % _w;
                int ya = Math.Max(0, y0) * _w, yb = Math.Min(_h - 1, y0 + 1) * _w;
                var top = Vector3.Lerp(_v[ya + xa], _v[ya + xb], tx);
                var bottom = Vector3.Lerp(_v[yb + xa], _v[yb + xb], tx);
                return direction + Vector3.Lerp(top, bottom, ty) * amount;
            }
        }

        private static float SmoothStep(float a, float b, float x)
        {
            float t = (x - a) / (b - a);
            t = t < 0 ? 0 : t > 1 ? 1 : t;
            return t * t * (3 - 2 * t);
        }

        private static void BuildTerrain(GeneratedPlanet p, Recipe rc, ParallelOptions parallel)
        {
            int w = p.Width, h = p.Height;
            var grid = new Grid(w, h);
            var noise = new SphereNoise(rc.Seed);
            var random = new DeterministicRandom(rc.Seed * 6007L + 11);
            var heights = new float[w * h];
            bool asteroid = p.Archetype == PlanetArchetype.Asteroid;
            bool ice = p.Archetype == PlanetArchetype.Ice;

            // Rock strength over gravity limits relief: about 9 km on Earth, taller on small bodies.
            double relief = Math.Min(9000 * Math.Sqrt(9.81 / Math.Max(0.01, p.Gravity)), 0.06 * p.Radius);
            if (ice) relief *= 0.25;
            if (p.Archetype == PlanetArchetype.Lava) relief *= 0.4;
            relief *= 0.45 + 1.1 * rc.Roughness;
            float reliefF = (float)relief;

            var continents = new (Vector3 centre, float size)[Math.Max(0, Math.Min(64, rc.Continents))];
            float share = (float)(rc.ContinentSize * 1.25 / Math.Sqrt(Math.Max(1, continents.Length)));
            for (int c = 0; c < continents.Length; c++) continents[c] = (random.Direction(), share * (float)random.Range(0.55, 1.35));

            var plates = new (Vector3 centre, Vector3 spin)[Math.Max(0, Math.Min(64, rc.Plates))];
            for (int c = 0; c < plates.Length; c++) plates[c] = (random.Direction(), random.Direction() * (float)random.Range(0.4, 1));
            var hotspots = new (Vector3 centre, float size)[Math.Max(0, Math.Min(64, rc.Hotspots))];
            for (int c = 0; c < hotspots.Length; c++) hotspots[c] = (random.Direction(), (float)random.Range(0.025, 0.09));

            // Elongated shape of small bodies.
            var axis1 = random.Direction();
            var axis2 = Vector3.Normalize(Vector3.Cross(axis1, random.Direction()));
            float stretch = (float)random.Range(0.15, 0.45), squash = (float)random.Range(0.05, 0.2);

            var continentWarp = asteroid ? null : new WarpField(noise, grid, 1.7f, parallel);
            var plateWarp = asteroid || plates.Length < 2 ? null : new WarpField(noise, grid, 2.6f, parallel);
            var detailWarp = asteroid ? null : new WarpField(noise, grid, 4f, parallel);

            // 1. Base shape and continent field; 2. plate boundaries are applied after sea level is known.
            Parallel.For(0, h, parallel, j =>
            {
                for (int i = 0; i < w; i++)
                {
                    var d = grid.Direction(i, j);
                    float v;
                    if (asteroid)
                    {
                        float along = Vector3.Dot(d, axis1), flat = Vector3.Dot(d, axis2);
                        v = stretch * (along * along - 0.33f) - squash * (flat * flat - 0.33f)
                            + 0.22f * Fbm(noise, d, 1.3f, 3, 5f) + 0.07f * Fbm(noise, d, 4f, 4, 9f, 0.55f);
                    }
                    else
                    {
                        var q = continentWarp!.At(i, j, d, 0.35f);
                        float land = 0;
                        for (int c = 0; c < continents.Length; c++)
                        {
                            float chord = Vector3.Distance(q, continents[c].centre) / continents[c].size;
                            if (chord < 1.4f) land = Math.Max(land, 1 - SmoothStep(0.25f, 1.4f, chord));
                        }
                        v = 0.6f * land + 0.75f * Fbm(noise, q, 1.9f, 7, 1.3f, 0.55f);
                    }
                    heights[j * w + i] = v;
                }
            });

            if (asteroid)
            {
                float r = (float)p.Radius;
                for (int k = 0; k < heights.Length; k++) heights[k] *= r * 0.8f;
            }
            else
            {
                float sea = Quantile(heights, grid, p.OceanFraction > 0 ? p.OceanFraction : 0.5);
                Parallel.For(0, h, parallel, j =>
                {
                    for (int i = 0; i < w; i++)
                    {
                        int k = j * w + i;
                        var d = grid.Direction(i, j);
                        float x = heights[k] - sea;
                        // Hypsometry: continental platforms with shelves, abyssal plains below.
                        float z = p.OceanFraction > 0
                            ? x > 0 ? reliefF * (0.035f * SmoothStep(0, 0.05f, x) + 0.22f * x * x + 0.04f * x)
                                    : -reliefF * (0.02f * SmoothStep(0, 0.04f, -x) + 0.42f * SmoothStep(0.04f, 0.2f, -x) + 0.05f * -x)
                            : reliefF * 0.3f * x;

                        var q = detailWarp!.At(i, j, d, 0.12f);
                        float uplift = 0;
                        if (plates.Length > 1)
                        {
                            var pq = plateWarp!.At(i, j, d, 0.22f);
                            int a = 0, b = 1;
                            float da = float.MaxValue, db = float.MaxValue;
                            for (int c = 0; c < plates.Length; c++)
                            {
                                float dist = Vector3.DistanceSquared(pq, plates[c].centre);
                                if (dist < da) { db = da; b = a; da = dist; a = c; }
                                else if (dist < db) { db = dist; b = c; }
                            }
                            float edge = (float)(Math.Sqrt(db) - Math.Sqrt(da)); // distance from the boundary
                            if (edge < 0.3f)
                            {
                                var normal = Vector3.Normalize(plates[b].centre - plates[a].centre);
                                var relative = Vector3.Cross(plates[a].spin - plates[b].spin, d);
                                float closing = Vector3.Dot(relative, normal);
                                float belt = (float)Math.Exp(-(edge * edge) / 0.004f);
                                float wide = (float)Math.Exp(-(edge * edge) / 0.018f);
                                float patch = SmoothStep(-0.25f, 0.25f, Fbm(noise, d, 3.3f, 3, 23f));
                                if (closing > 0)
                                {
                                    float crest = Ridge(noise, q, 11f, 5, 2.5f);
                                    if (x > -0.02f) uplift += reliefF * 0.75f * closing * (belt * crest + 0.25f * wide * crest) * (0.35f + patch);
                                    else
                                    {
                                        // Ocean trench on the lower plate, volcanic arc on the other.
                                        float side = a < b ? 1 : 0;
                                        uplift += reliefF * closing * (side * -0.5f * belt
                                                  + (1 - side) * 0.55f * (float)Math.Exp(-Math.Pow((edge - 0.07f) / 0.025f, 2)) * SmoothStep(0.1f, 0.6f, Ridge(noise, d, 22f, 3, 8f)));
                                    }
                                }
                                else
                                {
                                    float open = -closing;
                                    if (x < 0) uplift += reliefF * 0.14f * open * belt;          // mid-ocean ridge
                                    else uplift -= reliefF * 0.12f * open * belt * patch;        // continental rift
                                }
                            }
                        }

                        // Old ranges and hills away from present boundaries.
                        float rough = Ridge(noise, q, 5.5f, 6, 12f);
                        float highland = SmoothStep(-0.05f, 0.3f, Fbm(noise, d, 2.2f, 4, 31f));
                        if (p.OceanFraction <= 0 || x > 0)
                            z += reliefF * (0.34f * rough * rough * highland * (p.OceanFraction > 0 ? SmoothStep(0, 0.12f, x) : 1f)
                                            + 0.035f * Fbm(noise, d, 14f, 4, 7f, 0.6f));
                        else z += reliefF * 0.025f * Fbm(noise, d, 10f, 4, 7f, 0.6f);
                        z += uplift;

                        for (int c = 0; c < hotspots.Length; c++)
                        {
                            float t = Vector3.Distance(q, hotspots[c].centre) / hotspots[c].size;
                            if (t >= 1.5f) continue;
                            float cone = Math.Max(0, 1 - t / 1.5f);
                            z += reliefF * hotspots[c].size * 6f * cone * cone;
                            if (t < 0.12f) z -= reliefF * 0.08f * (1 - t / 0.12f); // caldera
                        }
                        heights[k] = z;
                    }
                });
            }
            parallel.CancellationToken.ThrowIfCancellationRequested();

            // Irregular bodies are shaded by their surface relief, not by their overall shape.
            if (asteroid) p.ShapeBase = (float[])heights.Clone();
            var craters = MakeCraters(p, rc, grid, ref random);
            if (craters.Count > 0) StampCraters(p, grid, heights, craters, noise, parallel);
            parallel.CancellationToken.ThrowIfCancellationRequested();

            if (rc.Rivers && p.OceanFraction > 0) CarveRivers(p, rc, grid, heights, parallel);

            // Final datum: exact requested ocean area at height zero.
            if (p.OceanFraction > 0)
            {
                float zero = Quantile(heights, grid, p.OceanFraction);
                for (int k = 0; k < heights.Length; k++) heights[k] -= zero;
            }
            else if (!asteroid)
            {
                float zero = Quantile(heights, grid, 0.5);
                for (int k = 0; k < heights.Length; k++) heights[k] -= zero;
            }
            p.Heights = heights;
        }

        // Area-weighted quantile by histogram (deterministic, no sort of the whole map).
        private static float Quantile(float[] values, Grid grid, double fraction)
        {
            float min = float.MaxValue, max = float.MinValue;
            foreach (var v in values) { if (v < min) min = v; if (v > max) max = v; }
            if (!(max > min)) return min;
            const int Bins = 1 << 16;
            var histogram = new double[Bins];
            double total = 0;
            float scale = (Bins - 1) / (max - min);
            for (int j = 0; j < grid.H; j++)
            {
                double area = grid.CosLat[j];
                for (int i = 0; i < grid.W; i++)
                    histogram[(int)((values[j * grid.W + i] - min) * scale)] += area;
                total += area * grid.W;
            }
            double target = Clamp01(fraction) * total, sum = 0;
            for (int b = 0; b < Bins; b++)
            {
                if (sum + histogram[b] >= target)
                {
                    double inside = histogram[b] > 0 ? (target - sum) / histogram[b] : 0;
                    return min + (float)((b + inside) / scale);
                }
                sum += histogram[b];
            }
            return max;
        }

        // Power-law sizes, N(>r) ~ r^-2, from basins down to about two pixels.
        private static List<Crater> MakeCraters(GeneratedPlanet p, Recipe rc, Grid grid, ref DeterministicRandom r)
        {
            var list = new List<Crater>();
            if (rc.CraterDensity <= 0) return list;
            double min = Math.Max(1.6 * Math.PI / grid.H, 0.004), max = p.Archetype == PlanetArchetype.Asteroid ? 0.7 : 0.35;
            // Saturation coverage: geometric area of craters comparable to the sphere.
            int count = (int)Math.Min(20000, rc.CraterDensity * 0.55 / (min * min));
            double gravity = Math.Max(0.01, p.Gravity);
            for (int c = 0; c < count; c++)
            {
                double u = r.NextDouble();
                double radius = min / Math.Sqrt(1 - u * (1 - min * min / (max * max)));
                double diameter = 2 * radius * p.Radius;
                double simple = 3200 * 9.81 / gravity;
                double depth = diameter <= simple ? diameter / 5 : 294 * Math.Pow(diameter / 1000, 0.301) * 9.81 / gravity;
                depth = Math.Min(depth, Math.Min(diameter / 7, 9000 * 9.81 / gravity));
                list.Add(new Crater
                {
                    Centre = r.Direction(), Radius = (float)radius, Depth = (float)depth,
                    Freshness = (float)Clamp01(1 - rc.CraterAge * 1.3 + 0.6 * (r.NextDouble() - 0.5))
                });
            }
            // Old first, so that young craters overprint them.
            list.Sort((a, b) =>
            {
                int f = a.Freshness.CompareTo(b.Freshness);
                return f != 0 ? f : b.Radius.CompareTo(a.Radius) != 0 ? b.Radius.CompareTo(a.Radius) : a.Centre.X.CompareTo(b.Centre.X);
            });
            return list;
        }

        // Calls action(pixel index, distance in radii) for every pixel of rows [first, end) within `reach` radii.
        private static void ForCraterPixels(Grid grid, in Crater c, float reach, int first, int end, Action<int, float, Crater> action)
        {
            double outer = c.Radius * reach;
            double lat = Math.Asin(Math.Max(-1, Math.Min(1, c.Centre.Y))), lon = Math.Atan2(-c.Centre.Z, c.Centre.X);
            int j0 = (int)Math.Floor((Math.PI / 2 - lat - outer) / Math.PI * grid.H);
            int j1 = (int)Math.Ceiling((Math.PI / 2 - lat + outer) / Math.PI * grid.H);
            j0 = Math.Max(first, j0);
            j1 = Math.Min(end - 1, j1);
            for (int j = j0; j <= j1; j++)
            {
                // Longitude half-width of the circle at this latitude.
                double denominator = grid.CosLat[j] * Math.Cos(lat);
                double cosSpan = denominator < 1e-9 ? -1 : (Math.Cos(outer) - grid.SinLat[j] * c.Centre.Y) / denominator;
                if (cosSpan >= 1) continue;
                double span = cosSpan <= -1 ? Math.PI : Math.Acos(cosSpan);
                int i0 = (int)Math.Floor((lon - span + Math.PI) / (2 * Math.PI) * grid.W);
                int i1 = (int)Math.Ceiling((lon + span + Math.PI) / (2 * Math.PI) * grid.W);
                if (i1 - i0 >= grid.W) { i0 = 0; i1 = grid.W - 1; }
                for (int i = i0; i <= i1; i++)
                {
                    int wrapped = ((i % grid.W) + grid.W) % grid.W;
                    float chord = Vector3.Distance(grid.Direction(wrapped, j), c.Centre) / c.Radius;
                    if (chord < reach) action(j * grid.W + wrapped, chord, c);
                }
            }
        }

        private static void StampCraters(GeneratedPlanet p, Grid grid, float[] heights, List<Crater> craters,
            SphereNoise noise, ParallelOptions parallel)
        {
            const int Band = 32;
            double transition = 1600 * 9.81 / Math.Max(0.01, p.Gravity) / p.Radius; // complex crater radius, rad
            Parallel.For(0, (grid.H + Band - 1) / Band, parallel, band =>
            {
                int first = band * Band, end = Math.Min(grid.H, first + Band);
                Action<int, float, Crater> stamp = (k, t, c) =>
                {
                    var d = grid.Direction(k % grid.W, k / grid.W);
                    // Irregular rim.
                    t *= 1 + 0.18f * noise.Noise(d.X / c.Radius + c.Centre.X * 40, d.Y / c.Radius, d.Z / c.Radius);
                    float soft = 0.45f + 0.55f * c.Freshness;
                    float rim = c.Depth * 0.28f * soft;
                    float change;
                    if (t < 1)
                    {
                        float floor = c.Radius > transition ? Math.Max(t * t * t * t, 0.12f) : t * t;
                        change = -c.Depth * soft + (c.Depth * soft + rim) * floor;
                        if (c.Radius > transition * 2 && t < 0.2f) change += c.Depth * 0.35f * (1 - t / 0.2f); // central peak
                        // Fresh floors replace what was there, older craters only add.
                        heights[k] *= 1 - 0.35f * c.Freshness * (1 - t) * (p.OceanFraction > 0 ? 0 : 1);
                    }
                    else change = rim / (t * t * t * t);
                    heights[k] += change;
                };
                foreach (var c in craters) ForCraterPixels(grid, c, 2.2f, first, end, stamp);
            });
        }

        // Priority-flood drainage and flow accumulation on a half-resolution grid; valleys carved along big flows.
        private static void CarveRivers(GeneratedPlanet p, Recipe rc, Grid grid, float[] heights, ParallelOptions parallel)
        {
            int w = Math.Max(16, Math.Min(512, grid.W / 2)), h = w / 2;
            var coarse = new float[w * h];
            var small = new Grid(w, h);
            var noise = new SphereNoise(rc.Seed + 77);
            float zero = Quantile(heights, grid, p.OceanFraction);
            Parallel.For(0, h, parallel, j =>
            {
                for (int i = 0; i < w; i++)
                    coarse[j * w + i] = heights[Math.Min(grid.H - 1, j * grid.H / h) * grid.W + Math.Min(grid.W - 1, i * grid.W / w)]
                                        - zero + 60 * Fbm(noise, small.Direction(i, j), 30f, 3, 2f);
            });

            int n = w * h;
            var order = new int[n];
            var down = new int[n];
            var level = new float[n];
            var seen = new bool[n];
            var heapKey = new float[n];
            var heapValue = new int[n];
            int count = 0, visited = 0;

            void Push(float key, int value)
            {
                int c = count++;
                while (c > 0)
                {
                    int parent = (c - 1) / 2;
                    if (heapKey[parent] <= key) break;
                    heapKey[c] = heapKey[parent]; heapValue[c] = heapValue[parent];
                    c = parent;
                }
                heapKey[c] = key; heapValue[c] = value;
            }

            int Pop()
            {
                int result = heapValue[0];
                float key = heapKey[--count];
                int value = heapValue[count], c = 0;
                while (true)
                {
                    int child = 2 * c + 1;
                    if (child >= count) break;
                    if (child + 1 < count && heapKey[child + 1] < heapKey[child]) child++;
                    if (heapKey[child] >= key) break;
                    heapKey[c] = heapKey[child]; heapValue[c] = heapValue[child];
                    c = child;
                }
                heapKey[c] = key; heapValue[c] = value;
                return result;
            }

            for (int k = 0; k < n; k++)
            {
                if (coarse[k] > 0) continue;
                seen[k] = true; down[k] = -1; level[k] = coarse[k];
                Push(coarse[k], k);
            }
            while (count > 0)
            {
                int k = Pop();
                order[visited++] = k;
                int i = k % w, j = k / w;
                for (int dj = -1; dj <= 1; dj++)
                    for (int di = -1; di <= 1; di++)
                    {
                        int jj = j + dj;
                        if ((di == 0 && dj == 0) || jj < 0 || jj >= h) continue;
                        int next = jj * w + (i + di + w) % w;
                        if (seen[next]) continue;
                        seen[next] = true;
                        down[next] = k;
                        level[next] = Math.Max(coarse[next], level[k] + 0.01f);
                        Push(level[next], next);
                    }
            }

            var flow = new float[n];
            for (int s = visited - 1; s >= 0; s--)
            {
                int k = order[s], j = k / w;
                // Rain follows the circulation belts.
                double a = Math.Abs(Math.Asin(small.SinLat[j]));
                double rain = 0.25 + Math.Exp(-a * a / 0.08) + Math.Exp(-(a - 0.95) * (a - 0.95) / 0.06);
                flow[k] += (float)rain * small.CosLat[j];
                if (down[k] >= 0) flow[down[k]] += flow[k];
            }

            float threshold = n / 2600f;
            var strength = new float[n];
            for (int k = 0; k < n; k++)
                if (coarse[k] > 0 && flow[k] > threshold)
                    strength[k] = Math.Min(1, 0.35f + 0.3f * (float)Math.Log(flow[k] / threshold));

            var rivers = new float[grid.W * grid.H];
            float depth = (float)(rc.Erosion * 260);
            Parallel.For(0, grid.H, parallel, j =>
            {
                for (int i = 0; i < grid.W; i++)
                {
                    // Meander: look the channel up at a warped position.
                    int k = j * grid.W + i;
                    if (heights[k] <= zero) continue;
                    var d = grid.Direction(i, j);
                    var q = Warp(noise, d, 1.6f / h, 45f);
                    float lat = (float)Math.Asin(Math.Max(-1, Math.Min(1, q.Y / q.Length()))), lon = (float)Math.Atan2(-q.Z, q.X);
                    float fx = (float)((lon + Math.PI) / (2 * Math.PI) * w - 0.5), fy = (float)((Math.PI / 2 - lat) / Math.PI * h - 0.5);
                    int x0 = (int)Math.Floor(fx), y0 = (int)Math.Floor(fy);
                    float tx = fx - x0, ty = fy - y0, value = 0;
                    for (int c = 0; c < 4; c++)
                    {
                        int x = ((x0 + (c & 1)) % w + w) % w, y = Math.Max(0, Math.Min(h - 1, y0 + (c >> 1)));
                        value += strength[y * w + x] * ((c & 1) != 0 ? tx : 1 - tx) * ((c >> 1) != 0 ? ty : 1 - ty);
                    }
                    rivers[k] = SmoothStep(0.18f, 0.5f, value);
                    float carve = depth * Math.Min(1, value * 1.6f);
                    heights[k] = Math.Max(zero + 1, heights[k] - carve);
                }
            });
            p.RiverMask = rivers;
        }
    }

    public sealed partial class GeneratedPlanet
    {
        internal float[]? RiverMask, ShapeBase;
    }
}
