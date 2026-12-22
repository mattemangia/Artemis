using System;
using System.Numerics;
using System.Threading.Tasks;

namespace Artemis.Planetary.Surface
{
    public static partial class PlanetGenerator
    {
        private readonly struct Color
        {
            public readonly float R, G, B;
            public Color(float r, float g, float b) { R = r; G = g; B = b; }
            public static Color Rgb(int hex) => new Color(((hex >> 16) & 255) / 255f, ((hex >> 8) & 255) / 255f, (hex & 255) / 255f);
            public static Color operator *(Color c, float s) => new Color(c.R * s, c.G * s, c.B * s);
            public static Color Lerp(Color a, Color b, float t)
            {
                t = t < 0 ? 0 : t > 1 ? 1 : t;
                return new Color(a.R + (b.R - a.R) * t, a.G + (b.G - a.G) * t, a.B + (b.B - a.B) * t);
            }
            public void Write(byte[] target, int pixel)
            {
                target[4 * pixel] = Byte(R);
                target[4 * pixel + 1] = Byte(G);
                target[4 * pixel + 2] = Byte(B);
                target[4 * pixel + 3] = 255;
            }
            private static byte Byte(float v) => (byte)(v <= 0 ? 0 : v >= 1 ? 255 : (int)(v * 255 + 0.5f));
        }

        private static Color C(int hex) => Color.Rgb(hex);

        private static Color Ramp(Color a, Color b, Color c, float t) => t < 0.5f ? Color.Lerp(a, b, t * 2) : Color.Lerp(b, c, t * 2 - 1);

        // Low, middle, high and accent colours of dry families, four palettes each.
        private static Color[] Palette(PlanetArchetype a, int index)
        {
            int[][] set = a switch
            {
                PlanetArchetype.Desert => new[] { new[] { 0x8a4a2a, 0xc07a45, 0xdfae77, 0x6a3424 }, new[] { 0x9c7a48, 0xcfae72, 0xe8d3a0, 0x6e5436 }, new[] { 0x6e3a30, 0xa0584a, 0xc79a86, 0x3f2a2a }, new[] { 0x7a6450, 0xa98e6e, 0xcdb9a0, 0x4a3c34 } },
                PlanetArchetype.Barren or PlanetArchetype.Asteroid => new[] { new[] { 0x46464a, 0x86837e, 0xbab6ae, 0x343438 }, new[] { 0x584e44, 0x8c7c6a, 0xb8aa96, 0x3a322c }, new[] { 0x55575c, 0x83868c, 0xaeb2b8, 0x35373d }, new[] { 0x4c4540, 0x77706a, 0xa29a94, 0x2e2a28 } },
                PlanetArchetype.Ice => new[] { new[] { 0x9fb4c8, 0xd7e3ec, 0xf6f9fc, 0x8a5a48 }, new[] { 0x7fa6c4, 0xc4dbe8, 0xeef6fa, 0x3d6a92 }, new[] { 0xb8a890, 0xdcd2c2, 0xf4efe6, 0x8c4a34 }, new[] { 0x8c9aa8, 0xc2ccd4, 0xeceff2, 0x56606c } },
                PlanetArchetype.Toxic => new[] { new[] { 0x6a3f16, 0xb4772a, 0xe0b45a, 0x3c2410 }, new[] { 0x5e5418, 0x9c8c2c, 0xcfc268, 0x343008 }, new[] { 0x70301c, 0xb0582c, 0xd8985c, 0x40180c }, new[] { 0x5a4a34, 0x96805a, 0xc4b08a, 0x2c2418 } },
                PlanetArchetype.Carbon => new[] { new[] { 0x121214, 0x2a2a2e, 0x55565c, 0xbfd8e8 }, new[] { 0x17120e, 0x33291f, 0x5c4c3a, 0xd8c8a0 }, new[] { 0x0e1214, 0x222c30, 0x45565c, 0xa8e0e0 }, new[] { 0x161016, 0x302434, 0x54465a, 0xd0c0f0 } },
                PlanetArchetype.Iron => new[] { new[] { 0x4a4644, 0x7c746e, 0xa8a09a, 0x8a4a30 }, new[] { 0x3e4246, 0x6a7076, 0x9aa0a6, 0x6e5a48 }, new[] { 0x52382c, 0x86604a, 0xb08c74, 0x3a3432 }, new[] { 0x44403a, 0x706a60, 0x9c9488, 0x7a3a28 } },
                _ => new[] { new[] { 0x141010, 0x2e2420, 0x4c3c34, 0xff6a10 }, new[] { 0x120e10, 0x2a2024, 0x463a40, 0xff8a18 }, new[] { 0x161210, 0x362a22, 0x58463a, 0xff5008 }, new[] { 0x0e0e10, 0x242428, 0x40404a, 0xffa030 } }
            };
            var p = set[index];
            return new[] { C(p[0]), C(p[1]), C(p[2]), C(p[3]) };
        }

        private static void PaintSurface(GeneratedPlanet p, Recipe rc, ParallelOptions parallel)
        {
            int w = p.Width, h = p.Height;
            var grid = new Grid(w, h);
            var noise = new SphereNoise(rc.Seed + 1000);
            var albedo = new byte[w * h * 4];
            var roughness = rc.Roughnesses ? new byte[w * h] : null;
            var emission = rc.Emission ? new byte[w * h * 4] : null;
            var heights = p.Heights;
            var a = p.Archetype;
            var pal = Palette(a, rc.Palette);
            bool living = a == PlanetArchetype.EarthLike || a == PlanetArchetype.Ocean || a == PlanetArchetype.SuperEarth ||
                          a == PlanetArchetype.Tundra;
            float max = 1;
            foreach (var v in heights) max = Math.Max(max, Math.Abs(v));

            // Vegetation exists only with oxygen, air and a mild climate.
            bool life = living && p.Atmosphere.O2 > 0.05 && p.SurfacePressure > 2e4 && p.SurfaceTemperature > 250 && p.SurfaceTemperature < 320;
            float mean = (float)p.SurfaceTemperature;

            bool dryFamily = !living;
            var moistureWarp = living ? new WarpField(noise, grid, 2.5f, parallel) : null;
            var fieldWarp = dryFamily ? new WarpField(noise, grid, a == PlanetArchetype.Ice ? 2.2f : a == PlanetArchetype.Toxic || a == PlanetArchetype.Barren || a == PlanetArchetype.Iron ? 2f : 3f, parallel) : null;
            float relief = p.SurfacePressure > 0 ? 6 : 14, limit = p.SurfacePressure > 0 ? 0.16f : 0.3f;

            Parallel.For(0, h, parallel, j =>
            {
                float sinLat = grid.SinLat[j], absLat = Math.Abs((float)Math.Asin(sinLat)) * 57.29578f;
                for (int i = 0; i < w; i++)
                {
                    int k = j * w + i;
                    var d = grid.Direction(i, j);
                    float z = heights[k];
                    float detail = Fbm(noise, d, 9f, 5, 4f, 0.6f);
                    float broad = Fbm(noise, d, 2.3f, 4, 19f);
                    // Slope towards the light gives a touch of relief shading.
                    int east = j * w + (i + 1) % w;
                    float zx = heights[east] - z;
                    if (p.ShapeBase != null) zx -= p.ShapeBase[east] - p.ShapeBase[k];
                    float slope = zx / (float)(p.Radius * 2 * Math.PI / w * Math.Max(0.15f, grid.CosLat[j]));
                    float shade = 1 + Math.Max(-limit, Math.Min(limit, slope * relief));
                    Color colour;
                    float rough = 0.85f;

                    if (living)
                    {
                        // Temperature from latitude and altitude; moisture from circulation belts and noise.
                        float t = mean + 12 - 36 * sinLat * sinLat - 0.0062f * Math.Max(0, z) + 4 * broad;
                        float wet = 0.52f + 1.05f * Fbm(noise, moistureWarp!.At(i, j, d, 0.3f), 3f, 5, 55f)
                                    + 0.35f * (float)Math.Exp(-absLat * absLat / 140) - 0.33f * (float)Math.Exp(-(absLat - 25) * (absLat - 25) / 90)
                                    + 0.15f * (float)Math.Exp(-(absLat - 52) * (absLat - 52) / 200);
                        if (z <= 0 && rc.Ocean)
                        {
                            float depth = -z;
                            colour = Ramp(C(0x2e7f98), C(0x164a7a), C(0x0a2248), SmoothStep(0, 1, depth / 4200));
                            colour = Color.Lerp(colour, C(0x3fa3a8), (1 - SmoothStep(0, 140, depth)) * SmoothStep(290, 300, t));
                            colour = colour * (1 + 0.05f * broad);
                            rough = 0.08f;
                            // Sea ice.
                            if (t + 3 * detail < 265) colour = Color.Lerp(C(0xc8d8e4), C(0xeef4f8), detail * 2 + 0.5f);
                        }
                        else
                        {
                            float dry = SmoothStep(0.25f, 0.5f, wet);
                            Color warm = Color.Lerp(C(0xcdb27c), Color.Lerp(C(0x86904a), C(0x1f4a1e), SmoothStep(0.55f, 0.85f, wet)), dry);
                            Color temperate = Color.Lerp(C(0xa89a72), Color.Lerp(C(0x6e8040), C(0x2c4a2a), SmoothStep(0.5f, 0.8f, wet)), dry);
                            Color cold = Color.Lerp(C(0x8c8472), C(0x3c5240), SmoothStep(0.35f, 0.7f, wet));
                            colour = Color.Lerp(temperate, warm, SmoothStep(286, 297, t));
                            colour = Color.Lerp(cold, colour, SmoothStep(272, 285, t));
                            if (!life) colour = Color.Lerp(C(0x7a5c46), C(0xb89a74), wet);
                            colour = Color.Lerp(colour, C(0x9a9284), (1 - SmoothStep(262, 274, t)) * 0.8f); // tundra
                            // Bare rock on high ground.
                            colour = Color.Lerp(colour, Color.Lerp(C(0x6e5e50), C(0x8e8880), detail + 0.5f), SmoothStep(1800, 4200, z + 900 * detail));
                            if (z < 25 && rc.Ocean) colour = Color.Lerp(C(0xc8b88a), colour, z / 25);
                            float snow = 1 - SmoothStep(259, 268, t + 9 * detail);
                            colour = Color.Lerp(colour, C(0xf2f5f8), snow);
                            colour = colour * ((1 + 0.22f * detail) * shade);
                            if (p.RiverMask != null && snow < 0.5f) colour = Color.Lerp(colour, C(0x1d4f7a), p.RiverMask[k] * 0.9f);
                        }
                    }
                    else
                    {
                        float height01 = 0.5f + 0.5f * Math.Max(-1, Math.Min(1, p.ShapeBase != null
                            ? (z - p.ShapeBase[k]) / (float)(p.Radius * 0.07) : z / (max * 0.55f)));
                        float tone = height01 + 0.55f * broad + 0.35f * detail;
                        colour = Ramp(pal[0], pal[1], pal[2], tone);
                        switch (a)
                        {
                            case PlanetArchetype.Desert:
                            {
                                // Dark bedrock provinces, dune seas and layered canyon walls.
                                var q = fieldWarp!.At(i, j, d, 0.25f);
                                float province = SmoothStep(0.05f, 0.22f, Fbm(noise, q, 2.8f, 5, 71f, 0.55f));
                                colour = Color.Lerp(colour, pal[3], province * 0.75f);
                                float dunes = (float)Math.Sin((q.Y + 0.4f * q.X) * 260) * SmoothStep(0.05f, 0.2f, -Fbm(noise, d, 3.5f, 3, 3f));
                                float strata = (float)Math.Sin(z * 0.012f) * Math.Min(1, Math.Abs(slope) * 30);
                                colour = colour * (1 + 0.04f * dunes + 0.08f * strata);
                                float channel = Ridge(noise, q, 6f, 4, 90f);
                                colour = Color.Lerp(colour, pal[0], SmoothStep(0.78f, 0.95f, channel) * 0.5f);
                                break;
                            }
                            case PlanetArchetype.Barren:
                            case PlanetArchetype.Asteroid:
                            {
                                // Maria: dark flood basalt filling low ground.
                                if (a == PlanetArchetype.Barren)
                                {
                                    float mare = SmoothStep(0.0f, 0.12f, Fbm(noise, fieldWarp!.At(i, j, d, 0.3f), 1.6f, 5, 8f)) * (1 - SmoothStep(0.45f, 0.62f, height01));
                                    colour = Color.Lerp(colour, pal[3], mare * 0.8f);
                                }
                                break;
                            }
                            case PlanetArchetype.Ice:
                            {
                                var q = fieldWarp!.At(i, j, d, 0.3f);
                                float crack = Math.Max(1 - SmoothStep(0, 0.035f, Math.Abs(Fbm(noise, q, 3.2f, 4, 13f))),
                                                       0.8f * (1 - SmoothStep(0, 0.03f, Math.Abs(Fbm(noise, q, 7f, 3, 47f)))));
                                float stain = SmoothStep(0.05f, 0.3f, Fbm(noise, q, 2f, 4, 99f));
                                colour = Color.Lerp(colour, pal[3], stain * 0.35f);
                                colour = Color.Lerp(colour, pal[3], crack * 0.75f);
                                rough = 0.3f;
                                break;
                            }
                            case PlanetArchetype.Toxic:
                            {
                                float flows = SmoothStep(-0.05f, 0.2f, Fbm(noise, fieldWarp!.At(i, j, d, 0.5f), 3f, 5, 61f, 0.55f));
                                colour = Color.Lerp(colour, pal[3], flows * 0.55f);
                                break;
                            }
                            case PlanetArchetype.Carbon:
                            {
                                float gem = SmoothStep(0.72f, 0.95f, Ridge(noise, d, 9f, 4, 6f));
                                colour = Color.Lerp(colour, pal[3], gem * 0.55f);
                                if (z <= 0 && rc.Ocean) { colour = C(0x060504); rough = 0.05f; }
                                else rough = 0.6f - 0.4f * gem;
                                break;
                            }
                            case PlanetArchetype.Iron:
                            {
                                colour = Color.Lerp(colour, pal[3], SmoothStep(0.0f, 0.25f, Fbm(noise, fieldWarp!.At(i, j, d, 0.3f), 2.6f, 5, 28f)) * 0.6f);
                                float scarp = SmoothStep(0.8f, 0.95f, Ridge(noise, d, 4f, 4, 44f));
                                colour = colour * (1 + 0.25f * scarp);
                                rough = 0.45f;
                                break;
                            }
                            case PlanetArchetype.Lava:
                            {
                                var q = fieldWarp!.At(i, j, d, 0.25f);
                                float crust = Fbm(noise, q, 6f, 4, 15f);
                                float crack = 1 - SmoothStep(0, 0.045f, Math.Abs(Fbm(noise, q, 4.5f, 4, 33f)));
                                float sea = rc.Ocean ? 1 - SmoothStep(-120, 40, z) : 0;
                                float heat = Math.Max(crack * (0.45f + 0.55f * SmoothStep(-0.1f, 0.2f, broad)),
                                                      sea * (0.75f + 0.8f * crust));
                                heat = heat < 0 ? 0 : heat > 1 ? 1 : heat;
                                var glow = Ramp(C(0x7a1400), pal[3], C(0xffd860), heat);
                                colour = Color.Lerp(colour, glow, SmoothStep(0.08f, 0.55f, heat));
                                if (emission != null) (glow * SmoothStep(0.1f, 0.7f, heat)).Write(emission, k);
                                rough = sea > 0.5f ? 0.3f : 0.9f;
                                break;
                            }
                        }
                        if (a != PlanetArchetype.Lava && !(a == PlanetArchetype.Carbon && z <= 0))
                            colour = colour * ((1 + 0.2f * detail) * shade);
                    }

                    // Polar caps of volatile ice.
                    if (rc.PolarCaps > 0 && a != PlanetArchetype.Ice)
                    {
                        float edge = (float)(1 - rc.PolarCaps * (living ? 0.62 : 0.35));
                        float cap = SmoothStep(edge - 0.02f, edge + 0.03f, Math.Abs(sinLat) + 0.12f * broad + 0.05f * detail);
                        if (cap > 0) colour = Color.Lerp(colour, C(0xeef3f7) * (1 + 0.08f * detail), cap);
                    }
                    colour.Write(albedo, k);
                    if (roughness != null) roughness[k] = (byte)(rough * 255);
                    if (emission != null && a != PlanetArchetype.Lava) emission[4 * k + 3] = 255;
                }
            });

            PaintCraterRays(p, rc, grid, noise, albedo, parallel);
            if (emission != null && life) PaintCityLights(p, rc, grid, noise, emission, parallel);
            p.Albedo = albedo;
            p.Roughness = roughness;
            p.Emission = emission;
            p.RiverMask = null;
            p.ShapeBase = null;
        }

        // Young craters on airless or thin-air bodies keep bright ejecta rays.
        private static void PaintCraterRays(GeneratedPlanet p, Recipe rc, Grid grid, SphereNoise noise, byte[] albedo, ParallelOptions parallel)
        {
            if (p.SurfacePressure > 2000 || rc.CraterDensity <= 0.02 || p.Archetype == PlanetArchetype.Asteroid) return;
            var r = new DeterministicRandom(rc.Seed * 7411L + 5);
            int count = (int)Math.Round((1 - rc.CraterAge) * 18 * Math.Min(1, rc.CraterDensity)) + 2;
            var rays = new Crater[count];
            for (int i = 0; i < count; i++)
                rays[i] = new Crater { Centre = r.Direction(), Radius = (float)r.LogRange(0.008, 0.035) };

            const int Band = 32;
            Parallel.For(0, (grid.H + Band - 1) / Band, parallel, band =>
            {
                Action<int, float, Crater> paint = (k, t, c) =>
                {
                    var d = grid.Direction(k % grid.W, k / grid.W);
                    var u = Vector3.Normalize(Vector3.Cross(c.Centre, Math.Abs(c.Centre.Y) < 0.9f ? Vector3.UnitY : Vector3.UnitX));
                    var v = Vector3.Cross(c.Centre, u);
                    var side = Vector3.Normalize(u * Vector3.Dot(d, u) + v * Vector3.Dot(d, v));
                    float streak = SmoothStep(0.05f, 0.45f, noise.Noise(side.X * 7 + c.Centre.X * 31, side.Y * 7, side.Z * 7));
                    float amount = t < 1.15f ? 0.45f : streak * 0.55f * (float)Math.Pow(1 - t / 14, 2) + 0.2f * Math.Max(0, 1 - t / 3);
                    for (int channel = 0; channel < 3; channel++)
                    {
                        int at = 4 * k + channel;
                        albedo[at] = (byte)(albedo[at] + (235 - albedo[at]) * amount);
                    }
                };
                int first = band * Band, end = Math.Min(grid.H, first + Band);
                foreach (var c in rays) ForCraterPixels(grid, c, 14f, first, end, paint);
            });
        }

        // Settlements gather on temperate coasts and lowlands.
        private static void PaintCityLights(GeneratedPlanet p, Recipe rc, Grid grid, SphereNoise noise, byte[] emission, ParallelOptions parallel)
        {
            Parallel.For(0, grid.H, parallel, j =>
            {
                for (int i = 0; i < grid.W; i++)
                {
                    int k = j * grid.W + i;
                    float z = p.Heights[k];
                    if (z <= 0 || z > 900 || Math.Abs(grid.SinLat[j]) > 0.85f) continue;
                    var d = grid.Direction(i, j);
                    float region = SmoothStep(0.02f, 0.25f, Fbm(noise, d, 4f, 4, 111f));
                    float town = SmoothStep(0.28f, 0.55f, noise.Fractal(d.X * 70, d.Y * 70, d.Z * 70, 3));
                    float light = region * town * (1 - z / 900);
                    if (light > 0) (C(0xffc870) * light).Write(emission, k);
                }
            });
        }

        // Zonal jets, turbulent belt edges and anticyclonic ovals.
        private static void PaintGiant(GeneratedPlanet p, Recipe rc, ParallelOptions parallel)
        {
            int w = p.Width, h = p.Height;
            var grid = new Grid(w, h);
            var noise = new SphereNoise(rc.Seed + 2000);
            var random = new DeterministicRandom(rc.Seed * 3571L + 1);
            p.Heights = new float[w * h];
            var albedo = new byte[w * h * 4];
            var roughness = rc.Roughnesses ? new byte[w * h] : null;
            var emission = rc.Emission ? new byte[w * h * 4] : null;

            int[][] set = p.Archetype == PlanetArchetype.GasGiant
                ? new[] { new[] { 0xe9dcc3, 0xc89b6c, 0x8c5a3c, 0xb5523a }, new[] { 0xeadfb8, 0xd2b478, 0xa88a58, 0xf0e8d0 }, new[] { 0xd8d0d8, 0x9a7a9c, 0x5c4470, 0xe8b0a0 }, new[] { 0xd9c6b0, 0xa86848, 0x6c3428, 0xf2e2c8 } }
                : p.Archetype == PlanetArchetype.IceGiant
                    ? new[] { new[] { 0xa8dce0, 0x8cc8d4, 0x70b0c4, 0xe8f8fa }, new[] { 0x5c8ce0, 0x3c68c8, 0x2c4ca4, 0x1c2c6c }, new[] { 0x8cd4c0, 0x70bcb0, 0x589c9c, 0xe0f4ec }, new[] { 0x8ca8e0, 0x6c84cc, 0x5464ac, 0xd8e0f8 } }
                    : new[] { new[] { 0xb8d0d4, 0x94b4c0, 0x7898ac, 0xe0ecf0 }, new[] { 0xd4c4ac, 0xb4a088, 0x948070, 0xeee4d4 }, new[] { 0x9cc4b4, 0x7ca498, 0x60847c, 0xd0e8e0 }, new[] { 0xc4b4cc, 0xa090ac, 0x80708c, 0xe8e0ec } };
            var pal = new[] { C(set[rc.Palette][0]), C(set[rc.Palette][1]), C(set[rc.Palette][2]), C(set[rc.Palette][3]) };
            float contrast = p.Archetype == PlanetArchetype.GasGiant ? 1f : p.Archetype == PlanetArchetype.IceGiant ? 0.3f : 0.4f;

            // Band tones along latitude.
            int bands = Math.Max(2, Math.Min(64, rc.Bands));
            var tones = new float[bands + 1];
            for (int b = 0; b <= bands; b++)
                tones[b] = (float)Clamp01((b % 2 == 0 ? 0.18 : 0.62) + random.Range(-0.18, 0.38));

            var storms = new (Vector3 centre, float radius, float spin, int colour)[Math.Max(0, Math.Min(32, rc.Storms))];
            for (int s = 0; s < storms.Length; s++)
            {
                double lat = random.Range(-0.9, 0.9), lon = random.Range(-Math.PI, Math.PI);
                float size = (float)(s == 0 ? random.Range(0.1, 0.19) : random.LogRange(0.018, 0.06));
                storms[s] = (PlanetSurface.DirectionFromLatLon(lat, lon), size, (float)random.Range(3, 7) * (random.NextDouble() < 0.5 ? -1 : 1),
                    random.NextDouble() < 0.55 ? 3 : 0);
            }

            Parallel.For(0, h, parallel, j =>
            {
                for (int i = 0; i < w; i++)
                {
                    int k = j * w + i;
                    var d = grid.Direction(i, j);
                    // Storm vortices twist the coordinates the bands are sampled with.
                    var q = d;
                    float inside = 0, edge = 0;
                    int stormColour = 0;
                    for (int s = 0; s < storms.Length; s++)
                    {
                        var st = storms[s];
                        var offset = q - st.centre;
                        // Ovals are wider in longitude than in latitude.
                        float t = (float)Math.Sqrt(offset.X * offset.X + offset.Z * offset.Z + offset.Y * offset.Y * 3.2f) / (st.radius * 1.3f);
                        if (t >= 2.2f) continue;
                        float angle = st.spin * (float)Math.Exp(-t * t);
                        float cos = (float)Math.Cos(angle), sin = (float)Math.Sin(angle);
                        q = st.centre + offset * cos + Vector3.Cross(st.centre, offset) * sin + st.centre * Vector3.Dot(st.centre, offset) * (1 - cos);
                        float core = 1 - SmoothStep(0.55f, 1f, t);
                        if (core > inside) { inside = core; stormColour = st.colour; }
                        edge = Math.Max(edge, (float)Math.Exp(-(t - 1.1f) * (t - 1.1f) * 18));
                    }

                    // Turbulence stretched along the jets: much finer in latitude than in longitude.
                    var stretched = new Vector3(q.X, q.Y * 3.5f, q.Z);
                    float turbulence = Fbm(noise, stretched, 3f, 5, 6f, 0.55f);
                    var warped = stretched + new Vector3(turbulence, Fbm(noise, stretched, 4f, 4, 21f), -turbulence) * 0.35f;
                    float fine = Fbm(noise, warped, 6f, 5, 40f, 0.6f);

                    float latitude = (float)(Math.Asin(Math.Max(-1, Math.Min(1, q.Y / q.Length()))) / Math.PI + 0.5);
                    float x = latitude * bands + (0.55f * turbulence + 0.35f * fine) * (p.Archetype == PlanetArchetype.GasGiant ? 1f : 0.4f);
                    x = x < 0 ? 0 : x > bands - 0.001f ? bands - 0.001f : x;
                    int band = (int)x;
                    float tone = tones[band] + (tones[band + 1] - tones[band]) * SmoothStep(0.3f, 0.7f, x - band);
                    tone = 0.5f + (tone - 0.5f) * contrast + 0.5f * fine * contrast;
                    var colour = Ramp(pal[0], pal[1], pal[2], tone);

                    if (inside > 0)
                        colour = Color.Lerp(colour, stormColour == 3 ? pal[3] : pal[0], inside * (0.75f + 0.5f * fine) * (contrast < 0.5f ? 0.7f : 1));
                    if (edge > 0) colour = Color.Lerp(colour, pal[0], edge * 0.35f * contrast);
                    // Darker, hazy poles.
                    float polar = SmoothStep(0.72f, 0.97f, Math.Abs(grid.SinLat[j]));
                    colour = Color.Lerp(colour, pal[2] * 0.75f, polar * 0.6f);
                    colour.Write(albedo, k);
                    if (roughness != null) roughness[k] = 230;
                    if (emission != null) emission[4 * k + 3] = 255;
                }
            });
            p.Albedo = albedo;
            p.Roughness = roughness;
            p.Emission = emission;
        }
    }
}
