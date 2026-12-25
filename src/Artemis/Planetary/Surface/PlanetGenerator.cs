// Procedural terrain evolved from SimPlanet (MIT): PlanetMap.GenerateTerrain and PerlinNoise.
using System;
using System.Text;
using System.Threading;
using System.Threading.Tasks;

namespace Artemis.Planetary.Surface
{
    /// <summary>
    /// Builds random planets: physical parameters, height, colour and optional maps. Deterministic for a given seed
    /// and options whatever the thread count.
    /// </summary>
    public static partial class PlanetGenerator
    {
        private const double EarthMass = 5.972e24, EarthRadius = 6.371e6, JupiterMass = 1.898e27, JupiterRadius = 6.9911e7;

        /// <summary>Builds a planet.</summary>
        public static GeneratedPlanet Generate(PlanetGenerationOptions options, CancellationToken cancellation = default)
        {
            if (options == null) throw new ArgumentNullException(nameof(options));
            var o = options;
            int width = Math.Max(16, Math.Min(2048, o.Width)), height = Math.Max(8, Math.Min(1024, o.Height));
            var planet = Resolve(o, width, height, out var recipe);
            var parallel = new ParallelOptions
            {
                CancellationToken = cancellation,
                MaxDegreeOfParallelism = o.MaxThreads > 0 ? o.MaxThreads : global::System.Environment.ProcessorCount
            };
            cancellation.ThrowIfCancellationRequested();
            if (planet.IsGiant) PaintGiant(planet, recipe, parallel);
            else
            {
                BuildTerrain(planet, recipe, parallel);
                PaintSurface(planet, recipe, parallel);
            }
            return planet;
        }

        /// <summary>Builds a planet on the thread pool; cancel to abandon it.</summary>
        public static Task<GeneratedPlanet> GenerateAsync(PlanetGenerationOptions options, CancellationToken cancellation = default)
        {
            var copy = options.Clone();
            return Task.Run(() => Generate(copy, cancellation), cancellation);
        }

        /// <summary>A plausible planet type for a distance from a star (luminosity in Suns, distance in AU).</summary>
        public static PlanetGenerationOptions RandomFor(double starLuminosity, double orbitDistanceAu, int seed)
        {
            double irradiance = 1361 * Math.Max(1e-6, starLuminosity) / Math.Pow(Math.Max(0.005, orbitDistanceAu), 2);
            var random = new DeterministicRandom(seed * 31L + 7);
            return new PlanetGenerationOptions { Seed = seed, Irradiance = irradiance, Archetype = Pick(irradiance, ref random) };
        }

        private static PlanetArchetype Pick(double s, ref DeterministicRandom r)
        {
            double u = r.NextDouble();
            PlanetArchetype Choose(params (PlanetArchetype a, double w)[] table)
            {
                double total = 0;
                foreach (var t in table) total += t.w;
                double x = u * total;
                foreach (var t in table) { x -= t.w; if (x <= 0) return t.a; }
                return table[table.Length - 1].a;
            }
            if (s > 40000) return Choose((PlanetArchetype.Lava, 5), (PlanetArchetype.Iron, 2), (PlanetArchetype.Barren, 1), (PlanetArchetype.GasGiant, 0.6));
            if (s > 4000) return Choose((PlanetArchetype.Barren, 3), (PlanetArchetype.Toxic, 3), (PlanetArchetype.Iron, 1), (PlanetArchetype.Desert, 1), (PlanetArchetype.Carbon, 0.5));
            if (s > 1900) return Choose((PlanetArchetype.Toxic, 3), (PlanetArchetype.Desert, 3), (PlanetArchetype.Barren, 1), (PlanetArchetype.SuperEarth, 1));
            if (s > 700) return Choose((PlanetArchetype.EarthLike, 4), (PlanetArchetype.Ocean, 1.5), (PlanetArchetype.Desert, 1.5), (PlanetArchetype.SuperEarth, 1), (PlanetArchetype.Barren, 0.5));
            if (s > 300) return Choose((PlanetArchetype.Tundra, 3), (PlanetArchetype.Desert, 3), (PlanetArchetype.Barren, 1), (PlanetArchetype.MiniNeptune, 1), (PlanetArchetype.EarthLike, 0.5));
            if (s > 80) return Choose((PlanetArchetype.Ice, 2), (PlanetArchetype.GasGiant, 3), (PlanetArchetype.MiniNeptune, 1), (PlanetArchetype.Barren, 1), (PlanetArchetype.Carbon, 0.3));
            return Choose((PlanetArchetype.GasGiant, 3), (PlanetArchetype.IceGiant, 3), (PlanetArchetype.Ice, 3), (PlanetArchetype.Asteroid, 0.5));
        }

        // Everything the painters need beyond the public planet data.
        private sealed class Recipe
        {
            public int Seed, Continents, Plates, Hotspots, Palette, Bands, Storms;
            public double ContinentSize, Roughness, CraterDensity, CraterAge, Erosion, PolarCaps, ReliefScale;
            public bool Rivers, Ocean, Roughnesses, Emission;
        }

        private static GeneratedPlanet Resolve(PlanetGenerationOptions o, int width, int height, out Recipe recipe)
        {
            var r = new DeterministicRandom(o.Seed);
            var a = o.Archetype;
            double s = Math.Max(0, Math.Min(1e9, o.Irradiance));
            if (a == PlanetArchetype.Random) a = Pick(s, ref r);

            var p = new GeneratedPlanet { Seed = o.Seed, Archetype = a, Width = width, Height = height, Irradiance = s, Name = MakeName(o.Seed) };

            double Draw(double lo, double hi) => r.Range(lo, hi);
            // Mass in Earth masses, iron, water and gas fractions per family.
            double mass, iron = Draw(0.25, 0.38), water = 0, gas = 0;
            switch (a)
            {
                case PlanetArchetype.EarthLike: mass = Draw(0.6, 1.6); water = Draw(1e-4, 4e-4); break;
                case PlanetArchetype.Ocean: mass = Draw(0.8, 3); water = Draw(0.002, 0.05); break;
                case PlanetArchetype.Desert: mass = r.LogRange(0.08, 1.5); water = Draw(0, 2e-5); break;
                case PlanetArchetype.Ice: mass = r.LogRange(0.005, 1); water = Draw(0.2, 0.55); iron = Draw(0.05, 0.2); break;
                case PlanetArchetype.Lava: mass = r.LogRange(0.4, 5); break;
                case PlanetArchetype.Barren: mass = r.LogRange(0.003, 0.15); iron = Draw(0.05, 0.35); break;
                case PlanetArchetype.Toxic: mass = Draw(0.5, 1.5); break;
                case PlanetArchetype.Tundra: mass = Draw(0.3, 1.8); water = Draw(5e-5, 2e-4); break;
                case PlanetArchetype.Carbon: mass = r.LogRange(0.2, 4); iron = Draw(0.15, 0.3); break;
                case PlanetArchetype.Iron: mass = r.LogRange(0.05, 1); iron = Draw(0.65, 0.9); break;
                case PlanetArchetype.SuperEarth: mass = Draw(2.5, 9); water = Draw(1e-4, 1e-3); break;
                case PlanetArchetype.MiniNeptune: mass = Draw(3, 10); gas = Draw(0.01, 0.08); water = Draw(0.1, 0.4); break;
                case PlanetArchetype.GasGiant: mass = r.LogRange(60, 1500); gas = Draw(0.8, 0.95); iron = 0.02; break;
                case PlanetArchetype.IceGiant: mass = Draw(10, 30); gas = Draw(0.1, 0.2); water = Draw(0.55, 0.7); iron = 0.05; break;
                default: mass = r.LogRange(1e-10, 3e-5); iron = Draw(0.05, 0.4); break;
            }
            if (o.Mass is double m && m > 0) mass = Math.Min(m / EarthMass, 1e4);
            iron = Clamp01(o.IronFraction ?? iron);
            water = Clamp01(o.WaterFraction ?? water);
            gas = Clamp01(o.GasFraction ?? gas);

            // Mass-radius relations by composition (rock/iron and water after Zeng et al.).
            double radius;
            if (a == PlanetArchetype.GasGiant)
            {
                double mj = mass * EarthMass / JupiterMass;
                radius = JupiterRadius * (mj < 1 ? Math.Pow(mj, 0.15) : Math.Pow(mj, -0.04));
            }
            else if (a == PlanetArchetype.IceGiant) radius = EarthRadius * 4 * Math.Pow(mass / 14.5, 0.4);
            else if (a == PlanetArchetype.Asteroid) radius = Math.Pow(3 * mass * EarthMass / (4 * Math.PI * (1800 + 3500 * iron)), 1.0 / 3);
            else
            {
                double rocky = (1.07 - 0.21 * iron) * Math.Pow(mass, mass < 0.1 ? 1.0 / 3.1 : 1.0 / 3.7);
                if (mass < 0.1) rocky *= Math.Pow(0.1, 1.0 / 3.7 - 1.0 / 3.1);
                radius = EarthRadius * rocky * (1 + 0.55 * water - 0.14 * water * water);
                if (a == PlanetArchetype.MiniNeptune) radius *= 1 + 3.2 * Math.Sqrt(gas);
            }
            p.Mass = mass * EarthMass;
            p.Radius = radius;
            p.Gravity = PlanetPhysics.Gravitational * p.Mass / (radius * radius);
            p.EscapeVelocity = Math.Sqrt(2 * PlanetPhysics.Gravitational * p.Mass / radius);
            p.IronFraction = iron;
            p.WaterFraction = water;
            p.GasFraction = gas;

            // Atmosphere.
            var mix = new AtmosphereMix { N2 = 0.96, CO2 = 0.04 };
            double pressure = 1e5 * Draw(0.3, 2);
            double cloud = 0.3;
            uint cloudColor = 0xF4F6F8;
            switch (a)
            {
                case PlanetArchetype.EarthLike:
                case PlanetArchetype.SuperEarth: mix = new AtmosphereMix { N2 = 0.78, O2 = 0.21, CO2 = 4e-4 }; cloud = Draw(0.4, 0.65); break;
                case PlanetArchetype.Ocean: mix = new AtmosphereMix { N2 = 0.8, O2 = 0.19, CO2 = 1e-3 }; cloud = Draw(0.5, 0.75); break;
                case PlanetArchetype.Desert: mix = new AtmosphereMix { CO2 = 0.95, N2 = 0.05 }; pressure = r.LogRange(400, 1.2e5); cloud = 0.05; cloudColor = 0xE8D8C0; break;
                case PlanetArchetype.Ice: mix = new AtmosphereMix { N2 = 0.95, CH4 = 0.05 }; pressure = r.NextDouble() < 0.6 ? 0 : r.LogRange(10, 2e5); cloud = 0.1; break;
                case PlanetArchetype.Lava: mix = new AtmosphereMix { CO2 = 0.8, N2 = 0.2 }; pressure = r.LogRange(1e2, 1e6); cloud = 0.15; cloudColor = 0x6E5A50; break;
                case PlanetArchetype.Barren:
                case PlanetArchetype.Iron:
                case PlanetArchetype.Asteroid: pressure = 0; cloud = 0; break;
                case PlanetArchetype.Toxic: mix = new AtmosphereMix { CO2 = 0.965, N2 = 0.035 }; pressure = r.LogRange(2e6, 1.2e7); cloud = 0.98; cloudColor = 0xE6C98A; break;
                case PlanetArchetype.Tundra: mix = new AtmosphereMix { N2 = 0.85, O2 = 0.14, CO2 = 0.01 }; cloud = Draw(0.2, 0.5); break;
                case PlanetArchetype.Carbon: mix = new AtmosphereMix { N2 = 0.5, CH4 = 0.5 }; cloud = 0.3; cloudColor = 0x8A7A66; break;
                case PlanetArchetype.MiniNeptune:
                case PlanetArchetype.GasGiant:
                case PlanetArchetype.IceGiant: mix = new AtmosphereMix { H2He = 0.97, CH4 = 0.03 }; pressure = 1e5; cloud = 0; break;
            }
            mix = Normalize(o.Atmosphere ?? mix);
            // The carbonate-silicate thermostat: living worlds hold as much CO2 as keeps them near their climate.
            if (o.Atmosphere == null && (a == PlanetArchetype.EarthLike || a == PlanetArchetype.Ocean || a == PlanetArchetype.SuperEarth || a == PlanetArchetype.Tundra))
                mix = Thermostat(mix, o.SurfacePressure ?? pressure, s, a == PlanetArchetype.Tundra ? 266 : 288);
            if (o.SurfacePressure is double wanted) pressure = Math.Max(0, Math.Min(1e9, wanted));
            else if (!Retains(p, mix, s)) pressure = 0;
            if (pressure <= 0) { pressure = 0; cloud = 0; }
            p.Atmosphere = mix;
            p.SurfacePressure = pressure;
            p.CloudCover = cloud;
            p.CloudColor = cloudColor;

            double teq = Math.Pow(s * 0.7 / (4 * PlanetPhysics.StefanBoltzmann), 0.25);
            bool moist = a == PlanetArchetype.EarthLike || a == PlanetArchetype.Ocean || a == PlanetArchetype.SuperEarth || a == PlanetArchetype.Tundra;
            double temperature = Math.Max(3, Greenhouse(mix, pressure, s, moist));
            if (p.IsGiant) temperature = Math.Max(50, teq);
            if (a == PlanetArchetype.Lava) temperature = Math.Max(temperature, 1500);
            if (o.SurfaceTemperature is double start) temperature = Math.Max(3, Math.Min(5000, start));
            p.SurfaceTemperature = temperature;

            bool wet = a == PlanetArchetype.EarthLike || a == PlanetArchetype.Ocean || a == PlanetArchetype.SuperEarth || a == PlanetArchetype.Tundra;
            double ocean = a == PlanetArchetype.EarthLike ? Draw(0.55, 0.75) : a == PlanetArchetype.Ocean ? Draw(0.88, 0.97)
                : a == PlanetArchetype.SuperEarth ? Draw(0.55, 0.88) : a == PlanetArchetype.Tundra ? Draw(0.2, 0.45) : 0;
            // Liquid water needs air and a temperature below boiling.
            if (wet && (pressure < 700 || temperature > 373 + 30 * Math.Log10(Math.Max(1, pressure / 1e5)) || water <= 0)) ocean = 0;
            if (a == PlanetArchetype.Lava) ocean = Draw(0.25, 0.55); // magma seas
            if (a == PlanetArchetype.Carbon) ocean = temperature < 190 ? Draw(0.1, 0.35) : 0; // hydrocarbon seas
            if (o.OceanFraction is double f) ocean = Clamp01(f);
            if (p.IsGiant || a == PlanetArchetype.Asteroid) ocean = 0;
            p.OceanFraction = ocean;
            p.OceanFrozen = ocean > 0 && a != PlanetArchetype.Lava && a != PlanetArchetype.Carbon && temperature < 255;

            bool geologicallyActive = mass > 0.25 && a != PlanetArchetype.Asteroid;
            p.RotationPeriod = o.RotationPeriod ?? (p.IsGiant ? Draw(32000, 62000) : a == PlanetArchetype.Toxic ? r.LogRange(3e5, 2e7)
                : a == PlanetArchetype.Asteroid ? r.LogRange(1e4, 1e5) : r.LogRange(3e4, 4e5));
            p.Obliquity = o.Obliquity ?? Math.Abs(r.Gaussian()) * 0.35;
            p.CoreHeatFlux = a == PlanetArchetype.Lava ? r.LogRange(1, 50) : 0.087 * Math.Min(4, Math.Pow(mass, 0.4));
            // A magma surface needs the heat to come from somewhere: whatever starlight does not supply is tidal
            // or interior heating.
            if (a == PlanetArchetype.Lava)
                p.CoreHeatFlux = Math.Max(p.CoreHeatFlux, 1.1 * PlanetPhysics.StefanBoltzmann * Math.Pow(1500, 4) - 0.2 * s);
            p.CoreTemperature = Math.Min(12000, 5200 * Math.Pow(mass, 0.25));
            p.RockAlbedo = a == PlanetArchetype.Barren ? 0.11 : a == PlanetArchetype.Desert ? 0.25 : a == PlanetArchetype.Carbon ? 0.05
                : a == PlanetArchetype.Ice ? 0.6 : a == PlanetArchetype.Iron ? 0.12 : 0.16;

            recipe = new Recipe
            {
                Seed = o.Seed,
                Continents = o.ContinentCount ?? 3 + r.Next(6),
                Plates = o.PlateCount ?? (geologicallyActive ? 7 + r.Next(9) : 0),
                Hotspots = o.HotspotCount ?? (geologicallyActive ? 3 + r.Next(8) : 0),
                Palette = (o.Palette ?? r.Next(4)) & 3,
                Bands = o.BandCount ?? (a == PlanetArchetype.GasGiant ? 9 + r.Next(10) : 4 + r.Next(4)),
                Storms = o.StormCount ?? (a == PlanetArchetype.GasGiant ? 3 + r.Next(10) : r.Next(3)),
                ContinentSize = o.ContinentSize ?? 1,
                Roughness = Clamp01(o.Roughness ?? Draw(0.35, 0.7)),
                CraterDensity = Math.Max(0, o.CraterDensity ?? (pressure > 2e4 || a == PlanetArchetype.Lava ? (a == PlanetArchetype.Desert ? 0.08 : 0.01)
                    : a == PlanetArchetype.Barren || a == PlanetArchetype.Asteroid ? Draw(0.6, 1) : a == PlanetArchetype.Ice ? Draw(0.05, 0.4)
                    : a == PlanetArchetype.Iron || a == PlanetArchetype.Carbon ? Draw(0.3, 0.6) : p.IsGiant ? 0 : Draw(0.15, 0.4))),
                CraterAge = Clamp01(o.CraterAge ?? Draw(0.2, 0.8)),
                Erosion = Clamp01(o.Erosion ?? (ocean > 0 && !p.OceanFrozen ? Draw(0.35, 0.7) : pressure > 1e3 ? Draw(0.1, 0.35) : 0)),
                PolarCaps = Clamp01(o.PolarCaps ?? (wet ? PlanetPhysics.Smooth((305 - temperature) / 90) * 0.55
                    : a == PlanetArchetype.Desert && temperature < 250 ? Draw(0.08, 0.2) : 0)),
                Rivers = o.Rivers ?? (ocean > 0.05 && ocean < 0.9 && !p.OceanFrozen && a != PlanetArchetype.Lava),
                Ocean = ocean > 0,
                Roughnesses = o.GenerateRoughness,
                Emission = o.GenerateEmission
            };

            bool rings = o.Rings ?? (p.IsGiant && a != PlanetArchetype.MiniNeptune && r.NextDouble() < (a == PlanetArchetype.GasGiant ? 0.45 : 0.3));
            if (rings) p.Rings = MakeRings(p, o.Seed);
            return p;
        }

        private static double Greenhouse(in AtmosphereMix mix, double pressure, double irradiance, bool moist)
        {
            double teq = Math.Pow(irradiance * 0.7 / (4 * PlanetPhysics.StefanBoltzmann), 0.25);
            double tau = PlanetPhysics.GreenhouseOpticalDepth(mix.CO2 * pressure, mix.CH4 * pressure, mix.H2He * pressure, pressure,
                moist && pressure > 0 ? 22 : 0);
            if (moist && pressure > 0) tau += 0.15; // clouds
            return teq * Math.Pow(1 + 0.75 * tau, 0.25);
        }

        private static AtmosphereMix Thermostat(AtmosphereMix mix, double pressure, double irradiance, double target)
        {
            double lo = Math.Log(1e-5), hi = Math.Log(0.6);
            var trial = mix;
            for (int i = 0; i < 24; i++)
            {
                double mid = 0.5 * (lo + hi);
                trial = mix;
                trial.CO2 = Math.Exp(mid);
                trial = Normalize(trial);
                if (Greenhouse(trial, pressure, irradiance, true) > target) hi = mid; else lo = mid;
            }
            return trial;
        }

        // Jeans criterion: gas is kept if escape speed exceeds six times the thermal speed high in the atmosphere.
        private static bool Retains(GeneratedPlanet p, in AtmosphereMix mix, double irradiance)
        {
            double teq = Math.Pow(irradiance * 0.7 / (4 * PlanetPhysics.StefanBoltzmann), 0.25);
            double exosphere = 1.5 * teq + 400 * Math.Sqrt(irradiance / 1361);
            double molar = mix.N2 * 0.028 + mix.O2 * 0.032 + mix.CO2 * 0.044 + mix.CH4 * 0.016 + mix.H2He * 0.0023;
            if (molar <= 0) return false;
            double thermal = Math.Sqrt(2 * 8.314 * exosphere / molar);
            return p.EscapeVelocity > 5.5 * thermal;
        }

        private static AtmosphereMix Normalize(AtmosphereMix m)
        {
            m.N2 = Math.Max(0, m.N2); m.O2 = Math.Max(0, m.O2); m.CO2 = Math.Max(0, m.CO2);
            m.CH4 = Math.Max(0, m.CH4); m.H2He = Math.Max(0, m.H2He);
            double sum = m.N2 + m.O2 + m.CO2 + m.CH4 + m.H2He;
            if (sum <= 0) return new AtmosphereMix { N2 = 1 };
            m.N2 /= sum; m.O2 /= sum; m.CO2 /= sum; m.CH4 /= sum; m.H2He /= sum;
            return m;
        }

        private static double Clamp01(double v) => v > 0 ? v < 1 ? v : 1 : 0;

        private static RingDescription MakeRings(GeneratedPlanet p, int seed)
        {
            var r = new DeterministicRandom(seed * 977L + 3);
            var noise = new SphereNoise(seed + 401);
            var ring = new RingDescription
            {
                InnerRadius = p.Radius * r.Range(1.2, 1.5),
                OuterRadius = p.Radius * r.Range(1.9, 2.6),
                Profile = new byte[512 * 4]
            };
            double baseOpacity = r.Range(0.35, 0.9);
            var tint = r.NextDouble() < 0.6 ? new Color(0.82f, 0.74f, 0.60f) : new Color(0.62f, 0.66f, 0.70f);
            for (int i = 0; i < 512; i++)
            {
                float x = i / 511f;
                double density = 0.55 + 0.9 * noise.Fractal(x * 14f, 0.37f, 0.11f, 5, 0.6f) + 0.35 * noise.Noise(x * 70f, 3.1f, 0.5f);
                // Resonance gaps.
                double gap = Math.Abs(noise.Noise(x * 9f, 7.7f, 2.2f)) < 0.04 ? 0.08 : 1;
                double edge = PlanetPhysics.Smooth(x * 12) * PlanetPhysics.Smooth((1 - x) * 16);
                var c = tint * (0.75f + 0.4f * noise.Fractal(x * 30f, 1.7f, 4.2f, 3));
                c.Write(ring.Profile, i);
                ring.Profile[4 * i + 3] = (byte)(255 * Clamp01(density * gap * edge * baseOpacity));
            }
            return ring;
        }

        private static readonly string[] Onsets = { "b", "br", "c", "d", "dr", "f", "g", "gl", "h", "k", "l", "m", "n", "p", "r", "s", "st", "t", "th", "tr", "v", "z", "" };
        private static readonly string[] Vowels = { "a", "e", "i", "o", "u", "a", "e", "o", "ae", "ia", "eo" };
        private static readonly string[] Codas = { "", "", "", "n", "r", "s", "l", "th", "x", "m" };
        private static readonly string[] Endings = { "a", "os", "is", "on", "ar", "ia", "us", "e", "or", "une" };

        /// <summary>A pronounceable name for a seed.</summary>
        public static string MakeName(int seed)
        {
            var r = new DeterministicRandom(seed * 131L + 17);
            var b = new StringBuilder();
            int syllables = 1 + r.Next(2);
            for (int i = 0; i < syllables; i++)
            {
                b.Append(Onsets[r.Next(Onsets.Length)]).Append(Vowels[r.Next(Vowels.Length)]);
                if (i < syllables - 1) b.Append(Codas[r.Next(Codas.Length)]);
            }
            b.Append(Onsets[r.Next(Onsets.Length - 1)]).Append(Endings[r.Next(Endings.Length)]);
            b[0] = char.ToUpperInvariant(b[0]);
            return b.ToString();
        }
    }

    public sealed partial class GeneratedPlanet
    {
        /// <summary>Builds a climate surface from this planet: terrain, air, water, ice, vegetation and sunlight.</summary>
        public PlanetSurface CreateSurface(int width = 256, int height = 128, int threads = 0)
        {
            var env = new PlanetEnvironment
            {
                Gravity = Gravity, RotationPeriod = RotationPeriod, CoreHeatFlux = CoreHeatFlux, EscapeVelocity = EscapeVelocity,
                CoreTemperature = CoreTemperature, RockAlbedo = RockAlbedo, Obliquity = Obliquity
            };
            env.Stars.Add(StarLight.FromSeason(Obliquity, 0, Irradiance));
            var s = new PlanetSurface(Radius, env, width, height, threads);
            s.SetHeightMap(Heights, Width, Height);

            double column = SurfacePressure / Gravity * s.SurfaceArea;
            var m = Atmosphere;
            double molar = m.N2 * 28 + m.O2 * 32 + m.CO2 * 44 + m.CH4 * 16 + m.H2He * 2.3;
            if (column > 0 && molar > 0)
            {
                s.SetGas(PlanetGas.N2, column * m.N2 * 28 / molar);
                s.SetGas(PlanetGas.O2, column * m.O2 * 32 / molar);
                s.SetGas(PlanetGas.CO2, column * m.CO2 * 44 / molar);
                s.SetGas(PlanetGas.CH4, column * m.CH4 * 16 / molar);
                s.SetGas(PlanetGas.H2He, column * m.H2He * 2.3 / molar);
            }
            s.SetTemperature(SurfaceTemperature);
            if (OceanFraction > 0 && Archetype != PlanetArchetype.Lava && Archetype != PlanetArchetype.Carbon)
            {
                s.SetSeaLevel(0);
                if (OceanFrozen)
                    for (int k = 0; k < width * height; k++) { s.Ice[k] = s.Water[k]; s.Water[k] = 0; }
            }
            for (int k = 0; k < width * height; k++)
            {
                double lat = Math.PI / 2 - (k / width + 0.5) * Math.PI / height;
                double t = SurfaceTemperature + 14 - 42 * Math.Sin(lat) * Math.Sin(lat);
                if (SurfaceTemperature < 500 && SurfacePressure > 0) s.Temperature[k] = (float)Math.Max(3, t);
                if (Archetype == PlanetArchetype.Lava && s.Elevation[k] < 0) s.Lava[k] = Math.Min(2000, -s.Elevation[k]);
                bool living = Archetype == PlanetArchetype.EarthLike || Archetype == PlanetArchetype.SuperEarth || Archetype == PlanetArchetype.Ocean;
                if (living && s.Water[k] <= 0 && t > 268 && t < 310) s.Biomass[k] = 3;
            }
            s.MarkTerrainDirty();
            s.AddDust(0);
            s.SetGas(PlanetGas.H2O, OceanFraction > 0 && !OceanFrozen && SurfacePressure > 0 ? 25 * s.SurfaceArea : 0);
            return s;
        }
    }
}
