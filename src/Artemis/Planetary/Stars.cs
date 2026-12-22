using System;

namespace Artemis.Planetary
{
    /// <summary>Simple stellar relations (mass in kg, results in SI).</summary>
    public static class Stars
    {
        /// <summary>Solar mass in kg.</summary>
        public const double SolarMass = 1.989e30;
        /// <summary>Solar radius in m.</summary>
        public const double SolarRadius = 6.957e8;
        /// <summary>Solar luminosity in W.</summary>
        public const double SolarLuminosity = 3.828e26;

        /// <summary>Main sequence luminosity.</summary>
        public static double Luminosity(double mass)
        {
            double m = mass / SolarMass;
            double l = m < 0.43 ? 0.23 * Math.Pow(m, 2.3) : m < 2 ? Math.Pow(m, 4) : m < 55 ? 1.4 * Math.Pow(m, 3.5) : 32000 * m;
            return l * SolarLuminosity;
        }

        /// <summary>Main sequence radius.</summary>
        public static double Radius(double mass)
        {
            double m = mass / SolarMass;
            return SolarRadius * Math.Pow(m, m < 1 ? 0.8 : 0.57);
        }

        /// <summary>Effective temperature from luminosity and radius.</summary>
        public static double Temperature(double luminosity, double radius) =>
            Math.Pow(luminosity / (4 * Math.PI * radius * radius * 5.670374e-8), 0.25);

        /// <summary>Main sequence lifetime in years.</summary>
        public static double Lifetime(double mass) => 1e10 * Math.Pow(mass / SolarMass, -2.5);

        /// <summary>Approximate black body colour (0xAARRGGBB) for 1000..40000 K.</summary>
        public static uint Color(double kelvin)
        {
            double t = Math.Max(1000, Math.Min(40000, kelvin)) / 100;
            double r = t <= 66 ? 255 : 329.7 * Math.Pow(t - 60, -0.1332);
            double g = t <= 66 ? 99.47 * Math.Log(t) - 161.12 : 288.12 * Math.Pow(t - 60, -0.0755);
            double b = t >= 66 ? 255 : t <= 19 ? 0 : 138.52 * Math.Log(t - 10) - 305.04;
            return 0xFF000000u | (Byte(r) << 16) | (Byte(g) << 8) | Byte(b);
        }

        private static uint Byte(double v) => (uint)Math.Max(0, Math.Min(255, v));

        /// <summary>Sets radius, luminosity, temperature, colour and kind of a star for a life stage.</summary>
        public static void Apply(CelestialBody star, StellarStage stage)
        {
            double m = star.Mass;
            star.Stage = stage;
            star.Kind = stage == StellarStage.BlackHole ? BodyKind.BlackHole : BodyKind.Star;
            double l, r;
            switch (stage)
            {
                case StellarStage.Protostar: r = 3 * Radius(m); l = 2 * Luminosity(m); break;
                case StellarStage.Giant:
                    r = Radius(m) * (m < 8 * SolarMass ? 120 : 400);
                    l = Luminosity(m) * (m < 8 * SolarMass ? 1000 : 10);
                    break;
                case StellarStage.WhiteDwarf: r = 8.4e6 * Math.Pow(m / (0.6 * SolarMass), -1.0 / 3.0); l = 0.002 * SolarLuminosity; break;
                case StellarStage.NeutronStar: r = 1.1e4; l = 1e-4 * SolarLuminosity; break;
                case StellarStage.BlackHole: r = 2 * Kepler.G * m / (2.998e8 * 2.998e8); l = 0; break;
                default: r = Radius(m); l = Luminosity(m); break;
            }
            star.Radius = r;
            star.Luminosity = l;
            if (l > 0) star.SurfaceTemperature = Temperature(l, r);
            star.Color = stage == StellarStage.BlackHole ? 0xFF000000 : Color(star.SurfaceTemperature);
        }

        /// <summary>Builds a star of a given mass.</summary>
        public static CelestialBody Create(double mass, StellarStage stage = StellarStage.MainSequence, string name = "Star", string nameIt = "Stella")
        {
            var s = new CelestialBody { Name = name, NameIt = nameIt, Kind = BodyKind.Star, Mass = mass, CoreTemperature = 1.5e7, SpinPeriod = 25 * Kepler.Day };
            Apply(s, stage);
            return s;
        }
    }
}
