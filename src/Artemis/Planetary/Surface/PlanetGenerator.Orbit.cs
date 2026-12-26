using System;

namespace Artemis.Planetary.Surface
{
    public static partial class PlanetGenerator
    {
        // Light (in Earths) and the carbon dioxide (bar, over 0.8 bar of other gases) that holds an Earth-like world
        // near 15 °C under it, found by running the surface model at each light for up to a thousand years.
        private static readonly double[] CalibratedLight = { 0.15, 0.23, 0.30, 0.35, 0.45, 0.55, 0.70, 0.85, 1.0, 1.1, 1.2 };
        private static readonly double[] CalibratedCarbon = { 3.0, 1.32, 0.71, 0.46, 0.20, 0.10, 0.032, 0.0082, 1.4e-3, 2.4e-4, 1e-5 };

        /// <summary>Whether a type is a world of seas and thin air, whose climate its air can set.</summary>
        public static bool CanHoldSeas(PlanetArchetype a) => a == PlanetArchetype.EarthLike ||
            a == PlanetArchetype.Ocean || a == PlanetArchetype.Tundra || a == PlanetArchetype.SuperEarth;

        /// <summary>The mean surface temperature, K, a world would be made with, without building it.</summary>
        public static double ExpectedTemperature(PlanetGenerationOptions options) =>
            Resolve(options, 16, 8, out _).SurfaceTemperature;

        /// <summary>Carbon dioxide, Pa, that keeps a wet world temperate under a light in W/m².</summary>
        public static double TemperateCarbon(double irradiance)
        {
            double s = irradiance / HabitableZone.SolarConstant;
            int last = CalibratedLight.Length - 1, i = 1;
            if (s <= CalibratedLight[0]) return 1e5 * CalibratedCarbon[0];
            if (s >= CalibratedLight[last]) return 1e5 * CalibratedCarbon[last];
            while (CalibratedLight[i] < s) i++;
            double t = (s - CalibratedLight[i - 1]) / (CalibratedLight[i] - CalibratedLight[i - 1]);
            return 1e5 * Math.Exp((1 - t) * Math.Log(CalibratedCarbon[i - 1]) + t * Math.Log(CalibratedCarbon[i]));
        }

        /// <summary>
        /// The options of a planet moved under a light of its own. With <paramref name="adapt"/> a wet world's air
        /// is chosen to keep it temperate there (a random type becomes one of the wet ones), within what the type
        /// allows: a few bar of nitrogen, oxygen and carbon dioxide. Everything else chosen by hand stays.
        /// </summary>
        public static PlanetGenerationOptions ForOrbit(PlanetGenerationOptions options, double irradiance, bool adapt)
        {
            var o = options.Clone();
            o.Irradiance = irradiance;
            if (!adapt) return o;
            if (o.Archetype == PlanetArchetype.Random)
            {
                PlanetArchetype[] wet = { PlanetArchetype.EarthLike, PlanetArchetype.Ocean, PlanetArchetype.SuperEarth };
                o.Archetype = wet[(o.Seed & 0x7FFFFFFF) % wet.Length];
            }
            if (!CanHoldSeas(o.Archetype)) return o;
            // A tundra is kept some degrees colder.
            bool cold = o.Archetype == PlanetArchetype.Tundra;
            double carbon = TemperateCarbon(cold ? irradiance * 0.95 : irradiance), pressure = 0.8e5 + carbon;
            double share = carbon / pressure, oxygen = o.Archetype == PlanetArchetype.Tundra ? 0.14
                : o.Archetype == PlanetArchetype.Ocean ? 0.19 : 0.21;
            o.SurfacePressure = pressure;
            o.Atmosphere = new AtmosphereMix { N2 = (1 - share) * (1 - oxygen), O2 = (1 - share) * oxygen, CO2 = share };
            o.SurfaceTemperature = cold ? 278 : 288;
            return o;
        }
    }
}
