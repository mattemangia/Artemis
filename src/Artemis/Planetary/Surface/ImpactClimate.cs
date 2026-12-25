// What impacts and very large explosions put into the air, how it dims the ground and how long it stays.
// The same numbers serve the surface model and the bodies that have none (see PlanetarySystem.Climate.cs).
//
// Figures the loads are set against (global mean, Earth):
// - Chicxulub: cooling of 15 to 26 K, light too weak for plants for one to two years (Brugger et al. 2017,
//   Geophys. Res. Lett. 44, 419; Bardeen et al. 2017, PNAS 114, E7415; Senel et al. 2023, Nat. Geosci. 16, 1033).
// - Soot of burning cities after a nuclear war: 5 Tg about 1.5 K, 150 Tg about 8 to 9 K, gone over some ten years
//   (Robock et al. 2007, J. Geophys. Res. 112, D13107; Coupe et al. 2019, J. Geophys. Res. Atmos. 124, 8522).
using System;

namespace Artemis.Planetary.Surface
{
    /// <summary>Visible optical depths of the three kinds of aerosol high in the air.</summary>
    public struct AerosolVeil
    {
        /// <summary>Fine rock dust.</summary>
        public double Dust;
        /// <summary>Black soot of fires: it absorbs sunlight, warms the high air and so stays longest.</summary>
        public double Soot;
        /// <summary>Droplets of sulphuric acid from vaporised rock and sea salt.</summary>
        public double Sulphate;

        /// <summary>All three together.</summary>
        public readonly double Total => Dust + Soot + Sulphate;

        // e-folding times on Earth, s.
        private const double Year = 3.156e7, DustLife = 0.8 * Year, SootLife = 3 * Year, SulphateLife = 1.5 * Year;

        /// <summary>Adds another veil, within the depth the model can tell apart.</summary>
        public void Add(in AerosolVeil other)
        {
            Dust = Limit(Dust + other.Dust);
            Soot = Limit(Soot + other.Soot);
            Sulphate = Limit(Sulphate + other.Sulphate);
        }

        private static double Limit(double v) => !(v > 0) ? 0 : Math.Min(30, v);

        // Particles fall faster through thin air and under strong gravity (a dust storm clears from Mars in months).
        private static double LifeScale(double pressure, double gravity) =>
            Math.Max(0.15, Math.Min(3, Math.Pow(Math.Max(pressure, 0) / 101325, 0.3)))
            * Math.Max(0.7, Math.Min(2, Math.Sqrt(9.81 / Math.Max(gravity, 0.1))));

        /// <summary>Lets the veil settle for <paramref name="dt"/> seconds in air of a pressure (Pa) under a gravity (m/s²).</summary>
        public void Settle(double dt, double pressure, double gravity)
        {
            if (!(Total > 0)) return;
            double scale = LifeScale(pressure, gravity);
            Dust = Faded(Dust, dt / (DustLife * scale));
            Soot = Faded(Soot, dt / (SootLife * scale));
            Sulphate = Faded(Sulphate, dt / (SulphateLife * scale));
        }

        private static double Faded(double v, double lives)
        {
            v *= Math.Exp(-lives);
            return v < 1e-4 ? 0 : v;
        }

        /// <summary>
        /// Share of the sunlight that drives the ground still doing so, 0..1. Thin air holds dust that also keeps
        /// heat in (Mars storms cool it little); a world already wrapped in bright haze (<paramref name="haze"/>,
        /// its albedo) changes little.
        /// </summary>
        public readonly double Transmission(double pressure, double haze = 0)
        {
            if (!(Total > 0)) return 1;
            double through = 1 / (1 + 0.35 * Dust) / (1 + 0.3 * Sulphate) * (1 - 0.21 * (1 - Math.Exp(-3 * Soot)));
            double strength = (0.2 + 0.8 * PlanetPhysics.Smooth(pressure / 5e4)) * (1 - 0.9 * PlanetPhysics.Smooth(haze / 0.6));
            return 1 - (1 - through) * strength;
        }

        /// <summary>Seconds until the ground gets 99 % of its light back.</summary>
        public readonly double ClearingTime(double pressure, double gravity, double haze = 0)
        {
            if (Transmission(pressure, haze) >= 0.99) return 0;
            double low = 0, high = 200 * Year;
            for (int i = 0; i < 40; i++)
            {
                double middle = 0.5 * (low + high);
                var later = this;
                later.Settle(middle, pressure, gravity);
                if (later.Transmission(pressure, haze) >= 0.99) high = middle; else low = middle;
            }
            return high;
        }
    }

    /// <summary>Loads of aerosol and gas an event puts into the air.</summary>
    public static class ImpactClimate
    {
        private const double EarthArea = 5.1e14;
        /// <summary>Extinction of black soot, m²/kg.</summary>
        public const double SootExtinction = 8000;
        /// <summary>Air thinner than this holds no veil, Pa.</summary>
        public const double LeastAir = 100;

        /// <summary>
        /// The veil of an impact of an energy (J) on a world of an area (m²), with the share of it that has plants
        /// that can burn and the share under sea, which stands for sediments rich in sulphur and carbonate.
        /// </summary>
        public static AerosolVeil Veil(double energy, double area, double pressure, double plants, double sea)
        {
            var veil = new AerosolVeil();
            if (!(pressure > LeastAir) || !(energy > 0)) return veil;
            // About 3 optical depths of dust for a Chicxulub-sized (4e23 J) event on Earth (SimPlanet's volcanic
            // aerosols, kept); wildfires and vaporised sediments add their soot and sulphur.
            double dust = 3 * Math.Sqrt(energy / 4e23) * EarthArea / area;
            veil.Add(new AerosolVeil
            {
                Dust = dust,
                Soot = dust * Math.Min(1, 4 * Math.Max(0, plants)),
                Sulphate = dust * Math.Min(1, 2 * Math.Max(0, sea)),
            });
            return veil;
        }

        /// <summary>
        /// Fine dust of a surface burst, as optical depth: about 3e7 kg a megaton, never more than the veil of an
        /// impact of the same energy.
        /// </summary>
        public static double BurstDust(double energy, double area) =>
            Math.Min(6e10 * energy / 4.184e15 / area, 3 * Math.Sqrt(energy / 4e23) * EarthArea / area);

        /// <summary>
        /// Carbon dioxide driven out of carbonate rock, kg: of the order of 1e15 kg for Chicxulub
        /// (Artemieva et al. 2017, Geophys. Res. Lett. 44, 10180, find about 4e14).
        /// </summary>
        public static double CarbonateGas(double energy, double sea) =>
            Math.Min(5e16, 6e14 * (energy / 4e23) * Math.Min(1, 2 * Math.Max(0, sea)));
    }
}
