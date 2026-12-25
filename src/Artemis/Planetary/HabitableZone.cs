using System;
using System.Collections.Generic;

namespace Artemis.Planetary
{
    /// <summary>
    /// Where an Earth-sized world can keep liquid water, after Kopparapu et al. 2014 (ApJ 787, L29; coefficients for
    /// one Earth mass): the conservative zone runs from the runaway to the maximum greenhouse, the optimistic one from
    /// recent Venus to early Mars. The fits hold for stars of 2600 to 7200 K; hotter and cooler ones are taken at
    /// those ends. Several stars add up their light, each weighed for its own colour, as if they stood at one place.
    /// </summary>
    public readonly struct HabitableZone
    {
        /// <summary>Astronomical unit in m.</summary>
        public const double AstronomicalUnit = 1.495978707e11;

        /// <summary>Light of the Sun at one astronomical unit, W/m².</summary>
        public static readonly double SolarConstant =
            Stars.SolarLuminosity / (4 * Math.PI * AstronomicalUnit * AstronomicalUnit);

        // Recent Venus, runaway greenhouse, maximum greenhouse, early Mars: S_eff = s + a T + b T² + c T³ + d T⁴.
        private static readonly double[,] Fit =
        {
            { 1.776, 2.136e-4, 2.533e-8, -1.332e-11, -3.097e-15 },
            { 1.107, 1.332e-4, 1.580e-8, -8.308e-12, -1.931e-15 },
            { 0.356, 6.171e-5, 1.698e-9, -3.198e-12, -5.575e-16 },
            { 0.320, 5.547e-5, 1.526e-9, -2.874e-12, -5.011e-16 },
        };

        // Light of the stars in Suns, divided by the flux each limit needs from them.
        private readonly double _venus, _runaway, _greenhouse, _mars;

        private HabitableZone(double venus, double runaway, double greenhouse, double mars) =>
            (_venus, _runaway, _greenhouse, _mars) = (venus, runaway, greenhouse, mars);

        /// <summary>Flux of a limit (0 recent Venus to 3 early Mars) in units of the Earth's, for a star's temperature.</summary>
        public static double EffectiveFlux(int limit, double temperature)
        {
            double t = Math.Max(2600, Math.Min(7200, temperature)) - 5780;
            return Fit[limit, 0] + t * (Fit[limit, 1] + t * (Fit[limit, 2] + t * (Fit[limit, 3] + t * Fit[limit, 4])));
        }

        /// <summary>Whether a body casts a light with a zone around it.</summary>
        public static bool Shines(CelestialBody b) =>
            b.Kind == BodyKind.Star && b.Stage != StellarStage.NeutronStar && b.Luminosity > 0;

        /// <summary>The zone of one star of a luminosity (W) and temperature (K).</summary>
        public static HabitableZone Of(double luminosity, double temperature)
        {
            double l = Math.Max(0, luminosity) / Stars.SolarLuminosity;
            return new HabitableZone(l / EffectiveFlux(0, temperature), l / EffectiveFlux(1, temperature),
                l / EffectiveFlux(2, temperature), l / EffectiveFlux(3, temperature));
        }

        /// <summary>The zone of the combined light of stars close together.</summary>
        public static HabitableZone Of(IEnumerable<CelestialBody> stars)
        {
            double a = 0, b = 0, c = 0, d = 0;
            foreach (var s in stars)
            {
                if (!Shines(s)) continue;
                var z = Of(s.Luminosity, s.SurfaceTemperature);
                (a, b, c, d) = (a + z._venus, b + z._runaway, c + z._greenhouse, d + z._mars);
            }
            return new HabitableZone(a, b, c, d);
        }

        /// <summary>Inner edge of the optimistic zone (recent Venus), m.</summary>
        public double OptimisticInner => Math.Sqrt(_venus) * AstronomicalUnit;
        /// <summary>Inner edge of the conservative zone (runaway greenhouse), m.</summary>
        public double Inner => Math.Sqrt(_runaway) * AstronomicalUnit;
        /// <summary>Outer edge of the conservative zone (maximum greenhouse), m.</summary>
        public double Outer => Math.Sqrt(_greenhouse) * AstronomicalUnit;
        /// <summary>Outer edge of the optimistic zone (early Mars), m.</summary>
        public double OptimisticOuter => Math.Sqrt(_mars) * AstronomicalUnit;

        /// <summary>Where a place lies for all the stars that light it, wherever they are.</summary>
        public static HabitablePlace At(Core.Vector3D position, IEnumerable<CelestialBody> bodies)
        {
            double venus = 0, runaway = 0, greenhouse = 0, mars = 0, light = 0;
            foreach (var s in bodies)
            {
                if (!Shines(s)) continue;
                double r2 = Math.Max((s.Position - position).MagnitudeSquared, s.Radius * s.Radius);
                var z = Of(s.Luminosity, s.SurfaceTemperature);
                double per = AstronomicalUnit * AstronomicalUnit / r2;
                venus += z._venus * per;
                runaway += z._runaway * per;
                greenhouse += z._greenhouse * per;
                mars += z._mars * per;
                light += s.Luminosity / (4 * Math.PI * r2);
            }
            var where = light <= 0 || mars < 1 ? HabitableRange.TooCold
                : venus > 1 ? HabitableRange.TooHot
                : runaway > 1 ? HabitableRange.InnerEdge
                : greenhouse < 1 ? HabitableRange.OuterEdge
                : HabitableRange.Inside;
            // Depth in the conservative zone: 0 at its inner edge, 1 at its outer one.
            double depth = runaway > 0 && greenhouse > runaway
                ? -Math.Log(runaway) / Math.Log(greenhouse / runaway) : double.NaN;
            return new HabitablePlace(where, light, depth);
        }
    }

    /// <summary>Where a place lies with respect to the habitable zone.</summary>
    public enum HabitableRange { TooHot, InnerEdge, Inside, OuterEdge, TooCold }

    /// <summary>A place around the stars: its range, the light there (W/m²) and its depth in the conservative zone.</summary>
    public readonly struct HabitablePlace
    {
        public HabitablePlace(HabitableRange range, double irradiance, double depth) =>
            (Range, Irradiance, Depth) = (range, irradiance, depth);

        public HabitableRange Range { get; }
        public double Irradiance { get; }
        /// <summary>0 at the inner edge of the conservative zone, 1 at its outer edge; outside them below 0 or above 1.</summary>
        public double Depth { get; }
    }
}
