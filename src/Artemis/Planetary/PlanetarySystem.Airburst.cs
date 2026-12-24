// Atmospheric breakup of small impactors: the "pancake" model of Collins, Melosh & Marcus (2005),
// "Earth Impact Effects Program", with an exponential atmosphere.
using System;

namespace Artemis.Planetary
{
    public sealed partial class PlanetarySystem
    {
        /// <summary>Scale height of the Earth's air, m; also assumed for worlds whose air is not known.</summary>
        public const double AirScaleHeight = 8000;

        /// <summary>Scale height of a body's atmosphere, m: kT/(μg) for the known ones and for the giants.</summary>
        public static double ScaleHeight(CelestialBody b)
        {
            // Molar mass of the gas, kg/mol: carbon dioxide, nitrogen, hydrogen with helium.
            double molar = b.Kind == BodyKind.GasGiant || b.Kind == BodyKind.IceGiant ? 0.0023
                : b.Name == "Venus" || b.Name == "Mars" ? 0.044 : b.Name == "Titan" ? 0.028 : 0;
            if (molar == 0 || !(b.SurfaceTemperature > 0) || !(b.SurfaceGravity > 0)) return AirScaleHeight;
            return Math.Clamp(8.314 * b.SurfaceTemperature / (molar * b.SurfaceGravity), 1000, 200000);
        }

        /// <summary>Height (m) at which the body breaks up and bursts in the air, or null when it reaches the ground.</summary>
        public static double? AirburstAltitude(CelestialBody target, CelestialBody impactor, double speed, double angle)
        {
            const double drag = 2, spread = 7;
            double h = ScaleHeight(target);
            double ground = target.AtmosphereMass / (4 * Math.PI * target.Radius * target.Radius * h);
            double density = impactor.Density, length = 2 * impactor.Radius;
            if (!(ground > 1e-3) || !(density > 0) || !(length > 0) || !(speed > 0)) return null;
            double sin = Math.Max(0.1, Math.Sin(angle));
            double strength = Math.Pow(10, 2.107 + 0.0624 * Math.Sqrt(density));
            double intact = 4.07 * drag * h * strength / (density * length * speed * speed * sin);
            if (intact >= 1) return null;
            double breakup = -h * (Math.Log(strength / (ground * speed * speed)) + 1.308 - 0.314 * intact - 1.303 * Math.Sqrt(1 - intact));
            if (!(breakup > 0)) return null;
            double dispersion = length * sin * Math.Sqrt(density / (drag * ground * Math.Exp(-breakup / h)));
            double burst = breakup - 2 * h * Math.Log(1 + dispersion / (2 * h) * Math.Sqrt(spread * spread - 1));
            return burst > 0 ? burst : (double?)null;
        }
    }
}
