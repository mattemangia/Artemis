// The veil of impacts and explosions over a body without a surface model: the same aerosols and light as over one,
// acting on its single temperature, so that the outcome hardly depends on which of the two is in use.
using System;
using Artemis.Planetary.Surface;

namespace Artemis.Planetary
{
    public sealed partial class PlanetarySystem
    {
        // Fitted to the surface model of the Earth under 5 and 150 Tg of soot and a Chicxulub-sized impact. Its seas
        // and vapour take the edge off the forcing; very deep cold is held up by the heat of the sea; and it cools
        // faster than it warms again, while the new snow lasts.
        private const double VeilResponse = 0.65, DeepCold = 15, DeepColdShare = 0.15;

        /// <summary>Seconds a world takes to follow a fall in its sunlight: thin air and bare rock are quick.</summary>
        public static double ClimateResponseTime(CelestialBody b)
        {
            double pressure = b.AtmosphereMass * b.SurfaceGravity / (4 * Math.PI * b.Radius * b.Radius);
            double sea = HasSea(b) ? 1 : 0.3;
            return 1.4 * Kepler.Year * Math.Min(3, 0.05 + 0.95 * pressure / 1e5) * sea;
        }

        private static bool HasSea(CelestialBody b) => b.WaterMass > 1e-4 * b.Mass;

        private static void LumpedVeil(CelestialBody b, double dt, double equilibrium)
        {
            if (!(b.Veil.Total > 0) && b.ClimateAnomaly == 0 && b.CarbonWarming == 0) return;
            double area = 4 * Math.PI * b.Radius * b.Radius, pressure = b.AtmosphereMass * b.SurfaceGravity / area;
            double without = b.SurfaceTemperature - b.ClimateAnomaly;
            double response = ClimateResponseTime(b), recovery = HasSea(b) ? 2.2 * response : response;
            // In steps of at most a month until the world is itself again.
            const double month = 30 * 86400.0;
            int steps = (int)Math.Max(1, Math.Min(240, Math.Ceiling(dt / month)));
            double anomaly = b.ClimateAnomaly, knee = DeepCold * equilibrium / 290;
            for (int i = 0; i < steps; i++)
            {
                double step = i == 239 ? Math.Max(0, dt - 239 * month) : dt / steps;
                double target = VeilResponse * equilibrium * (Math.Pow(b.Veil.Transmission(pressure), 0.25) - 1);
                if (target < -knee) target = -knee + (target + knee) * DeepColdShare;
                target += b.CarbonWarming;
                anomaly = target + (anomaly - target) * Math.Exp(-step / (target < anomaly ? response : recovery));
                b.Veil.Settle(step, pressure, b.SurfaceGravity);
            }
            b.ClimateAnomaly = Math.Abs(anomaly) < 0.005 && b.Veil.Total == 0 && b.CarbonWarming == 0 ? 0 : anomaly;
            b.SurfaceTemperature = Math.Max(3, without + b.ClimateAnomaly);
        }

        /// <summary>
        /// The climate effect of a strike on a body without a surface model (rocky worlds only): the veil of an
        /// impact, or the soot and dust given for an explosion, and the warming of the carbon dioxide freed.
        /// </summary>
        public static void StrikeClimate(CelestialBody b, double energy, AerosolVeil? given = null)
        {
            if (b.Kind == BodyKind.Star || b.Kind == BodyKind.GasGiant || b.Kind == BodyKind.IceGiant ||
                b.Kind == BodyKind.BlackHole) return;
            double area = 4 * Math.PI * b.Radius * b.Radius, pressure = b.AtmosphereMass * b.SurfaceGravity / area;
            if (given is { } veil)
            {
                if (pressure > ImpactClimate.LeastAir) b.Veil.Add(veil);
                return;
            }
            // Only what the composition tells: a wet world has seas and, in the habitable range, plants.
            double sea = b.WaterMass > 1e-4 * b.Mass ? 0.7 : 0;
            bool living = sea > 0 && b.SurfaceTemperature > 260 && b.SurfaceTemperature < 320 && pressure > 5e4;
            b.Veil.Add(ImpactClimate.Veil(energy, area, pressure, living ? 0.2 : 0, sea));
            if (sea > 0 && pressure > ImpactClimate.LeastAir)
            {
                double before = 3.2e15 * area / 5.1e14;
                b.CarbonWarming = Math.Min(10, b.CarbonWarming + 3 * Math.Log(1 + ImpactClimate.CarbonateGas(energy, sea) / before, 2));
            }
        }
    }
}
