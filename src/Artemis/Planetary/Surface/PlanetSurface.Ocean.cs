// Impacts into deep water. Cavity size: Collins, Melosh & Marcus (2005), water target. Rim wave:
// A(D) = min(0.14 Dtc, H) Dtc / 2D, after Wünnemann, Collins & Weiss (2010), Rev. Geophys. 48, RG4006.
using System;
using System.Numerics;

namespace Artemis.Planetary.Surface
{
    public sealed partial class PlanetSurface
    {
        /// <summary>Diameter of the transient cavity an impactor opens in deep water, m.</summary>
        public static double WaterCavityDiameter(double impactorRadius, double density, double speed, double gravity, double sinAngle) =>
            1.365 * Math.Pow(density / PlanetPhysics.WaterDensity, 1.0 / 3) * Math.Pow(2 * impactorRadius, 0.78) *
            Math.Pow(speed, 0.44) * Math.Pow(gravity, -0.22) * Math.Pow(sinAngle, 1.0 / 3);

        /// <summary>Height of the rim wave at a distance from the impact, m, in water of the given depth.</summary>
        public static double RimWaveHeight(double cavityDiameter, double waterDepth, double distance)
        {
            double initial = Math.Min(0.14 * cavityDiameter, waterDepth);
            return initial * Math.Min(1, cavityDiameter / (2 * Math.Max(distance, 1)));
        }

        // Empties a cavity and heaps the water into a raised rim around it, which then spreads as a wave in all
        // directions. Part boils away into the air and rains back later (the steam over the sea comes with the
        // heat of the impact, see SpreadImpactHeat). Total water is unchanged.
        private void OceanCavity(Vector3 centre, double energy, double radius, double density, double speed, double sin, double gravity)
        {
            double cavity = WaterCavityDiameter(radius, density, speed, gravity, sin);
            // The grid cannot hold a cavity smaller than a cell and a half: the rim is placed farther out, with
            // the height the wave has by then.
            double inner = Math.Min(1, Math.Max(cavity / 2 / Radius, Math.PI / Height * 1.5));
            double rim = Math.Min(2, 1.45 * inner), width = 0.35 * inner;
            double height = RimWaveHeight(cavity, _water[CellIndex(centre)], rim * Radius);
            var ring = new double[_n];
            var bowl = new double[_n];
            double ringVolume = 0, bowlVolume = 0;
            for (int k = 0; k < _n; k++)
            {
                double angle = Angle(k, centre), area = _rowArea[k / Width];
                if (angle < inner)
                {
                    double x = angle / inner;
                    bowl[k] = _water[k] * (1 - x * x * x * x);
                    bowlVolume += bowl[k] * area;
                }
                else if (angle < rim + 2 * width && _water[k] > 50)
                {
                    double x = (angle - rim) / width;
                    ring[k] = height * Math.Exp(-x * x);
                    ringVolume += ring[k] * area;
                }
            }
            if (!(bowlVolume > 0)) return;
            // A tenth of the energy turns water into steam.
            double vapour = Math.Min(0.1 * energy / (2.6e6 * PlanetPhysics.WaterDensity), 0.4 * bowlVolume);
            double raised = Math.Min(ringVolume, 0.9 * bowlVolume - vapour);
            double share = (raised + vapour) / bowlVolume, scale = ringVolume > 0 ? raised / ringVolume : 0;
            if (ringVolume <= 0) share = vapour / bowlVolume;
            double boiled = 0;
            for (int k = 0; k < _n; k++)
            {
                if (bowl[k] > 0)
                {
                    _water[k] -= bowl[k] * share;
                    boiled += bowl[k] * _rowArea[k / Width];
                }
                else if (ring[k] > 0)
                {
                    _water[k] += ring[k] * scale;
                }
            }
            _gas[(int)PlanetGas.H2O] += vapour / bowlVolume * boiled * PlanetPhysics.WaterDensity;
        }
    }
}
