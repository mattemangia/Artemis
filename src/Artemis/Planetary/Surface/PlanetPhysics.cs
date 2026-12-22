// Gas absorption curves evolved from SimPlanet (MIT): AtmosphereSimulator (per-gas absorption), rewritten
// as grey optical depths with pressure broadening and calibrated on Venus, Earth and Mars.
using System;

namespace Artemis.Planetary.Surface
{
    /// <summary>Physical constants and material laws used by <see cref="PlanetSurface"/> (SI units).</summary>
    public static class PlanetPhysics
    {
        /// <summary>Stefan-Boltzmann constant, W/m²/K⁴.</summary>
        public const double StefanBoltzmann = 5.670374e-8;
        /// <summary>Gravitational constant, m³/kg/s².</summary>
        public const double Gravitational = 6.6743e-11;
        /// <summary>Latent heat of water vaporisation, J/kg.</summary>
        public const double LatentVaporisation = 2.45e6;
        /// <summary>Latent heat of ice fusion, J/kg.</summary>
        public const double LatentFusion = 3.34e5;
        /// <summary>Latent heat of rock fusion, J/kg.</summary>
        public const double LatentRock = 4.0e5;
        /// <summary>Density of water, kg/m³ (ice is stored as water equivalent).</summary>
        public const double WaterDensity = 1000;
        /// <summary>Density of rock, kg/m³.</summary>
        public const double RockDensity = 3000;
        /// <summary>Freezing point of water, K.</summary>
        public const double FreezingPoint = 273.15;
        /// <summary>Melting point of surface rock, K.</summary>
        public const double RockMeltingPoint = 1473;
        /// <summary>Critical temperature of water, K.</summary>
        public const double WaterCritical = 647;

        private const double GasConstant = 8.314;

        /// <summary>Molar mass of a gas, kg/mol.</summary>
        public static double MolarMass(PlanetGas gas) => gas switch
        {
            PlanetGas.N2 => 0.028,
            PlanetGas.O2 => 0.032,
            PlanetGas.CO2 => 0.044,
            PlanetGas.H2O => 0.018,
            PlanetGas.CH4 => 0.016,
            _ => 0.0023
        };

        /// <summary>Saturation pressure over the condensed phase (Clausius-Clapeyron), Pa.</summary>
        public static double SaturationPressure(PlanetGas gas, double temperature)
        {
            double t0, latent, critical;
            switch (gas)
            {
                case PlanetGas.N2: t0 = 77.4; latent = 2.1e5; critical = 126; break;
                case PlanetGas.O2: t0 = 90.2; latent = 2.2e5; critical = 155; break;
                case PlanetGas.CO2: t0 = 194.7; latent = 5.7e5; critical = 304; break;
                case PlanetGas.H2O: t0 = 373.15; latent = 2.35e6; critical = WaterCritical; break;
                case PlanetGas.CH4: t0 = 111.7; latent = 5.1e5; critical = 191; break;
                default: t0 = 20.3; latent = 4.5e5; critical = 33; break;
            }
            if (temperature >= critical) return 1e30;
            double t = Math.Max(temperature, 1.0);
            return 101325 * Math.Exp(-latent * MolarMass(gas) / GasConstant * (1.0 / t - 1.0 / t0));
        }

        /// <summary>
        /// Grey thermal optical depth from partial pressures (Pa), total pressure (Pa) and the water vapour column (kg/m²).
        /// </summary>
        public static double GreenhouseOpticalDepth(double co2, double ch4, double h2, double total, double vapourColumn)
        {
            double tau = 0;
            if (co2 > 0) tau += 1.3e-3 * Math.Pow(Math.Sqrt(co2 * total), 0.72);
            if (ch4 > 0) tau += 1.5e-3 * Math.Pow(Math.Sqrt(ch4 * total), 0.6);
            if (h2 > 0) tau += 2.0e-10 * h2 * total;
            if (vapourColumn > 0) tau += 0.052 * Math.Sqrt(vapourColumn);
            return Math.Min(tau, 1e5);
        }

        /// <summary>
        /// Magnetic dynamo estimate relative to present Earth from core temperature (K), spin period (s) and radius (m).
        /// A field needs a liquid convecting iron core (hot enough, body large enough) organised by rotation.
        /// </summary>
        public static double DynamoField(double coreTemperature, double rotationPeriod, double radius)
        {
            double r = radius / 6.371e6;
            // Liquid-core threshold and convective vigour (after SimPlanet's magnetosphere, MIT).
            double convection = Smooth((coreTemperature - 3000) / 1500.0) * Math.Min(1.6, Math.Sqrt(Math.Max(0, coreTemperature - 2500) / 2700.0));
            double size = Smooth((r - 0.3) / 0.4) * Math.Min(3, r);
            double period = rotationPeriod > 0 && !double.IsInfinity(rotationPeriod) ? rotationPeriod : 1e9;
            double spin = 1.0 / (1.0 + Math.Pow(period / (20 * 86400.0), 2));
            double boost = Math.Min(1.5, Math.Pow(86400.0 / Math.Max(period, 3600), 0.25));
            return convection * size * spin * boost;
        }

        internal static double Smooth(double x)
        {
            x = x < 0 ? 0 : x > 1 ? 1 : x;
            return x * x * (3 - 2 * x);
        }
    }
}
