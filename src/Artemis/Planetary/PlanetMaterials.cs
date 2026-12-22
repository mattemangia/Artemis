using System;

namespace Artemis.Planetary
{
    /// <summary>Material layer of an impact particle.</summary>
    public enum PlanetLayer : byte { IronCore, Mantle, Crust, Water, Ice, Gas, MetallicHydrogen, Plasma, Rubble }

    /// <summary>Equation of state and appearance of a layer.</summary>
    public readonly struct PlanetLayerInfo
    {
        /// <summary>English name.</summary>
        public readonly string Name;
        /// <summary>Italian name.</summary>
        public readonly string NameIt;
        /// <summary>Reference density, kg/m^3.</summary>
        public readonly double Density;
        /// <summary>Zero pressure sound speed, m/s.</summary>
        public readonly double SoundSpeed;
        /// <summary>Tait exponent.</summary>
        public readonly double Gamma;
        /// <summary>Thermal pressure coefficient (Grueneisen).</summary>
        public readonly double Grueneisen;
        /// <summary>Specific heat, J/kg/K.</summary>
        public readonly double SpecificHeat;
        /// <summary>Base colour, 0xAARRGGBB.</summary>
        public readonly uint Color;

        internal PlanetLayerInfo(string name, string it, double density, double c, double gamma, double grun, double cv, uint color)
        {
            Name = name; NameIt = it; Density = density; SoundSpeed = c; Gamma = gamma; Grueneisen = grun; SpecificHeat = cv; Color = color;
        }
    }

    /// <summary>Layer table and temperature colouring.</summary>
    public static class PlanetMaterials
    {
        private static readonly PlanetLayerInfo[] Table =
        {
            new("Iron core", "Nucleo di ferro", 7800, 4600, 4, 1.5, 700, 0xFF8A6A58),
            new("Mantle", "Mantello", 3300, 5500, 4, 1.2, 1100, 0xFF7A4B36),
            new("Crust", "Crosta", 2900, 5000, 4, 1.0, 1100, 0xFF8C857A),
            new("Water", "Acqua", 1000, 1500, 5, 0.6, 4000, 0xFF2F66B0),
            new("Ice", "Ghiaccio", 920, 3000, 4, 0.8, 2100, 0xFFC4DCEB),
            new("Gas", "Gas", 700, 1000, 2, 0.66, 12000, 0xFFD2B48C),
            new("Metallic hydrogen", "Idrogeno metallico", 1500, 1500, 2, 0.66, 12000, 0xFFA08C96),
            new("Stellar plasma", "Plasma stellare", 1400, 2000, 2, 0.66, 20000, 0xFFFFD27A),
            new("Rubble", "Detriti", 2500, 3000, 4, 0.8, 900, 0xFF76706A),
        };

        /// <summary>Properties of a layer.</summary>
        public static PlanetLayerInfo Get(PlanetLayer layer) => Table[(int)layer];

        /// <summary>Glow colour of hot material; alpha is the glow strength (0 below 700 K).</summary>
        public static uint ThermalColor(double kelvin)
        {
            if (kelvin < 700) return 0;
            uint alpha = (uint)(255 * Math.Min(1, (kelvin - 700) / 1800));
            double r = 255;
            double g = Math.Min(255, Math.Max(0, (kelvin - 1000) / 6000 * 255));
            double b = Math.Min(255, Math.Max(0, (kelvin - 4000) / 6000 * 255));
            return (alpha << 24) | ((uint)r << 16) | ((uint)g << 8) | (uint)b;
        }
    }
}
