using System.Collections.Generic;
using System.Numerics;

namespace Artemis.Planetary.Surface
{
    /// <summary>Atmospheric gases tracked as global masses (kg).</summary>
    public enum PlanetGas
    {
        /// <summary>Molecular nitrogen.</summary>
        N2,
        /// <summary>Molecular oxygen.</summary>
        O2,
        /// <summary>Carbon dioxide.</summary>
        CO2,
        /// <summary>Water vapour.</summary>
        H2O,
        /// <summary>Methane.</summary>
        CH4,
        /// <summary>Hydrogen/helium envelope gas.</summary>
        H2He
    }

    /// <summary>Coarse description of the current state of a surface.</summary>
    public enum PlanetClass
    {
        /// <summary>No significant atmosphere or water.</summary>
        Barren,
        /// <summary>Liquid water, land and moderate temperatures.</summary>
        Temperate,
        /// <summary>Almost completely covered by liquid water.</summary>
        OceanWorld,
        /// <summary>Water present but frozen over most of the globe.</summary>
        Snowball,
        /// <summary>Very cold, dry surface.</summary>
        Frozen,
        /// <summary>Warm or cold dry rock with an atmosphere.</summary>
        Desert,
        /// <summary>Extreme greenhouse (steam or dense CO2).</summary>
        Greenhouse,
        /// <summary>Surface largely molten or incandescent.</summary>
        Molten
    }

    /// <summary>A light source seen from the planet.</summary>
    public struct StarLight
    {
        /// <summary>
        /// Unit vector towards the star in the planet's non-rotating frame whose +Y is the spin axis.
        /// The Y component is the sine of the declination, so obliquity and season are expressed here.
        /// </summary>
        public Vector3 Direction;

        /// <summary>Irradiance at the planet, W/m².</summary>
        public double Irradiance;

        /// <summary>Creates a light source.</summary>
        public StarLight(Vector3 direction, double irradiance)
        {
            Direction = direction.LengthSquared() > 0 ? Vector3.Normalize(direction) : Vector3.UnitX;
            Irradiance = irradiance;
        }

        /// <summary>Star direction for an axial tilt (rad) and an orbital phase (rad, 0 = northern spring equinox).</summary>
        public static StarLight FromSeason(double obliquity, double orbitalPhase, double irradiance)
        {
            double sinDec = global::System.Math.Sin(obliquity) * global::System.Math.Sin(orbitalPhase);
            double cosDec = global::System.Math.Sqrt(global::System.Math.Max(0, 1 - sinDec * sinDec));
            return new StarLight(new Vector3((float)cosDec, (float)sinDec, 0), irradiance);
        }
    }

    /// <summary>External and interior forcing, freely editable between steps.</summary>
    public sealed class PlanetEnvironment
    {
        /// <summary>
        /// Where the world is on its year, radians: 0 as its spin axis turns towards the first star in the north.
        /// Lets a long step be walked through the seasons; not a number when unknown.
        /// </summary>
        public double SeasonPhase { get; set; } = double.NaN;

        /// <summary>Light sources.</summary>
        public List<StarLight> Stars { get; } = new List<StarLight>(4);

        /// <summary>
        /// Axial tilt, rad. Only used when a step is a large fraction of <see cref="OrbitalPeriod"/>: insolation is then
        /// the annual mean for this tilt. Shorter steps take the season from the star directions.
        /// </summary>
        public double Obliquity;

        /// <summary>Orbital period, s.</summary>
        public double OrbitalPeriod = 3.156e7;

        /// <summary>Surface gravity, m/s².</summary>
        public double Gravity = 9.81;

        /// <summary>Scale of the gravitational constant behind <see cref="Gravity"/> (see <see cref="PlanetarySystem.GravityMultiplier"/>).</summary>
        public double GravityMultiplier = 1;

        /// <summary>Sidereal rotation period, s. Infinity or 0 means no spin relative to the stars' frame.</summary>
        public double RotationPeriod = 86164;

        /// <summary>Heat flow from the interior, W/m².</summary>
        public double CoreHeatFlux = 0.087;

        /// <summary>Tidal dissipation reaching the surface, W/m².</summary>
        public double TidalHeatFlux;

        /// <summary>Escape velocity, m/s.</summary>
        public double EscapeVelocity = 11186;

        /// <summary>Core temperature, K (drives the dynamo).</summary>
        public double CoreTemperature = 5200;

        /// <summary>If not negative, replaces the dynamo estimate (field relative to present Earth).</summary>
        public double MagneticFieldOverride = -1;

        /// <summary>Bond albedo of bare dry rock.</summary>
        public double RockAlbedo = 0.16;
    }

    /// <summary>Planet-wide scalar outputs refreshed by every step.</summary>
    public struct PlanetGlobals
    {
        /// <summary>Area-weighted mean surface temperature, K.</summary>
        public double MeanTemperature;
        /// <summary>Lowest cell temperature, K.</summary>
        public double MinTemperature;
        /// <summary>Highest cell temperature, K.</summary>
        public double MaxTemperature;
        /// <summary>Fraction of the area covered by ice or snow.</summary>
        public double IceFraction;
        /// <summary>Fraction of the area covered by liquid water.</summary>
        public double OceanFraction;
        /// <summary>Fraction of the area covered by magma.</summary>
        public double MoltenFraction;
        /// <summary>Equilibrium sea level, m above the height datum.</summary>
        public double WaterLevel;
        /// <summary>Surface pressure at the datum, Pa.</summary>
        public double SurfacePressure;
        /// <summary>Grey long-wave optical depth of gases and clouds.</summary>
        public double OpticalDepth;
        /// <summary>Area-weighted cloud cover 0..1.</summary>
        public double CloudCover;
        /// <summary>Planetary (Bond) albedo 0..1.</summary>
        public double Albedo;
        /// <summary>Magnetic field relative to present Earth.</summary>
        public double MagneticField;
        /// <summary>Optical depth of the stratospheric veil of dust, soot and sulphate together.</summary>
        public double DustOpticalDepth;
        /// <summary>The part of it that is soot.</summary>
        public double SootOpticalDepth;
        /// <summary>Share of the sunlight still driving the ground under the veil, 1 when the air is clear.</summary>
        public double SunlightThroughVeil;
        /// <summary>Stellar power absorbed, W/m² (area mean).</summary>
        public double AbsorbedFlux;
        /// <summary>Thermal power emitted to space, W/m² (area mean).</summary>
        public double EmittedFlux;
        /// <summary>Coarse classification.</summary>
        public PlanetClass Classification;
    }

    /// <summary>Where every tracked mass currently is, kg.</summary>
    public struct PlanetMassLedger
    {
        /// <summary>Liquid water on the surface.</summary>
        public double LiquidWater;
        /// <summary>Water ice.</summary>
        public double Ice;
        /// <summary>Water vapour.</summary>
        public double Vapour;
        /// <summary>Water lost to space.</summary>
        public double WaterEscaped;
        /// <summary>Organic matter (CH2O).</summary>
        public double Biomass;
        /// <summary>Gas in the atmosphere (all gases, including vapour).</summary>
        public double Atmosphere;
        /// <summary>Gas frozen or liquefied out of the atmosphere (water excluded).</summary>
        public double CondensedGas;
        /// <summary>Gas lost to space (water excluded).</summary>
        public double EscapedGas;
        /// <summary>CO2 locked in carbonate rock (negative when volcanoes released more than weathering stored).</summary>
        public double CrustCarbon;
        /// <summary>Mass of impactors added to the planet.</summary>
        public double ImpactorMass;
        /// <summary>Water added (positive) or removed by the user.</summary>
        public double WaterAdded;
        /// <summary>Gas added or removed by the user (water vapour excluded), and seeded vegetation.</summary>
        public double GasAdded;
        /// <summary>Steam released by volcanoes.</summary>
        public double WaterOutgassed;

        /// <summary>All water, wherever it is, except the part bound in biomass.</summary>
        public double TotalWater => LiquidWater + Ice + Vapour + WaterEscaped;
    }

    /// <summary>A crater record for high resolution decals.</summary>
    public struct SurfaceCrater
    {
        /// <summary>Unit vector of the centre, body-fixed frame.</summary>
        public Vector3 Direction;
        /// <summary>Final diameter, m.</summary>
        public double Diameter;
        /// <summary>Final depth, m.</summary>
        public double Depth;
        /// <summary>Volume of impact melt, m³.</summary>
        public double MeltVolume;
        /// <summary>Impact energy, J.</summary>
        public double Energy;
        /// <summary>Simulation time of the impact, s.</summary>
        public double Time;
        /// <summary>True if the impact point was under water.</summary>
        public bool InOcean;
    }
}
