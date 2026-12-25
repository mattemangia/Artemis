using System.Collections.Generic;
using System.Numerics;

namespace Artemis.Planetary.Surface
{
    /// <summary>Family of bodies the generator can build.</summary>
    public enum PlanetArchetype
    {
        /// <summary>Picked from the irradiance and seed.</summary>
        Random,
        /// <summary>Continents, oceans, biomes.</summary>
        EarthLike,
        /// <summary>Ocean world with islands.</summary>
        Ocean,
        /// <summary>Arid rock and dunes.</summary>
        Desert,
        /// <summary>Frozen crust with fractures.</summary>
        Ice,
        /// <summary>Molten surface.</summary>
        Lava,
        /// <summary>Airless cratered rock.</summary>
        Barren,
        /// <summary>Dense hot Venus-like atmosphere over volcanic plains.</summary>
        Toxic,
        /// <summary>Cold, partly snow covered.</summary>
        Tundra,
        /// <summary>Graphite and diamond crust.</summary>
        Carbon,
        /// <summary>Exposed metal core.</summary>
        Iron,
        /// <summary>Large rocky world.</summary>
        SuperEarth,
        /// <summary>Small world with a thick hydrogen envelope.</summary>
        MiniNeptune,
        /// <summary>Jupiter or Saturn like.</summary>
        GasGiant,
        /// <summary>Uranus or Neptune like.</summary>
        IceGiant,
        /// <summary>Irregular small body.</summary>
        Asteroid
    }

    /// <summary>Atmosphere mole fractions; they are normalised before use.</summary>
    public struct AtmosphereMix
    {
        /// <summary>Nitrogen.</summary>
        public double N2;
        /// <summary>Oxygen.</summary>
        public double O2;
        /// <summary>Carbon dioxide.</summary>
        public double CO2;
        /// <summary>Methane.</summary>
        public double CH4;
        /// <summary>Hydrogen and helium.</summary>
        public double H2He;
    }

    /// <summary>Generator input. Every nullable value is drawn from the seed when left null.</summary>
    public sealed class PlanetGenerationOptions
    {
        /// <summary>Seed; equal seed and options give identical output.</summary>
        public int Seed;
        /// <summary>Family.</summary>
        public PlanetArchetype Archetype;
        /// <summary>Output columns (up to 2048).</summary>
        public int Width = 1024;
        /// <summary>Output rows (up to 1024).</summary>
        public int Height = 512;
        /// <summary>Stellar irradiance, W/m².</summary>
        public double Irradiance = 1361;
        /// <summary>Mass, kg.</summary>
        public double? Mass;
        /// <summary>Iron core mass fraction 0..1.</summary>
        public double? IronFraction;
        /// <summary>Water/ice mass fraction 0..1.</summary>
        public double? WaterFraction;
        /// <summary>Hydrogen/helium mass fraction 0..1.</summary>
        public double? GasFraction;
        /// <summary>Number of continents.</summary>
        public int? ContinentCount;
        /// <summary>Continent size multiplier (1 = typical).</summary>
        public double? ContinentSize;
        /// <summary>Tectonic plates (0 = stagnant lid).</summary>
        public int? PlateCount;
        /// <summary>Volcanic hotspots.</summary>
        public int? HotspotCount;
        /// <summary>Fraction of the area below sea level 0..1.</summary>
        public double? OceanFraction;
        /// <summary>Terrain roughness 0..1.</summary>
        public double? Roughness;
        /// <summary>Crater density 0 (none) .. 1 (saturated highlands).</summary>
        public double? CraterDensity;
        /// <summary>Crater age 0 (fresh, with rays) .. 1 (degraded).</summary>
        public double? CraterAge;
        /// <summary>Erosion 0..1.</summary>
        public double? Erosion;
        /// <summary>Carve river networks.</summary>
        public bool? Rivers;
        /// <summary>Polar cap extent 0 (none) .. 1 (global).</summary>
        public double? PolarCaps;
        /// <summary>Mean surface temperature the world starts with, K; worked out from light and air if null.</summary>
        public double? SurfaceTemperature;
        /// <summary>Surface pressure, Pa.</summary>
        public double? SurfacePressure;
        /// <summary>Atmosphere composition.</summary>
        public AtmosphereMix? Atmosphere;
        /// <summary>Colour variant 0..3.</summary>
        public int? Palette;
        /// <summary>Zonal bands of giants.</summary>
        public int? BandCount;
        /// <summary>Large storms of giants.</summary>
        public int? StormCount;
        /// <summary>Ring system.</summary>
        public bool? Rings;
        /// <summary>Spin period, s.</summary>
        public double? RotationPeriod;
        /// <summary>Axial tilt, rad.</summary>
        public double? Obliquity;
        /// <summary>Also build a roughness map.</summary>
        public bool GenerateRoughness;
        /// <summary>Also build a night emission map (lava glow, or city lights on living worlds).</summary>
        public bool GenerateEmission;
        /// <summary>Worker threads, 0 = all.</summary>
        public int MaxThreads;

        /// <summary>Shallow copy.</summary>
        public PlanetGenerationOptions Clone() => (PlanetGenerationOptions)MemberwiseClone();
    }

    /// <summary>A ring system.</summary>
    public sealed class RingDescription
    {
        /// <summary>Inner radius, m.</summary>
        public double InnerRadius;
        /// <summary>Outer radius, m.</summary>
        public double OuterRadius;
        /// <summary>Radial colour/opacity profile from inner to outer edge, RGBA8.</summary>
        public byte[] Profile = null!;
    }

    /// <summary>Generator output. Maps are row-major, row 0 north, column 0 at longitude -180°.</summary>
    public sealed partial class GeneratedPlanet
    {
        /// <summary>Generated name.</summary>
        public string Name = "";
        /// <summary>Seed used.</summary>
        public int Seed;
        /// <summary>Resolved family (never Random).</summary>
        public PlanetArchetype Archetype;
        /// <summary>Map columns.</summary>
        public int Width;
        /// <summary>Map rows.</summary>
        public int Height;
        /// <summary>Height relative to sea level (or mean radius), m.</summary>
        public float[] Heights = null!;
        /// <summary>Surface (or cloud top) colour, RGBA8.</summary>
        public byte[] Albedo = null!;
        /// <summary>Optional roughness, one byte per pixel.</summary>
        public byte[]? Roughness;
        /// <summary>Optional night-side emission, RGBA8.</summary>
        public byte[]? Emission;
        /// <summary>Rings, or null.</summary>
        public RingDescription? Rings;

        /// <summary>Mass, kg.</summary>
        public double Mass;
        /// <summary>Mean radius, m.</summary>
        public double Radius;
        /// <summary>Surface gravity, m/s².</summary>
        public double Gravity;
        /// <summary>Escape velocity, m/s.</summary>
        public double EscapeVelocity;
        /// <summary>Iron mass fraction.</summary>
        public double IronFraction;
        /// <summary>Water mass fraction.</summary>
        public double WaterFraction;
        /// <summary>Hydrogen/helium mass fraction.</summary>
        public double GasFraction;
        /// <summary>Irradiance, W/m².</summary>
        public double Irradiance;
        /// <summary>Estimated mean surface temperature, K.</summary>
        public double SurfaceTemperature;
        /// <summary>Surface pressure, Pa (0 = airless).</summary>
        public double SurfacePressure;
        /// <summary>Composition (normalised mole fractions).</summary>
        public AtmosphereMix Atmosphere;
        /// <summary>Area fraction below sea level.</summary>
        public double OceanFraction;
        /// <summary>True if the sea is frozen.</summary>
        public bool OceanFrozen;
        /// <summary>Cloud deck opacity 0..1 (for rendering over <see cref="Albedo"/>).</summary>
        public double CloudCover;
        /// <summary>Cloud colour, 0xRRGGBB.</summary>
        public uint CloudColor;
        /// <summary>Spin period, s.</summary>
        public double RotationPeriod;
        /// <summary>Axial tilt, rad.</summary>
        public double Obliquity;
        /// <summary>Interior heat flow, W/m².</summary>
        public double CoreHeatFlux;
        /// <summary>Core temperature, K.</summary>
        public double CoreTemperature;
        /// <summary>Bare rock albedo.</summary>
        public double RockAlbedo;

        /// <summary>True if there is no solid surface to stand on.</summary>
        public bool IsGiant => Archetype == PlanetArchetype.GasGiant || Archetype == PlanetArchetype.IceGiant ||
                               Archetype == PlanetArchetype.MiniNeptune;
    }

    /// <summary>A random star with planets and moons.</summary>
    public sealed class StarSystemDescription
    {
        /// <summary>Star name.</summary>
        public string Name = "";
        /// <summary>Seed.</summary>
        public int Seed;
        /// <summary>Star mass, kg.</summary>
        public double StarMass;
        /// <summary>Star radius, m.</summary>
        public double StarRadius;
        /// <summary>Star effective temperature, K.</summary>
        public double StarTemperature;
        /// <summary>Luminosity relative to the Sun.</summary>
        public double Luminosity;
        /// <summary>Planets ordered by distance.</summary>
        public List<OrbitingBody> Planets { get; } = new List<OrbitingBody>();
    }

    /// <summary>Plain orbital and physical data of a planet or moon; elements are relative to its parent.</summary>
    public sealed class OrbitingBody
    {
        /// <summary>Name.</summary>
        public string Name = "";
        /// <summary>Family.</summary>
        public PlanetArchetype Archetype;
        /// <summary>Mass, kg.</summary>
        public double Mass;
        /// <summary>Radius, m.</summary>
        public double Radius;
        /// <summary>Semi-major axis, m.</summary>
        public double SemiMajorAxis;
        /// <summary>Eccentricity.</summary>
        public double Eccentricity;
        /// <summary>Inclination, rad.</summary>
        public double Inclination;
        /// <summary>Longitude of the ascending node, rad.</summary>
        public double AscendingNode;
        /// <summary>Argument of periapsis, rad.</summary>
        public double ArgumentOfPeriapsis;
        /// <summary>Mean anomaly at epoch, rad.</summary>
        public double MeanAnomaly;
        /// <summary>Spin period, s.</summary>
        public double RotationPeriod;
        /// <summary>Axial tilt, rad.</summary>
        public double Obliquity;
        /// <summary>Options that rebuild this body's maps with <see cref="PlanetGenerator.Generate"/>.</summary>
        public PlanetGenerationOptions Options = null!;
        /// <summary>Moons ordered by distance.</summary>
        public List<OrbitingBody> Moons { get; } = new List<OrbitingBody>();
    }
}
