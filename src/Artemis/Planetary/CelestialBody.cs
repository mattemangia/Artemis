using System;
using System.Collections.Generic;
using Artemis.Core;

namespace Artemis.Planetary
{
    /// <summary>Kind of a celestial body.</summary>
    public enum BodyKind { Star, Rocky, GasGiant, IceGiant, Moon, Dwarf, Asteroid, Comet, BlackHole }

    /// <summary>Life stage of a star or stellar remnant.</summary>
    public enum StellarStage { None, Protostar, MainSequence, Giant, WhiteDwarf, NeutronStar, BlackHole }

    /// <summary>Which quantity stays fixed when mass, radius or density is edited.</summary>
    public enum EditLock { Density, Radius, Mass }

    /// <summary>Mass fractions of the main reservoirs of a body; they sum to 1.</summary>
    public struct Composition
    {
        /// <summary>Iron-nickel core fraction.</summary>
        public double Iron;
        /// <summary>Silicate mantle and crust fraction.</summary>
        public double Silicate;
        /// <summary>Water and ice fraction.</summary>
        public double Water;
        /// <summary>Hydrogen, helium and atmosphere fraction.</summary>
        public double Gas;

        /// <summary>Creates a normalised composition.</summary>
        public Composition(double iron, double silicate, double water, double gas)
        {
            iron = Math.Max(iron, 0); silicate = Math.Max(silicate, 0); water = Math.Max(water, 0); gas = Math.Max(gas, 0);
            double t = iron + silicate + water + gas;
            if (t <= 0) { silicate = 1; t = 1; }
            Iron = iron / t; Silicate = silicate / t; Water = water / t; Gas = gas / t;
        }

        /// <summary>Typical composition of a kind of body.</summary>
        public static Composition For(BodyKind kind)
        {
            switch (kind)
            {
                case BodyKind.Star: return new Composition(0, 0, 0, 1);
                case BodyKind.GasGiant: return new Composition(0.02, 0.04, 0.04, 0.9);
                case BodyKind.IceGiant: return new Composition(0.04, 0.2, 0.62, 0.14);
                case BodyKind.Moon: return new Composition(0.05, 0.95, 0, 0);
                case BodyKind.Dwarf: return new Composition(0.05, 0.55, 0.4, 0);
                case BodyKind.Comet: return new Composition(0, 0.3, 0.7, 0);
                case BodyKind.Asteroid: return new Composition(0.1, 0.9, 0, 0);
                default: return new Composition(0.32, 0.68, 0, 0);
            }
        }
    }

    /// <summary>Light received by a body from one star.</summary>
    public struct StarLight
    {
        /// <summary>The emitting star.</summary>
        public CelestialBody Star;
        /// <summary>Irradiance in W/m^2.</summary>
        public double Irradiance;
        /// <summary>Unit vector from the body towards the star.</summary>
        public Vector3D Direction;
    }

    /// <summary>Continuous 0..1 state factors for rendering.</summary>
    public struct BodyState
    {
        /// <summary>Surface water and ground frozen.</summary>
        public float Frozen;
        /// <summary>Liquid water range.</summary>
        public float Temperate;
        /// <summary>Oceans boiling.</summary>
        public float OceansBoiling;
        /// <summary>Fraction of the initial atmosphere and water lost.</summary>
        public float AtmosphereStripped;
        /// <summary>Magma surface.</summary>
        public float Molten;
        /// <summary>Rock vaporising.</summary>
        public float Vaporising;
    }

    /// <summary>An impact crater stored on a body surface.</summary>
    public sealed class Crater
    {
        /// <summary>Unit vector from the body centre, in the inertial frame at the time of impact.</summary>
        public Vector3D Direction;
        /// <summary>Spin angle of the body at impact: rotate Direction by (SpinAngle - this) around SpinAxis to follow the surface.</summary>
        public double SpinAngleAtImpact;
        /// <summary>Angular radius of the rim in radians.</summary>
        public double AngularRadius;
        /// <summary>Rim diameter in metres.</summary>
        public double Diameter;
        /// <summary>Depth in metres.</summary>
        public double Depth;
        /// <summary>Seconds since formation.</summary>
        public double Age;
        /// <summary>Residual glow, 1 at formation decaying to 0.</summary>
        public double Heat;

        internal Crater Clone() => (Crater)MemberwiseClone();
    }

    /// <summary>
    /// A star, planet, moon or small body (SI units). All properties may be edited at any time;
    /// use <see cref="SetMass"/>, <see cref="SetRadius"/> and <see cref="SetDensity"/> to keep
    /// mass, radius and density consistent.
    /// </summary>
    public sealed class CelestialBody
    {
        /// <summary>Identifier, unique inside a system.</summary>
        public string Id { get; set; } = "";
        /// <summary>English name.</summary>
        public string Name { get; set; } = "Body";
        /// <summary>Italian name.</summary>
        public string NameIt { get; set; } = "Corpo";
        private BodyKind _kind = BodyKind.Rocky;
        private Composition? _composition;
        /// <summary>Kind of body.</summary>
        public BodyKind Kind { get => _kind; set => _kind = value; }
        /// <summary>Mass in kg.</summary>
        public double Mass { get; set; }
        /// <summary>Gravity multiplier of the system holding the body (<see cref="PlanetarySystem.GravityMultiplier"/>).</summary>
        public double GravityMultiplier { get; internal set; } = 1;
        /// <summary>The gravitational constant that acts on this body.</summary>
        public double G => Kepler.G * GravityMultiplier;
        /// <summary>Mean radius in metres.</summary>
        public double Radius { get; set; }
        /// <summary>Behaviour of the Set* editing methods.</summary>
        public EditLock Lock { get; set; } = EditLock.Density;
        /// <summary>Layer mass fractions (defaults to the typical ones of the kind).</summary>
        public Composition Composition { get => _composition ?? Composition.For(_kind); set => _composition = value; }
        internal bool HasComposition => _composition != null;
        /// <summary>Position in metres.</summary>
        public Vector3D Position { get; set; }
        /// <summary>Velocity in m/s.</summary>
        public Vector3D Velocity { get; set; }
        /// <summary>Unit spin axis.</summary>
        public Vector3D SpinAxis { get; set; } = new Vector3D(0, 0, 1);
        /// <summary>Sidereal rotation period in seconds (negative = retrograde, 0 = none).</summary>
        public double SpinPeriod { get; set; } = Kepler.Day;
        /// <summary>Current rotation angle in radians.</summary>
        public double SpinAngle { get; set; }
        /// <summary>Angle between the spin axis and the ecliptic normal, radians. Setting it tilts about X.</summary>
        public double Obliquity
        {
            get => Math.Acos(Math.Max(-1, Math.Min(1, SpinAxis.Normalized.Z)));
            set
            {
                // Keeps the direction the pole leans to; an upright axis leans to ecliptic longitude 90 degrees, like the Earth's.
                double lean = Math.Sqrt(SpinAxis.X * SpinAxis.X + SpinAxis.Y * SpinAxis.Y);
                bool upright = lean < 1e-9 * SpinAxis.Magnitude || lean == 0;
                double x = upright ? 0 : SpinAxis.X / lean, y = upright ? 1 : SpinAxis.Y / lean;
                SpinAxis = new Vector3D(x * Math.Sin(value), y * Math.Sin(value), Math.Cos(value));
            }
        }

        /// <summary>Mean surface (or photosphere) temperature in K.</summary>
        public double SurfaceTemperature { get; set; } = 250;
        /// <summary>Core temperature in K (drives the internal heat flux).</summary>
        public double CoreTemperature { get; set; } = 2000;
        /// <summary>Bond albedo.</summary>
        public double Albedo { get; set; } = 0.3;
        /// <summary>Greenhouse strength: surface T^4 = equilibrium T^4 * (1 + Greenhouse).</summary>
        public double Greenhouse { get; set; }
        /// <summary>Surface magnetic field in tesla, 0 if none.</summary>
        public double MagneticField { get; set; }

        /// <summary>Main colour, 0xAARRGGBB.</summary>
        public uint Color { get; set; } = 0xFF9A8F84;
        /// <summary>Secondary colour (bands, continents), 0xAARRGGBB.</summary>
        public uint Color2 { get; set; } = 0xFF6E655C;
        /// <summary>Atmosphere colour, 0 if none.</summary>
        public uint AtmosphereColor { get; set; }
        /// <summary>Outer ring radius in metres, 0 if the body has no visual ring.</summary>
        public double RingRadius { get; set; }
        /// <summary>Shape a small body kept from the collision it was born in, null = none known (its look decides).</summary>
        public BodyOutline? Outline { get; set; }
        /// <summary>Craters, oldest first.</summary>
        public List<Crater> Craters { get; } = new();
        /// <summary>Past positions, oldest first.</summary>
        public List<Vector3D> Trail { get; } = new();
        /// <summary>Body this one orbits as a satellite; null for bodies integrated on their own.</summary>
        public CelestialBody? Primary { get; set; }
        /// <summary>True while inside the Roche limit of a much larger body.</summary>
        public bool TidalDisruption { get; set; }
        /// <summary>True while this body stands for an active particle cluster.</summary>
        public bool IsCluster { get; internal set; }
        internal bool TidalContact;
        internal Vector3D Recoil;
        /// <summary>Mass this black hole or neutron star has swallowed, kg (part of <see cref="Mass"/>).</summary>
        public double AccretedMass { get; internal set; }

        // Stars.
        /// <summary>Life stage of a star.</summary>
        public StellarStage Stage { get; set; }
        /// <summary>Stellar age in years.</summary>
        public double Age { get; set; }
        /// <summary>Bolometric luminosity in W (stars).</summary>
        public double Luminosity { get; set; }

        // Outputs of the thermal model, also the inputs of a surface model.
        /// <summary>Light per star, refreshed every system step.</summary>
        public List<StarLight> Light { get; } = new();
        /// <summary>Total stellar irradiance in W/m^2.</summary>
        public double Irradiance { get; internal set; }
        /// <summary>Internal heat flux at the surface in W/m^2.</summary>
        public double CoreHeatFlux { get; internal set; }
        /// <summary>Tidal dissipation in W.</summary>
        public double TidalHeating { get; internal set; }
        /// <summary>Current mass loss rate in kg/s (evaporation, comet tail).</summary>
        public double MassLossRate { get; internal set; }
        /// <summary>State factors for the renderer.</summary>
        public BodyState State;
        /// <summary>
        /// Attachment slot for a detailed surface model. While non-null the built-in model leaves
        /// surface temperature, water and atmosphere to it (<see cref="PlanetarySystem.OverrideSurface"/>).
        /// </summary>
        public object? SurfaceModel { get; set; }
        internal double InitialVolatiles = -1;

        // Climate after a blow. A surface model keeps its own veil; these serve a body without one.
        /// <summary>Aerosol high in the air of a body without a surface model.</summary>
        public Surface.AerosolVeil Veil;
        /// <summary>What that veil (and freed carbon dioxide) has done to its temperature so far, K.</summary>
        public double ClimateAnomaly;
        /// <summary>Lasting warming from carbon dioxide freed by impacts, K.</summary>
        public double CarbonWarming;
        /// <summary>Temperature (K, 0 = never struck), carbon dioxide (kg) and time before the first strike.</summary>
        public double StrikeTemperature, StrikeCarbon, StrikeTime;

        /// <summary>Mean density in kg/m^3.</summary>
        public double Density => Radius > 0 ? Mass / (4.0 / 3.0 * Math.PI * Radius * Radius * Radius) : 0;
        /// <summary>Surface escape velocity in m/s.</summary>
        public double EscapeVelocity => Radius > 0 ? Math.Sqrt(2 * G * Mass / Radius) : 0;
        /// <summary>Surface gravity in m/s^2.</summary>
        public double SurfaceGravity => Radius > 0 ? G * Mass / (Radius * Radius) : 0;
        /// <summary>Water and ice mass in kg.</summary>
        public double WaterMass => Mass * Composition.Water;
        /// <summary>Gas and atmosphere mass in kg.</summary>
        public double AtmosphereMass => Mass * Composition.Gas;
        /// <summary>Black body equilibrium temperature under the current irradiance, K.</summary>
        public double EquilibriumTemperature => Math.Pow(Irradiance * (1 - Albedo) / (4 * 5.670374e-8), 0.25);
        /// <summary>Rotation period below which the equator is unbound, s.</summary>
        public double BreakUpPeriod => Mass > 0 ? 2 * Math.PI * Math.Sqrt(Radius * Radius * Radius / (G * Mass)) : 0;
        /// <summary>Flattening (equatorial - polar) / equatorial caused by rotation.</summary>
        public double Oblateness
        {
            get
            {
                if (SpinPeriod == 0 || Mass <= 0 || Kind == BodyKind.BlackHole) return 0;
                double q = BreakUpPeriod / SpinPeriod;
                return Math.Min(1.25 * q * q, 0.45);
            }
        }

        /// <summary>Distance from this body inside which a fluid satellite of the given density is torn apart.</summary>
        public double RocheRadius(double satelliteDensity = 3000) => Kepler.RocheLimit(Radius, Density, satelliteDensity);

        /// <summary>Edits the mass; with a density lock the radius follows.</summary>
        public void SetMass(double mass)
        {
            mass = Math.Max(mass, 1);
            if (Lock == EditLock.Density && Mass > 0) Radius *= Math.Pow(mass / Mass, 1.0 / 3.0);
            Mass = mass;
        }

        /// <summary>Edits the radius; with a density lock the mass follows.</summary>
        public void SetRadius(double radius)
        {
            radius = Math.Max(radius, 1);
            if (Lock == EditLock.Density && Radius > 0) Mass *= Math.Pow(radius / Radius, 3);
            Radius = radius;
        }

        /// <summary>Edits the density; with a radius lock the mass changes, otherwise the radius.</summary>
        public void SetDensity(double density)
        {
            density = Math.Max(density, 1e-3);
            if (Lock == EditLock.Radius) Mass = density * 4.0 / 3.0 * Math.PI * Radius * Radius * Radius;
            else Radius = Math.Pow(Mass / (density * 4.0 / 3.0 * Math.PI), 1.0 / 3.0);
        }

        /// <summary>Changes the water mass; total mass changes with it.</summary>
        public void SetWaterMass(double kg) => SetReservoirs(kg, AtmosphereMass);
        /// <summary>Changes the atmosphere mass; total mass changes with it.</summary>
        public void SetAtmosphereMass(double kg) => SetReservoirs(WaterMass, kg);

        internal void SetReservoirs(double water, double gas)
        {
            var c = Composition;
            double iron = Mass * c.Iron, silicate = Mass * c.Silicate;
            water = Math.Max(water, 0); gas = Math.Max(gas, 0);
            Mass = iron + silicate + water + gas;
            Composition = new Composition(iron, silicate, water, gas);
        }

        /// <summary>Copy without trail and light list; <see cref="Primary"/> is copied by reference.</summary>
        public CelestialBody Clone()
        {
            var b = new CelestialBody
            {
                Id = Id, Name = Name, NameIt = NameIt, Kind = Kind, Mass = Mass, Radius = Radius, Lock = Lock,
                _composition = _composition, Position = Position, Velocity = Velocity, SpinAxis = SpinAxis,
                SpinPeriod = SpinPeriod, SpinAngle = SpinAngle, SurfaceTemperature = SurfaceTemperature,
                Veil = Veil, ClimateAnomaly = ClimateAnomaly, CarbonWarming = CarbonWarming,
                StrikeTemperature = StrikeTemperature, StrikeCarbon = StrikeCarbon, StrikeTime = StrikeTime,
                CoreTemperature = CoreTemperature, Albedo = Albedo, Greenhouse = Greenhouse, MagneticField = MagneticField,
                Color = Color, Color2 = Color2, AtmosphereColor = AtmosphereColor, RingRadius = RingRadius,
                Primary = Primary, TidalDisruption = TidalDisruption, Stage = Stage, Age = Age, Luminosity = Luminosity,
                Irradiance = Irradiance, State = State, AccretedMass = AccretedMass, SurfaceModel = SurfaceModel, InitialVolatiles = InitialVolatiles, Outline = Outline, GravityMultiplier = GravityMultiplier,
            };
            foreach (var c in Craters) b.Craters.Add(c.Clone());
            return b;
        }
    }

    /// <summary>What happened inside a <see cref="PlanetarySystem"/>.</summary>
    public enum PlanetaryEventKind
    {
        /// <summary>A small body hit a large one and left a crater.</summary>
        Crater,
        /// <summary>Two comparable bodies are colliding.</summary>
        GiantImpact,
        /// <summary>Two bodies merged (or one was swallowed).</summary>
        Merge,
        /// <summary>A body entered the Roche limit.</summary>
        RocheDisruption,
        /// <summary>A particle cluster settled back into bodies.</summary>
        ClusterSettled,
        /// <summary>A star exploded.</summary>
        Supernova,
        /// <summary>A star changed life stage.</summary>
        StageChanged,
        /// <summary>A body that gathered its surroundings has become a planet.</summary>
        PlanetFormed,
        /// <summary>A small body broke up and burst in the air, leaving no crater.</summary>
        Airburst,
    }

    /// <summary>Event raised by a <see cref="PlanetarySystem"/>.</summary>
    public sealed class PlanetaryEvent
    {
        /// <summary>Kind of event.</summary>
        public PlanetaryEventKind Kind;
        /// <summary>Simulation time in seconds.</summary>
        public double Time;
        /// <summary>Larger body.</summary>
        public CelestialBody Target = null!;
        /// <summary>Smaller body (state at the moment of contact).</summary>
        public CelestialBody? Impactor;
        /// <summary>Impact point.</summary>
        public Vector3D Position;
        /// <summary>Relative speed, m/s.</summary>
        public double RelativeSpeed;
        /// <summary>Angle between relative velocity and local horizontal, radians (pi/2 = head on).</summary>
        public double ImpactAngle;
        /// <summary>Energy in J.</summary>
        public double Energy;
        /// <summary>Crater created, if any.</summary>
        public Crater? Crater;
        /// <summary>Height of an airburst above the ground, m.</summary>
        public double Altitude;
    }
}
