using System;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter
{
    /// <summary>Sides of the world bounds that are solid; the others kill particles that cross them.</summary>
    [Flags]
    public enum MatterBounds { None = 0, MinX = 1, MaxX = 2, MinY = 4, MaxY = 8, MinZ = 16, MaxZ = 32, All = 63 }

    /// <summary>Bits of <see cref="MatterWorld.State"/>.</summary>
    [Flags]
    public enum MatterState : byte { None = 0, Alive = 1, Fixed = 2, Sleeping = 4, Gas = 8, Liquid = 16, Detonated = 32, Burning = 64, Burnt = 128 }

    /// <summary>What to do when a new body overlaps existing particles.</summary>
    public enum MatterOverlap
    {
        /// <summary>Do not add anything.</summary>
        Reject,
        /// <summary>Leave out the points that would overlap.</summary>
        Carve,
    }

    /// <summary>Configuration of a <see cref="MatterWorld"/>.</summary>
    public sealed class MatterWorldSettings
    {
        /// <summary>2 (z locked to zero) or 3.</summary>
        public int Dimensions { get; set; } = 3;
        /// <summary>Particle spacing h, metres.</summary>
        public float Spacing { get; set; } = 0.05f;
        /// <summary>Highest elastic wave speed simulated, m/s. Sets the time step.</summary>
        public float SoundSpeedLimit { get; set; } = 250f;
        /// <summary>m/s^2.</summary>
        public Vector3 Gravity { get; set; } = new Vector3(0, -9.81f, 0);
        /// <summary>Lower corner of the world.</summary>
        public Vector3 BoundsMin { get; set; } = new Vector3(-1000, 0, -1000);
        /// <summary>Upper corner of the world.</summary>
        public Vector3 BoundsMax { get; set; } = new Vector3(1000, 1000, 1000);
        /// <summary>Which sides are solid.</summary>
        public MatterBounds SolidBounds { get; set; } = MatterBounds.MinY;
        /// <summary>Friction coefficient of solid bounds.</summary>
        public float GroundFriction { get; set; } = 0.6f;
        /// <summary>Maximum number of particles.</summary>
        public int Capacity { get; set; } = 200_000;
        /// <summary>Multiplier of conduction, cooling and burning rates.</summary>
        public float ThermalRateScale { get; set; } = 1f;
        /// <summary>Whether resting particles stop being simulated.</summary>
        public bool AllowSleeping { get; set; } = true;
        /// <summary>
        /// Whether detonation gas that has spent its energy leaves the world (into the
        /// atmosphere, recorded in <see cref="MatterLedger.MassVented"/>).
        /// </summary>
        public bool VentSpentGas { get; set; } = true;
        /// <summary>Air density for drag on exposed particles, kg/m^3. Zero for vacuum.</summary>
        public float AirDensity { get; set; } = 1.225f;
        /// <summary>Velocity of the air, m/s.</summary>
        public Vector3 Wind { get; set; }
        /// <summary>Temperature of the surroundings, K.</summary>
        public float AmbientTemperature { get; set; } = 293f;
        /// <summary>
        /// A <see cref="SoundSpeedLimit"/> at which a structure holds up under its own
        /// weight. Stiffness is capped by that speed, so beams sag and slender walls
        /// buckle when it is too low; cost per simulated second grows in proportion.
        /// The density of the structure cancels out; <paramref name="loadRatio"/> says
        /// how much weight a member carries compared with its own.
        /// </summary>
        /// <param name="height">Total height, m.</param>
        /// <param name="thinnestMember">Thickness of the thinnest load bearing part, m.</param>
        /// <param name="longestSpan">Longest unsupported horizontal stretch, m (0 if none).</param>
        /// <param name="loadRatio">Carried weight over own weight.</param>
        /// <param name="gravity">m/s^2.</param>
        public static float SuggestSoundSpeedLimit(float height, float thinnestMember, float longestSpan = 0f, float loadRatio = 3f,
            float gravity = 9.81f)
        {
            double t = Math.Max(1e-4, thinnestMember), h = Math.Max(0, height), span = Math.Max(0, longestSpan);
            double weight = Math.Abs(gravity) * (1.0 + Math.Max(0, loadRatio));
            double buckling = 5 * weight * h * h * h / (t * t);      // Euler, free top
            double sag = 50 * weight * span * span * span / (t * t); // deflection under about 0.5 % of the span
            return (float)Math.Min(3000, Math.Max(150, Math.Sqrt(Math.Max(buckling, sag))));
        }

        /// <summary>
        /// Uses vector instructions for bonds where the processor has them. Off gives
        /// the scalar solver, which differs only by rounding.
        /// </summary>
        public bool UseSimd { get; set; } = true;
        /// <summary>Threads stepping the world; 0 uses one per core, or one per performance core on macOS.</summary>
        public int Threads { get; set; }
    }

    /// <summary>What happened.</summary>
    public enum MatterEventKind : byte { BondBroken, Impact, Detonation, Spark, Scrape }

    /// <summary>A visual effect cue produced by the solver.</summary>
    public struct MatterEvent
    {
        /// <summary>Kind of event.</summary>
        public MatterEventKind Kind;
        /// <summary>Where.</summary>
        public Vector3 Position;
        /// <summary>Velocity of the particle involved.</summary>
        public Vector3 Velocity;
        /// <summary>Impact speed (m/s), released energy (J) or plastic strain, depending on the kind.</summary>
        public float Intensity;
        /// <summary>Registry index of the material.</summary>
        public ushort Material;
    }

    /// <summary>How a body moves as a whole: see <see cref="MatterWorld.TryMotion"/>.</summary>
    public readonly record struct MatterMotion(System.Numerics.Vector3 Centre, System.Numerics.Vector3 Velocity, System.Numerics.Vector3 Spin,
        System.Numerics.Vector3 Axis, float Length);

    /// <summary>Summary of one body.</summary>
    public struct MatterBodyStats
    {
        /// <summary>Alive particles.</summary>
        public int Count;
        /// <summary>Bounding box.</summary>
        public Vector3 Min, Max;
        /// <summary>Centre of mass.</summary>
        public Vector3 CenterOfMass;
        /// <summary>Mass weighted mean velocity.</summary>
        public Vector3 MeanVelocity;
        /// <summary>kg.</summary>
        public float Mass;
        /// <summary>J.</summary>
        public float KineticEnergy;
        /// <summary>Fraction of initial bonds broken.</summary>
        public float Damage;
    }

    /// <summary>World energy totals in joules.</summary>
    public struct MatterEnergies
    {
        /// <summary>Motion.</summary>
        public double Kinetic;
        /// <summary>Stored in stretched or compressed bonds and contacts.</summary>
        public double Elastic;
        /// <summary>Heat above ambient temperature.</summary>
        public double Thermal;
        /// <summary>Unreleased explosive energy.</summary>
        public double Chemical;
        /// <summary>Internal energy of detonation gas.</summary>
        public double Gas;
        /// <summary>Sum of the above.</summary>
        public double Total => Kinetic + Elastic + Thermal + Chemical + Gas;
    }

    /// <summary>A double precision 3-vector used by the ledger.</summary>
    public struct MatterVector
    {
        /// <summary>Components.</summary>
        public double X, Y, Z;
        internal void Add(double x, double y, double z) { X += x; Y += y; Z += z; }
        /// <inheritdoc/>
        public override string ToString() => $"({X:g6}, {Y:g6}, {Z:g6})";
    }

    /// <summary>
    /// Bookkeeping of everything that entered or left the world. Mass in the world always
    /// equals MassAdded - MassOutOfBounds - MassErased - MassVented - MassBurned.
    /// </summary>
    public struct MatterLedger
    {
        /// <summary>kg spawned.</summary>
        public double MassAdded;
        /// <summary>kg that left through open bounds.</summary>
        public double MassOutOfBounds;
        /// <summary>kg removed by the user.</summary>
        public double MassErased;
        /// <summary>kg of spent detonation gas released to the atmosphere.</summary>
        public double MassVented;
        /// <summary>Momentum carried by spawned particles, kg m/s.</summary>
        public MatterVector MomentumAdded;
        /// <summary>Momentum carried away by removed particles.</summary>
        public MatterVector MomentumRemoved;
        /// <summary>Impulse of gravity.</summary>
        public MatterVector ImpulseGravity;
        /// <summary>Impulse of solid bounds.</summary>
        public MatterVector ImpulseBounds;
        /// <summary>Impulse of anchored and sleeping particles on moving ones.</summary>
        public MatterVector ImpulseSupports;
        /// <summary>Impulse of user tools (push, pull, explosion, set velocity).</summary>
        public MatterVector ImpulseUser;
        /// <summary>Impulse of air drag, rest damping and falling asleep.</summary>
        public MatterVector ImpulseDrag;
        /// <summary>kg turned into flame and smoke by burning.</summary>
        public double MassBurned;
        /// <summary>J released by combustion.</summary>
        public double EnergyCombustion;
        /// <summary>J radiated to the surroundings.</summary>
        public double EnergyRadiated;
        /// <summary>kg currently in the world according to this ledger.</summary>
        public double MassPresent => MassAdded - MassOutOfBounds - MassErased - MassVented - MassBurned;
    }

    /// <summary>Result of a ray cast.</summary>
    public struct MatterHit
    {
        /// <summary>Particle index.</summary>
        public int Index;
        /// <summary>Body id.</summary>
        public int Body;
        /// <summary>Distance along the ray.</summary>
        public float Distance;
        /// <summary>Hit point.</summary>
        public Vector3 Point;
    }

    /// <summary>Everything about one particle.</summary>
    public struct MatterProbe
    {
        /// <summary>Position.</summary>
        public Vector3 Position;
        /// <summary>Velocity.</summary>
        public Vector3 Velocity;
        /// <summary>Material.</summary>
        public MatterMaterial Material;
        /// <summary>kg.</summary>
        public float Mass;
        /// <summary>K.</summary>
        public float Temperature;
        /// <summary>0..1.</summary>
        public float Damage;
        /// <summary>Current number of bonds.</summary>
        public int Bonds;
        /// <summary>Body id.</summary>
        public int Body;
        /// <summary>State bits.</summary>
        public MatterState State;
    }
}

namespace Artemis.Matter
{
    /// <summary>Kind of a <see cref="MatterJoint"/>.</summary>
    public enum MatterJointKind { Pin, Spring, Motor, Torsion, Slide }

    /// <summary>A breakable connection between two bodies, or a body and the world.</summary>
    public sealed class MatterJoint
    {
        /// <summary>Id in its world.</summary>
        public int Id { get; internal set; }
        /// <summary>Kind.</summary>
        public MatterJointKind Kind { get; internal set; }
        /// <summary>First body, -1 for the world.</summary>
        public int BodyA { get; internal set; }
        /// <summary>Second body, -1 for the world.</summary>
        public int BodyB { get; internal set; }
        /// <summary>Current end at body A.</summary>
        public System.Numerics.Vector3 PointA { get; internal set; }
        /// <summary>Current end at body B.</summary>
        public System.Numerics.Vector3 PointB { get; internal set; }
        /// <summary>Rest length of a spring, or the longest travel of a slide, m.</summary>
        public float RestLength { get; set; }
        /// <summary>Stiffness of a spring, or of the one that runs a slide back, N/m.</summary>
        public float Stiffness { get; set; }
        /// <summary>Damping of a spring, or of a slide on its way out, N s/m.</summary>
        public float Damping { get; set; }
        /// <summary>Motor speed, rad/s of B relative to A about <see cref="Axis"/>; the speed at which a slide runs back, m/s.</summary>
        public float TargetSpeed { get; set; }
        /// <summary>
        /// Motor torque limit, N m (N m per metre of depth is not implied: 2D bodies are one spacing thick), or the force
        /// that holds a slide in its place, N.
        /// </summary>
        public float MaxTorque { get; set; }
        /// <summary>Angle turned by B relative to A since creation, rad (motors and torsion springs).</summary>
        public float Angle { get; internal set; }
        /// <summary>How far body B of a slide has gone back against <see cref="Axis"/>, m.</summary>
        public float Travel => Kind == MatterJointKind.Slide ? Angle : 0;
        /// <summary>Angle at which a torsion spring is relaxed, rad.</summary>
        public float RestAngle { get; set; }
        /// <summary>
        /// Axis of a motor or torsion spring (z in 2D). It turns with body A, if there is one; setting it
        /// gives the axis for the present pose. For a slide the way forward as it was at creation, which turns with body B.
        /// </summary>
        public System.Numerics.Vector3 Axis { get; set; } = System.Numerics.Vector3.UnitZ;
        /// <summary>Force (N) that breaks a pin, slide or spring, torque (N m) that breaks a motor or torsion spring.</summary>
        public float BreakLoad { get; set; } = float.PositiveInfinity;
        /// <summary>Force or torque of the last substep.</summary>
        public float Load { get; internal set; }
        /// <summary>Whether it has broken.</summary>
        public bool Broken { get; internal set; }
        /// <summary>
        /// A torsion spring that acts as a pure couple, turning each body about its own centre of mass, so
        /// that it pushes neither: for a servo between bodies that are free to move. Not part of the saved state: whoever drives the joint sets it again.
        /// </summary>
        public bool AboutCentres { get; set; }
    }
}
