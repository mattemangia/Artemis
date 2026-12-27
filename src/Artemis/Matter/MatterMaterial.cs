namespace Artemis.Matter
{
    /// <summary>Broad family of a material, used to group presets in an editor.</summary>
    public enum MatterCategory { Metal, Ceramic, Rock, Construction, Glass, Polymer, Composite, Wood, Organic, Granular, Liquid, Explosive, Special }

    /// <summary>Behaviour of the particles of a material.</summary>
    public enum MatterPhase { Solid, Granular, Liquid, Gas, Explosive }

    /// <summary>
    /// Physical description of a material, SI units. Instances are editable; call
    /// <see cref="MatterWorld.RefreshMaterials"/> after changing one that is in use.
    /// </summary>
    public sealed class MatterMaterial
    {
        /// <summary>Stable identifier, for example "steel_mild".</summary>
        public string Id { get; set; } = "";
        /// <summary>English name.</summary>
        public string Name { get; set; } = "";
        /// <summary>Italian name.</summary>
        public string NameIt { get; set; } = "";
        /// <summary>Family.</summary>
        public MatterCategory Category { get; set; }
        /// <summary>Behaviour.</summary>
        public MatterPhase Phase { get; set; }
        /// <summary>kg/m^3.</summary>
        public float Density { get; set; } = 1000f;
        /// <summary>Pa. For loose and liquid materials it sets the contact stiffness.</summary>
        public float YoungsModulus { get; set; } = 1e8f;
        /// <summary>Pa. Stress at which bonds start to flow plastically (ductile materials).</summary>
        public float YieldStrength { get; set; }
        /// <summary>Pa. Ultimate tensile stress.</summary>
        public float TensileStrength { get; set; }
        /// <summary>Plastic strain a bond survives before breaking. Below 0.01 the material is brittle.</summary>
        public float Ductility { get; set; }
        /// <summary>
        /// J/m^2 needed to open a crack in a brittle material. A bond coarser than the
        /// material's own process zone softens gradually instead of snapping, so that
        /// the energy to break a wall does not depend on the particle spacing.
        /// </summary>
        public float FractureEnergy { get; set; }
        /// <summary>
        /// 0..1: how much a particle's other bonds weaken once one of them breaks. A
        /// lattice understates the stress at a crack tip; glass needs this for cracks
        /// to run and branch instead of stopping next to the impact. It does not
        /// change the strength of an unbroken piece.
        /// </summary>
        public float NotchSensitivity { get; set; }
        /// <summary>
        /// A fibrous wood that never yields: it flexes, springs back, and past its breaking
        /// strain cracks right across.
        /// </summary>
        public bool Splinters { get; set; }
        /// <summary>
        /// m. When not zero, the first break of a piece cuts it into radial cracks and
        /// rings around that point, the innermost this wide: annealed glass.
        /// </summary>
        public float ShardSize { get; set; }

        /// <summary>
        /// Mean size in metres of the blocks that stone, concrete and the like break into, 0 for none. The blocks
        /// are Voronoi cells: cracks run between them more easily than through them. Cells twice and half this size lie
        /// over them, so that what is left is of every size. Never smaller than about two spacings.
        /// </summary>
        public float BlockSize { get; set; }
        /// <summary>
        /// m. When not zero, the first break of a piece crumbles all of it into dice about
        /// this wide (never less than about two particles): tempered glass.
        /// </summary>
        public float DiceSize { get; set; }
        /// <summary>Compressive strength as a multiple of the tensile strength.</summary>
        public float CompressionFactor { get; set; } = 4f;
        /// <summary>Random spread of bond strength, 0..1.</summary>
        public float StrengthVariation { get; set; } = 0.05f;
        /// <summary>Coulomb friction coefficient.</summary>
        public float Friction { get; set; } = 0.5f;
        /// <summary>Coefficient of restitution of contacts, 0..1.</summary>
        public float Restitution { get; set; } = 0.3f;
        /// <summary>Pa. Weak attraction between unbonded particles.</summary>
        public float Cohesion { get; set; }
        /// <summary>K.</summary>
        public float MeltingPoint { get; set; } = 1e9f;
        /// <summary>K. Zero means not flammable / not heat sensitive.</summary>
        public float IgnitionPoint { get; set; }
        /// <summary>J/(kg K).</summary>
        public float SpecificHeat { get; set; } = 1000f;
        /// <summary>W/(m K).</summary>
        public float ThermalConductivity { get; set; } = 1f;
        /// <summary>m/s. Zero for inert materials.</summary>
        public float DetonationVelocity { get; set; }
        /// <summary>J/kg. Zero for inert materials.</summary>
        public float DetonationEnergy { get; set; }
        /// <summary>Impact speed (m/s) that sets off an explosive. Zero means impact insensitive.</summary>
        public float TriggerSpeed { get; set; }
        /// <summary>Johnson-Cook strain rate coefficient C: strength scales by 1 + C ln(strain rate / 1 s^-1).</summary>
        public float RateSensitivity { get; set; } = 0.015f;
        /// <summary>Johnson-Cook thermal exponent m: strength scales by 1 - T*^m, T* = homologous temperature.</summary>
        public float ThermalSoftening { get; set; } = 1f;
        /// <summary>Fraction of critical damping along a bond.</summary>
        public float Damping { get; set; } = 0.06f;
        /// <summary>Dynamic viscosity of the liquid (or molten) state, Pa s.</summary>
        public float Viscosity { get; set; }
        /// <summary>Temperature a freshly spawned particle has, K. Zero means ambient.</summary>
        public float SpawnTemperature { get; set; }
        /// <summary>J/kg released by burning. Zero for materials that do not burn.</summary>
        public float CombustionEnergy { get; set; }
        /// <summary>Seconds a particle burns at thermal rate scale 1.</summary>
        public float BurnTime { get; set; }
        /// <summary>Flame temperature, K.</summary>
        public float BurnTemperature { get; set; } = 1200f;
        /// <summary>Fraction of the mass left behind after burning.</summary>
        public float AshFraction { get; set; } = 0.05f;
        /// <summary>Id of the material left behind after burning.</summary>
        public string Residue { get; set; } = "ash";
        /// <summary>0xAARRGGBB.</summary>
        public uint Color { get; set; } = 0xFF808080;
        /// <summary>Per particle brightness jitter suggested to the renderer, 0..1.</summary>
        public float ColorVariation { get; set; } = 0.05f;
        /// <summary>Rendering hint, 0..1.</summary>
        public float Metallic { get; set; }
        /// <summary>Rendering hint, 0..1.</summary>
        public float Roughness { get; set; } = 0.8f;
        /// <summary>Rendering hint, 0..1.</summary>
        public float Opacity { get; set; } = 1f;

        /// <summary>A copy that can be customised and registered under another id.</summary>
        public MatterMaterial Clone() => (MatterMaterial)MemberwiseClone();

        /// <inheritdoc/>
        public override string ToString() => Id;
    }
}
