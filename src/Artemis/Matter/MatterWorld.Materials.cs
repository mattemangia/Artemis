using System;
using System.Collections.Generic;

namespace Artemis.Matter
{
    // Per material and per material pair constants. Only the materials actually used
    // in the world take part, so the pair table stays small.
    public sealed partial class MatterWorld
    {
        // Share of the soft side's breaking stretch at which it comes off bone.
        private const float TissueGrip = 0.3f;

        // Splintering wood: how many times its real breaking strain a fibre takes, the same at
        // any stiffness of the world (the strain of a bent beam is its curvature, and a soft
        // lattice already bends it far), how far past it the fibre is gone, and how much more
        // it takes to crush than to tear.
        private const float WoodSnap = 4.5f, WoodTail = 1.15f, WoodCrush = 8f;

        // Share of that strain that the long fibres of slender members take: they carry the load until
        // they tear, and then the softer lattice under them goes at once.
        private const float FibreSnap = 0.3f;

        private struct MaterialInfo
        {
            public float Mass, HeatCapacity;      // kg, J/K per particle
            public float Stiffness;               // bond / contact spring, N/m
            public float Yield, Ultimate, Tensile, Ductility, CompressionFactor, Variation;
            public float Softening;               // failure strain / strength strain of brittle bonds
            public float Notch;                   // bond strength kept by a particle that has cracked
            public float Shard, Dice, Block;      // sizes of the fracture pattern, 0 = none
            public float Friction, Restitution, CohesionForce, Damping, Diffusivity, Viscosity;
            public float Melting, Ignition, Trigger, DetonationVelocity, Energy; // Energy: J per particle
            public float Rate, SofteningExponent, SpawnTemperature, TensileStress;
            public float Combustion, BurnTime, BurnTemperature, AshFraction;
            public float Shatters, Chips;     // energy of a small hard thing that does it, J
            public bool Hard, Crumbles, Cullet;
            public bool Bonded, Liquid, Explosive, Brittle, Metal, Tissue, Supple, Splinters;
        }

        private struct Pair
        {
            // The first four are read together by the vector bond loop.
            public float K;                       // bond stiffness
            public float Damp;                    // bond damping, N s/m
            public float LimitT, LimitC;
            public float Yield, Ultimate, Ductility, InvCf, Rate, Softening;
            public float ContactK, ContactDamp, Friction, Cohesion, Conduction, Viscous;
        }

        private readonly List<int> _used = new List<int>();   // local -> registry index
        private readonly Dictionary<int, int> _local = new Dictionary<int, int>();
        private MaterialInfo[] _info = Array.Empty<MaterialInfo>();
        private bool _anySupple;
        private Pair[] _pairs = Array.Empty<Pair>();
        private float _maxDiffusion = 1e-9f;

        // Local index of a material, extending the tables if it is new to this world.
        private int Use(MatterMaterial material)
        {
            int global = MatterMaterials.IndexOf(material);
            if (_local.TryGetValue(global, out int local)) return local;
            _used.Add(global);
            _local[global] = _used.Count - 1;
            RefreshMaterials();
            return _used.Count - 1;
        }

        /// <summary>Rebuilds the derived constants; call after editing a material that is in use.</summary>
        public void RefreshMaterials()
        {
            int n = _used.Count;
            _info = new MaterialInfo[n];
            _anySupple = false;
            _pairs = new Pair[n * n];
            float stiffnessFactor = _dim == 2 ? (float)(Math.Sqrt(3) / 2) : (float)(1 / Math.Sqrt(2));
            for (int i = 0; i < n; i++)
            {
                MatterMaterial m = MatterMaterials.ByIndex(_used[i]);
                float density = Math.Max(1f, m.Density);
                float young = Math.Max(1e3f, m.YoungsModulus);
                double effective = Math.Min(young, density * (double)_c * _c);
                float scale = (float)Math.Sqrt(young / effective);
                float Rescale(float strain) => Math.Min(strain * scale, Math.Max(0.25f, strain));

                ref MaterialInfo d = ref _info[i];
                d.Mass = density * _cellVolume;
                d.HeatCapacity = d.Mass * Math.Max(1f, m.SpecificHeat);
                d.Stiffness = (float)(effective * _h) * stiffnessFactor;
                d.Bonded = m.Phase == MatterPhase.Solid || m.Phase == MatterPhase.Explosive;
                d.Liquid = m.Phase == MatterPhase.Liquid;
                d.Explosive = m.Phase == MatterPhase.Explosive;
                d.Brittle = m.Ductility < 0.01f;
                float yield = Math.Max(1e-5f, m.YieldStrength / young);
                float tensile = Math.Max(yield, m.TensileStrength / young);
                d.Yield = Rescale(yield);
                d.Ultimate = Math.Max(d.Yield, Rescale(tensile));
                d.Tensile = Rescale(tensile);
                d.TensileStress = m.TensileStrength;
                d.Ductility = d.Brittle ? 0f : Rescale(m.Ductility);
                // Wood, cast iron and laminates splinter: the soft lattice must not turn
                // their little plastic strain into a long rubbery stretch.
                if (m.Ductility < 0.05f) d.Ductility = Math.Min(d.Ductility, Math.Max(m.Ductility, 0.5f * d.Ultimate));
                d.CompressionFactor = Math.Max(0.1f, m.CompressionFactor);
                float strengthStress = Math.Max(1f, m.TensileStrength);
                d.Softening = !d.Brittle ? 1f
                    : Math.Max(1f, Math.Min(12f, 2f * m.FractureEnergy * young / (strengthStress * strengthStress * _h)));
                // Wood never flows: it flexes, springs back, and past its strength it cracks.
                if (m.Splinters)
                {
                    d.Brittle = true;
                    d.Ductility = 0f;
                    d.Tensile = WoodSnap * m.TensileStrength / young;
                    d.Softening = WoodTail;
                    d.CompressionFactor *= WoodCrush;
                }
                d.Splinters = m.Splinters;
                d.Notch = 1f - Math.Max(0f, Math.Min(0.9f, m.NotchSensitivity));
                d.Shard = Math.Max(0f, m.ShardSize);
                d.Block = Math.Max(0f, m.BlockSize);
                d.Dice = Math.Max(0f, m.DiceSize);
                d.Variation = Math.Max(0f, Math.Min(0.9f, m.StrengthVariation));
                d.Friction = Math.Max(0f, m.Friction);
                d.Restitution = Math.Max(0.01f, Math.Min(1f, m.Restitution));
                d.CohesionForce = m.Cohesion * _h * _h;
                d.Damping = Math.Max(0f, Math.Min(0.5f, m.Damping));
                d.Diffusivity = m.ThermalConductivity / (density * Math.Max(1f, m.SpecificHeat));
                d.Viscosity = Math.Max(0f, m.Viscosity);
                d.Melting = Math.Max(100f, m.MeltingPoint);
                d.Ignition = m.IgnitionPoint;
                d.Trigger = m.TriggerSpeed;
                d.DetonationVelocity = m.DetonationVelocity;
                d.Energy = m.DetonationEnergy * d.Mass;
                d.Rate = Math.Max(0f, m.RateSensitivity);
                d.SofteningExponent = Math.Max(0.1f, m.ThermalSoftening);
                d.SpawnTemperature = m.SpawnTemperature;
                d.Combustion = m.CombustionEnergy;
                d.BurnTime = Math.Max(1e-3f, m.BurnTime);
                d.BurnTemperature = m.BurnTemperature;
                d.AshFraction = Math.Max(0f, Math.Min(1f, m.AshFraction));
                d.Metal = m.Category == MatterCategory.Metal;
                d.Tissue = m.Category == MatterCategory.Organic;
                d.Supple = d.Bonded && m.YoungsModulus < 7e6f;
                d.Hard = m.YoungsModulus >= 1e9f;
                d.Cullet = m.Id == "glass_shards";
                // Laminated glass holds together on its film.
                d.Crumbles = m.Category == MatterCategory.Glass && m.Phase == MatterPhase.Solid && m.Id != "glass_laminated";
                StrikeEnergies(m, out d.Shatters, out d.Chips);
                _anySupple |= d.Supple;
            }

            float laplace = (_dim == 2 ? 2f / 3f : 0.5f) / (_h * _h);
            _maxDiffusion = 1e-9f;
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                {
                    ref MaterialInfo a = ref _info[i];
                    ref MaterialInfo b = ref _info[j];
                    ref Pair p = ref _pairs[i * n + j];
                    // Every expression is symmetric in (a, b): both ends of a bond must agree bit for bit.
                    float k = 2f * (a.Stiffness * b.Stiffness) / (a.Stiffness + b.Stiffness);
                    float reduced = (a.Mass * b.Mass) / (a.Mass + b.Mass);
                    float critical = 2f * (float)Math.Sqrt(k * reduced);
                    p.K = k;
                    p.Damp = Math.Min(a.Damping, b.Damping) * 2f * critical;
                    bool brittle = a.Brittle || b.Brittle;
                    p.Yield = Math.Min(a.Yield, b.Yield);
                    p.Ultimate = Math.Min(a.Ultimate, b.Ultimate);
                    p.Ductility = brittle ? 0f : Math.Min(a.Ductility, b.Ductility);
                    float cf = Math.Min(a.CompressionFactor, b.CompressionFactor);
                    p.LimitT = brittle ? Math.Min(a.Tensile, b.Tensile) : p.Yield;
                    p.LimitC = Math.Min(0.45f, brittle ? p.LimitT * cf : p.Yield * Math.Min(cf, 1.6f));
                    // Soft tissue grips bone and stretches with it: the joint between them gives
                    // way at a share of the tissue's own stretch, not at the bone's tiny one,
                    // which tore the flesh off a mannequin that merely fell over.
                    if (a.Tissue && b.Tissue && a.Brittle != b.Brittle)
                    {
                        p.LimitT = TissueGrip * (a.Brittle ? b : a).Tensile;
                        p.LimitC = Math.Min(0.45f, p.LimitT * cf);
                    }
                    p.InvCf = 1f / Math.Max(0.5f, cf);
                    p.Softening = Math.Min(a.Softening, b.Softening);
                    p.Rate = 0.5f * (a.Rate + b.Rate);
                    float e = (float)Math.Log(Math.Sqrt(a.Restitution * b.Restitution));
                    float zeta = -e / (float)Math.Sqrt(Math.PI * Math.PI + e * e);
                    p.ContactK = k;
                    p.ContactDamp = zeta * critical;
                    p.Friction = (float)Math.Sqrt(a.Friction * b.Friction);
                    p.Cohesion = Math.Min(a.CohesionForce, b.CohesionForce);
                    float sum = a.Diffusivity + b.Diffusivity;
                    p.Conduction = sum > 0 ? 2f * (a.Diffusivity * b.Diffusivity) / sum * laplace : 0f;
                    _maxDiffusion = Math.Max(_maxDiffusion, p.Conduction);
                    float viscosity = a.Viscosity > 0 && b.Viscosity > 0 ? (float)Math.Sqrt(a.Viscosity * b.Viscosity) : Math.Max(a.Viscosity, b.Viscosity);
                    p.Viscous = viscosity * _h;
                }
        }
    }
}
