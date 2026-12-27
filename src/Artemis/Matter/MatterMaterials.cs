using System;
using System.Collections.Generic;

namespace Artemis.Matter
{
    /// <summary>
    /// Registry of material presets. A material's index in this registry is what
    /// <see cref="MatterWorld.Material"/> stores per particle.
    /// </summary>
    public static partial class MatterMaterials
    {
        private static readonly List<MatterMaterial> List = new List<MatterMaterial>();
        private static readonly Dictionary<string, int> Index = new Dictionary<string, int>(StringComparer.Ordinal);
        private static readonly object Gate = new object();

        /// <summary>All registered materials, in index order.</summary>
        public static IReadOnlyList<MatterMaterial> All => List;

        /// <summary>The material with the given id. Throws if unknown.</summary>
        public static MatterMaterial ById(string id) => List[Index[id]];

        /// <summary>Looks a material up by id. An id ending in "~NN" is the thinned variant of a material
        /// (see <see cref="Thinned"/>) and one ending in "@NN" a lighter one (see <see cref="Lighter"/>), made when
        /// first asked for.</summary>
        public static bool TryGet(string id, out MatterMaterial material)
        {
            bool found = Index.TryGetValue(id, out int i);
            material = found ? List[i] : null!;
            if (found) return true;
            int at = id.LastIndexOfAny(Marks);
            if (at <= 0 || !int.TryParse(id.AsSpan(at + 1), out int number) || number < 1 || number > (id[at] == '~' ? 99 : LightestStep)
                || !Index.TryGetValue(id.Substring(0, at), out int whole)) return false;
            material = id[at] == '~' ? Thinned(List[whole], number) : Lighter(List[whole], number);
            return true;
        }

        private static readonly char[] Marks = { '~', '@' };

        /// <summary>How much lighter each step of <see cref="Lighter"/> is, and the last of them.</summary>
        public const float LighterRatio = 1.4f;
        /// <summary>The last step of <see cref="Lighter"/>.</summary>
        public const int LightestStep = 40;

        /// <summary>
        /// A material of the same stiffness and strength, but <paramref name="step"/> times <see cref="LighterRatio"/>
        /// lighter: for things finer than a particle, whose particles must weigh what the thing does.
        /// </summary>
        public static MatterMaterial Lighter(MatterMaterial whole, int step)
        {
            if (whole == null) throw new ArgumentNullException(nameof(whole));
            string id = whole.Id + "@" + step;
            lock (Gate)
            {
                if (Index.TryGetValue(id, out int i)) return List[i];
                MatterMaterial m = whole.Clone();
                m.Id = id;
                m.Density = whole.Density / (float)Math.Pow(LighterRatio, step);
                Register(m);
                return m;
            }
        }

        /// <summary>
        /// A material that fills only <paramref name="percent"/> of its volume: density, stiffness and strength
        /// scaled together. A member drawn thicker than it is, to keep two particle layers, then weighs and
        /// carries what its true section does.
        /// </summary>
        public static MatterMaterial Thinned(MatterMaterial whole, int percent)
        {
            if (whole == null) throw new ArgumentNullException(nameof(whole));
            string id = whole.Id + "~" + percent;
            lock (Gate)
            {
                if (Index.TryGetValue(id, out int i)) return List[i];
                float share = percent / 100f;
                MatterMaterial m = whole.Clone();
                m.Id = id;
                m.Density *= share;
                m.YoungsModulus *= share;
                m.YieldStrength *= share;
                m.TensileStrength *= share;
                m.FractureEnergy *= share;
                Register(m);
                return m;
            }
        }

        /// <summary>Material stored at a registry index.</summary>
        public static MatterMaterial ByIndex(int index) => List[index];

        /// <summary>Registry index of a material, registering it if necessary.</summary>
        public static int IndexOf(MatterMaterial material)
        {
            lock (Gate)
            {
                if (Index.TryGetValue(material.Id, out int i) && ReferenceEquals(List[i], material))
                    return i;
                return Register(material);
            }
        }

        /// <summary>Adds a custom material (or replaces the one with the same id) and returns its index.</summary>
        public static int Register(MatterMaterial material)
        {
            if (material == null) throw new ArgumentNullException(nameof(material));
            lock (Gate)
            {
                if (Index.TryGetValue(material.Id, out int i))
                {
                    List[i] = material;
                    return i;
                }
                if (List.Count >= 4096) throw new InvalidOperationException("Too many materials.");
                List.Add(material);
                Index[material.Id] = List.Count - 1;
                return List.Count - 1;
            }
        }

        private static MatterMaterial Add(string id, string name, string it, MatterCategory cat, MatterPhase phase,
            float density, float youngGPa, float yieldMPa, float tensileMPa, float ductility, float compression,
            uint color, float melt, float cp, float conductivity)
        {
            var m = new MatterMaterial
            {
                Id = id, Name = name, NameIt = it, Category = cat, Phase = phase, Density = density,
                YoungsModulus = youngGPa * 1e9f, YieldStrength = yieldMPa * 1e6f, TensileStrength = tensileMPa * 1e6f,
                Ductility = ductility, CompressionFactor = compression, Color = color, MeltingPoint = melt,
                SpecificHeat = cp, ThermalConductivity = conductivity,
            };
            Register(m);
            return m;
        }

        private static void Metal(string id, string name, string it, float density, float e, float yield, float tensile,
            float ductility, float rate, float softening, uint color, float melt, float cp, float cond, float roughness = 0.4f)
        {
            var m = Add(id, name, it, MatterCategory.Metal, MatterPhase.Solid, density, e, yield, tensile, ductility, 4f, color, melt, cp, cond);
            m.Metallic = 1f; m.Roughness = roughness; m.Friction = 0.3f; m.Restitution = 0.35f; m.StrengthVariation = 0.04f;
            m.RateSensitivity = rate; m.ThermalSoftening = softening;
        }

        private static MatterMaterial Brittle(string id, string name, string it, MatterCategory cat, float density, float e,
            float tensile, float compression, uint color, float melt, float cp, float cond, float variation = 0.2f)
        {
            var m = Add(id, name, it, cat, MatterPhase.Solid, density, e, tensile, tensile, 0f, compression, color, melt, cp, cond);
            m.StrengthVariation = variation; m.Friction = 0.6f; m.Restitution = 0.2f; m.RateSensitivity = 0.02f;
            m.FractureEnergy = cat == MatterCategory.Glass ? 8f : cat == MatterCategory.Ceramic ? 40f : cat == MatterCategory.Organic ? 1000f : 90f;
            return m;
        }

        private static MatterMaterial Loose(string id, string name, string it, MatterCategory cat, MatterPhase phase,
            float density, float e, float friction, float restitution, float cohesion, uint color, float melt, float cp, float cond)
        {
            var m = Add(id, name, it, cat, phase, density, e, 0f, 0f, 0f, 1f, color, melt, cp, cond);
            m.Friction = friction; m.Restitution = restitution; m.Cohesion = cohesion; m.ColorVariation = 0.12f;
            return m;
        }

        private static void Explosive(string id, string name, string it, float density, float e, float tensile,
            float detVelocity, float detMJ, float trigger, float ignition, uint color, bool powder = false)
        {
            var m = Add(id, name, it, MatterCategory.Explosive, MatterPhase.Explosive, density, e, tensile, tensile,
                powder ? 0f : 0.15f, 5f, color, 1e9f, 1200f, 0.3f);
            m.DetonationVelocity = detVelocity; m.DetonationEnergy = detMJ * 1e6f; m.TriggerSpeed = trigger;
            m.IgnitionPoint = ignition; m.Friction = 0.6f; m.Restitution = 0.1f;
        }

        static MatterMaterials()
        {
            // Metals: E in GPa, strengths in MPa, then Johnson-Cook C and m.
            Metal("steel_mild", "Mild steel", "Acciaio dolce", 7850, 205, 280, 440, 0.30f, 0.022f, 1.0f, 0xFF8A8F96, 1750, 490, 50);
            Metal("steel_rha", "RHA armour steel", "Acciaio balistico RHA", 7850, 210, 1100, 1250, 0.25f, 0.014f, 1.0f, 0xFF5E665A, 1750, 490, 42, 0.6f);
            Metal("steel_tool", "Hardened tool steel", "Acciaio per utensili temprato", 7800, 210, 2000, 2300, 0.07f, 0.01f, 1.1f, 0xFF4A4E55, 1700, 460, 25);
            Metal("steel_ar500", "AR500 steel", "Acciaio AR500", 7850, 205, 1400, 1650, 0.16f, 0.012f, 1.0f, 0xFF6B6055, 1750, 470, 40, 0.6f);
            Metal("aluminium_6061", "Aluminium 6061-T6", "Alluminio 6061-T6", 2700, 69, 276, 310, 0.17f, 0.002f, 1.34f, 0xFFC4C9CE, 925, 896, 167);
            Metal("aluminium_7075", "Aluminium 7075-T6", "Alluminio 7075-T6", 2810, 72, 503, 570, 0.12f, 0.006f, 1.2f, 0xFFB6BCC4, 900, 960, 130);
            Metal("titanium", "Titanium Ti-6Al-4V", "Titanio Ti-6Al-4V", 4430, 114, 880, 950, 0.16f, 0.028f, 0.8f, 0xFF9A9690, 1930, 526, 7);
            Metal("copper", "Copper", "Rame", 8960, 117, 120, 230, 0.6f, 0.025f, 1.09f, 0xFFC7774A, 1358, 385, 400, 0.3f);
            Metal("lead", "Lead", "Piombo", 11340, 16, 18, 28, 0.6f, 0.04f, 1.0f, 0xFF5C6070, 600, 129, 35, 0.7f);
            Metal("brass", "Brass", "Ottone", 8500, 100, 200, 360, 0.45f, 0.009f, 1.68f, 0xFFC9A64E, 1200, 380, 110, 0.3f);
            Metal("gold", "Gold", "Oro", 19300, 79, 100, 130, 0.45f, 0.02f, 1.0f, 0xFFE8BC3C, 1337, 129, 315, 0.2f);
            Metal("tungsten", "Tungsten alloy", "Lega di tungsteno", 17600, 360, 1500, 1700, 0.2f, 0.016f, 1.0f, 0xFF4C4F58, 3400, 134, 90);
            Metal("uranium_du", "Depleted uranium", "Uranio impoverito", 18600, 170, 1100, 1550, 0.22f, 0.007f, 1.0f, 0xFF4E5548, 1400, 116, 27);
            Metal("iron", "Iron", "Ferro", 7870, 200, 150, 300, 0.3f, 0.06f, 0.55f, 0xFF77736F, 1811, 449, 80, 0.6f);

            // Ceramics.
            Brittle("alumina", "Alumina", "Allumina", MatterCategory.Ceramic, 3900, 370, 380, 10, 0xFFEDE8DC, 2345, 880, 30, 0.1f);
            Brittle("sic", "Silicon carbide", "Carburo di silicio", MatterCategory.Ceramic, 3200, 410, 450, 10, 0xFF33363B, 3000, 750, 120, 0.1f);
            Brittle("b4c", "Boron carbide", "Carburo di boro", MatterCategory.Ceramic, 2520, 450, 420, 10, 0xFF25272C, 3036, 950, 30, 0.1f);

            // Rocks and construction.
            Brittle("granite", "Granite", "Granito", MatterCategory.Rock, 2700, 60, 15, 12, 0xFF8E837E, 1500, 790, 2.8f);
            Brittle("basalt", "Basalt", "Basalto", MatterCategory.Rock, 2950, 70, 18, 12, 0xFF4A4A4E, 1470, 840, 1.7f);
            Brittle("sandstone", "Sandstone", "Arenaria", MatterCategory.Rock, 2300, 20, 6, 10, 0xFFC2A172, 1700, 920, 2.4f);
            Brittle("limestone", "Limestone", "Calcare", MatterCategory.Rock, 2600, 50, 8, 10, 0xFFCFC7B0, 1600, 900, 1.3f);
            var ice = Brittle("ice", "Ice", "Ghiaccio", MatterCategory.Rock, 917, 9, 1.5f, 5, 0xFFBFE3F5, 273.15f, 2100, 2.2f);
            ice.Friction = 0.05f; ice.Opacity = 0.7f; ice.Roughness = 0.1f;
            Brittle("regolith", "Regolith", "Regolite", MatterCategory.Rock, 1800, 0.5f, 0.15f, 6, 0xFF7C766E, 1500, 800, 0.1f, 0.4f).ColorVariation = 0.15f;
            Brittle("concrete", "Concrete", "Calcestruzzo", MatterCategory.Construction, 2400, 30, 3.5f, 10, 0xFFA7A49D, 1800, 880, 1.7f, 0.3f).ColorVariation = 0.1f;
            Brittle("concrete_reinforced", "Reinforced concrete matrix", "Calcestruzzo per cemento armato", MatterCategory.Construction, 2450, 33, 5.5f, 10, 0xFF97958F, 1800, 880, 1.8f);
            Brittle("brick", "Brick", "Mattone", MatterCategory.Construction, 1900, 15, 3, 10, 0xFFB25B3E, 1900, 840, 0.7f).ColorVariation = 0.14f;
            Brittle("mortar", "Mortar", "Malta", MatterCategory.Construction, 1800, 8, 1.0f, 10, 0xFFC9C3B5, 1800, 840, 0.9f, 0.3f);
            Brittle("plaster", "Plaster", "Intonaco", MatterCategory.Construction, 1100, 3, 1.5f, 5, 0xFFEAE6DE, 1700, 1090, 0.4f);

            // Glass and polymers.
            var glass = Brittle("glass", "Glass", "Vetro", MatterCategory.Glass, 2500, 70, 45, 15, 0x669FD8E0, 1700, 840, 1, 0.6f);
            glass.Opacity = 0.35f; glass.Roughness = 0.05f; glass.Damping = 0.01f; glass.NotchSensitivity = 0.5f;
            glass.ShardSize = 0.07f;
            var armGlass = Brittle("glass_armoured", "Armoured glass", "Vetro blindato", MatterCategory.Glass, 2450, 72, 180, 12, 0x7779C4B4, 1700, 900, 1, 0.2f);
            armGlass.Damping = 0.02f; armGlass.NotchSensitivity = 0.3f;
            armGlass.Opacity = 0.45f; armGlass.Roughness = 0.05f;
            var pc = Add("polycarbonate", "Polycarbonate", "Policarbonato", MatterCategory.Polymer, MatterPhase.Solid, 1200, 2.4f, 62, 72, 0.9f, 2, 0x88D8E8F0, 540, 1200, 0.2f);
            pc.Opacity = 0.5f; pc.Roughness = 0.1f; pc.RateSensitivity = 0.05f;
            Add("uhmwpe", "UHMWPE", "Polietilene UHMWPE", MatterCategory.Composite, MatterPhase.Solid, 970, 40, 1200, 2200, 0.05f, 0.5f, 0xFFE9EBEE, 420, 1900, 0.4f).Friction = 0.15f;
            Add("kevlar", "Kevlar laminate", "Kevlar", MatterCategory.Composite, MatterPhase.Solid, 1440, 70, 1800, 2600, 0.03f, 0.3f, 0xFFD8B83A, 1e9f, 1420, 0.04f);
            var rubber = Add("rubber", "Rubber", "Gomma", MatterCategory.Polymer, MatterPhase.Solid, 1100, 0.02f, 40, 40, 0f, 8, 0xFF2B2B2E, 500, 2000, 0.16f);
            rubber.Restitution = 0.9f; rubber.Friction = 0.9f; rubber.Damping = 0.01f; rubber.IgnitionPoint = 650;
            var foam = Add("foam", "Foam", "Schiuma espansa", MatterCategory.Polymer, MatterPhase.Solid, 60, 0.008f, 0.3f, 0.6f, 0.8f, 3, 0xFFF2E6A8, 500, 1300, 0.03f);
            foam.Damping = 0.3f; foam.IgnitionPoint = 620; foam.Restitution = 0.2f; foam.CompressionFactor = 0.5f;

            // Wood.
            var oak = Add("oak", "Oak", "Quercia", MatterCategory.Wood, MatterPhase.Solid, 720, 11, 60, 90, 0.02f, 1.5f, 0xFF9C6B3C, 1e9f, 2000, 0.17f);
            var pine = Add("pine", "Pine", "Pino", MatterCategory.Wood, MatterPhase.Solid, 500, 9, 30, 45, 0.015f, 1.5f, 0xFFD2A465, 1e9f, 2300, 0.12f);
            oak.IgnitionPoint = 573; pine.IgnitionPoint = 553;
            oak.ColorVariation = pine.ColorVariation = 0.14f; oak.StrengthVariation = pine.StrengthVariation = 0.25f;
            oak.NotchSensitivity = pine.NotchSensitivity = 0.4f;
            oak.Splinters = pine.Splinters = true;

            // Organic.
            var gel = Add("gel", "Ballistic gelatin", "Gelatina balistica", MatterCategory.Organic, MatterPhase.Solid, 1030, 0.001f, 0.25f, 0.5f, 1.2f, 6, 0xAAE8B86A, 320, 3900, 0.55f);
            gel.Opacity = 0.6f; gel.Damping = 0.15f; gel.Roughness = 0.2f;
            Brittle("bone", "Bone", "Osso", MatterCategory.Organic, 1900, 17, 130, 1.6f, 0xFFE6DCC0, 1e9f, 1300, 0.4f, 0.15f).IgnitionPoint = 900;
            var flesh = Add("flesh", "Soft tissue", "Tessuto molle", MatterCategory.Organic, MatterPhase.Solid, 1050, 0.002f, 0.6f, 1.0f, 0.8f, 5, 0xFFB4555A, 1e9f, 3500, 0.5f);
            flesh.Damping = 0.2f;

            // Loose materials.
            Loose("sand", "Sand", "Sabbia", MatterCategory.Granular, MatterPhase.Granular, 1600, 0.05f, 0.8f, 0.15f, 0, 0xFFD9BE7E, 1980, 830, 0.3f);
            Loose("gravel", "Gravel", "Ghiaia", MatterCategory.Granular, MatterPhase.Granular, 1700, 0.1f, 0.9f, 0.2f, 0, 0xFF8D877D, 1700, 840, 0.7f).ColorVariation = 0.22f;
            Loose("snow", "Snow", "Neve", MatterCategory.Granular, MatterPhase.Granular, 300, 0.005f, 0.6f, 0.05f, 2000, 0xFFF4F8FF, 273.15f, 2100, 0.2f);
            Loose("soil", "Soil", "Terra", MatterCategory.Granular, MatterPhase.Granular, 1400, 0.04f, 0.8f, 0.05f, 4000, 0xFF6E4B30, 1600, 1000, 0.5f);
            var water = Loose("water", "Water", "Acqua", MatterCategory.Liquid, MatterPhase.Liquid, 1000, 2.2f, 0f, 0.05f, 100, 0xAA3C7FD0, 1e9f, 4186, 0.6f);
            water.Opacity = 0.6f; water.Roughness = 0.05f; water.ColorVariation = 0.03f; water.Viscosity = 0.001f;
            var oil = Loose("oil", "Oil", "Olio", MatterCategory.Liquid, MatterPhase.Liquid, 870, 1.5f, 0.05f, 0.02f, 200, 0xCC5A4A16, 1e9f, 2000, 0.15f);
            oil.Opacity = 0.8f; oil.IgnitionPoint = 520; oil.Roughness = 0.1f; oil.Viscosity = 0.08f;
            Loose("lava", "Lava", "Lava", MatterCategory.Liquid, MatterPhase.Liquid, 2700, 1f, 0.3f, 0.02f, 3000, 0xFFFF5A14, 1400, 1200, 1.5f);

            // Explosives: detonation velocity m/s, energy MJ/kg.
            Explosive("tnt", "TNT", "Tritolo (TNT)", 1650, 8, 4, 6900, 4.2f, 1100, 800, 0xFFC9B458);
            Explosive("c4", "C4 (RDX)", "C4 (RDX)", 1600, 1, 1, 8000, 5.4f, 1500, 900, 0xFFE4DFC8);
            Explosive("petn", "PETN", "PETN", 1770, 9, 3, 8300, 5.8f, 500, 480, 0xFFF0EDE4);
            Explosive("anfo", "ANFO", "ANFO", 850, 0.3f, 0.1f, 4200, 3.7f, 1200, 700, 0xFFDCA8A0, true);
            Explosive("gunpowder", "Gunpowder", "Polvere da sparo", 1000, 0.3f, 0.5f, 600, 2.8f, 250, 570, 0xFF35312E, true);

            var lava = ById("lava");
            lava.Viscosity = 100f; lava.SpawnTemperature = 1450;

            MoreMaterials();

            // Special.
            var indestructible = Add("unobtainium", "Indestructible", "Indistruttibile", MatterCategory.Special, MatterPhase.Solid, 8000, 200, 1e6f, 1e6f, 0f, 10, 0xFF7B4FD6, 1e9f, 500, 20);
            indestructible.Metallic = 0.8f; indestructible.Roughness = 0.2f; indestructible.StrengthVariation = 0;
        }
    }
}
