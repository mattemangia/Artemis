namespace Artemis.Matter
{
    public static partial class MatterMaterials
    {
        private static MatterMaterial Solid(string id, string name, string it, MatterCategory cat, float density, float e, float yield,
            float tensile, float ductility, float compression, uint color, float melt = 1e9f, float cp = 1000, float cond = 0.3f)
        {
            var m = Add(id, name, it, cat, MatterPhase.Solid, density, e, yield, tensile, ductility, compression, color, melt, cp, cond);
            m.StrengthVariation = 0.12f;
            return m;
        }

        private static MatterMaterial Liquid(string id, string name, string it, float density, float e, float viscosity, uint color,
            float cp = 2000, float cond = 0.2f, float cohesion = 100)
        {
            var m = Loose(id, name, it, MatterCategory.Liquid, MatterPhase.Liquid, density, e, 0f, 0.05f, cohesion, color, 1e9f, cp, cond);
            m.Viscosity = viscosity; m.Opacity = 0.7f; m.Roughness = 0.1f; m.ColorVariation = 0.03f;
            return m;
        }

        private static void Burns(string id, float ignition, float energyMJ, float seconds, float flame = 1200, float ash = 0.05f, string residue = "ash")
        {
            var m = ById(id);
            m.IgnitionPoint = ignition; m.CombustionEnergy = energyMJ * 1e6f; m.BurnTime = seconds;
            m.BurnTemperature = flame; m.AshFraction = ash; m.Residue = residue;
        }

        private static void MoreMaterials()
        {
            // More metals.
            Metal("steel_stainless", "Stainless steel 304", "Acciaio inox 304", 8000, 193, 215, 560, 0.5f, 0.014f, 1.0f, 0xFFB8BCC0, 1700, 500, 16, 0.25f);
            Metal("steel_spring", "Spring steel", "Acciaio per molle", 7850, 206, 1500, 1700, 0.08f, 0.01f, 1.0f, 0xFF6E737B, 1750, 480, 45);
            Metal("steel_rebar", "Rebar steel", "Acciaio da armatura", 7850, 200, 500, 620, 0.18f, 0.02f, 1.0f, 0xFF6F5B4F, 1750, 490, 50, 0.8f);
            Metal("cast_iron", "Cast iron", "Ghisa", 7200, 110, 230, 250, 0.012f, 0.01f, 1.0f, 0xFF565452, 1450, 460, 52, 0.7f);
            Metal("magnesium", "Magnesium AZ31", "Magnesio AZ31", 1770, 45, 200, 260, 0.14f, 0.013f, 1.5f, 0xFFD2D4D0, 900, 1020, 96);
            Metal("zinc", "Zinc", "Zinco", 7140, 100, 90, 150, 0.35f, 0.02f, 1.0f, 0xFFA9B0B5, 692, 388, 116);
            Metal("tin", "Tin", "Stagno", 7290, 47, 14, 25, 0.45f, 0.03f, 1.0f, 0xFFCDD0CC, 505, 228, 66);
            Metal("nickel_superalloy", "Inconel 718", "Superlega Inconel 718", 8190, 200, 1030, 1350, 0.2f, 0.013f, 1.3f, 0xFF9C9A92, 1600, 435, 11);
            Metal("chromium", "Chromium", "Cromo", 7190, 279, 300, 420, 0.04f, 0.01f, 1.0f, 0xFFDDE3E8, 2180, 449, 94, 0.1f);
            Metal("silver", "Silver", "Argento", 10490, 83, 60, 170, 0.45f, 0.02f, 1.0f, 0xFFE6E6E6, 1235, 235, 429, 0.2f);
            Metal("platinum", "Platinum", "Platino", 21450, 168, 140, 240, 0.35f, 0.02f, 1.0f, 0xFFD9D9D4, 2041, 133, 72, 0.2f);
            Metal("bronze", "Bronze", "Bronzo", 8800, 110, 190, 380, 0.3f, 0.01f, 1.4f, 0xFFA9743B, 1220, 380, 60, 0.4f);
            Metal("aluminium_cast", "Cast aluminium", "Alluminio pressofuso", 2680, 71, 160, 230, 0.04f, 0.002f, 1.3f, 0xFFB0B4B8, 870, 900, 120, 0.6f);
            var molten = Liquid("steel_molten", "Molten steel", "Acciaio fuso", 7000, 50, 0.006f, 0xFFFFA030, 800, 30, 1000);
            molten.SpawnTemperature = 1900; molten.MeltingPoint = 1750;
            var mercury = Liquid("mercury", "Mercury", "Mercurio", 13534, 28.5f, 0.0015f, 0xFFC8CCD0, 140, 8.3f, 500);
            mercury.Metallic = 1; mercury.Roughness = 0.05f; mercury.Opacity = 1;

            // Glass and ceramics.
            var t = Brittle("glass_tempered", "Tempered glass", "Vetro temperato", MatterCategory.Glass, 2500, 70, 140, 7, 0x6690E0D0, 1700, 840, 1, 0.1f);
            t.Damping = 0.01f; t.NotchSensitivity = 0.8f; t.DiceSize = 0.015f;
            t.Opacity = 0.35f; t.Roughness = 0.05f;
            var lam = Solid("glass_laminated", "Laminated glass", "Vetro stratificato", MatterCategory.Glass, 2450, 60, 70, 80, 0.012f, 10, 0x7790CCE0, 1700, 870, 1);
            lam.Opacity = 0.4f; lam.Roughness = 0.05f;
            Brittle("porcelain", "Porcelain", "Porcellana", MatterCategory.Ceramic, 2400, 70, 45, 8, 0xFFF6F4EE, 1900, 1070, 1.5f, 0.2f);
            Brittle("clay_fired", "Terracotta", "Terracotta", MatterCategory.Ceramic, 1800, 10, 4, 8, 0xFFC0623C, 1800, 900, 0.8f);
            Brittle("tungsten_carbide", "Tungsten carbide", "Carburo di tungsteno", MatterCategory.Ceramic, 15600, 600, 900, 5, 0xFF55585E, 3050, 200, 80, 0.08f);

            // Rock, mineral and building.
            Brittle("marble", "Marble", "Marmo", MatterCategory.Rock, 2710, 55, 10, 11, 0xFFE8E4E0, 1600, 880, 2.5f);
            Brittle("slate", "Slate", "Ardesia", MatterCategory.Rock, 2750, 75, 30, 6, 0xFF525A62, 1500, 760, 2f, 0.35f);
            Brittle("obsidian", "Obsidian", "Ossidiana", MatterCategory.Rock, 2400, 70, 35, 12, 0xFF181418, 1300, 900, 1.2f, 0.25f).Roughness = 0.1f;
            Brittle("coal", "Coal", "Carbone", MatterCategory.Rock, 1350, 3, 2, 8, 0xFF1C1C1E, 1e9f, 1300, 0.3f, 0.3f);
            Brittle("chalk", "Chalk", "Gesso naturale", MatterCategory.Rock, 2000, 5, 1.5f, 5, 0xFFF3F1E8, 1600, 900, 0.9f);
            Brittle("salt", "Rock salt", "Salgemma", MatterCategory.Rock, 2160, 30, 2, 12, 0xFFF0E8E4, 1074, 850, 6f).Opacity = 0.8f;
            Brittle("asphalt", "Asphalt", "Asfalto", MatterCategory.Construction, 2300, 3, 2.5f, 4, 0xFF33333A, 1e9f, 920, 0.75f);
            Brittle("uhpc", "Ultra high performance concrete", "Calcestruzzo UHPC", MatterCategory.Construction, 2550, 50, 12, 14, 0xFF8B8D90, 1800, 900, 2f, 0.1f);
            Brittle("adobe", "Adobe", "Mattone crudo", MatterCategory.Construction, 1600, 0.5f, 0.3f, 6, 0xFFB89063, 1700, 900, 0.6f, 0.35f);
            Brittle("cinder_block", "Cinder block", "Blocco in cemento", MatterCategory.Construction, 1400, 8, 1.5f, 8, 0xFFA8A8A4, 1700, 880, 0.7f);
            Brittle("drywall", "Drywall", "Cartongesso", MatterCategory.Construction, 800, 2, 1f, 4, 0xFFDDD8CC, 1700, 1090, 0.17f);
            Brittle("aerated_concrete", "Aerated concrete", "Calcestruzzo cellulare", MatterCategory.Construction, 500, 1.7f, 0.5f, 6, 0xFFDCDCD6, 1700, 1000, 0.12f);

            // Polymers and composites.
            Solid("carbon_fibre", "Carbon fibre laminate", "Fibra di carbonio", MatterCategory.Composite, 1600, 135, 1500, 1600, 0f, 0.6f, 0xFF202024, cp: 800, cond: 7);
            Solid("fibreglass", "Fibreglass", "Vetroresina", MatterCategory.Composite, 1900, 25, 400, 450, 0.012f, 0.8f, 0xFFB7D0A8);
            Solid("epoxy", "Epoxy resin", "Resina epossidica", MatterCategory.Polymer, 1200, 3.5f, 70, 80, 0.03f, 2, 0xCCC89850, 500, 1100, 0.2f);
            Solid("nylon", "Nylon", "Nylon", MatterCategory.Polymer, 1140, 3, 70, 85, 0.6f, 1.3f, 0xFFF0EAD8, 533, 1700, 0.25f);
            Solid("pvc", "PVC", "PVC", MatterCategory.Polymer, 1380, 3, 50, 55, 0.4f, 1.3f, 0xFF9AA4B0, 500, 900, 0.19f);
            Solid("abs", "ABS plastic", "Plastica ABS", MatterCategory.Polymer, 1050, 2.2f, 42, 46, 0.3f, 1.4f, 0xFFD84038, 490, 1400, 0.17f);
            Solid("acrylic", "Acrylic (PMMA)", "Plexiglas", MatterCategory.Polymer, 1190, 3.1f, 72, 75, 0.03f, 1.6f, 0x88E0F0FF, 430, 1460, 0.19f).Opacity = 0.3f;
            var neo = Solid("neoprene", "Neoprene", "Neoprene", MatterCategory.Polymer, 1240, 0.008f, 17, 17, 0f, 8, 0xFF26303A, 530, 1100, 0.19f);
            neo.Restitution = 0.7f; neo.Friction = 0.9f; neo.Damping = 0.05f;
            var aero = Solid("aerogel", "Aerogel", "Aerogel", MatterCategory.Special, 100, 0.01f, 0.016f, 0.016f, 0f, 6, 0x66B8D8FF, 1700, 1000, 0.015f);
            aero.Opacity = 0.25f;
            var cork = Solid("cork", "Cork", "Sughero", MatterCategory.Wood, 200, 0.03f, 1.0f, 1.5f, 0.2f, 2, 0xFFB98A55, 1e9f, 1900, 0.04f);
            cork.Damping = 0.2f; cork.Restitution = 0.55f;

            // Wood and fibre.
            Solid("plywood", "Plywood", "Compensato", MatterCategory.Wood, 600, 8, 35, 40, 0.02f, 1.5f, 0xFFC99B62, cp: 1700, cond: 0.13f);
            Solid("balsa", "Balsa", "Balsa", MatterCategory.Wood, 160, 3, 12, 14, 0.01f, 1.2f, 0xFFEBD3A4, cp: 2900, cond: 0.055f);
            Solid("bamboo", "Bamboo", "Bambù", MatterCategory.Wood, 700, 18, 140, 160, 0.02f, 0.6f, 0xFFBFB45A, cp: 1600, cond: 0.17f);
            Solid("walnut", "Walnut", "Noce", MatterCategory.Wood, 650, 12, 55, 80, 0.018f, 1.4f, 0xFF5B3A26, cp: 2000, cond: 0.15f);
            // The blocks they break into (see BlockSize).
            foreach (var (id, size) in new[]
                     {
                         ("granite", 0.25f), ("basalt", 0.25f), ("sandstone", 0.2f), ("limestone", 0.22f), ("marble", 0.22f), ("ice", 0.2f),
                         ("concrete", 0.22f), ("concrete_reinforced", 0.25f), ("uhpc", 0.3f), ("aerated_concrete", 0.18f), ("cinder_block", 0.12f),
                         ("brick", 0.08f), ("adobe", 0.1f), ("clay_fired", 0.08f), ("porcelain", 0.05f), ("asphalt", 0.15f), ("coal", 0.12f), ("salt", 0.12f),
                     })
                ById(id).BlockSize = size;
            foreach (string id in new[] { "plywood", "balsa", "bamboo", "walnut" })
            {
                ById(id).Splinters = true;
                ById(id).NotchSensitivity = 0.4f;
            }
            // Selected, seasoned and strapped with iron, as in the arm of a siege engine: it
            // gives a little under its loads instead of cracking.
            var fitted = ById("oak").Clone();
            fitted.Id = "timber_fitted"; fitted.Name = "Fitted timber"; fitted.NameIt = "Legno da macchine";
            fitted.Splinters = false; fitted.NotchSensitivity = 0;
            Register(fitted);
            Solid("paper", "Paper", "Carta", MatterCategory.Organic, 800, 3, 20, 30, 0.03f, 0.3f, 0xFFF7F4EA, cp: 1340, cond: 0.05f);
            Solid("cardboard", "Cardboard", "Cartone", MatterCategory.Organic, 250, 0.5f, 5, 8, 0.05f, 0.5f, 0xFFB89466, cp: 1340, cond: 0.06f);
            Solid("rope_hemp", "Hemp", "Canapa", MatterCategory.Organic, 1100, 8, 250, 300, 0.03f, 0.3f, 0xFFC2A46A, cp: 1600, cond: 0.05f);

            // Living tissue.
            Solid("leather", "Leather", "Cuoio", MatterCategory.Organic, 950, 0.1f, 15, 25, 0.3f, 2, 0xFF7A4A28, cp: 1500, cond: 0.16f).Damping = 0.15f;
            var fat = Solid("fat", "Fat tissue", "Grasso", MatterCategory.Organic, 920, 0.0008f, 0.2f, 0.3f, 0.8f, 5, 0xFFF2D77A, cp: 2300, cond: 0.2f);
            fat.Damping = 0.25f;
            var muscle = Solid("muscle", "Muscle", "Muscolo", MatterCategory.Organic, 1060, 0.003f, 0.8f, 1.2f, 0.7f, 5, 0xFF9E2F33, cp: 3400, cond: 0.5f);
            muscle.Damping = 0.2f;
            Solid("skin", "Skin", "Pelle", MatterCategory.Organic, 1100, 0.015f, 7, 12, 0.4f, 3, 0xFFE0A987, cp: 3400, cond: 0.37f).Damping = 0.15f;

            // Liquids: viscosity in Pa s.
            Liquid("gasoline", "Gasoline", "Benzina", 745, 1.1f, 0.0006f, 0x99E0B040, 2220, 0.12f, 20);
            Liquid("alcohol", "Ethanol", "Alcol etilico", 789, 0.9f, 0.0012f, 0x66D8E8F8, 2440, 0.17f, 20);
            Liquid("acid", "Sulfuric acid", "Acido solforico", 1840, 3f, 0.027f, 0xAAC8E040, 1380, 0.5f, 50);
            Liquid("mud", "Mud", "Fango", 1700, 0.05f, 5f, 0xFF5A4030, 1500, 1f, 1500).Opacity = 1;
            Liquid("honey", "Honey", "Miele", 1420, 2f, 10f, 0xDDE89818, 2500, 0.5f, 3000);
            Liquid("glycerine", "Glycerine", "Glicerina", 1260, 4.4f, 1.4f, 0x88E8E8E0, 2430, 0.29f, 500);

            // Grains and powders.
            var cullet = Loose("glass_shards", "Broken glass", "Vetro rotto", MatterCategory.Glass, MatterPhase.Granular, 2500, 70f, 0.5f, 0.2f, 0, 0x889FD8E0, 1700, 840, 1f);
            cullet.Opacity = 0.55f; cullet.Roughness = 0.05f;
            Loose("ash", "Ash", "Cenere", MatterCategory.Granular, MatterPhase.Granular, 600, 0.005f, 0.6f, 0.02f, 200, 0xFF8A8886, 1700, 800, 0.1f);
            Loose("iron_filings", "Iron filings", "Limatura di ferro", MatterCategory.Granular, MatterPhase.Granular, 4000, 0.5f, 0.7f, 0.2f, 0, 0xFF62625E, 1811, 450, 2f);
            Loose("salt_grains", "Salt", "Sale", MatterCategory.Granular, MatterPhase.Granular, 1300, 0.05f, 0.7f, 0.1f, 0, 0xFFF6F4F2, 1074, 850, 0.3f);
            Loose("sawdust", "Sawdust", "Segatura", MatterCategory.Granular, MatterPhase.Granular, 210, 0.005f, 0.8f, 0.05f, 100, 0xFFD6B678, 1e9f, 1700, 0.07f);
            Loose("grain", "Cereal grain", "Cereali", MatterCategory.Granular, MatterPhase.Granular, 750, 0.03f, 0.55f, 0.3f, 0, 0xFFE0C060, 1e9f, 1600, 0.15f);
            Loose("ball_bearings", "Steel balls", "Sfere d'acciaio", MatterCategory.Granular, MatterPhase.Granular, 4700, 5f, 0.2f, 0.85f, 0, 0xFFC0C4C8, 1750, 490, 30).Metallic = 1;
            Loose("ice_grains", "Crushed ice", "Ghiaccio tritato", MatterCategory.Granular, MatterPhase.Granular, 550, 0.05f, 0.1f, 0.1f, 100, 0xFFD8F0FF, 273.15f, 2100, 1f);

            // More explosives and incendiaries.
            Explosive("hmx", "HMX", "HMX (ottogene)", 1900, 12, 3, 9100, 5.7f, 900, 550, 0xFFF4EFE0);
            Explosive("dynamite", "Dynamite", "Dinamite", 1480, 0.5f, 0.3f, 6000, 5.0f, 600, 470, 0xFFB84830);
            Explosive("black_powder", "Black powder", "Polvere nera", 950, 0.3f, 0.05f, 400, 2.7f, 200, 560, 0xFF222024, true);
            Explosive("semtex", "Semtex", "Semtex", 1540, 0.6f, 0.8f, 7900, 5.2f, 1500, 900, 0xFFD87828);
            Loose("thermite", "Thermite", "Termite", MatterCategory.Explosive, MatterPhase.Granular, 2500, 0.2f, 0.7f, 0.05f, 100, 0xFF8A4A38, 1e9f, 800, 3f);

            // Combustion: ignition K, MJ/kg, seconds, flame K, residue fraction.
            Burns("oak", 573, 16, 12); Burns("pine", 553, 17, 8); Burns("walnut", 563, 16, 11); Burns("plywood", 560, 16, 7); Burns("timber_fitted", 573, 16, 12);
            Burns("balsa", 540, 16, 2.5f); Burns("bamboo", 560, 16, 6); Burns("cork", 600, 26, 6); Burns("paper", 506, 15, 1.5f);
            Burns("cardboard", 510, 15, 2); Burns("rope_hemp", 530, 16, 3); Burns("sawdust", 530, 17, 2); Burns("grain", 600, 15, 4);
            Burns("coal", 730, 28, 25, 1500, 0.1f); Burns("rubber", 650, 32, 10, 1300, 0.1f); Burns("neoprene", 720, 24, 8, 1200, 0.2f);
            Burns("foam", 620, 40, 2, 1300); Burns("leather", 650, 19, 5); Burns("fat", 600, 39, 8, 1100); Burns("asphalt", 700, 40, 15, 1300, 0.6f, "gravel");
            Burns("abs", 690, 36, 6); Burns("pvc", 720, 18, 6, 1100, 0.15f); Burns("nylon", 700, 31, 5); Burns("acrylic", 730, 26, 5);
            Burns("epoxy", 700, 30, 6, 1200, 0.1f); Burns("uhmwpe", 620, 46, 5); Burns("carbon_fibre", 850, 30, 20, 1500, 0.3f);
            Burns("gasoline", 530, 46, 1.5f, 1500, 0); Burns("alcohol", 640, 27, 2, 1350, 0); Burns("oil", 520, 42, 5, 1400, 0);
            Burns("magnesium", 900, 25, 3, 3100, 0.3f); Burns("thermite", 1500, 4, 1.2f, 2800, 0.55f, "steel_molten");
        }
    }
}
