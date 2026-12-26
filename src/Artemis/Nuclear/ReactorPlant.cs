using System;
using System.Text.Json.Serialization;

namespace Artemis.Nuclear
{
    /// <summary>The material that slows the neutrons in a reactor.</summary>
    public enum ReactorModerator
    {
        /// <summary>Solid graphite blocks: the RBMK family.</summary>
        Graphite,
        /// <summary>Heavy water (D2O): the CANDU family.</summary>
        HeavyWater,
    }

    /// <summary>
    /// A small, deterministic model of a thermal reactor's neutronics, heat balance and failure:
    /// point kinetics with one delayed-neutron group, control rods, pump and coolant flow, void
    /// reactivity, fuel-temperature feedback, xenon poisoning, decay heat, cladding oxidation,
    /// hydrogen, fuel melting and loss of containment.
    ///
    /// It is a teaching model, not a plant simulator: coefficients are simplified and the water
    /// inventory is represented by one effective heat capacity. Both designs gain reactivity when their
    /// light- or heavy-water coolant boils away, the graphite one far more. What tells them apart is the
    /// way they stop: the heavy-water design has fast independent shutdown systems that act by
    /// themselves, the graphite one (as it was in 1986) slow rods with a positive transient at low
    /// power, and protection that can be, and here starts, switched off.
    /// </summary>
    public sealed class ReactorPlant
    {
        // ------------------------------------------------------------ fixed design

        public ReactorModerator Moderator { get; set; } = ReactorModerator.Graphite;
        public double RatedThermalPowerMW { get; set; } = 3200;
        public double NominalElectricalEfficiency { get; set; } = 0.33;
        public double FuelHeatCapacityMJPerK { get; set; } = 80;
        public double CoolantHeatCapacityMJPerK { get; set; } = 140;
        public double NominalFuelTemperatureK { get; set; } = 900;
        public double NominalCoolantTemperatureK { get; set; } = 550;
        public double CoolantInletTemperatureK { get; set; } = 520;
        public double BoilingPointK { get; set; } = 559;
        public double NominalPressureMPa { get; set; } = 7;
        public double RupturePressureMPa { get; set; } = 17.5;

        public double InitialRodInsertion { get; set; } = 0.55;
        public double InitialPump { get; set; } = 1;
        public double NominalVoidFraction { get; set; } = 0.06;
        public double RodWorth { get; set; } = 0.03;
        public double VoidWorth { get; set; } = 0.012;
        public double FuelReactivityPerK { get; set; } = -1.5e-5;
        public double XenonWorth { get; set; } = 0.004;
        public double GraphiteFireBonusMW { get; set; } = 150;

        public double Beta { get; set; } = 0.0065;
        public double DelayedDecayPerSecond { get; set; } = 0.08;
        public double PromptGenerationSeconds { get; set; } = 0.008;
        public double RodSpeedPerSecond { get; set; } = 0.06;
        public double ScramSpeedPerSecond { get; set; } = 0.45;
        /// <summary>Absorbers that only an emergency shutdown brings in, in Δk/k.</summary>
        public double ShutdownWorth { get; set; }
        /// <summary>Share of the full flow that goes on by convection with the pump stopped, while the circuit holds.</summary>
        public double NaturalCirculation { get; set; } = 0.04;
        public double PumpResponsePerSecond { get; set; } = 0.45;
        public double DecayYield { get; set; } = 0.07;
        public double DecayTimeConstantSeconds { get; set; } = 45;
        public double IodineHalfLifeSeconds { get; set; } = 90;
        public double XenonHalfLifeSeconds { get; set; } = 120;
        public double HydrogenExplosionKg { get; set; } = 30;
        public double CoreInventoryBq { get; set; } = 1.8e18;
        public double MaximumPowerFraction { get; set; } = 20;

        // ------------------------------------------------------------ live state

        /// <summary>Simulated seconds since the plant was started or reset.</summary>
        public double TimeSeconds { get; set; }

        /// <summary>Fission power divided by rated thermal power. 1 is full power; it can exceed 1.</summary>
        public double PowerFraction { get; set; } = 1;
        /// <summary>Highest fission power reached since reset, in rated powers.</summary>
        public double PeakPowerFraction { get; set; } = 1;
        /// <summary>Delayed-neutron precursor population, in the same normalisation as the kinetics.</summary>
        public double Precursor { get; set; }
        /// <summary>Decay heat divided by rated thermal power (about 0.07 just after full power).</summary>
        public double DecayHeatFraction { get; set; } = 0.07;

        public double FuelTemperatureK { get; set; } = 900;
        /// <summary>Highest fuel temperature reached since reset.</summary>
        public double PeakFuelTemperatureK { get; set; } = 900;
        public double CoolantTemperatureK { get; set; } = 550;
        public double PressureMPa { get; set; } = 7;
        /// <summary>Steam fraction in the core outlet, 0..1.</summary>
        public double VoidFraction { get; set; } = 0.06;
        /// <summary>Iodine-135 and xenon-135, normalised to their equilibrium at full power.</summary>
        public double Iodine { get; set; } = 1;
        public double Xenon { get; set; } = 1;

        /// <summary>Actual rod insertion, 0 = withdrawn, 1 = fully inserted.</summary>
        public double RodInsertion { get; set; } = 0.55;
        public double RodTarget { get; set; } = 0.55;
        public double PumpCommand { get; set; } = 1;
        public double CoolantFlow { get; set; } = 1;
        public bool Scrammed { get; set; }
        /// <summary>Automatic protection: shuts the reactor down by itself on too much power, pressure or fuel heat, or too little flow.</summary>
        public bool Protection { get; set; }
        /// <summary>The last shutdown was the protection's and not the operator's.</summary>
        public bool Tripped { get; set; }
        /// <summary>How much of <see cref="ShutdownWorth"/> is in, 0..1.</summary>
        public double ShutdownRods { get; set; }
        /// <summary>When the circuit burst; the hydrogen needs a little longer to gather and mix with air, as at Chernobyl.</summary>
        public double RupturedAt { get; set; }
        /// <summary>The core was broken up from outside, by a blast or a blow.</summary>
        public bool Wrecked { get; set; }
        /// <summary>Short positive reactivity of an RBMK scram caused by the graphite displacer tips.</summary>
        public double ScramPulse { get; set; }

        /// <summary>Last total reactivity, in Δk/k. Divide by <see cref="Beta"/> for dollars.</summary>
        public double LastReactivity { get; set; }
        /// <summary>Cladding oxidation and failure, 0..1.</summary>
        public double CladdingDamage { get; set; }
        /// <summary>Fraction of the fuel that has melted, 0..1.</summary>
        public double MeltFraction { get; set; }
        public double HydrogenKg { get; set; }
        /// <summary>Graphite moderator burning, 0..1; only the graphite design can have it.</summary>
        public double GraphiteFire { get; set; }
        public bool PressureRuptured { get; set; }
        public bool ContainmentBreached { get; set; }
        public bool Meltdown { get; set; }
        public bool Exploded { get; set; }
        public double TimeInMeltdown { get; set; }
        /// <summary>Fraction of the fission-product inventory released outside the core, 0..1.</summary>
        public double ReleaseFraction { get; set; }

        public int SteamExplosionCount { get; set; }
        public int ExplosionCount { get; set; }
        /// <summary>Set by an explosion in <see cref="Step"/>; the host turns it into a blast and clears it.</summary>
        public bool ExplosionPending { get; set; }
        public double PendingExplosionKgTNT { get; set; }

        // ------------------------------------------------------------ derived readings

        public double ThermalPowerMW => RatedThermalPowerMW *
            Math.Max(0, (1 - DecayYield) * PowerFraction + DecayHeatFraction + GraphiteFire * GraphiteFireBonusMW / RatedThermalPowerMW);
        /// <summary>The turbine takes little more than its rated steam, and trips with the reactor or a broken circuit.</summary>
        public double ElectricPowerMW => Scrammed || PressureRuptured || Exploded ? 0
            : RatedThermalPowerMW * (1 - DecayYield) * Math.Min(PowerFraction, 1.05) * NominalElectricalEfficiency;
        public double ReactivityDollars => LastReactivity / Beta;
        public double CoreDamage => Math.Max(CladdingDamage, MeltFraction);
        public double ReleasedActivityBq => CoreInventoryBq * ReleaseFraction;
        public bool PromptCritical => LastReactivity > Beta;

        [JsonIgnore]
        public bool Destroyed => Exploded;

        [JsonIgnore]
        public (string It, string En) Status
        {
            get
            {
                if (Wrecked) return ("nocciolo distrutto", "core destroyed");
                if (Exploded) return ("esploso · meltdown", "exploded · meltdown");
                if (Meltdown) return ("meltdown in corso", "meltdown in progress");
                if (CladdingDamage > 0.05 || FuelTemperatureK > 1600) return ("nocciolo danneggiato", "core damaged");
                if (LastReactivity > Beta) return ("criticità immediata", "prompt critical");
                if (FuelTemperatureK > 1150) return ("surriscaldamento", "overheating");
                if (PressureRuptured) return ("perdita di pressione", "pressure boundary lost");
                if (Scrammed) return ("arresto d'emergenza", "emergency shutdown");
                if (PowerFraction < 0.03) return ("spento · calore residuo", "shut down · decay heat");
                if (PowerFraction > 1.25) return ("potenza in salita", "power rising");
                return ("critico · produzione", "critical · generating");
            }
        }

        // ------------------------------------------------------------ construction

        /// <summary>The graphite-moderated RBMK-like design: 3,200 MW thermal.</summary>
        public static ReactorPlant Graphite()
        {
            var plant = new ReactorPlant
            {
                Moderator = ReactorModerator.Graphite,
                RatedThermalPowerMW = 3200,
                FuelHeatCapacityMJPerK = 80,
                CoolantHeatCapacityMJPerK = 140,
                NominalFuelTemperatureK = 900,
                NominalCoolantTemperatureK = 550,
                CoolantInletTemperatureK = 520,
                BoilingPointK = 559,
                NominalPressureMPa = 7,
                RupturePressureMPa = 13.5,
                RodWorth = 0.03,
                VoidWorth = 0.025,
                ScramSpeedPerSecond = 0.06,
                ShutdownWorth = 0.022,
                FuelReactivityPerK = -1.5e-5,
                GraphiteFireBonusMW = 150,
            };
            plant.Reset();
            return plant;
        }

        /// <summary>The heavy-water-moderated CANDU-like design: 1,900 MW thermal.</summary>
        public static ReactorPlant HeavyWater()
        {
            var plant = new ReactorPlant
            {
                Moderator = ReactorModerator.HeavyWater,
                RatedThermalPowerMW = 1900,
                FuelHeatCapacityMJPerK = 55,
                CoolantHeatCapacityMJPerK = 95,
                NominalFuelTemperatureK = 850,
                NominalCoolantTemperatureK = 580,
                CoolantInletTemperatureK = 550,
                BoilingPointK = 592,
                NominalPressureMPa = 11,
                RupturePressureMPa = 16.5,
                RodWorth = 0.03,
                VoidWorth = 0.011,
                HydrogenExplosionKg = 15,
                ScramSpeedPerSecond = 0.7,
                ShutdownWorth = 0.05,
                Protection = true,
                FuelReactivityPerK = -1e-5,
                GraphiteFireBonusMW = 0,
            };
            plant.Reset();
            return plant;
        }

        public ReactorPlant Clone() => (ReactorPlant)MemberwiseClone();

        /// <summary>Back to the initial critical state, before any control was touched.</summary>
        public void Reset()
        {
            TimeSeconds = 0;
            PowerFraction = PeakPowerFraction = 1;
            Precursor = Beta / (PromptGenerationSeconds * DelayedDecayPerSecond);
            DecayHeatFraction = DecayYield;
            FuelTemperatureK = NominalFuelTemperatureK;
            PeakFuelTemperatureK = NominalFuelTemperatureK;
            CoolantTemperatureK = NominalCoolantTemperatureK;
            PressureMPa = NominalPressureMPa;
            VoidFraction = NominalVoidFraction;
            Iodine = Xenon = 1;
            RodInsertion = RodTarget = InitialRodInsertion;
            PumpCommand = CoolantFlow = InitialPump;
            Scrammed = Tripped = Wrecked = false;
            ScramPulse = ShutdownRods = 0;
            LastReactivity = 0;
            CladdingDamage = MeltFraction = HydrogenKg = GraphiteFire = ReleaseFraction = 0;
            PressureRuptured = ContainmentBreached = Meltdown = Exploded = false;
            TimeInMeltdown = RupturedAt = 0;
            SteamExplosionCount = ExplosionCount = 0;
            ExplosionPending = false;
            PendingExplosionKgTNT = 0;
        }

        // ------------------------------------------------------------ controls

        /// <summary>Move the control rods towards this insertion, 0 (out) to 1 (in). Ignored after a scram.</summary>
        public void SetRods(double insertion)
        {
            if (Scrammed) return;
            RodTarget = Math.Max(0, Math.Min(1, insertion));
        }

        /// <summary>Pump setting, 0 (stopped) to 1 (full flow). The flow follows it in about two seconds.</summary>
        public void SetPump(double flow) => PumpCommand = Math.Max(0, Math.Min(1, flow));

        /// <summary>Emergency shutdown: rods are driven all the way in and cannot be withdrawn until a reset.</summary>
        public void Scram()
        {
            if (Scrammed || Exploded) return;
            Scrammed = true;
            RodTarget = 1;
            // An RBMK at low power has a short positive scram transient: the graphite tips enter first.
            if (Moderator == ReactorModerator.Graphite && PowerFraction < 0.4 && RodInsertion < 0.85)
                ScramPulse = 0.0045;
        }

        /// <summary>The core has been broken up from outside: the chain reaction ends and what it held is open to the air.</summary>
        public void Destroy(double released = 0.2)
        {
            if (Exploded) return;
            Exploded = Wrecked = PressureRuptured = ContainmentBreached = true;
            ReleaseFraction = Math.Min(1, ReleaseFraction + Math.Max(0, released));
            HydrogenKg = 0;
            PressureMPa = 0.1;
        }

        private void Protect()
        {
            if (!Protection || Scrammed || Exploded) return;
            if (PowerFraction > 1.2 || PressureMPa > 1.15 * NominalPressureMPa
                || FuelTemperatureK > NominalFuelTemperatureK + 200 || (PowerFraction > 0.1 && CoolantFlow < 0.7 * InitialPump))
            {
                Scram();
                Tripped = true;
            }
        }

        /// <summary>Reactivity from the control and feedback terms, in Δk/k, at the present state.</summary>
        public double Reactivity()
        {
            double voidSpan = Math.Max(1e-4, 1 - NominalVoidFraction);
            double rod = RodWorth * (InitialRodInsertion - RodInsertion);
            double voidTerm = VoidWorth * (VoidFraction - NominalVoidFraction) / voidSpan;
            double temperature = FuelReactivityPerK * (FuelTemperatureK - NominalFuelTemperatureK);
            double xenon = -XenonWorth * (Xenon - 1);
            return rod + voidTerm + temperature + xenon + ScramPulse - ShutdownWorth * ShutdownRods;
        }

        // ------------------------------------------------------------ simulation

        /// <summary>Advance the plant. The step is split internally, so long calls stay stable.</summary>
        public void Step(double seconds)
        {
            if (!(seconds > 0) || double.IsNaN(seconds) || double.IsInfinity(seconds)) return;
            double left = seconds;
            while (left > 1e-9)
            {
                double h = Math.Min(left, 0.1);
                StepOnce(h);
                left -= h;
            }
        }

        private void StepOnce(double h)
        {
            TimeSeconds += h;
            Protect();

            // The rods and the pump move at finite speed.
            double wanted = Scrammed ? 1 : RodTarget;
            double speed = Scrammed ? ScramSpeedPerSecond : RodSpeedPerSecond;
            double travel = wanted - RodInsertion;
            RodInsertion += Math.Sign(travel) * Math.Min(Math.Abs(travel), speed * h);
            double flowChange = PumpCommand - CoolantFlow;
            CoolantFlow += Math.Sign(flowChange) * Math.Min(Math.Abs(flowChange), PumpResponsePerSecond * h);

            if (Scrammed) ShutdownRods = Math.Min(1, ShutdownRods + ScramSpeedPerSecond * h);
            // With the circuit open the pump pushes the water out, and with the core gone there is nothing to push it through.
            double flow = Exploded ? 0 : PressureRuptured ? 0.3 * CoolantFlow : Math.Max(CoolantFlow, NaturalCirculation);

            double lambda = DelayedDecayPerSecond, beta = Beta, prompt = PromptGenerationSeconds;
            ScramPulse *= Math.Exp(-h / 1.5);
            double rho = Math.Max(-0.12, Math.Min(0.08, Reactivity()));
            // A core that has flown apart is no longer a reactor.
            if (Exploded) rho = -0.12;
            // The steam burst has already thrown the channels out of place: within a second it cannot stay critical.
            else if (PressureRuptured) rho -= 0.12 * Math.Min(1, (TimeSeconds - RupturedAt) / 0.8);
            LastReactivity = rho;

            // Implicit Euler for the two coupled kinetic equations; stable at the step sizes used here.
            double a = 1 - h * (rho - beta) / prompt;
            double b = h * lambda;
            double det = a * (1 + b) - h * h * lambda * beta / prompt;
            double newPower, newPrecursors;
            if (det > 0.02)
            {
                newPower = (PowerFraction * (1 + b) + b * Precursor) / det;
                newPrecursors = (Precursor * a + h * beta / prompt * PowerFraction) / det;
            }
            else
            {
                newPower = PowerFraction * Math.Exp(Math.Max(-20, Math.Min(20, h * (rho - beta) / prompt)));
                newPrecursors = Precursor;
            }
            PowerFraction = Math.Max(0, Math.Min(MaximumPowerFraction, newPower));
            Precursor = Math.Max(0, Math.Min(MaximumPowerFraction * beta / (prompt * lambda), newPrecursors));
            if (Exploded)
            {
                PowerFraction *= Math.Exp(-h / 0.3);
                Precursor *= Math.Exp(-h / 0.3);
            }
            PeakPowerFraction = Math.Max(PeakPowerFraction, PowerFraction);

            // Decay heat follows the fission power with a short, game-friendly time constant.
            double decayTarget = DecayYield * Math.Min(PowerFraction, 3);
            DecayHeatFraction += (decayTarget - DecayHeatFraction) * Math.Min(1, h / DecayTimeConstantSeconds);

            double voidSeverity = Math.Max(0, Math.Min(1, (VoidFraction - NominalVoidFraction) / Math.Max(1e-4, 1 - NominalVoidFraction)));
            double denominator = Math.Max(1, NominalFuelTemperatureK - NominalCoolantTemperatureK);
            double transferPerK = RatedThermalPowerMW / denominator;
            double removalPerK = RatedThermalPowerMW / Math.Max(1, NominalCoolantTemperatureK - CoolantInletTemperatureK);

            double thermal = (1 - DecayYield) * PowerFraction + DecayHeatFraction;
            if (Moderator == ReactorModerator.Graphite && GraphiteFire > 0)
                thermal += GraphiteFire * GraphiteFireBonusMW / RatedThermalPowerMW;
            double heatMW = thermal * RatedThermalPowerMW;
            double transferMW = transferPerK * (FuelTemperatureK - CoolantTemperatureK) * (1 - 0.3 * voidSeverity);
            // Fuel in the open cools by radiation and by the air.
            // Steam rushing out cools bare fuel poorly.
            if (PressureRuptured) transferMW *= 0.15;
            if (Exploded) transferMW = 0.07 * RatedThermalPowerMW * Math.Pow(FuelTemperatureK / 2400, 4);
            double removedMW = flow > 0
                ? removalPerK * flow * Math.Max(0, CoolantTemperatureK - CoolantInletTemperatureK) * (1 - 0.35 * voidSeverity)
                : 0;
            FuelTemperatureK += h * (heatMW - transferMW) / FuelHeatCapacityMJPerK;
            if (Exploded) CoolantTemperatureK += (373 - CoolantTemperatureK) * Math.Min(1, h / 5);
            else CoolantTemperatureK += h * (transferMW - removedMW) / (CoolantHeatCapacityMJPerK * (1 + 7 * voidSeverity));
            FuelTemperatureK = Math.Max(293, Math.Min(4500, FuelTemperatureK));
            PeakFuelTemperatureK = Math.Max(PeakFuelTemperatureK, FuelTemperatureK);
            CoolantTemperatureK = Math.Max(293, Math.Min(4500, CoolantTemperatureK));

            // Steam voids respond to the coolant passing its boiling point; the pump strips some of them.
            double superheat = Math.Max(0, Math.Min(1, (CoolantTemperatureK - BoilingPointK) / 35));
            double voidTarget = NominalVoidFraction + (1 - NominalVoidFraction) * superheat * (1 - 0.25 * CoolantFlow);
            // Without pressure the water flashes to steam.
            if (PressureRuptured) voidTarget = 1;
            VoidFraction += (voidTarget - VoidFraction) * Math.Min(1, h * (0.8 + 0.4 * CoolantFlow));
            VoidFraction = Math.Max(0, Math.Min(1, VoidFraction));

            // The pressure boundary follows the coolant temperature and the steam in the core.
            double targetPressure = NominalPressureMPa + Math.Max(0, CoolantTemperatureK - NominalCoolantTemperatureK) * 0.04
                + (VoidFraction - NominalVoidFraction) * 2.0 + Math.Max(0, PowerFraction - 1) * 0.25;
            if (ContainmentBreached) targetPressure = 0.25;
            PressureMPa += (targetPressure - PressureMPa) * Math.Min(1, h / 1.5);

            // Iodine-135 decays into xenon-135, which burns up under flux. The time constants are shortened for play.
            double lambdaI = Math.Log(2) / IodineHalfLifeSeconds, lambdaX = Math.Log(2) / XenonHalfLifeSeconds;
            double oldIodine = Iodine, flux = Math.Min(PowerFraction, 3);
            Iodine = Math.Max(0, Iodine + h * lambdaI * (flux - Iodine));
            // At full flux neutron capture removes xenon quickly, so its equilibrium stays small. With the
            // flux gone that burnup stops while iodine keeps feeding it: the xenon peak after a shutdown.
            double fullProduction = lambdaI * (0.955 + 0.047);
            double capture = Math.Max(0, fullProduction - lambdaX) * flux;
            Xenon = Math.Max(0, Xenon + h * (lambdaI * (0.955 * oldIodine + 0.047 * flux) - (lambdaX + capture) * Xenon));

            // Zirconium cladding oxidises in steam. The rate climbs steeply with temperature.
            if (FuelTemperatureK > 1150 && !Exploded)
            {
                double increase = Math.Min(1 - CladdingDamage, h * 0.0025 * Math.Exp(Math.Min(8, (FuelTemperatureK - 1150) / 170)));
                CladdingDamage += increase;
                HydrogenKg = Math.Min(100, HydrogenKg + increase * 40);
                // Zirconium burning in steam gives off some 150 MJ for each kilogram of hydrogen.
                FuelTemperatureK = Math.Min(4500, FuelTemperatureK + increase * 40 * 150 / FuelHeatCapacityMJPerK);
            }

            if (Moderator == ReactorModerator.Graphite)
            {
                double fireTarget = FuelTemperatureK > 1400 && CladdingDamage > 0.05
                    ? Math.Max(0, Math.Min(1, (FuelTemperatureK - 1400) / 600)) : 0;
                GraphiteFire += (fireTarget - GraphiteFire) * Math.Min(1, h * 0.12);
            }

            if (FuelTemperatureK > 2550 && !Exploded)
            {
                double rate = 0.07 * Math.Pow(Math.Max(0, (FuelTemperatureK - 2550) / 500), 2);
                MeltFraction = Math.Min(1, MeltFraction + h * rate);
            }
            if (MeltFraction >= 0.25) Meltdown = true;
            if (Meltdown) TimeInMeltdown += h;

            // A steam explosion ruptures the pressure boundary; later hydrogen can explode too.
            if (!PressureRuptured && PressureMPa >= RupturePressureMPa)
            {
                PressureRuptured = ContainmentBreached = true;
                RupturedAt = TimeSeconds;
                SteamExplosionCount++;
                ExplosionCount++;
                ExplosionPending = true;
                PendingExplosionKgTNT += 2.5 + 4 * VoidFraction;
                ReleaseFraction = Math.Min(1, ReleaseFraction + 0.05 + 0.08 * VoidFraction);
                CladdingDamage = Math.Max(CladdingDamage, 0.1);
                PressureMPa = 0.3;
                GraphiteFire = Math.Max(GraphiteFire, Moderator == ReactorModerator.Graphite ? 0.25 : 0);
            }

            if (!Exploded && FuelTemperatureK > 1100 && HydrogenKg >= HydrogenExplosionKg
                && (!PressureRuptured || TimeSeconds - RupturedAt > 1))
            {
                Exploded = true;
                Meltdown = true;
                ContainmentBreached = true;
                MeltFraction = Math.Max(MeltFraction, 0.35);
                ExplosionCount++;
                ExplosionPending = true;
                PendingExplosionKgTNT += 7 + 9 * Math.Max(MeltFraction, VoidFraction);
                ReleaseFraction = Math.Min(1, ReleaseFraction + 0.35);
                HydrogenKg = 0;
                PressureMPa = 0.25;
            }

            // Once the barrier is open, fission products keep escaping while the core is hot.
            if (ContainmentBreached && !Exploded)
                ReleaseFraction = Math.Min(1, ReleaseFraction + h * (0.0012 + 0.003 * MeltFraction));
        }
    }
}
