using System;
using System.Collections.Generic;
using Artemis.Core;

namespace Artemis.Planetary
{
    public sealed partial class PlanetarySystem
    {
        /// <summary>Enables heating, cooling, evaporation and state factors.</summary>
        public bool ThermalEvolution { get; set; } = true;
        /// <summary>Stellar years that pass per simulated year (accelerated stellar evolution).</summary>
        public double StellarTimeScale { get; set; } = 1;
        /// <summary>Mass removed from the simulation as distant debris, kg.</summary>
        public double EscapedMass { get; private set; }
        /// <summary>Mass lost to space by evaporation and surface models, kg.</summary>
        public double EvaporatedMass { get; private set; }
        /// <summary>Total mass swallowed by black holes and neutron stars, kg (already part of their mass).</summary>
        public double AccretedMass { get; private set; }

        // Debris passing this close to a compact object falls into it (disc accretion is not resolved).
        private static double CaptureRadius(CelestialBody b) => IsCompact(b) ? Math.Max(3 * b.Radius, 5e7) : b.Radius;

        /// <summary>Momentum carried by <see cref="EscapedMass"/> and <see cref="EvaporatedMass"/>.</summary>
        public Vector3D LedgerMomentum { get; private set; }

        private const double Sigma = 5.670374e-8;

        private void UpdateLight(CelestialBody b)
        {
            b.Light.Clear();
            double total = 0;
            foreach (var s in _bodies)
            {
                if (s == b || s.Kind != BodyKind.Star || s.Luminosity <= 0) continue;
                var d = s.Position - b.Position;
                double r2 = Math.Max(d.MagnitudeSquared, s.Radius * s.Radius);
                double flux = s.Luminosity / (4 * Math.PI * r2);
                b.Light.Add(new StarLight { Star = s, Irradiance = flux, Direction = d.Normalized });
                total += flux;
            }
            b.Irradiance = total;
        }

        /// <summary>
        /// Surface model feedback: sets the temperature and the water and atmosphere masses. Mass that
        /// disappears from the body is booked as evaporated (negative amounts book accretion).
        /// </summary>
        public void OverrideSurface(CelestialBody body, double temperature, double waterMass, double atmosphereMass)
        {
            body.SurfaceTemperature = temperature;
            double before = body.Mass;
            body.SetReservoirs(waterMass, atmosphereMass);
            double lost = before - body.Mass;
            EvaporatedMass += lost;
            LedgerMomentum += body.Velocity * lost;
        }

        private static float Smooth(double a, double b, double x)
        {
            double t = Math.Max(0, Math.Min(1, (x - a) / (b - a)));
            return (float)(t * t * (3 - 2 * t));
        }

        private void UpdatePhysics(CelestialBody b, double dt)
        {
            if (b.Kind == BodyKind.Star || b.Kind == BodyKind.BlackHole)
            {
                UpdateStar(b, dt);
                return;
            }
            if (!ThermalEvolution) return;
            UpdateLight(b);

            // Internal heat: scaled from the Earth (87 mW/m^2 at 5700 K).
            double re = b.Radius / 6.371e6;
            b.CoreHeatFlux = 0.087 * Math.Pow(b.CoreTemperature / 5700, 4) * (b.Mass / 5.972e24) / (re * re + 1e-12);
            double area = 4 * Math.PI * b.Radius * b.Radius;
            b.CoreTemperature = Math.Max(30, b.CoreTemperature - b.CoreHeatFlux * area * dt / (b.Mass * 1000));

            b.TidalHeating = 0;
            var host = b.Primary;
            if (host != null)
            {
                var r = b.Position - host.Position;
                Kepler.ToShape(G * (host.Mass + b.Mass), r, b.Velocity - host.Velocity, out double a, out double e);
                if (a > 0 && e < 1)
                {
                    double n = Math.Sqrt(G * (host.Mass + b.Mass) / (a * a * a));
                    b.TidalHeating = 10.5 * 0.015 * G * host.Mass * host.Mass * Math.Pow(b.Radius, 5) * n * e * e / Math.Pow(a, 6);
                }
            }

            if (b.SurfaceModel == null)
            {
                // Radiative balance, relaxed implicitly so any step size is stable.
                double inner = b.CoreHeatFlux + b.TidalHeating / area;
                double absorbed = b.Irradiance * (1 - b.Albedo) / 4 + inner;
                double equilibrium = Math.Max(3, Math.Pow(absorbed * (1 + b.Greenhouse) / Sigma, 0.25));
                // What a veil has taken away is kept apart, so that it comes back as the veil settles.
                double t = Math.Max(3, b.SurfaceTemperature - b.ClimateAnomaly);
                double hot = Math.Max(t, equilibrium);
                double capacity = t > 1400 ? 5e9 : 2e8;       // J/m^2/K, latent heat of magma included
                double rate = 4 * Sigma * hot * hot * hot / (capacity * (1 + b.Greenhouse));
                b.SurfaceTemperature = equilibrium + (t - equilibrium) * Math.Exp(-rate * dt) + b.ClimateAnomaly;
                LumpedVeil(b, dt, equilibrium);
            }
            double temperature = b.SurfaceTemperature;

            if (b.InitialVolatiles < 0) b.InitialVolatiles = b.WaterMass + b.AtmosphereMass;
            b.MassLossRate = 0;
            bool giant = b.Kind == BodyKind.GasGiant || b.Kind == BodyKind.IceGiant;
            if (b.SurfaceModel == null && !b.IsCluster)
            {
                // Boiling moves water into the atmosphere.
                if (!giant && temperature > 420 && b.WaterMass > 0)
                {
                    double moved = b.WaterMass * (1 - Math.Exp(-dt / (100 * Kepler.Year) * (temperature - 420) / 200));
                    b.SetReservoirs(b.WaterMass - moved, b.AtmosphereMass + moved);
                }
                // Energy limited hydrodynamic escape and rock sublimation.
                double rate = 0;
                if (b.Irradiance > 5 * 1361 || temperature > 1000)
                    rate = 1e-4 * Math.PI * Math.Pow(b.Radius, 3) * b.Irradiance / (G * b.Mass);
                double sublimation = temperature > 2500 ? area * 0.01 * (temperature - 2500) / 500 : 0;
                double gasLoss = Math.Min(rate * dt, b.AtmosphereMass);
                double rockLoss = Math.Min(sublimation * dt, 0.001 * b.Mass);
                if (b.Kind == BodyKind.Comet && b.Irradiance > 200)
                    gasLoss = 0;
                double iceLoss = b.Kind == BodyKind.Comet ? Math.Min(area * Math.Max(0, b.Irradiance - 200) / 2.8e6 * dt, b.WaterMass) : 0;
                if (gasLoss + rockLoss + iceLoss > 0)
                {
                    double before = b.Mass;
                    b.SetReservoirs(b.WaterMass - iceLoss, b.AtmosphereMass - gasLoss);
                    if (rockLoss > 0)
                    {
                        var c = b.Composition;
                        double silicate = Math.Max(b.Mass * c.Silicate - rockLoss, 0);
                        double iron = b.Mass * c.Iron, water = b.Mass * c.Water, gas = b.Mass * c.Gas;
                        b.Mass = iron + silicate + water + gas;
                        b.Composition = new Composition(iron, silicate, water, gas);
                    }
                    double lost = before - b.Mass;
                    EvaporatedMass += lost;
                    LedgerMomentum += b.Velocity * lost;
                    b.MassLossRate = lost / Math.Max(dt, 1e-9);
                }
            }

            bool water1 = b.WaterMass > 0;
            double initial = b.InitialVolatiles;
            b.State = new BodyState
            {
                Frozen = 1 - Smooth(230, 273, temperature),
                Temperate = Smooth(250, 280, temperature) * (1 - Smooth(310, 370, temperature)),
                OceansBoiling = water1 ? Smooth(340, 450, temperature) : 0,
                AtmosphereStripped = initial > 0 ? (float)Math.Max(0, Math.Min(1, 1 - (b.WaterMass + b.AtmosphereMass) / initial)) : 0,
                Molten = giant ? 0 : Smooth(900, 1700, temperature),
                Vaporising = giant ? 0 : Smooth(2200, 3200, temperature),
            };

            ShedSpin(b);
        }

        private void ShedSpin(CelestialBody b)
        {
            double limit = b.BreakUpPeriod;
            if (b.SpinPeriod == 0 || Math.Abs(b.SpinPeriod) >= limit || b.Radius < 1e5) return;
            // The equator is unbound: launch 1% of the mass into a ring and slow down.
            const int count = 40;
            var axis = b.SpinAxis.Normalized * Math.Sign(b.SpinPeriod);
            var e1 = Vector3D.Cross(axis, Math.Abs(axis.Z) < 0.9 ? new Vector3D(0, 0, 1) : new Vector3D(1, 0, 0)).Normalized;
            var e2 = Vector3D.Cross(axis, e1);
            double m = 0.01 * b.Mass / count;
            var mix = Shed(b, m * count);
            double speed = 1.02 * Math.Sqrt(G * b.Mass / (1.1 * b.Radius));
            var momentum = Vector3D.Zero;
            for (int i = 0; i < count; i++)
            {
                double a = 2 * Math.PI * i / count;
                var radial = e1 * Math.Cos(a) + e2 * Math.Sin(a);
                var tangent = e2 * Math.Cos(a) - e1 * Math.Sin(a);
                var v = b.Velocity + tangent * speed;
                momentum += tangent * (speed * m);
                AddParticle(b, b.Position + radial * (1.1 * b.Radius), v, ParticleDebris, m, mix);
            }
            b.Velocity -= momentum / b.Mass;
            b.SpinPeriod *= 1.08;
        }

        private void UpdateStar(CelestialBody s, double dt)
        {
            if (s.Kind == BodyKind.BlackHole) { s.Stage = StellarStage.BlackHole; return; }
            if (s.Stage == StellarStage.None) Stars.Apply(s, StellarStage.MainSequence);
            MassTransfer(s, dt);
            s.Age += dt / Kepler.Year * StellarTimeScale;
            double life = Stars.Lifetime(s.Mass);
            switch (s.Stage)
            {
                case StellarStage.Protostar:
                    if (s.Age > 0.005 * life) ChangeStage(s, StellarStage.MainSequence);
                    break;
                case StellarStage.MainSequence:
                    if (s.Age > life) ChangeStage(s, StellarStage.Giant);
                    break;
                case StellarStage.Giant:
                    if (s.Age > 1.1 * life)
                    {
                        if (s.Mass > 8 * Stars.SolarMass) Supernova(s);
                        else
                        {
                            // The envelope leaves as a planetary nebula.
                            double core = Math.Min(s.Mass, 0.45 * Stars.SolarMass + 0.1 * s.Mass);
                            Eject(s, s.Mass - core, 1.3 * s.EscapeVelocity + 1.5e4, 600);
                            ChangeStage(s, StellarStage.WhiteDwarf);
                        }
                    }
                    break;
            }
        }

        /// <summary>Sets a stellar life stage by hand.</summary>
        public void ChangeStage(CelestialBody star, StellarStage stage)
        {
            Stars.Apply(star, stage);
            _events.Add(new PlanetaryEvent { Kind = PlanetaryEventKind.StageChanged, Time = Time, Target = star, Position = star.Position });
        }

        /// <summary>Explodes a star: an ejecta shell of particles plus a neutron star or black hole remnant.</summary>
        public void Supernova(CelestialBody star, int particles = 2000)
        {
            double remnant = star.Mass > 20 * Stars.SolarMass ? 0.3 * star.Mass : Math.Min(1.5 * Stars.SolarMass, 0.5 * star.Mass);
            double ejected = star.Mass - remnant;
            Eject(star, ejected, 8e6, particles);
            Stars.Apply(star, remnant > 2.2 * Stars.SolarMass ? StellarStage.BlackHole : StellarStage.NeutronStar);
            _events.Add(new PlanetaryEvent { Kind = PlanetaryEventKind.Supernova, Time = Time, Target = star, Position = star.Position, Energy = 1e44 });
            foreach (var b in _bodies)
            {
                if (b == star || b.IsCluster) continue;
                // Deposited heat: the share of 1e44 J intercepted by the body, spread over its outer layer.
                double share = b.Radius * b.Radius / (4 * Math.Max((b.Position - star.Position).MagnitudeSquared, 1));
                b.SurfaceTemperature = Math.Min(2e4, b.SurfaceTemperature + 1e44 * 0.01 * share / (4 * Math.PI * b.Radius * b.Radius * 5e9));
            }
        }

        private void Eject(CelestialBody star, double mass, double speed, int count)
        {
            if (mass <= 0) return;
            double m = mass / count;
            var momentum = Vector3D.Zero;
            double radius = star.Radius;
            star.Mass -= mass;
            for (int i = 0; i < count; i++)
            {
                // Fibonacci sphere (a circle for flat systems).
                double z = star.Position.Z == 0 && star.Velocity.Z == 0 ? 0 : 1 - 2 * (i + 0.5) / count;
                double s = Math.Sqrt(1 - z * z), a = i * 2.39996323;
                var d = new Vector3D(s * Math.Cos(a), s * Math.Sin(a), z);
                double v = speed * (0.8 + 0.4 * ((i * 37) % 101) / 100.0);
                momentum += d * (v * m);
                AddParticle(star, star.Position + d * radius, star.Velocity + d * v, ParticleEjecta, m);
            }
            star.Velocity -= momentum / star.Mass;
        }

        /// <summary>Roche lobe overflow onto a compact or smaller companion.</summary>
        private void MassTransfer(CelestialBody donor, double dt)
        {
            foreach (var other in _bodies)
            {
                if (other == donor || other.IsCluster || (other.Kind != BodyKind.Star && other.Kind != BodyKind.BlackHole)) continue;
                double d = (other.Position - donor.Position).Magnitude;
                double q = donor.Mass / other.Mass, q13 = Math.Pow(q, 1.0 / 3.0);
                // Eggleton's Roche lobe radius.
                double lobe = d * 0.49 * q13 * q13 / (0.6 * q13 * q13 + Math.Log(1 + q13));
                double overflow = donor.Radius / lobe - 1;
                if (overflow <= 0) continue;
                double moved = Math.Min(donor.Mass * 0.01, donor.Mass * Math.Pow(Math.Min(overflow, 1), 3) * dt / (50 * Kepler.Year));
                double m = other.Mass + moved;
                other.Velocity = (other.Velocity * other.Mass + donor.Velocity * moved) / m;
                other.Mass = m;
                donor.Mass -= moved;
                donor.MassLossRate = moved / Math.Max(dt, 1e-9);
                break;
            }
        }
    }
}
