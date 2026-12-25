using System;
using System.Collections.Generic;
using Artemis.Core;

namespace Artemis.Planetary
{
    // The whole running state as bytes: a system read back continues exactly as the one written,
    // collisions in progress included. Pending events are not part of it (a paused impact is found
    // again at the next step).
    public sealed partial class PlanetarySystem
    {
        private const int StateVersion = 4;
        private const int MaxBodies = 4000, MaxStateParticles = 2_000_000, MaxClusterParticles = 400_000;
        private const long MaxDraws = 20_000_000;

        /// <summary>Writes the complete state.</summary>
        public void WriteState(StateWriter w) => WriteState(w, StateVersion);

        internal void WriteState(StateWriter w, int version)
        {
            w.Int(version);
            w.Double(_gravityMultiplier);
            w.Double(Time); w.Double(MaxStep); w.Double(Accuracy); w.Double(GiantImpactMassRatio);
            w.Double(TrailInterval); w.Double(FrameBudgetMilliseconds); w.Double(_nextTrail);
            w.Double(StellarTimeScale); w.Double(ParticleStep); w.Double(_particleLag);
            w.Double(EscapedMass); w.Double(EvaporatedMass); w.Double(AccretedMass); w.Vector(LedgerMomentum);
            w.Double(AccretionInterval); w.Double(_accretionLag); w.Double(MoonletMass);
            w.Int((int)ImpactBehavior); w.Int(TrailLength); w.Int(ImpactParticles); w.Int(ImpactDimensions);
            w.Int(ClusterSubSteps); w.Int(_moonlets); w.Long(_accretionDraws);
            w.Bool(ThermalEvolution); w.Bool(DebrisAccretion);

            w.Int(_bodies.Count);
            foreach (var b in _bodies) WriteBody(w, b, version);
            foreach (var b in _bodies) w.Int(b.Primary == null ? -1 : _bodies.IndexOf(b.Primary));

            w.Int(ParticleCount);
            w.Array(_pr, ParticleCount); w.Array(_pv, ParticleCount); w.Array(_pa, ParticleCount); w.Array(_last, ParticleCount);
            w.Array(_pm, ParticleCount); w.Array(_group, ParticleCount);
            for (int i = 0; i < ParticleCount; i++) w.Int(_host[i] == null ? -1 : _bodies.IndexOf(_host[i]!));

            w.Int(_clusters.Count);
            foreach (var c in _clusters)
            {
                w.Int(_bodies.IndexOf(c.Proxy));
                w.Double(c.Age); w.Double(c.MinimumAge); w.Double(c.MaximumAge); w.Int(c.Syncs);
                w.Int(c.Sources.Count);
                foreach (var s in c.Sources) WriteBody(w, s, version);
                c.Simulation.WriteState(w);
            }

            // A collision that was holding time while its particles were being built.
            var (a, b2) = _waiting != null ? (_waiting.A, _waiting.B) : _resume;
            w.Int(a == null ? -1 : _bodies.IndexOf(a));
            w.Int(b2 == null ? -1 : _bodies.IndexOf(b2));

            if (version < 3) return;
            w.Double(AccretionTimeScale); w.Int(MaxMoonlets);
            for (int i = 0; i < ParticleCount; i++)
            {
                var c = _mix[i];
                w.Double(c.Iron); w.Double(c.Silicate); w.Double(c.Water); w.Double(c.Gas);
            }
        }

        /// <summary>Builds a system from a state written by <see cref="WriteState"/>.</summary>
        public static PlanetarySystem ReadState(StateReader r)
        {
            int version = r.Int(1, int.MaxValue);
            if (version > StateVersion) throw StateReader.Bad("written by a newer version");
            var s = new PlanetarySystem();
            s._gravityMultiplier = r.Range(1e-6, 1e6);
            s.Time = r.Double(); s.MaxStep = r.Range(1e-3, 1e12); s.Accuracy = r.Range(1e-4, 10);
            s.GiantImpactMassRatio = r.Range(0, 1);
            s.TrailInterval = r.Range(0, 1e15); s.FrameBudgetMilliseconds = r.Range(0, 1e6); s._nextTrail = r.Double();
            s.StellarTimeScale = r.Range(0, 1e15); s.ParticleStep = r.Range(1e-3, 1e15); s._particleLag = r.Range(0, 1e15);
            s.EscapedMass = r.Double(); s.EvaporatedMass = r.Double(); s.AccretedMass = r.Double();
            s.LedgerMomentum = r.Vector(1e60);
            s.AccretionInterval = r.Range(1, 1e15); s._accretionLag = r.Range(0, 1e18); s.MoonletMass = r.Range(0, 1e45);
            s.ImpactBehavior = (GiantImpactBehavior)r.Int(0, 2);
            s.TrailLength = r.Int(0, 100_000);
            s.ImpactParticles = r.Int(1, 200_000);
            s.ImpactDimensions = r.Int(2, 3);
            s.ClusterSubSteps = r.Int(1, 10_000);
            s._moonlets = r.Int(0, int.MaxValue / 2);
            long draws = r.Long(MaxDraws);
            for (long k = 0; k < draws; k++) s._accretionRandom.NextDouble();
            s._accretionDraws = draws;
            s.ThermalEvolution = r.Bool(); s.DebrisAccretion = r.Bool();

            int count = r.Count(MaxBodies, 200);
            var ids = new HashSet<string>(StringComparer.OrdinalIgnoreCase);
            for (int i = 0; i < count; i++)
            {
                var b = ReadBody(r, s._gravityMultiplier, version);
                if (b.Id.Length == 0 || !ids.Add(b.Id)) throw StateReader.Bad("body ids are not unique");
                s._bodies.Add(b);
            }
            for (int i = 0; i < count; i++)
            {
                int p = r.Int(-1, count - 1);
                if (p == i) throw StateReader.Bad("a body orbits itself");
                if (p >= 0) s._bodies[i].Primary = s._bodies[p];
            }
            foreach (var b in s._bodies)
            {
                // The light list is derived; the irradiance is part of the state.
                double irradiance = b.Irradiance;
                s.UpdateLight(b);
                b.Irradiance = irradiance;
            }

            int n = r.Count(MaxStateParticles, 4 * 24 + 8 + 1 + 4);
            var pr = r.Array<Vector3D>(n); var pv = r.Array<Vector3D>(n); var pa = r.Array<Vector3D>(n); var last = r.Array<Vector3D>(n);
            CheckVectors(pr); CheckVectors(pv); CheckVectors(pa); CheckVectors(last);
            var mass = r.Doubles(n, 0, 1e45);
            var group = r.Array<byte>(n);
            for (int i = 0; i < n; i++)
            {
                int h = r.Int(-1, count - 1);
                var host = h < 0 ? null : s._bodies[h];
                if (host != null) s.AddParticle(host, host.Position, host.Velocity, group[i], mass[i]);
                else s.AddOrphan(group[i], mass[i]);
                s._pr[i] = pr[i]; s._pv[i] = pv[i]; s._pa[i] = pa[i]; s._last[i] = last[i];
            }

            int clusters = r.Count(32, 64);
            for (int k = 0; k < clusters; k++)
            {
                int at = r.Int(0, count - 1);
                var proxy = s._bodies[at];
                if (!proxy.IsCluster || s._clusters.Exists(c => c.Proxy == proxy)) throw StateReader.Bad("cluster without its body");
                var cluster = new ImpactCluster
                {
                    Proxy = proxy, Age = r.Range(0, 1e15), MinimumAge = r.Range(0, 1e15), MaximumAge = r.Range(0, 1e15),
                    Syncs = r.Int(0, int.MaxValue),
                };
                int sources = r.Int(1, 64);
                for (int i = 0; i < sources; i++) cluster.Sources.Add(ReadBody(r, s._gravityMultiplier, version));
                cluster.Simulation = PlanetaryImpactSimulation.ReadState(r, sources, MaxClusterParticles, s._gravityMultiplier);
                s._clusters.Add(cluster);
            }
            foreach (var b in s._bodies)
                if (b.IsCluster && !s._clusters.Exists(c => c.Proxy == b)) throw StateReader.Bad("cluster body without particles");

            int a = r.Int(-1, count - 1), other = r.Int(-1, count - 1);
            // Started again by the next Advance, in the way that caller asks for.
            if (a >= 0) s._resume = (s._bodies[a], other < 0 || other == a ? null : s._bodies[other]);
            if (version >= 3)
            {
                s.AccretionTimeScale = r.Range(0, 1e9); s.MaxMoonlets = r.Int(0, MaxBodies);
                var mix = r.Doubles(n * 4, 0, 1);
                for (int i = 0; i < n; i++)
                    // Not normalised again: it must go on exactly as it was.
                    s._mix[i] = new Composition { Iron = mix[4 * i], Silicate = mix[4 * i + 1], Water = mix[4 * i + 2], Gas = mix[4 * i + 3] };
            }
            return s;
        }

        // A particle with no host moves on a straight line; its state is absolute.
        private void AddOrphan(byte group, double mass)
        {
            var nowhere = new CelestialBody();
            AddParticle(nowhere, Vector3D.Zero, Vector3D.Zero, group, mass);
            _host[ParticleCount - 1] = null;
        }

        private static void CheckVectors(Vector3D[] values)
        {
            foreach (var v in values)
                if (!(Math.Abs(v.X) <= 1e30 && Math.Abs(v.Y) <= 1e30 && Math.Abs(v.Z) <= 1e30))
                    throw StateReader.Bad("particle not finite");
        }

        private static void WriteBody(StateWriter w, CelestialBody b, int version)
        {
            w.Text(b.Id); w.Text(b.Name); w.Text(b.NameIt);
            w.Int((int)b.Kind); w.Double(b.Mass); w.Double(b.Radius); w.Int((int)b.Lock);
            var c = b.Composition;
            w.Bool(b.HasComposition);
            w.Double(c.Iron); w.Double(c.Silicate); w.Double(c.Water); w.Double(c.Gas);
            w.Vector(b.Position); w.Vector(b.Velocity); w.Vector(b.SpinAxis);
            w.Double(b.SpinPeriod); w.Double(b.SpinAngle); w.Double(b.SurfaceTemperature); w.Double(b.CoreTemperature);
            w.Double(b.Albedo); w.Double(b.Greenhouse); w.Double(b.MagneticField);
            w.UInt(b.Color); w.UInt(b.Color2); w.UInt(b.AtmosphereColor); w.Double(b.RingRadius);
            w.Bool(b.TidalDisruption); w.Bool(b.TidalContact); w.Bool(b.IsCluster); w.Vector(b.Recoil);
            w.Double(b.AccretedMass); w.Int((int)b.Stage); w.Double(b.Age); w.Double(b.Luminosity);
            w.Double(b.Irradiance); w.Double(b.CoreHeatFlux); w.Double(b.TidalHeating); w.Double(b.MassLossRate);
            w.Float(b.State.Frozen); w.Float(b.State.Temperate); w.Float(b.State.OceansBoiling);
            w.Float(b.State.AtmosphereStripped); w.Float(b.State.Molten); w.Float(b.State.Vaporising);
            w.Double(b.InitialVolatiles);

            w.Int(b.Craters.Count);
            foreach (var x in b.Craters)
            {
                w.Vector(x.Direction); w.Double(x.SpinAngleAtImpact); w.Double(x.AngularRadius);
                w.Double(x.Diameter); w.Double(x.Depth); w.Double(x.Age); w.Double(x.Heat);
            }
            w.Int(b.Trail.Count);
            foreach (var p in b.Trail) w.Vector(p);
            if (version < 2) return;
            w.Bool(b.Outline != null);
            if (b.Outline != null) w.Array(b.Outline.Radii.ToArray(), b.Outline.Radii.Length);
            if (version < 4) return;
            w.Double(b.Veil.Dust); w.Double(b.Veil.Soot); w.Double(b.Veil.Sulphate);
            w.Double(b.ClimateAnomaly); w.Double(b.CarbonWarming);
            w.Double(b.StrikeTemperature); w.Double(b.StrikeCarbon); w.Double(b.StrikeTime);
        }

        private static CelestialBody ReadBody(StateReader r, double gravity, int version)
        {
            var b = new CelestialBody
            {
                Id = r.Text(200), Name = r.Text(200), NameIt = r.Text(200), Kind = (BodyKind)r.Int(0, (int)BodyKind.BlackHole),
                Mass = r.Range(0, 1e45), Radius = r.Range(1e-3, 1e15), Lock = (EditLock)r.Int(0, 2),
                GravityMultiplier = gravity,
            };
            // Set as written: the constructor would normalise again and change the last bit.
            bool own = r.Bool();
            var composition = new Composition
            {
                Iron = r.Range(0, 1.01), Silicate = r.Range(0, 1.01), Water = r.Range(0, 1.01), Gas = r.Range(0, 1.01),
            };
            if (own) b.Composition = composition;
            b.Position = r.Vector(); b.Velocity = r.Vector(1e12); b.SpinAxis = r.Vector();
            b.SpinPeriod = r.Double(); b.SpinAngle = r.Double(1e6);
            b.SurfaceTemperature = r.Range(0, 1e12); b.CoreTemperature = r.Range(0, 1e12);
            b.Albedo = r.Double(10); b.Greenhouse = r.Range(0, 1e9); b.MagneticField = r.Double();
            b.Color = r.UInt(); b.Color2 = r.UInt(); b.AtmosphereColor = r.UInt(); b.RingRadius = r.Double();
            b.TidalDisruption = r.Bool(); b.TidalContact = r.Bool(); b.IsCluster = r.Bool(); b.Recoil = r.Vector(1e60);
            b.AccretedMass = r.Double(); b.Stage = (StellarStage)r.Int(0, (int)StellarStage.BlackHole);
            b.Age = r.Double(); b.Luminosity = r.Range(0, 1e60);
            b.Irradiance = r.Double(); b.CoreHeatFlux = r.Double(); b.TidalHeating = r.Double(); b.MassLossRate = r.Double();
            b.State = new BodyState
            {
                Frozen = r.Float(), Temperate = r.Float(), OceansBoiling = r.Float(),
                AtmosphereStripped = r.Float(), Molten = r.Float(), Vaporising = r.Float(),
            };
            b.InitialVolatiles = r.Double();

            int craters = r.Count(1000, 72);
            for (int i = 0; i < craters; i++)
                b.Craters.Add(new Crater
                {
                    Direction = r.Vector(2), SpinAngleAtImpact = r.Double(1e6), AngularRadius = r.Range(0, 100),
                    Diameter = r.Range(0, 1e15), Depth = r.Range(0, 1e15), Age = r.Range(0, 1e18), Heat = r.Range(0, 10),
                });
            int trail = r.Count(100_000, 24);
            for (int i = 0; i < trail; i++) b.Trail.Add(r.Vector());
            if (version >= 2 && r.Bool())
                b.Outline = new BodyOutline(r.Floats(BodyOutline.Rows * BodyOutline.Columns, BodyOutline.Least, BodyOutline.Greatest));
            if (version < 4) return b;
            b.Veil = new Surface.AerosolVeil { Dust = r.Range(0, 30), Soot = r.Range(0, 30), Sulphate = r.Range(0, 30) };
            b.ClimateAnomaly = r.Range(-1e4, 1e4); b.CarbonWarming = r.Range(0, 1e3);
            b.StrikeTemperature = r.Range(0, 1e12); b.StrikeCarbon = r.Range(0, 1e27); b.StrikeTime = r.Double();
            return b;
        }
    }

    public sealed partial class PlanetaryImpactSimulation
    {
        // Forces are evaluated again from positions and velocities, so only the moving state is stored;
        // the simulation that was saved does the same (RenewForces), and both go on exactly alike.
        // Density and potential are kept too: they are from before the last recentring, and reading
        // them back keeps the energy and the picture exactly as they were.
        internal void WriteState(StateWriter w)
        {
            w.Int(Dimensions); w.Int(Count); w.Int(_bodyCounter); w.Double(Time);
            w.Vector(Origin); w.Vector(FrameVelocity);
            w.Float(ViscosityAlpha); w.Float(ViscosityBeta); w.Float(Courant); w.Float(Theta); w.Int(RelaxationSteps);
            w.Double(_lu); w.Double(_vu); w.Double(_mu); w.Double(_tu); w.Float(_g); w.Float(_softening);
            EnsureEvaluated();
            foreach (var a in StateArrays()) w.Array(a, Count);
            w.Array(_eta, Count);
            w.Array(_phi, Count);
            w.Array(_layer, Count);
            w.Array(_body, Count);
            RenewForces();
        }

        internal static PlanetaryImpactSimulation ReadState(StateReader r, int bodies, int maxParticles, double gravity)
        {
            var sim = new PlanetaryImpactSimulation(r.Int(2, 3));
            int n = r.Count(maxParticles, 15 * 4 + 1 + 4);
            sim._gravity = gravity;
            sim._bodyCounter = r.Int(bodies, bodies);
            sim.Time = r.Range(0, 1e15);
            sim.Origin = r.Vector(); sim.FrameVelocity = r.Vector(1e12);
            sim.ViscosityAlpha = r.Float(); sim.ViscosityBeta = r.Float(); sim.Courant = r.Float(); sim.Theta = r.Float();
            sim.RelaxationSteps = r.Int(0, 100_000);
            sim._lu = r.Range(1e-9, 1e15); sim._vu = r.Range(1e-9, 1e12); sim._mu = r.Range(1e-9, 1e45); sim._tu = r.Range(1e-12, 1e15);
            sim._g = r.Float(); sim._softening = r.Float();
            sim._unitsSet = true;
            sim.EnsureCapacity(n);
            sim.Count = n;
            var arrays = sim.StateArrays();
            // x y z vx vy vz u m v0 sp b t0 coh: masses, volumes and spacings must be positive.
            for (int k = 0; k < arrays.Length; k++)
            {
                float min = k == 7 || k == 8 || k == 9 ? float.Epsilon : k == 6 || k >= 10 ? 0 : -1e18f;
                System.Array.Copy(r.Floats(n, min, 1e18f), arrays[k], n);
            }
            var eta = r.Floats(n, 0);
            var phi = r.Floats(n);
            var layer = r.Array<byte>(n);
            var body = r.Array<int>(n);
            for (int i = 0; i < n; i++)
                if (layer[i] > (byte)PlanetLayer.Rubble || body[i] < 0 || body[i] >= bodies)
                    throw StateReader.Bad("particle layer or source out of range");
            System.Array.Copy(layer, sim._layer, n);
            System.Array.Copy(body, sim._body, n);
            System.Array.Copy(eta, sim._eta, n);
            System.Array.Copy(phi, sim._phi, n);
            sim.RenewForces();
            sim._outputDirty = true;
            return sim;
        }
    }
}
