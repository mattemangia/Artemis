using System;
using System.Collections.Generic;
using Artemis.Core;

namespace Artemis.Planetary
{
    /// <summary>Bodies turned into particles inside a running <see cref="PlanetarySystem"/>.</summary>
    public sealed class ImpactCluster
    {
        /// <summary>Point mass standing for the cluster in the N-body system.</summary>
        public CelestialBody Proxy { get; internal set; } = null!;
        /// <summary>The particles; world position = <see cref="PlanetaryImpactSimulation.Origin"/> + X.</summary>
        public PlanetaryImpactSimulation Simulation { get; internal set; } = null!;
        /// <summary>The bodies that went in, largest first.</summary>
        public List<CelestialBody> Sources { get; } = new();
        /// <summary>Simulated seconds since the last body entered.</summary>
        public double Age { get; internal set; }
        /// <summary>Earliest age at which it may settle back into bodies.</summary>
        public double MinimumAge { get; set; }
        /// <summary>Age at which it settles regardless.</summary>
        public double MaximumAge { get; set; }
        internal int Syncs;
        internal readonly List<CelestialBody> External = new();
    }

    public sealed partial class PlanetarySystem
    {
        private readonly List<ImpactCluster> _clusters = new();
        /// <summary>Collisions in progress.</summary>
        public IReadOnlyList<ImpactCluster> Clusters => _clusters;
        /// <summary>Particle budget of a new cluster.</summary>
        public int ImpactParticles { get; set; } = 6000;
        /// <summary>Dimensions of new clusters (2 for flat systems).</summary>
        public int ImpactDimensions { get; set; } = 3;
        /// <summary>Largest number of particle steps per system step.</summary>
        public int ClusterSubSteps { get; set; } = 8;

        private readonly List<(Vector3D, double, double)> _externalList = new();

        // ---------------------------------------------------------------- background preparation

        private sealed class Preparation
        {
            public CelestialBody A = null!;
            public CelestialBody? B;
            public ImpactPreparation Job = null!;
        }

        private readonly List<Preparation> _preparations = new();
        private Preparation? _waiting;
        private (CelestialBody? A, CelestialBody? B) _resume;   // waiting collision of a state just read

        /// <summary>Build particle bodies inside <see cref="Advance"/> (tests, headless) instead of in the background.</summary>
        public bool BlockingPreparation { get; set; }
        /// <summary>Simulated seconds ahead of a predicted encounter at which bodies are built.</summary>
        public double PreparationHorizon { get; set; } = 10 * Kepler.Day;
        /// <summary>True while a background build is running.</summary>
        public bool Preparing
        {
            get
            {
                foreach (var p in _preparations) if (!p.Job.IsReady) return true;
                return false;
            }
        }
        /// <summary>True while time is held at a collision until its particles are ready.</summary>
        public bool WaitingForPreparation => _waiting != null && !_waiting.Job.IsReady;
        /// <summary>Progress of the awaited (or slowest running) build, 1 if none.</summary>
        public float PreparationProgress
        {
            get
            {
                if (_waiting != null) return _waiting.Job.Progress;
                float progress = 1;
                foreach (var p in _preparations) progress = Math.Min(progress, p.Job.Progress);
                return progress;
            }
        }

        /// <summary>Wall seconds until the slowest running build should be done, 0 if none is running.</summary>
        public double PreparationRemaining
        {
            get
            {
                double longest = 0;
                foreach (var p in _preparations) longest = Math.Max(longest, p.Job.Remaining);
                return longest;
            }
        }

        // Returns the finished build for an encounter, starting it if needed; null while running.
        private ImpactPreparation? Prepared(CelestialBody a, CelestialBody? b)
        {
            var p = Ensure(a, b);
            if (p.Job.IsReady)
            {
                p.Job.Wait();
                return p.Job;
            }
            _waiting = p;
            p.Job.Urgent = true;
            return null;
        }

        // Bodies and particle counts an encounter needs: a new pair, a single body (Roche) or a body joining a cluster.
        private void Requirements(CelestialBody a, CelestialBody? b, out CelestialBody[] bodies, out int[] counts, out double speed)
        {
            var cluster = a.IsCluster ? _clusters.Find(c => c.Proxy == a) : null;
            speed = 0;
            if (b == null)
            {
                bodies = new[] { a };
                counts = new[] { ImpactParticles };
                return;
            }
            double gm = G * (a.Mass + b.Mass);
            speed = PlanetaryImpactSimulation.ContactSpeed(gm, a.Radius + b.Radius, (b.Position - a.Position).Magnitude,
                (b.Velocity - a.Velocity).Magnitude);
            if (cluster != null)
            {
                bodies = new[] { b };
                counts = new[] { (int)Math.Max(8, Math.Min(ImpactParticles, ImpactParticles * b.Mass / (a.Mass + b.Mass))) };
                return;
            }
            PlanetaryImpactSimulation.SplitBudget(a, b, ImpactParticles, ImpactDimensions, out int na, out int nb);
            bodies = new[] { a, b };
            counts = new[] { na, nb };
        }

        private Preparation Ensure(CelestialBody a, CelestialBody? b)
        {
            Requirements(a, b, out var bodies, out var counts, out double speed);
            var found = _preparations.Find(p => p.A == a && p.B == b);
            if (found != null)
            {
                bool valid = found.Job.Counts.Length == bodies.Length;
                for (int i = 0; valid && i < bodies.Length; i++)
                    valid = Math.Abs(bodies[i].Mass / found.Job.Masses[i] - 1) < 0.05
                        && Math.Abs(bodies[i].Radius / found.Job.Radii[i] - 1) < 0.05
                        && Math.Abs(counts[i] - found.Job.Counts[i]) <= 0.05 * counts[i] + 2;
                if (valid) return found;
                _preparations.Remove(found);
            }
            var created = new Preparation
            {
                A = a, B = b,
                Job = PlanetaryImpactSimulation.StartPreparation(bodies, counts, speed, ImpactDimensions, 60, !BlockingPreparation),
            };
            // Without a collision under way the simulation needs next to nothing: the build may have the cores.
            created.Job.Urgent = _clusters.Count == 0;
            _preparations.Add(created);
            return created;
        }

        // Starts building bodies for encounters that are about to happen.
        private void Predict()
        {
            if (ImpactBehavior != GiantImpactBehavior.Simulate || BlockingPreparation) return;
            _preparations.RemoveAll(p => p != _waiting && p.Job.IsReady
                && (!_bodies.Contains(p.A) || (p.B != null && !_bodies.Contains(p.B))));
            for (int i = 0; i < _bodies.Count; i++)
            {
                for (int j = i + 1; j < _bodies.Count; j++)
                {
                    var a = _bodies[i];
                    var b = _bodies[j];
                    if (b.Mass > a.Mass) (a, b) = (b, a);
                    if (b.IsCluster) continue;
                    var r = b.Position - a.Position;
                    var v = b.Velocity - a.Velocity;
                    double distance = r.Magnitude, closing = -Vector3D.Dot(r, v) / Math.Max(distance, 1);
                    if (closing <= 0) continue;
                    double roche = RocheDistance(b, a);
                    if (!a.IsCluster && roche > 0 && b.Kind != BodyKind.Star && distance < 3 * roche
                        && (distance - roche) / closing < PreparationHorizon
                        && Kepler.Periapsis(G * (a.Mass + b.Mass), r, v) < roche)
                    {
                        Ensure(b, null);
                        continue;
                    }
                    double radii = a.Radius + b.Radius;
                    if ((distance - radii) / closing > PreparationHorizon) continue;
                    if (!a.IsCluster && !IsGiantPair(a, b)) continue;
                    if (a.IsCluster && b.Mass * 10 < a.Mass * GiantImpactMassRatio) continue;
                    if (Kepler.Periapsis(G * (a.Mass + b.Mass), r, v) < 1.1 * radii) Ensure(a, b);
                }
            }
        }

        // Carries out the collision or disruption that was waiting for its particles.
        private bool ResumeWaiting()
        {
            if (_resume.A != null)
            {
                _waiting = Ensure(_resume.A, _resume.B);
                _waiting.Job.Urgent = true;
                _resume = default;
            }
            var w = _waiting;
            if (w == null) return true;
            if (!w.Job.IsReady) return false;
            _waiting = null;
            if (!_bodies.Contains(w.A) || (w.B != null && !_bodies.Contains(w.B))) return true;
            if (w.B != null) Collide(w.A, w.B);
            else CheckRoche(w.A);
            return _waiting == null;
        }

        private bool StartCluster(CelestialBody big, CelestialBody? small)
        {
            var job = Prepared(big, small);
            if (job == null) return false;
            _preparations.RemoveAll(p => p.A == big || p.B == big || (small != null && (p.A == small || p.B == small)));
            PlanetaryImpactSimulation sim;
            if (small != null) sim = PlanetaryImpactSimulation.FromBodies(big, small, ImpactParticles, ImpactDimensions, job, ShapeOf);
            else
            {
                sim = new PlanetaryImpactSimulation(ImpactDimensions) { Origin = big.Position, FrameVelocity = big.Velocity, ShapeOf = ShapeOf };
                sim.AddPrepared(job, 0, big, 0);
            }
            var proxy = big.Clone();
            proxy.Craters.Clear();
            proxy.IsCluster = true;
            proxy.Position = sim.Origin;
            proxy.Velocity = sim.FrameVelocity;
            proxy.SpinPeriod = 0;
            var cluster = new ImpactCluster { Proxy = proxy, Simulation = sim };
            cluster.Sources.Add(big.Clone());
            if (small != null)
            {
                cluster.Sources.Add(small.Clone());
                proxy.Mass = big.Mass + small.Mass;
                proxy.Radius = big.Radius + small.Radius;
                Detach(small, big);
            }
            RehostParticles(big, big, true);
            int index = _bodies.IndexOf(big);
            _bodies[index] = proxy;
            RehostParticles(big, proxy, false);
            foreach (var b in _bodies) if (b.Primary == big) b.Primary = proxy;
            SetSettleTimes(cluster);
            _clusters.Add(cluster);
            return true;
        }

        private void SetSettleTimes(ImpactCluster c)
        {
            double r = c.Sources[0].Radius;
            double freeFall = Math.Sqrt(r * r * r / (G * c.Proxy.Mass));
            c.Age = 0;
            c.MinimumAge = 30 * freeFall;
            c.MaximumAge = 120 * freeFall;
        }

        private bool AbsorbIntoCluster(CelestialBody proxy, CelestialBody other)
        {
            if (other.IsCluster && other.Mass > proxy.Mass) (proxy, other) = (other, proxy);
            var cluster = _clusters.Find(c => c.Proxy == proxy);
            if (cluster == null) return false;
            // Far heavier bodies stay outside: they pull on the particles and swallow them.
            if (!other.IsCluster && (other.Mass > 10 * proxy.Mass || other.Kind == BodyKind.BlackHole
                || (other.Kind == BodyKind.Star && proxy.Kind != BodyKind.Star)))
                return false;
            var otherCluster = other.IsCluster ? _clusters.Find(c => c.Proxy == other) : null;
            var sim = cluster.Simulation;
            double m = proxy.Mass + other.Mass;
            ImpactPreparation? job = null;
            if (otherCluster == null)
            {
                job = Prepared(proxy, other);
                if (job == null) return false;
                _preparations.RemoveAll(p => p.A == other || p.B == other);
            }
            var body = other.Clone();
            sim.Origin = proxy.Position;
            sim.FrameVelocity = proxy.Velocity;
            if (otherCluster != null)
            {
                otherCluster.Simulation.Origin = other.Position;
                otherCluster.Simulation.FrameVelocity = other.Velocity;
                sim.Append(otherCluster.Simulation);
                cluster.Sources.AddRange(otherCluster.Sources);
                _clusters.Remove(otherCluster);
            }
            else
            {
                sim.ShapeOf = ShapeOf;
                sim.AddPrepared(job!, 0, body, (other.Velocity - proxy.Velocity).Magnitude);
                cluster.Sources.Add(body);
            }
            proxy.Position = (proxy.Position * proxy.Mass + other.Position * other.Mass) / m;
            proxy.Velocity = (proxy.Velocity * proxy.Mass + other.Velocity * other.Mass) / m;
            proxy.Mass = m;
            Detach(other, proxy);
            sim.Recentre();
            sim.Origin = proxy.Position;
            sim.FrameVelocity = proxy.Velocity;
            SetSettleTimes(cluster);
            _events.Add(new PlanetaryEvent
            {
                Kind = PlanetaryEventKind.GiantImpact, Time = Time, Target = proxy, Impactor = body, Position = other.Position,
                RelativeSpeed = (other.Velocity - proxy.Velocity).Magnitude,
            });
            return true;
        }

        private double _subStepMs = 10;   // measured wall time of one particle substep

        private bool FrameLimited => FrameBudgetMilliseconds > 0 && !BlockingPreparation;

        private double ClusterStep(double dt, int budget, double spentMs, out int cost)
        {
            int allowed = Math.Max(1, Math.Min(budget, ClusterSubSteps));
            if (FrameLimited) allowed = Math.Max(1, Math.Min(allowed, (int)((FrameBudgetMilliseconds - spentMs) / _subStepMs)));
            var clock = System.Diagnostics.Stopwatch.StartNew();
            int taken = 0;
            foreach (var c in _clusters)
            {
                SetExternal(c);
                dt = Math.Min(dt, c.Simulation.StableStep * allowed);
            }
            cost = 1;
            foreach (var c in _clusters)
            {
                var sim = c.Simulation;
                double before = sim.Time;
                int steps = 0;
                while (sim.Count > 0 && sim.Time - before < dt * (1 - 1e-9) && steps < 1000)
                {
                    sim.Advance(dt - (sim.Time - before), 1);
                    steps++;
                }
                cost = Math.Max(cost, steps);
                taken += steps;
            }
            if (taken > 0) _subStepMs = Math.Max(0.01, clock.Elapsed.TotalMilliseconds / taken);
            return dt;
        }

        private void SetExternal(ImpactCluster c)
        {
            c.External.Clear();
            _externalList.Clear();
            var centre = c.Proxy.Position;
            foreach (var b in _bodies)
            {
                if (b == c.Proxy || b.IsCluster || c.External.Count >= 16) continue;
                double d = (b.Position - centre).Magnitude;
                // Keep the bodies with a non negligible tide or within reach.
                if (b.Mass / (d * d * d) < 1e-4 * c.Proxy.Mass / Math.Pow(20 * c.Proxy.Radius, 3) && d > 20 * c.Proxy.Radius) continue;
                c.External.Add(b);
                double radius = CaptureRadius(b);
                // Material deep inside the tidal radius of a compact object is swallowed.
                if (IsCompact(b)) radius = Math.Max(radius, 0.25 * RocheDistance(c.Sources[0], b));
                _externalList.Add((b.Position, b.Mass, radius));
            }
            c.Simulation.Origin = centre;
            c.Simulation.FrameVelocity = c.Proxy.Velocity;
            c.Simulation.SetExternalBodies(_externalList);
        }

        private void SyncClusters(double dt)
        {
            for (int k = _clusters.Count - 1; k >= 0; k--)
            {
                var c = _clusters[k];
                var sim = c.Simulation;
                var proxy = c.Proxy;
                for (int e = 0; e < c.External.Count; e++)
                {
                    var b = c.External[e];
                    // Equal and opposite to what the tide gave the particles.
                    b.Velocity -= sim.DrainTidalImpulse(e) / b.Mass;
                    sim.DrainAbsorbed(e, out double mass, out var momentum);
                    if (mass <= 0) continue;
                    // The swallowed material followed the frame until now.
                    momentum += (proxy.Velocity - sim.FrameVelocity) * mass;
                    b.Velocity = (b.Velocity * b.Mass + momentum) / (b.Mass + mass);
                    b.Mass += mass;
                    if (IsCompact(b)) { b.AccretedMass += mass; AccretedMass += mass; }
                }
                // Recentre: the drift of the particle barycentre goes to the proxy.
                var origin = sim.Origin;
                var frame = sim.FrameVelocity;
                sim.Recentre();
                proxy.Position += sim.Origin - origin;
                proxy.Velocity += sim.FrameVelocity - frame;
                sim.Origin = proxy.Position;
                sim.FrameVelocity = proxy.Velocity;
                proxy.Mass = sim.TotalMass;
                c.Age += dt;

                if (sim.Count == 0)
                {
                    _clusters.RemoveAt(k);
                    Detach(proxy, null);
                    _events.Add(new PlanetaryEvent { Kind = PlanetaryEventKind.ClusterSettled, Time = Time, Target = proxy, Position = proxy.Position });
                    continue;
                }
                if (c.Age >= c.MaximumAge) { Collapse(c); continue; }
                if (c.Age < c.MinimumAge) continue;
                if (++c.Syncs % 25 != 0) continue;
                var clumps = sim.FindClumps();
                bool quiet = clumps[0].Agitation < 0.08;
                // A second large lump heading back keeps the collision alive.
                for (int i = 1; i < clumps.Count && quiet; i++)
                {
                    if (clumps[i].Mass < 0.05 * proxy.Mass) break;
                    var r = clumps[i].Position - clumps[0].Position;
                    var v = clumps[i].Velocity - clumps[0].Velocity;
                    if (Kepler.Periapsis(G * clumps[0].Mass, r, v) < 1.2 * (clumps[0].Radius + clumps[i].Radius)
                        && r.Magnitude < 10 * clumps[0].Radius) quiet = false;
                }
                if (quiet) Collapse(c);
            }
        }

        /// <summary>
        /// Turns a cluster back into bodies now: large lumps become bodies, the rest either falls
        /// onto them or becomes massive debris particles. Mass and momentum are conserved.
        /// </summary>
        public void Collapse(ImpactCluster cluster)
        {
            if (!_clusters.Remove(cluster)) return;
            var sim = cluster.Simulation;
            var proxy = cluster.Proxy;
            var of = new int[sim.Count];
            var clumps = sim.FindClumps(of);
            var source = cluster.Sources[0];
            foreach (var s in cluster.Sources) if (s.Mass > source.Mass) source = s;

            var bodies = new List<CelestialBody>();
            var index = new int[clumps.Count];
            // A body shredded into crumbs leaves no remnant, only debris.
            double incoming = 0;
            foreach (var s in cluster.Sources) incoming += s.Mass;
            if (cluster.Sources.Count == 1 && clumps[0].Mass < 0.15 * incoming)
            {
                Shred(cluster);
                return;
            }
            var absorb = new bool[clumps.Count];
            var touching = new bool[clumps.Count];
            touching[0] = true;
            for (int i = 0; i < clumps.Count; i++)
            {
                index[i] = -1;
                if (i > 0 && (clumps[i].Mass < 0.02 * proxy.Mass || clumps[i].Count < 20)) continue;
                if (i > 0)
                {
                    // A lump still touching the main one, or falling back onto it, is part of it.
                    var r = clumps[i].Position - clumps[0].Position;
                    var v = clumps[i].Velocity - clumps[0].Velocity;
                    double contact = 1.5 * (clumps[0].Radius + clumps[i].Radius), gm = G * clumps[0].Mass;
                    if (r.Magnitude < contact || (v.MagnitudeSquared / 2 < gm / r.Magnitude && Kepler.Periapsis(gm, r, v) < contact))
                    {
                        absorb[i] = true;
                        touching[i] = r.Magnitude < contact;
                        continue;
                    }
                }
                var b = sim.BodyFromClump(clumps[i]);
                index[i] = bodies.Count;
                bodies.Add(b);
            }
            var main = bodies[0];
            main.Id = proxy.Id;
            main.Name = source.Name; main.NameIt = source.NameIt; main.Kind = source.Kind;
            main.Color = source.Color; main.Color2 = source.Color2; main.AtmosphereColor = source.AtmosphereColor;
            main.Albedo = source.Albedo; main.Greenhouse = source.Greenhouse; main.MagneticField = source.MagneticField;
            main.SurfaceModel = source.SurfaceModel;
            main.Primary = proxy.Primary;
            if (main.Kind == BodyKind.Star) Stars.Apply(main, source.Stage);
            for (int i = 1; i < bodies.Count; i++)
            {
                bodies[i].Id = main.Id + "-fragment";
                bodies[i].Color = main.Color; bodies[i].Color2 = main.Color2;
                string id = bodies[i].Id;
                for (int n = 2; Find(bodies[i].Id) != null || bodies.FindIndex(o => o != bodies[i] && o.Id == bodies[i].Id) >= 0; n++)
                    bodies[i].Id = id + "-" + n;
            }

            // Loose material: onto a body, or into orbit as particles.
            var loose = new List<(Vector3D, Vector3D, double, Composition)>();
            var mainPosition = main.Position;
            var mainVelocity = main.Velocity;
            double mu = G * main.Mass, radius = main.Radius, mainMass = main.Mass;
            var accretedMomentum = main.Velocity * main.Mass;
            var accretedCentre = main.Position * main.Mass;
            double total = main.Mass;
            for (int p = 0; p < sim.Count; p++)
            {
                if (index[of[p]] >= 0) continue;
                sim.GetParticleState(p, out var x, out var v, out double m, out var layer);
                var r = x - mainPosition;
                var w = v - mainVelocity;
                bool bound = w.MagnitudeSquared / 2 < mu / r.Magnitude;
                if (absorb[of[p]] || r.Magnitude < 1.1 * radius || (bound && Kepler.Periapsis(mu, r, w) < radius))
                {
                    total += m;
                    accretedMomentum += v * m;
                    accretedCentre += x * m;
                }
                else loose.Add((x, v, m, Material(layer)));
            }
            main.Position = accretedCentre / total;
            main.Velocity = accretedMomentum / total;
            main.Mass = total;
            if (main.Kind != BodyKind.Star) main.Radius *= Math.Pow(total / mainMass, 1.0 / 3.0);
            sim.Shape(main, of, touching);
            for (int i = 1; i < clumps.Count; i++)
            {
                if (index[i] < 0) continue;
                var alone = new bool[clumps.Count];
                alone[i] = true;
                sim.Shape(bodies[index[i]], of, alone);
            }

            int at = _bodies.IndexOf(proxy);
            RehostParticles(proxy, proxy, true);
            if (at >= 0) _bodies[at] = main; else _bodies.Add(main);
            RehostParticles(proxy, main, false);
            foreach (var b in _bodies) if (b.Primary == proxy) b.Primary = main;
            for (int i = 1; i < bodies.Count; i++)
            {
                bodies[i].Primary = null;
                _bodies.Add(bodies[i]);
                bodies[i].Primary = FindPrimary(bodies[i]);
            }

            // Unbound material orbits the central body of the system.
            var central = Central ?? main;
            foreach (var (x, v, m, material) in loose)
            {
                var r = x - main.Position;
                var w = v - main.Velocity;
                bool bound = w.MagnitudeSquared / 2 < G * main.Mass / r.Magnitude;
                AddParticle(bound ? main : central, x, v, main.Kind == BodyKind.Star ? ParticleEjecta : ParticleDebris, m, material);
            }
            _events.Add(new PlanetaryEvent { Kind = PlanetaryEventKind.ClusterSettled, Time = Time, Target = main, Position = main.Position });
        }

        private void Shred(ImpactCluster cluster)
        {
            var sim = cluster.Simulation;
            var proxy = cluster.Proxy;
            CelestialBody? host = null;
            double strongest = 0;
            foreach (var b in _bodies)
            {
                double pull = b.Mass / Math.Max((b.Position - proxy.Position).MagnitudeSquared, 1);
                if (b != proxy && !b.IsCluster && pull > strongest) { host = b; strongest = pull; }
            }
            if (host == null) { _clusters.Add(cluster); return; }
            Detach(proxy, host);
            for (int p = 0; p < sim.Count; p++)
            {
                sim.GetParticleState(p, out var x, out var v, out double m, out var layer);
                AddParticle(host, x, v, cluster.Sources[0].Kind == BodyKind.Star ? ParticleEjecta : ParticleDebris, m, Material(layer));
            }
            _events.Add(new PlanetaryEvent { Kind = PlanetaryEventKind.ClusterSettled, Time = Time, Target = host, Impactor = proxy, Position = proxy.Position });
        }

        // ---------------------------------------------------------------- snapshots

        /// <summary>Saves bodies, particles, ledger and clusters.</summary>
        public SystemSnapshot Save()
        {
            var s = new SystemSnapshot
            {
                Gravity = _gravityMultiplier, Time = Time, NextTrail = _nextTrail, Lag = _particleLag, Escaped = EscapedMass, Evaporated = EvaporatedMass,
                Momentum = LedgerMomentum, Accreted = AccretedMass, Count = ParticleCount,
                Last = new ReadOnlySpan<Vector3D>(_last, 0, ParticleCount).ToArray(),
                R = new ReadOnlySpan<Vector3D>(_pr, 0, ParticleCount).ToArray(),
                V = new ReadOnlySpan<Vector3D>(_pv, 0, ParticleCount).ToArray(),
                A = new ReadOnlySpan<Vector3D>(_pa, 0, ParticleCount).ToArray(),
                Mass = ParticleMass.ToArray(), Group = ParticleGroup.ToArray(),
                Mix = new ReadOnlySpan<Composition>(_mix, 0, ParticleCount).ToArray(),
                Host = new int[ParticleCount],
            };
            foreach (var b in _bodies) { var c = b.Clone(); c.IsCluster = b.IsCluster; s.Bodies.Add(c); }
            for (int i = 0; i < s.Bodies.Count; i++)
                if (_bodies[i].Primary != null) s.Bodies[i].Primary = s.Bodies[_bodies.IndexOf(_bodies[i].Primary!)];
            for (int i = 0; i < ParticleCount; i++) s.Host[i] = _host[i] == null ? -1 : _bodies.IndexOf(_host[i]!);
            foreach (var c in _clusters) s.Clusters.Add((_bodies.IndexOf(c.Proxy), c, c.Simulation.Save(), c.Age, new List<CelestialBody>(c.Sources)));
            return s;
        }

        /// <summary>Restores a snapshot (body objects are replaced by copies).</summary>
        public void Restore(SystemSnapshot s)
        {
            _bodies.Clear();
            _events.Clear();
            _pending.Clear();
            _clusters.Clear();
            _preparations.Clear();
            _waiting = null;
            _resume = default;
            _gravityMultiplier = s.Gravity;
            foreach (var b in s.Bodies) { var c = b.Clone(); c.IsCluster = b.IsCluster; _bodies.Add(c); }
            for (int i = 0; i < _bodies.Count; i++)
                if (s.Bodies[i].Primary != null) _bodies[i].Primary = _bodies[s.Bodies.IndexOf(s.Bodies[i].Primary!)];
            ParticleCount = 0;
            for (int i = 0; i < s.Count && _bodies.Count > 0; i++)
            {
                var host = s.Host[i] >= 0 ? _bodies[s.Host[i]] : _bodies[0];
                AddParticle(host, host.Position, host.Velocity, s.Group[i], s.Mass[i], s.Mix[i]);
                _pr[i] = s.R[i]; _pv[i] = s.V[i]; _pa[i] = s.A[i]; _last[i] = s.Last[i];
            }
            foreach (var (proxy, cluster, snapshot, age, sources) in s.Clusters)
            {
                cluster.Proxy = _bodies[proxy];
                cluster.Simulation.Restore(snapshot);
                cluster.Simulation.GravityMultiplier = s.Gravity;
                cluster.Age = age;
                cluster.Sources.Clear();
                cluster.Sources.AddRange(sources);
                _clusters.Add(cluster);
            }
            Time = s.Time; _nextTrail = s.NextTrail; _particleLag = s.Lag;
            AccretedMass = s.Accreted; EscapedMass = s.Escaped; EvaporatedMass = s.Evaporated; LedgerMomentum = s.Momentum;
        }
    }

    /// <summary>Saved state of a <see cref="PlanetarySystem"/>.</summary>
    public sealed class SystemSnapshot
    {
        internal double Gravity = 1, Time, NextTrail, Lag, Escaped, Evaporated, Accreted;
        internal Vector3D Momentum;
        internal int Count;
        internal Vector3D[] Last = Array.Empty<Vector3D>(), R = Array.Empty<Vector3D>(), V = Array.Empty<Vector3D>(), A = Array.Empty<Vector3D>();
        internal double[] Mass = Array.Empty<double>();
        internal byte[] Group = Array.Empty<byte>();
        internal Composition[] Mix = Array.Empty<Composition>();
        internal int[] Host = Array.Empty<int>();
        internal readonly List<CelestialBody> Bodies = new();
        internal readonly List<(int, ImpactCluster, ImpactSnapshot, double, List<CelestialBody>)> Clusters = new();
    }
}
