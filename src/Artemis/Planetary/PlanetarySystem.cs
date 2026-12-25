using System;
using System.Collections.Generic;
using Artemis.Core;

namespace Artemis.Planetary
{
    /// <summary>What a <see cref="PlanetarySystem"/> does when two comparable bodies collide.</summary>
    public enum GiantImpactBehavior
    {
        /// <summary>Turn them into particles inside the running system (<see cref="PlanetarySystem.Clusters"/>).</summary>
        Simulate,
        /// <summary>Merge immediately, conserving mass, momentum and spin.</summary>
        Merge,
        /// <summary>Raise the event and stop advancing until <see cref="PlanetarySystem.ResolveImpact"/> or <see cref="PlanetarySystem.Merge"/>.</summary>
        Pause,
    }

    /// <summary>
    /// N-body system in SI doubles. Free bodies use a leapfrog with adaptive step; satellites are
    /// integrated around their primary with an exact Kepler drift plus perturbation kicks, so
    /// short period moons stay stable with large steps. Small particles (belts, rings, debris)
    /// orbit a host and feel the massive bodies. Mass is never destroyed: it moves between
    /// bodies, particles and the escaped/evaporated ledger.
    /// </summary>
    public sealed partial class PlanetarySystem
    {
        private readonly List<CelestialBody> _bodies = new();
        private readonly List<PlanetaryEvent> _events = new();
        private readonly List<PlanetaryEvent> _pending = new();

        /// <summary>Massive bodies (cluster stand-ins have <see cref="CelestialBody.IsCluster"/>).</summary>
        public IReadOnlyList<CelestialBody> Bodies => _bodies;
        /// <summary>Simulated time in seconds.</summary>
        public double Time { get; private set; }
        private double _gravityMultiplier = 1;
        /// <summary>
        /// Scales the gravitational constant for this system (1 = nature). It applies to everything that
        /// gravity does here: orbits, particles, collisions and the surface gravity of the bodies.
        /// </summary>
        /// <summary>Shapes of the bodies that a collision turns into particles (null = spheres).</summary>
        public BodyShape? ShapeOf { get; set; }

        public double GravityMultiplier
        {
            get => _gravityMultiplier;
            set
            {
                if (!(value > 0) || double.IsInfinity(value)) throw new ArgumentOutOfRangeException(nameof(value));
                if (value == _gravityMultiplier) return;
                FlushParticles(); // the time already passed belongs to the old value
                _gravityMultiplier = value;
                foreach (var b in _bodies) b.GravityMultiplier = value;
                foreach (var c in _clusters) c.Simulation.GravityMultiplier = value;
                // Particle bodies being built were relaxed under the old value.
                _preparations.Clear();
                _waiting = null;
                _resume = default;
            }
        }
        /// <summary>The gravitational constant of this system, m^3 kg^-1 s^-2.</summary>
        public double G => Kepler.G * _gravityMultiplier;
        /// <summary>Largest integration step in seconds.</summary>
        public double MaxStep { get; set; } = Kepler.Day;
        /// <summary>Step as a fraction of the shortest pair time scale.</summary>
        public double Accuracy { get; set; } = 0.06;
        /// <summary>Smaller/larger mass ratio above which a collision is a giant impact.</summary>
        public double GiantImpactMassRatio { get; set; } = 0.005;
        /// <summary>Reaction to giant impacts.</summary>
        public GiantImpactBehavior ImpactBehavior { get; set; } = GiantImpactBehavior.Simulate;
        /// <summary>Seconds between trail samples (0 disables trails).</summary>
        public double TrailInterval { get; set; } = 2 * Kepler.Day;
        /// <summary>Maximum trail samples per body.</summary>
        public int TrailLength { get; set; } = 200;
        /// <summary>
        /// While bodies are particles (and <see cref="BlockingPreparation"/> is off), <see cref="Advance"/>
        /// returns after about this much wall time, taking at least one particle substep. 0 = no limit.
        /// </summary>
        public double FrameBudgetMilliseconds { get; set; } = 10;
        /// <summary>True while a giant impact waits to be resolved (Pause behaviour).</summary>
        public bool HasPendingImpact => _pending.Count > 0;
        private double _nextTrail;

        /// <summary>Returns and clears the events raised since the last call.</summary>
        public List<PlanetaryEvent> DrainEvents()
        {
            var r = new List<PlanetaryEvent>(_events);
            _events.Clear();
            return r;
        }

        /// <summary>Finds a body by id (case insensitive).</summary>
        public CelestialBody? Find(string id)
        {
            foreach (var b in _bodies) if (string.Equals(b.Id, id, StringComparison.OrdinalIgnoreCase)) return b;
            return null;
        }

        /// <summary>
        /// Adds a body (also while running). With <paramref name="detectPrimary"/> a body bound inside
        /// the Hill sphere of a planet becomes its satellite.
        /// </summary>
        public CelestialBody Add(CelestialBody body, bool detectPrimary = true)
        {
            if (string.IsNullOrEmpty(body.Id)) body.Id = body.Name.ToLowerInvariant();
            string id = body.Id;
            for (int k = 2; Find(body.Id) != null; k++) body.Id = id + "-" + k;
            body.GravityMultiplier = _gravityMultiplier;
            _bodies.Add(body);
            if (detectPrimary && body.Primary == null) body.Primary = FindPrimary(body);
            UpdateLight(body);
            return body;
        }

        /// <summary>User deletion: removes a body and its cluster; satellites and particles are released.</summary>
        public bool Remove(CelestialBody body)
        {
            _clusters.RemoveAll(c => c.Proxy == body);
            return Detach(body, null);
        }

        private bool Detach(CelestialBody body, CelestialBody? into)
        {
            if (!_bodies.Contains(body)) return false;
            RehostParticles(body, into);
            _bodies.Remove(body);
            foreach (var b in _bodies) if (b.Primary == body) b.Primary = b == into ? null : into;
            body.Primary = null;
            return true;
        }

        /// <summary>Most massive body, the reference for Hill spheres.</summary>
        public CelestialBody? Central
        {
            get
            {
                CelestialBody? c = null;
                foreach (var b in _bodies) if (c == null || b.Mass > c.Mass) c = b;
                return c;
            }
        }

        /// <summary>Radius of the Hill sphere of a body with respect to the central one.</summary>
        public double HillRadius(CelestialBody body)
        {
            var c = Central;
            if (c == null || c == body) return double.PositiveInfinity;
            double d = (body.Position - c.Position).Magnitude;
            return d * Math.Pow(body.Mass / (3 * c.Mass), 1.0 / 3.0);
        }

        private CelestialBody? FindPrimary(CelestialBody body)
        {
            var central = Central;
            CelestialBody? best = null;
            double bestDistance = double.MaxValue;
            foreach (var s in _bodies) if (s.Primary == body) return null;
            foreach (var p in _bodies)
            {
                if (p == body || p == central || p.Primary != null || p.IsCluster || body.IsCluster || p.Mass < 8 * body.Mass) continue;
                var r = body.Position - p.Position;
                double d = r.Magnitude;
                if (d > 0.5 * HillRadius(p) || d >= bestDistance) continue;
                var v = body.Velocity - p.Velocity;
                if (v.MagnitudeSquared / 2 - G * (p.Mass + body.Mass) / d >= 0) continue;
                best = p;
                bestDistance = d;
            }
            return best;
        }

        /// <summary>
        /// Advances by up to <paramref name="seconds"/> using at most <paramref name="maxSubSteps"/>
        /// steps and returns the time really simulated. Active particle clusters limit the step, so
        /// less time than asked may be returned while a collision is in progress.
        /// </summary>
        public double Advance(double seconds, int maxSubSteps = 2000)
        {
            double done = 0;
            int budget = maxSubSteps;
            if (!ResumeWaiting()) return 0;
            var clock = System.Diagnostics.Stopwatch.StartNew();
            while (budget > 0 && done < seconds && _pending.Count == 0 && _waiting == null)
            {
                if (FrameLimited && _clusters.Count > 0 && done > 0 && clock.Elapsed.TotalMilliseconds > FrameBudgetMilliseconds) break;
                double remaining = seconds - done;
                double dt = SuggestedStep();
                if (dt >= remaining) dt = remaining;
                else if (2 * dt > remaining) dt = remaining / 2;
                int cost = 1;
                if (_clusters.Count > 0) dt = ClusterStep(dt, budget, clock.Elapsed.TotalMilliseconds, out cost);
                Step(dt);
                done += dt;
                budget -= cost;
                if (remaining == dt) break;
            }
            if (_particleLag >= Math.Min(ParticleStep, ParticleLagLimit())) FlushParticles();
            return done;
        }

        private double SuggestedStep()
        {
            double dt = MaxStep;
            for (int i = 0; i < _bodies.Count; i++)
            {
                var a = _bodies[i];
                if (a.Primary != null) continue;
                for (int j = i + 1; j < _bodies.Count; j++)
                {
                    var b = _bodies[j];
                    if (b.Primary != null) continue;
                    var r = b.Position - a.Position;
                    double d = Math.Max(r.Magnitude, 0.5 * (a.Radius + b.Radius));
                    double t = Accuracy * Math.Sqrt(d * d * d / (G * (a.Mass + b.Mass) + 1e-30));
                    double speed = (b.Velocity - a.Velocity).Magnitude;
                    // Only pairs heavy enough to deflect each other need resolving.
                    if (speed > 0 && speed * speed * d < 200 * G * (a.Mass + b.Mass))
                        t = Math.Min(t, 0.1 * d / speed);
                    // Do not jump over the start of a collision.
                    double closing = -Vector3D.Dot(r, b.Velocity - a.Velocity) / Math.Max(r.Magnitude, 1);
                    double gap = r.Magnitude - 1.3 * (a.Radius + b.Radius);
                    if (ImpactBehavior == GiantImpactBehavior.Simulate && closing > 0 && gap < closing * t)
                        t = Math.Min(t, Math.Max(gap, 0.05 * (a.Radius + b.Radius)) / closing);
                    if (t < dt) dt = t;
                }
            }
            return Math.Max(dt, 0.5);
        }

        // Scratch state of one step.
        private readonly List<CelestialBody> _roots = new();
        private Vector3D[] _x = new Vector3D[16], _v = new Vector3D[16], _old = new Vector3D[16];
        private double[] _mass = new double[16];
        private readonly List<CelestialBody> _sats = new();
        private Vector3D[] _r = new Vector3D[16], _u = new Vector3D[16], _k = new Vector3D[16];

        private void Step(double dt)
        {
            _roots.Clear();
            foreach (var b in _bodies) if (b.Primary == null) _roots.Add(b);
            int n = _roots.Count;
            if (n > _x.Length)
            {
                int cap = n * 2;
                _x = new Vector3D[cap]; _v = new Vector3D[cap]; _old = new Vector3D[cap]; _mass = new double[cap];
            }

            // Barycentres of the planet-moon systems.
            for (int i = 0; i < n; i++)
            {
                var p = _roots[i];
                double m = p.Mass;
                Vector3D mx = p.Position * p.Mass, mv = p.Velocity * p.Mass;
                foreach (var s in _bodies)
                {
                    if (s.Primary != p) continue;
                    m += s.Mass; mx += s.Position * s.Mass; mv += s.Velocity * s.Mass;
                }
                _mass[i] = m;
                _x[i] = m > 0 ? mx / m : p.Position;
                _v[i] = m > 0 ? mv / m : p.Velocity;
            }

            KickRoots(n, 0.5 * dt);
            for (int i = 0; i < n; i++) { _old[i] = _x[i]; _x[i] += _v[i] * dt; }

            // Satellite systems, sub-stepped, with the other systems interpolated.
            for (int i = 0; i < n; i++) IntegrateSatellites(i, n, dt);

            KickRoots(n, 0.5 * dt);
            for (int i = 0; i < n; i++) PlaceSystem(i);

            Time += dt;
            SyncClusters(dt);
            UpdateBodies(dt);
            if (_waiting == null) DetectCollisions(dt);
            Predict();
            AccumulateParticles(dt);
        }

        private void KickRoots(int n, double dt)
        {
            for (int i = 0; i < n; i++)
            {
                for (int j = i + 1; j < n; j++)
                {
                    var d = _x[j] - _x[i];
                    double r2 = d.MagnitudeSquared;
                    double soft = _roots[i].Radius + _roots[j].Radius;
                    double inv = 1 / Math.Sqrt(Math.Max(r2, 0.25 * soft * soft) + 1);
                    var f = d * (G * inv * inv * inv * dt);
                    _v[i] += f * _mass[j];
                    _v[j] -= f * _mass[i];
                }
            }
        }

        private Vector3D Pull(Vector3D from, Vector3D to, double mass)
        {
            var d = to - from;
            double r2 = d.MagnitudeSquared + 1;
            return d * (G * mass / (r2 * Math.Sqrt(r2)));
        }

        private void IntegrateSatellites(int root, int n, double dt)
        {
            var p = _roots[root];
            _sats.Clear();
            foreach (var s in _bodies) if (s.Primary == p) _sats.Add(s);
            int m = _sats.Count;
            if (m == 0) return;
            if (m > _r.Length) { _r = new Vector3D[m * 2]; _u = new Vector3D[m * 2]; _k = new Vector3D[m * 2]; }

            double sub = dt;
            for (int k = 0; k < m; k++)
            {
                _r[k] = _sats[k].Position - p.Position;
                _u[k] = _sats[k].Velocity - p.Velocity;
                double mu = G * (p.Mass + _sats[k].Mass);
                double d = _r[k].Magnitude;
                sub = Math.Min(sub, 2 * Math.PI * Math.Sqrt(d * d * d / mu) / 16);
            }
            int steps = (int)Math.Min(Math.Ceiling(dt / Math.Max(sub, 60)), 4000);
            double h = dt / steps;

            KickSatellites(root, n, m, 0, 0.5 * h);
            for (int step = 1; step <= steps; step++)
            {
                for (int k = 0; k < m; k++)
                    Kepler.Propagate(G * (p.Mass + _sats[k].Mass), ref _r[k], ref _u[k], h);
                KickSatellites(root, n, m, (double)step / steps, step == steps ? 0.5 * h : h);

                for (int k = 0; k < m; k++)
                {
                    var s = _sats[k];
                    double radii = p.Radius + s.Radius;
                    double rm = _r[k].Magnitude;
                    bool outward = Vector3D.Dot(_r[k], _u[k]) > 0;
                    if (rm < radii || (outward && rm < 2 * radii && Kepler.Periapsis(G * (p.Mass + s.Mass), _r[k], _u[k]) < radii))
                        s.TidalContact = true;
                }
            }
            // Stored relative; PlaceSystem makes them absolute.
            for (int k = 0; k < m; k++) { _sats[k].Position = _r[k]; _sats[k].Velocity = _u[k]; }
        }

        private void KickSatellites(int root, int n, int m, double fraction, double h)
        {
            var bary = _old[root] + (_x[root] - _old[root]) * fraction;
            var offset = Vector3D.Zero;
            double total = _roots[root].Mass;
            for (int k = 0; k < m; k++) { offset += _r[k] * _sats[k].Mass; total += _sats[k].Mass; }
            var primary = bary - offset / total;

            var onPrimary = Vector3D.Zero;
            for (int j = 0; j < n; j++)
                if (j != root) onPrimary += Pull(primary, _old[j] + (_x[j] - _old[j]) * fraction, _mass[j]);

            for (int k = 0; k < m; k++)
            {
                var pos = primary + _r[k];
                var a = -onPrimary;
                for (int j = 0; j < n; j++)
                    if (j != root) a += Pull(pos, _old[j] + (_x[j] - _old[j]) * fraction, _mass[j]);
                for (int o = 0; o < m; o++)
                {
                    if (o == k) continue;
                    a += Pull(_r[k], _r[o], _sats[o].Mass) - Pull(Vector3D.Zero, _r[o], _sats[o].Mass);
                }
                _k[k] = a;
            }
            for (int k = 0; k < m; k++) _u[k] += _k[k] * h;
        }

        private void PlaceSystem(int root)
        {
            var p = _roots[root];
            double total = p.Mass;
            Vector3D off = Vector3D.Zero, offV = Vector3D.Zero;
            foreach (var s in _bodies)
            {
                if (s.Primary != p) continue;
                total += s.Mass; off += s.Position * s.Mass; offV += s.Velocity * s.Mass;
            }
            if (total <= 0) { p.Position = _x[root]; p.Velocity = _v[root]; return; }
            p.Position = _x[root] - off / total;
            p.Velocity = _v[root] - offV / total;
            foreach (var s in _bodies)
            {
                if (s.Primary != p) continue;
                s.Position += p.Position;
                s.Velocity += p.Velocity;
            }
        }

        private readonly List<CelestialBody> _iteration = new();

        private void UpdateBodies(double dt)
        {
            bool trail = TrailInterval > 0 && Time >= _nextTrail;
            if (trail) _nextTrail = Time + TrailInterval;
            _iteration.Clear();
            _iteration.AddRange(_bodies);
            var central = Central;
            foreach (var b in _iteration)
            {
                if (!_bodies.Contains(b)) continue;
                if (b.SpinPeriod != 0) b.SpinAngle = Math.IEEERemainder(b.SpinAngle + 2 * Math.PI * dt / b.SpinPeriod, 2 * Math.PI);
                for (int i = 0; i < b.Craters.Count; i++)
                {
                    b.Craters[i].Age += dt;
                    b.Craters[i].Heat *= Math.Exp(-dt / (20 * Kepler.Day));
                }
                if (trail)
                {
                    b.Trail.Add(b.Position);
                    if (b.Trail.Count > TrailLength) b.Trail.RemoveRange(0, b.Trail.Count - TrailLength);
                }
                if (b.Primary != null)
                {
                    // Release satellites that left the Hill sphere.
                    if ((b.Position - b.Primary.Position).Magnitude > HillRadius(b.Primary)) b.Primary = null;
                }
                else if (b != central) b.Primary = FindPrimary(b);
                if (b.IsCluster) continue;
                if (_waiting == null) CheckRoche(b);
                if (!_bodies.Contains(b)) continue;
                UpdatePhysics(b, dt);
            }
        }

        // Distance inside which <paramref name="b"/> is torn apart by <paramref name="o"/>, 0 if it cannot be.
        private static double RocheDistance(CelestialBody b, CelestialBody o)
        {
            // Small bodies are held by their own strength, not by gravity.
            if (o == b || o.IsCluster || b.Radius < 2e5 || b.Kind == BodyKind.BlackHole || b.Stage == StellarStage.NeutronStar) return 0;
            // A compact object disrupts inside the tidal radius of its mass, far outside its surface.
            if (IsCompact(o)) return o.Mass < 3 * b.Mass ? 0 : 1.6 * b.Radius * Math.Pow(o.Mass / b.Mass, 1.0 / 3.0);
            if (o.Mass < 10 * b.Mass || b.Kind == BodyKind.Star) return 0;
            return 0.8 * Kepler.RocheLimit(o.Radius, o.Density, b.Density);
        }

        private static bool IsCompact(CelestialBody b) => b.Kind == BodyKind.BlackHole || b.Stage == StellarStage.NeutronStar;

        private void CheckRoche(CelestialBody b)
        {
            CelestialBody? by = null;
            foreach (var o in _bodies)
            {
                double limit = RocheDistance(b, o);
                if (limit > 0 && (b.Position - o.Position).MagnitudeSquared < limit * limit) { by = o; break; }
            }
            bool was = b.TidalDisruption;
            if (by == null) { b.TidalDisruption = false; return; }
            if (was) return;
            var snapshot = b.Clone();
            if (ImpactBehavior == GiantImpactBehavior.Simulate)
            {
                // Wait for the particles; the flag stays clear so this runs again.
                if (!StartCluster(b, null)) return;
            }
            b.TidalDisruption = true;
            _events.Add(new PlanetaryEvent
            {
                Kind = PlanetaryEventKind.RocheDisruption, Time = Time, Target = by, Impactor = snapshot,
                Position = snapshot.Position, RelativeSpeed = (snapshot.Velocity - by.Velocity).Magnitude,
            });
        }

        private void DetectCollisions(double dt)
        {
            for (int i = 0; i < _bodies.Count; i++)
            {
                for (int j = i + 1; j < _bodies.Count; j++)
                {
                    var a = _bodies[i];
                    var b = _bodies[j];
                    var r = b.Position - a.Position;
                    var v = b.Velocity - a.Velocity;
                    double radii = a.Radius + b.Radius;
                    bool satellitePair = (a.Primary == b && a.TidalContact) || (b.Primary == a && b.TidalContact);
                    double v2 = v.MagnitudeSquared;
                    bool hit;
                    if (a.IsCluster || b.IsCluster)
                        hit = r.MagnitudeSquared < 1.21 * radii * radii;
                    else
                    {
                        // Closest approach along the straight segment covered in this step.
                        double t = v2 > 0 ? Math.Max(-dt, Math.Min(0, -Vector3D.Dot(r, v) / v2)) : 0;
                        bool linearPair = a.Primary != b && b.Primary != a;
                        hit = satellitePair || r.MagnitudeSquared < radii * radii ||
                              (linearPair && (r + v * t).MagnitudeSquared < radii * radii &&
                               (a.Primary == null || a.Primary != b.Primary || OrbitsMeet(a, b, dt, radii)));
                        if (!hit && IsGiantPair(a, b) && r.MagnitudeSquared < 1.7 * radii * radii && Vector3D.Dot(r, v) < 0
                            && Kepler.Periapsis(G * (a.Mass + b.Mass), r, v) < 0.95 * radii)
                            hit = true;
                    }
                    if (!hit) continue;
                    if (!Collide(a, b))
                    {
                        // Time is held until the particles are ready.
                        if (_waiting != null) return;
                        a.TidalContact = b.TidalContact = false;
                        continue;
                    }
                    a.TidalContact = b.TidalContact = false;
                    if (_pending.Count > 0) return;
                    i = -1; // the list changed
                    break;
                }
            }
        }

        // Two moons of one planet move on curves: a straight line over a long step would have Io run into Ganymede.
        // Walks their orbits back over the step, in parts short enough to be straight.
        private bool OrbitsMeet(CelestialBody a, CelestialBody b, double dt, double radii)
        {
            var p = a.Primary!;
            Vector3D ra = a.Position - p.Position, va = a.Velocity - p.Velocity, rb = b.Position - p.Position, vb = b.Velocity - p.Velocity;
            double mua = G * (p.Mass + a.Mass), mub = G * (p.Mass + b.Mass);
            Kepler.ToShape(mua, ra, va, out double sa, out double ea);
            Kepler.ToShape(mub, rb, vb, out double sb, out double eb);
            double part = double.MaxValue;
            if (sa > 0 && ea < 1 && sb > 0 && eb < 1)
            {
                // Orbits whose heights never cross cannot meet.
                if (sa * (1 - ea) > sb * (1 + eb) + radii || sb * (1 - eb) > sa * (1 + ea) + radii) return false;
                part = 2 * Math.PI * Math.Sqrt(Math.Min(sa * sa * sa / mua, sb * sb * sb / mub)) / 200;
            }
            int parts = (int)Math.Min(2000, Math.Max(1, Math.Ceiling(dt / part)));
            double h = dt / parts;
            for (int i = 0; i < parts; i++)
            {
                Vector3D r = rb - ra, v = vb - va;
                double v2 = v.MagnitudeSquared, t = v2 > 0 ? Math.Max(-h, Math.Min(0, -Vector3D.Dot(r, v) / v2)) : 0;
                if ((r + v * t).MagnitudeSquared < radii * radii) return true;
                Kepler.Propagate(mua, ref ra, ref va, -h);
                Kepler.Propagate(mub, ref rb, ref vb, -h);
            }
            return false;
        }

        // Below this radius collisions are not resolved with particles.
        private const double SmallBody = 1e5;

        private bool IsGiantPair(CelestialBody a, CelestialBody b)
        {
            if (ImpactBehavior != GiantImpactBehavior.Simulate) return false;
            bool sa = a.Kind == BodyKind.Star || a.Kind == BodyKind.BlackHole, sb = b.Kind == BodyKind.Star || b.Kind == BodyKind.BlackHole;
            if (sa != sb || a.Kind == BodyKind.BlackHole || b.Kind == BodyKind.BlackHole) return false;
            if (Math.Max(a.Radius, b.Radius) < SmallBody || Embryos(a, b)) return false;
            return Math.Min(a.Mass, b.Mass) >= GiantImpactMassRatio * Math.Max(a.Mass, b.Mass);
        }

        private bool Collide(CelestialBody a, CelestialBody b)
        {
            if (a.IsCluster || b.IsCluster) return AbsorbIntoCluster(a.IsCluster ? a : b, a.IsCluster ? b : a);
            var big = a.Mass >= b.Mass ? a : b;
            var small = big == a ? b : a;
            var r = small.Position - big.Position;
            var v = small.Velocity - big.Velocity;
            double mu = G * (a.Mass + b.Mass);
            // State at first contact, on the two body orbit.
            var rc = r; var vc = v;
            MoveToContact(mu, ref rc, ref vc, a.Radius + b.Radius);
            double speed = vc.Magnitude;
            var dir = rc.Magnitude > 0 ? rc.Normalized : new Vector3D(1, 0, 0);
            double angle = speed > 0 ? Math.Asin(Math.Min(1, Math.Abs(Vector3D.Dot(vc, dir)) / speed)) : Math.PI / 2;

            var snapshot = small.Clone();
            snapshot.Position = big.Position + rc;
            snapshot.Velocity = big.Velocity + vc;
            var ev = new PlanetaryEvent
            {
                Time = Time, Target = big, Impactor = snapshot, Position = big.Position + dir * big.Radius,
                RelativeSpeed = speed, ImpactAngle = angle,
                Energy = 0.5 * small.Mass * big.Mass / (small.Mass + big.Mass) * speed * speed,
            };

            bool absorbing = big.Kind == BodyKind.BlackHole || big.Stage == StellarStage.NeutronStar
                || (big.Kind == BodyKind.Star && small.Kind != BodyKind.Star);
            if (Embryos(big, small))
            {
                ev.Kind = PlanetaryEventKind.Merge;
                _events.Add(ev);
                Merge(big, small);
                return true;
            }
            if (!absorbing && small.Mass >= GiantImpactMassRatio * big.Mass && big.Radius >= SmallBody)
            {
                ev.Kind = PlanetaryEventKind.GiantImpact;
                _events.Add(ev);
                switch (ImpactBehavior)
                {
                    case GiantImpactBehavior.Simulate:
                        if (StartCluster(big, small)) break;
                        _events.Remove(ev);
                        return false;
                    case GiantImpactBehavior.Pause:
                        ev.Impactor = small;
                        _pending.Add(ev);
                        break;
                    default: Merge(big, small); break;
                }
                return true;
            }

            bool solid = !absorbing && big.Kind != BodyKind.GasGiant && big.Kind != BodyKind.IceGiant && big.Kind != BodyKind.Star;
            double? burst = solid ? AirburstAltitude(big, small, speed, angle) : null;
            if (burst is { } altitude)
            {
                // The energy goes into the air: no crater and nothing thrown out of the ground.
                ev.Kind = PlanetaryEventKind.Airburst;
                ev.Altitude = altitude;
                solid = false;
            }
            else if (solid)
            {
                ev.Kind = PlanetaryEventKind.Crater;
                ev.Crater = MakeCrater(big, small, dir, speed, angle);
                big.Craters.Add(ev.Crater);
                if (big.Craters.Count > 200) big.Craters.RemoveAt(0);
            }
            else ev.Kind = PlanetaryEventKind.Merge;
            _events.Add(ev);
            Merge(big, small);
            if (solid) ThrowEjecta(big, dir, ev.Crater!, 0.3 * small.Mass, speed);
            return true;
        }

        /// <summary>Moves part of a body into ejecta particles; momentum is conserved.</summary>
        private void ThrowEjecta(CelestialBody body, Vector3D dir, Crater crater, double mass, double impactSpeed)
        {
            const int count = 900, rays = 13;
            if (mass <= 0 || mass >= 0.5 * body.Mass || body.Radius < 1e4) return;
            var side = Vector3D.Cross(dir, Math.Abs(dir.Z) < 0.9 ? new Vector3D(0, 0, 1) : new Vector3D(1, 0, 0)).Normalized;
            var side2 = Vector3D.Cross(dir, side);
            var momentum = Vector3D.Zero;
            var random = new Random(body.Craters.Count * 7919 + 192);
            double m = mass / count;
            var launchVelocity = body.Velocity;
            var mix = Shed(body, mass);
            // Point-source scaling: the mass thrown faster than v falls as v^-1.65, and the fast material comes from
            // near the centre. Neighbouring launch points move alike, so the ejecta opens as a curtain instead of
            // flying apart as separate shots. The powers and limits keep the energy below 2% of the impact's.
            double escape = Math.Sqrt(2 * G * body.Mass / body.Radius);
            double slowest = Math.Min(0.1 * escape, 0.06 * impactSpeed), fastest = 0.55 * impactSpeed;
            for (int i = 0; i < count; i++)
            {
                double share = (i + random.NextDouble()) / count;
                double speed = Math.Min(fastest, slowest * Math.Pow(Math.Max(share, 1e-4), -1 / 1.65));
                double from = Math.Sqrt(slowest / speed);
                // Material gathers into rays, more so the faster it is.
                double az = 2 * Math.PI * random.NextDouble();
                az -= (0.35 + 0.5 * (1 - from)) / rays * Math.Sin(rays * az);
                var outward = side * Math.Cos(az) + side2 * Math.Sin(az);
                double steepness = (45 + 12 * from + 6 * (random.NextDouble() - 0.5)) * Math.PI / 180;
                var velocity = launchVelocity + (dir * Math.Sin(steepness) + outward * Math.Cos(steepness)) * speed;
                momentum += (velocity - body.Velocity) * m;
                // Launch within the crater, not 45 degrees away around the planet.
                double angle = Math.Min(0.1, crater.AngularRadius) * from;
                var radial = dir * Math.Cos(angle) + outward * Math.Sin(angle);
                AddParticle(body, body.Position + radial * (body.Radius * 1.00001), velocity, ParticleDebris, m, mix);
            }
            // Preserve absolute particle velocities when the remnant recoils.
            RehostParticles(body, body, true);
            body.Velocity -= momentum / body.Mass;
            RehostParticles(body, body, false);
        }

        private static void MoveToContact(double mu, ref Vector3D r, ref Vector3D v, double radii)
        {
            double v2 = v.MagnitudeSquared;
            if (v2 <= 0 || r.Magnitude >= radii) return;
            double lo = 0, hi = radii / Math.Sqrt(v2);
            for (int i = 0; i < 20; i++)
            {
                var rr = r; var vv = v;
                Kepler.Propagate(mu, ref rr, ref vv, -hi);
                if (rr.Magnitude >= radii) break;
                hi *= 1.6;
            }
            for (int i = 0; i < 30; i++)
            {
                double mid = 0.5 * (lo + hi);
                var rr = r; var vv = v;
                Kepler.Propagate(mu, ref rr, ref vv, -mid);
                if (rr.Magnitude >= radii) hi = mid; else lo = mid;
            }
            Kepler.Propagate(mu, ref r, ref v, -hi);
        }

        /// <summary>Crater from the Collins et al. (2005) scaling laws.</summary>
        public static Crater MakeCrater(CelestialBody target, CelestialBody impactor, Vector3D direction, double speed, double angle)
        {
            double g = Math.Max(target.SurfaceGravity, 1e-4);
            double length = 2 * impactor.Radius;
            double transient = 1.161 * Math.Pow(impactor.Density / Math.Max(target.Density, 1), 1.0 / 3.0)
                * Math.Pow(length, 0.78) * Math.Pow(Math.Max(speed, 1), 0.44) * Math.Pow(g, -0.22)
                * Math.Pow(Math.Max(Math.Sin(angle), 0.1), 1.0 / 3.0);
            double simpleLimit = 3200 * 9.81 / g;
            double diameter = 1.25 * transient, depth;
            if (diameter > simpleLimit)
            {
                diameter = 1.17 * Math.Pow(transient, 1.13) / Math.Pow(simpleLimit, 0.13);
                depth = 1000 * 0.4 * Math.Pow(diameter / 1000, 0.3);
            }
            else depth = diameter / 5;
            diameter = Math.Min(diameter, Math.PI * target.Radius);
            return new Crater
            {
                Direction = direction, SpinAngleAtImpact = target.SpinAngle,
                AngularRadius = diameter / (2 * target.Radius), Diameter = diameter,
                Depth = Math.Min(depth, 0.2 * target.Radius), Heat = 1,
            };
        }

        /// <summary>Perfectly inelastic merge into <paramref name="target"/>, keeping mass, momentum and spin.</summary>
        public void Merge(CelestialBody target, CelestialBody other)
        {
            _pending.RemoveAll(e => e.Target == target || e.Target == other || e.Impactor == target || e.Impactor == other);
            double m = target.Mass + other.Mass;
            var x = (target.Position * target.Mass + other.Position * other.Mass) / m;
            var v = (target.Velocity * target.Mass + other.Velocity * other.Mass) / m;
            var spin = Spin(target) + Spin(other)
                + Vector3D.Cross(target.Position - x, target.Velocity - v) * target.Mass
                + Vector3D.Cross(other.Position - x, other.Velocity - v) * other.Mass;
            var ca = target.Composition;
            var cb = other.Composition;
            if (IsCompact(target)) { target.AccretedMass += other.Mass; AccretedMass += other.Mass; }
            var composition = new Composition(
                ca.Iron * target.Mass + cb.Iron * other.Mass, ca.Silicate * target.Mass + cb.Silicate * other.Mass,
                ca.Water * target.Mass + cb.Water * other.Mass, ca.Gas * target.Mass + cb.Gas * other.Mass);
            double radius = Math.Pow(Math.Pow(target.Radius, 3) + Math.Pow(other.Radius, 3), 1.0 / 3.0);
            double oldMass = target.Mass;
            // Detach first so that particles keep their absolute state.
            Detach(other, target);
            RehostParticles(target, target, true);
            target.Mass = m;
            target.Composition = composition;
            target.Position = x;
            target.Velocity = v;
            if (target.Kind == BodyKind.Star || target.Kind == BodyKind.BlackHole)
            {
                double age = target.Age * oldMass / m;
                Stars.Apply(target, target.Stage == StellarStage.None ? StellarStage.MainSequence : target.Stage);
                target.Age = age;
            }
            else target.Radius = radius;
            SetSpin(target, spin);
            RehostParticles(target, target, false);
        }

        private static Vector3D Spin(CelestialBody b) =>
            b.SpinPeriod == 0 ? Vector3D.Zero : b.SpinAxis * (0.4 * b.Mass * b.Radius * b.Radius * 2 * Math.PI / b.SpinPeriod);

        private static void SetSpin(CelestialBody b, Vector3D momentum)
        {
            double l = momentum.Magnitude;
            if (l <= 0) { b.SpinPeriod = 0; return; }
            double period = 0.4 * b.Mass * b.Radius * b.Radius * 2 * Math.PI / l;
            // Faster than break-up is shed as debris by the next physics update.
            period = Math.Max(period, 0.7 * b.BreakUpPeriod);
            var axis = momentum / l;
            // The axis must not jump to the other pole, or the whole surface would turn over with it: a body that
            // turns backwards (Venus, Uranus) keeps its north and its negative period.
            if (b.SpinPeriod != 0 && Vector3D.Dot(axis, b.SpinAxis) < 0)
            {
                axis = -axis;
                period = -period;
            }
            b.SpinAxis = axis;
            b.SpinPeriod = period;
        }

        /// <summary>
        /// Pause behaviour: replaces the bodies of a pending impact with the remnants of a particle
        /// simulation (<see cref="PlanetaryImpactSimulation.ToCelestialBodies"/>).
        /// </summary>
        public void ResolveImpact(PlanetaryEvent impact, IReadOnlyList<CelestialBody> remnants)
        {
            _pending.Remove(impact);
            var target = impact.Target;
            var other = impact.Impactor == null ? null : Find(impact.Impactor.Id);
            if (other == target) other = null;
            double mass = target.Mass + (other?.Mass ?? 0);
            var momentum = target.Velocity * target.Mass + (other == null ? Vector3D.Zero : other.Velocity * other.Mass);
            if (remnants.Count == 0) { if (other != null) Merge(target, other); return; }
            if (other != null) Detach(other, target);

            var main = remnants[0];
            // What the listed remnants do not hold (small debris) stays with the main one.
            double mainMass = mass;
            var mainMomentum = momentum;
            for (int i = 1; i < remnants.Count; i++)
            {
                mainMass -= remnants[i].Mass;
                mainMomentum -= remnants[i].Velocity * remnants[i].Mass;
            }
            RehostParticles(target, target, true);
            target.Mass = mainMass;
            target.Radius = main.Radius * Math.Pow(mainMass / main.Mass, 1.0 / 3.0);
            target.Composition = main.Composition;
            target.Position = main.Position;
            target.Velocity = mainMomentum / mainMass;
            target.SpinAxis = main.SpinAxis;
            target.SpinPeriod = main.SpinPeriod;
            target.SurfaceTemperature = main.SurfaceTemperature;
            target.CoreTemperature = main.CoreTemperature;
            target.Craters.Clear();
            target.Outline = null;
            RehostParticles(target, target, false);
            for (int i = 1; i < remnants.Count; i++) Add(remnants[i].Clone());
        }

        /// <summary>Total energy of the massive bodies in J.</summary>
        public double TotalEnergy()
        {
            double e = 0;
            for (int i = 0; i < _bodies.Count; i++)
            {
                e += 0.5 * _bodies[i].Mass * _bodies[i].Velocity.MagnitudeSquared;
                for (int j = i + 1; j < _bodies.Count; j++)
                    e -= G * _bodies[i].Mass * _bodies[j].Mass / (_bodies[i].Position - _bodies[j].Position).Magnitude;
            }
            return e;
        }

        /// <summary>All mass: bodies, clusters, particles and the escaped/evaporated ledger.</summary>
        public double TotalMass()
        {
            double m = EscapedMass + EvaporatedMass;
            foreach (var b in _bodies) m += b.Mass;
            for (int i = 0; i < ParticleCount; i++) m += _pm[i];
            return m;
        }

        /// <summary>All linear momentum, including particles and the ledger.</summary>
        public Vector3D TotalMomentum()
        {
            var p = LedgerMomentum;
            foreach (var b in _bodies) p += b.Velocity * b.Mass;
            for (int i = 0; i < ParticleCount; i++)
                if (_pm[i] > 0) p += _last[i] * _pm[i];
            return p;
        }

        /// <summary>Orbital angular momentum of the massive bodies about the origin.</summary>
        public Vector3D TotalAngularMomentum()
        {
            var l = Vector3D.Zero;
            foreach (var b in _bodies) l += Vector3D.Cross(b.Position, b.Velocity) * b.Mass;
            return l;
        }

        /// <summary>Shifts velocities so the momentum of the massive bodies is zero.</summary>
        public void ZeroMomentum()
        {
            double m = 0;
            var p = Vector3D.Zero;
            foreach (var b in _bodies) { m += b.Mass; p += b.Velocity * b.Mass; }
            if (m <= 0) return;
            foreach (var b in _bodies) b.Velocity -= p / m;
        }
    }
}
