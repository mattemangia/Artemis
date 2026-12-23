using System;
using System.Collections.Generic;
using Artemis.Core;

namespace Artemis.Planetary
{
    public sealed partial class PlanetaryImpactSimulation
    {
        private int _bodyCounter;
        /// <summary>Damped steps used to bring a new body to hydrostatic equilibrium.</summary>
        public int RelaxationSteps { get; set; } = DefaultRelaxationSteps;
        private const int DefaultRelaxationSteps = 60;

        /// <summary>
        /// Two bodies with particle counts proportional to their volume (equal spacing). Relative
        /// velocity and impact parameter are kept; bodies closer than 1.2 radii sums are moved back
        /// along their two body orbit. The local origin is the barycentre.
        /// </summary>
        public static PlanetaryImpactSimulation FromBodies(CelestialBody a, CelestialBody b, int particleBudget, int dimensions) =>
            FromBodies(a, b, particleBudget, dimensions, null);

        internal static PlanetaryImpactSimulation FromBodies(CelestialBody a, CelestialBody b, int particleBudget, int dimensions,
            ImpactPreparation? prepared, BodyShape? shapes = null)
        {
            var sim = new PlanetaryImpactSimulation(dimensions) { GravityMultiplier = a.GravityMultiplier, ShapeOf = shapes };
            var pa = a.Clone();
            var pb = b.Clone();
            if (dimensions == 2)
            {
                pa.Position = Flat(pa.Position); pa.Velocity = Flat(pa.Velocity);
                pb.Position = Flat(pb.Position); pb.Velocity = Flat(pb.Velocity);
            }
            double m = pa.Mass + pb.Mass;
            var x = (pa.Position * pa.Mass + pb.Position * pb.Mass) / m;
            var v = (pa.Velocity * pa.Mass + pb.Velocity * pb.Mass) / m;
            var r = pb.Position - pa.Position;
            var w = pb.Velocity - pa.Velocity;
            double start = 1.2 * (pa.Radius + pb.Radius);
            // Long bodies must not start inside each other.
            var line = r.Magnitude > 0 ? r.Normalized : new Vector3D(1, 0, 0);
            var shapeA = shapes?.Invoke(pa);
            var shapeB = shapes?.Invoke(pb);
            if (shapeA != null || shapeB != null)
            {
                double ra = pa.Radius * (shapeA != null ? Factor(shapeA, line) / MeanFactor(shapeA, dimensions) : 1);
                double rb = pb.Radius * (shapeB != null ? Factor(shapeB, -line) / MeanFactor(shapeB, dimensions) : 1);
                start = Math.Max(start, 1.05 * (ra + rb));
            }
            if (r.Magnitude < start && w.MagnitudeSquared > 0)
            {
                double mu = a.G * m;
                double sign = -1;
                double hi = start / w.Magnitude;
                for (int i = 0; i < 40; i++)
                {
                    var rr = r; var vv = w;
                    Kepler.Propagate(mu, ref rr, ref vv, sign * hi);
                    if (rr.Magnitude >= start) break;
                    hi *= 1.4;
                }
                double lo = 0;
                for (int i = 0; i < 30; i++)
                {
                    double mid = 0.5 * (lo + hi);
                    var rr = r; var vv = w;
                    Kepler.Propagate(mu, ref rr, ref vv, sign * mid);
                    if (rr.Magnitude >= start) hi = mid; else lo = mid;
                }
                var r2 = r; var w2 = w;
                Kepler.Propagate(mu, ref r2, ref w2, sign * hi);
                // Bound pairs that never separate that far keep their state.
                if (r2.Magnitude > r.Magnitude) { r = r2; w = w2; }
            }
            sim.Origin = x;
            sim.FrameVelocity = v;
            pa.Position = x - r * (pb.Mass / m); pa.Velocity = v - w * (pb.Mass / m);
            pb.Position = x + r * (pa.Mass / m); pb.Velocity = v + w * (pa.Mass / m);

            SplitBudget(pa, pb, particleBudget, dimensions, out int na, out int nb);
            double speed = Math.Sqrt(w.MagnitudeSquared + 2 * a.G * m / (pa.Radius + pb.Radius));
            if (prepared == null)
            {
                sim.AddBody(pa, na, true, speed);
                sim.AddBody(pb, nb, true, speed);
            }
            else
            {
                sim.AddPrepared(prepared, 0, pa, speed);
                sim.AddPrepared(prepared, 1, pb, speed);
            }
            return sim;
        }

        private static Vector3D Flat(Vector3D v) => new Vector3D(v.X, v.Y, 0);

        internal struct LayerSpec { public PlanetLayer Layer; public double MassFraction, Speed, Density; }

        internal static List<LayerSpec> Layers(CelestialBody body, double referenceSpeed)
        {
            var list = new List<LayerSpec>();
            double vesc = body.EscapeVelocity;
            double cap = 4 * Math.Max(Math.Max(vesc, referenceSpeed), 300);
            void Add(PlanetLayer layer, double fraction)
            {
                if (fraction <= 1e-4) return;
                var info = PlanetMaterials.Get(layer);
                bool gas = info.Gamma == 2;
                double c = gas ? Math.Max(0.6 * vesc, 500) : Math.Min(Math.Max(info.SoundSpeed, 0.5 * vesc), cap);
                list.Add(new LayerSpec { Layer = layer, MassFraction = fraction, Speed = c, Density = info.Density });
            }
            var k = body.Composition;
            if (body.Kind == BodyKind.Star) Add(PlanetLayer.Plasma, 1);
            else
            {
                // Giants keep one rocky core: very dense particles inside gas would be unstable.
                bool giant = k.Gas > 0.5;
                Add(PlanetLayer.IronCore, giant ? 0 : k.Iron);
                bool crusted = k.Water + k.Gas < 0.05 && body.Radius > 1e6;
                Add(PlanetLayer.Mantle, giant ? k.Silicate + k.Iron : k.Silicate * (crusted ? 0.93 : 1));
                if (crusted) Add(PlanetLayer.Crust, k.Silicate * 0.07);
                Add(body.SurfaceTemperature < 260 || k.Gas > 0.05 ? PlanetLayer.Ice : PlanetLayer.Water, k.Water);
                if (k.Gas > 0.5) { Add(PlanetLayer.MetallicHydrogen, k.Gas * 0.6); Add(PlanetLayer.Gas, k.Gas * 0.4); }
                else Add(PlanetLayer.Gas, k.Gas);
            }
            return list;
        }

        // Integrates hydrostatic equilibrium inward from the surface for a density scale s.
        // Returns the mass left at the centre (negative if it ran out early).
        private double Profile(List<LayerSpec> layers, double mass, double radius, double s, double[]? rs, double[]? ms)
        {
            const int steps = 600;
            double dr = radius / steps, m = mass, p = 0;
            for (int i = 0; i < steps; i++)
            {
                double r = radius - (i + 0.5) * dr;
                double inside = m / mass, cumulative = 0;
                var layer = layers[layers.Count - 1];
                for (int k = 0; k < layers.Count; k++)
                {
                    cumulative += layers[k].MassFraction;
                    if (inside <= cumulative) { layer = layers[k]; break; }
                }
                double gamma = PlanetMaterials.Get(layer.Layer).Gamma;
                double rho0 = s * layer.Density;
                double rho = rho0 * Math.Pow(1 + gamma * p / (rho0 * layer.Speed * layer.Speed), 1 / gamma);
                // 2D: rho stands for density times an effective thickness of 4R/3.
                double shell = Dimensions == 3 ? 4 * Math.PI * r * r : 2 * Math.PI * r * (4.0 / 3.0 * radius);
                if (rs != null) { rs[i] = radius - i * dr; ms![i] = Math.Max(m, 0); }
                m -= shell * rho * dr;
                if (m <= 0) { if (rs == null) return -1 - (steps - i); m = 0; }
                p += G * Math.Max(m, 0) * rho / (r * r + 0.01 * dr * dr) * dr;
                if (p > 1e17) p = 1e17;
            }
            if (rs != null) { rs[steps] = 0; ms![steps] = 0; }
            return m;
        }

        /// <summary>
        /// Builds a body in hydrostatic equilibrium (also while running) at its world position and
        /// velocity, spinning as given. <paramref name="particles"/> 0 matches the current spacing.
        /// Blocks while relaxing unless the body is cached (see <see cref="Prepare"/>).
        /// Returns the body index.
        /// </summary>
        public int AddBody(CelestialBody body, int particles = 0, bool relax = true, double referenceSpeed = 0)
        {
            if (particles <= 0) particles = MatchingParticles(body);
            var template = GetTemplate(body, particles, Dimensions, relax ? RelaxationSteps : 0, referenceSpeed, -1, null);
            return Insert(template, body, referenceSpeed);
        }

        // Particle count giving the spacing already in use.
        internal int MatchingParticles(CelestialBody body)
        {
            if (!_unitsSet) return 2000;
            double cell = Dimensions == 2 ? Math.Sqrt(3) / 2 * _lu * _lu : _lu * _lu * _lu / Math.Sqrt(2);
            double volume = Dimensions == 2 ? Math.PI * body.Radius * body.Radius : 4.0 / 3.0 * Math.PI * Math.Pow(body.Radius, 3);
            return (int)Math.Max(8, Math.Min(40000, volume / cell));
        }

        internal int AddPrepared(ImpactPreparation job, int index, CelestialBody body, double referenceSpeed) =>
            Insert(job.Templates[index], body, referenceSpeed);

        private void Fill(CelestialBody body, List<LayerSpec> layers, int n, double scale, double spacing, double v0)
        {
            const int steps = 600;
            var rs = new double[steps + 1];
            var ms = new double[steps + 1];
            double radius = body.Radius, mass = body.Mass;
            Profile(layers, mass, radius, scale, rs, ms);

            // Particle count and mass per layer, inner to outer.
            double thickness = Dimensions == 3 ? 1 : 4.0 / 3.0 * radius;
            var counts = new int[layers.Count];
            var exact = 0.0;
            int assigned = 0;
            for (int k = 0; k < layers.Count; k++)
            {
                exact += layers[k].MassFraction * mass / (scale * layers[k].Density * thickness) / v0;
                int upTo = k == layers.Count - 1 ? n : Math.Min(n, (int)Math.Round(exact));
                counts[k] = upTo - assigned;
                assigned = upTo;
            }

            // Lattice directions, sorted by radius and mapped onto the mass profile.
            var points = new List<Vector3D>();
            double reach = Dimensions == 2 ? Math.Sqrt(n * Math.Sqrt(3) / 2 / Math.PI) : Math.Pow(n / Math.Sqrt(2) * 3 / (4 * Math.PI), 1.0 / 3.0);
            var shift = new Vector3D(0.13, 0.071, Dimensions == 2 ? 0 : 0.037);
            while (points.Count < n)
            {
                reach += 1;
                points.Clear();
                foreach (var p in Lattice(Dimensions, reach)) points.Add(p + shift);
            }
            points.Sort((p, q) => p.MagnitudeSquared.CompareTo(q.MagnitudeSquared));

            EnsureCapacity(n);
            Count = n;
            int layer = 0, inLayer = 0;
            double enclosed = 0;
            for (int i = 0; i < n; i++)
            {
                while (layer < layers.Count - 1 && inLayer >= counts[layer]) { layer++; inLayer = 0; }
                var spec = layers[layer];
                var info = PlanetMaterials.Get(spec.Layer);
                double particleMass = counts[layer] > 0 ? spec.MassFraction * mass / counts[layer] : mass / n;
                double target = enclosed + 0.5 * particleMass;
                enclosed += particleMass;
                inLayer++;

                int a = 0, b = steps;
                while (b - a > 1)
                {
                    int mid = (a + b) / 2;
                    if (ms[mid] >= target) a = mid; else b = mid;
                }
                double f = ms[a] > ms[b] ? (target - ms[b]) / (ms[a] - ms[b]) : 0.5;
                double r = rs[b] + (rs[a] - rs[b]) * Math.Max(0, Math.Min(1, f));
                var dir = points[i].Normalized;
                var pos = dir * (r / _lu);
                _x[i] = (float)pos.X; _y[i] = (float)pos.Y; _z[i] = (float)pos.Z;

                _m[i] = (float)(particleMass / _mu);
                _sp[i] = (float)(spacing / _lu);
                _v0[i] = (float)(v0 / Math.Pow(_lu, Dimensions));
                double c = spec.Speed / _vu;
                _b[i] = (float)(_m[i] / _v0[i] * c * c / info.Gamma);
                _layer[i] = (byte)spec.Layer;
                double depth = 1 - r / radius;
                _t0[i] = (float)(body.SurfaceTemperature + (body.CoreTemperature - body.SurfaceTemperature) * Math.Max(0, depth));
                // Small solid bodies are held by cohesion, not gravity.
                _coh[i] = radius < 3e5 && info.Gamma != 2 ? _b[i] * 2e-3f : 0;
            }
            _dirty = true;
        }

        private void Relax(int steps, ImpactPreparation? job)
        {
            for (int k = 0; k < steps; k++)
            {
                job?.Tick();
                if (job is { Urgent: true }) _parallel.MaxDegreeOfParallelism = Math.Max(1, Environment.ProcessorCount / 2);
                EnsureEvaluated();
                StepInternal(_dtStable);
                for (int i = 0; i < Count; i++) { _vx[i] *= 0.92f; _vy[i] *= 0.92f; _vz[i] *= 0.92f; _u[i] = 0; _du[i] = 0; }
            }
            for (int i = 0; i < Count; i++) { _vx[i] = _vy[i] = _vz[i] = _u[i] = 0; }
            // Keep the centre of mass where the body was requested.
            double cx = 0, cy = 0, cz = 0, m = 0;
            for (int i = 0; i < Count; i++) { cx += _m[i] * (double)_x[i]; cy += _m[i] * (double)_y[i]; cz += _m[i] * (double)_z[i]; m += _m[i]; }
            for (int i = 0; i < Count; i++) { _x[i] -= (float)(cx / m); _y[i] -= (float)(cy / m); _z[i] -= (float)(cz / m); }
            _dirty = true;
        }
    }
}
