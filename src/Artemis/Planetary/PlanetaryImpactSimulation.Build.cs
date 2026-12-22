using System;
using System.Collections.Generic;
using Artemis.Core;

namespace Artemis.Planetary
{
    public sealed partial class PlanetaryImpactSimulation
    {
        private int _bodyCounter;
        /// <summary>Damped steps used to bring a new body to hydrostatic equilibrium.</summary>
        public int RelaxationSteps { get; set; } = 60;

        /// <summary>
        /// Two bodies with particle counts proportional to their volume (equal spacing). Relative
        /// velocity and impact parameter are kept; bodies closer than 1.2 radii sums are moved back
        /// along their two body orbit. The local origin is the barycentre.
        /// </summary>
        public static PlanetaryImpactSimulation FromBodies(CelestialBody a, CelestialBody b, int particleBudget, int dimensions)
        {
            var sim = new PlanetaryImpactSimulation(dimensions);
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
            if (r.Magnitude < start && w.MagnitudeSquared > 0)
            {
                double mu = Kepler.G * m;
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

            double va = Math.Pow(pa.Radius, dimensions), vb = Math.Pow(pb.Radius, dimensions);
            int minimum = Math.Max(30, particleBudget / 500);
            int nb = (int)Math.Round(particleBudget * vb / (va + vb));
            nb = Math.Max(minimum, Math.Min(particleBudget - minimum, nb));
            double speed = Math.Sqrt(w.MagnitudeSquared + 2 * Kepler.G * m / (pa.Radius + pb.Radius));
            sim.AddBody(pa, particleBudget - nb, true, speed);
            sim.AddBody(pb, nb, true, speed);
            return sim;
        }

        private static Vector3D Flat(Vector3D v) => new Vector3D(v.X, v.Y, 0);

        private struct LayerSpec { public PlanetLayer Layer; public double MassFraction, Speed, Density; }

        private static List<LayerSpec> Layers(CelestialBody body, double referenceSpeed)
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
                p += Kepler.G * Math.Max(m, 0) * rho / (r * r + 0.01 * dr * dr) * dr;
                if (p > 1e17) p = 1e17;
            }
            if (rs != null) { rs[steps] = 0; ms![steps] = 0; }
            return m;
        }

        /// <summary>
        /// Builds a body in hydrostatic equilibrium (also while running) at its world position and
        /// velocity, spinning as given. <paramref name="particles"/> 0 matches the current spacing.
        /// Returns the body index.
        /// </summary>
        public int AddBody(CelestialBody body, int particles = 0, bool relax = true, double referenceSpeed = 0)
        {
            var layers = Layers(body, referenceSpeed);
            double radius = body.Radius, mass = body.Mass;

            // Density scale that gives exactly this mass inside this radius.
            double lo = Math.Log(1e-4), hi = Math.Log(1e4);
            for (int i = 0; i < 50; i++)
            {
                double mid = 0.5 * (lo + hi);
                if (Profile(layers, mass, radius, Math.Exp(mid), null, null) > 0) lo = mid; else hi = mid;
            }
            double scale = Math.Exp(0.5 * (lo + hi));

            // Reference volume of one particle (equal for all layers of the body).
            double thickness = Dimensions == 3 ? 1 : 4.0 / 3.0 * radius;
            double reference = 0;
            foreach (var l in layers) reference += l.MassFraction * mass / (scale * l.Density * thickness);
            if (particles <= 0)
            {
                double cell = _unitsSet ? (Dimensions == 2 ? Math.Sqrt(3) / 2 * _lu * _lu : _lu * _lu * _lu / Math.Sqrt(2)) : reference / 2000;
                particles = (int)Math.Max(8, Math.Min(40000, reference / cell));
            }
            double v0 = reference / particles;
            double spacing = Dimensions == 2 ? Math.Sqrt(v0 * 2 / Math.Sqrt(3)) : Math.Pow(v0 * Math.Sqrt(2), 1.0 / 3.0);

            double speed = 0;
            foreach (var l in layers) speed = Math.Max(speed, l.Speed);
            if (!_unitsSet)
            {
                _lu = spacing;
                _vu = Math.Max(Math.Max(speed, referenceSpeed), body.EscapeVelocity);
                _mu = mass / particles;
                _tu = _lu / _vu;
                _g = (float)(Kepler.G * _mu / (_lu * _vu * _vu));
                _unitsSet = true;
                Origin = Count == 0 && Origin == Vector3D.Zero ? body.Position : Origin;
            }

            var piece = new PlanetaryImpactSimulation(Dimensions)
            {
                _lu = _lu, _vu = _vu, _mu = _mu, _tu = _tu, _g = _g, _unitsSet = true,
                _softening = (float)(0.6 * spacing / _lu), Courant = Courant, Theta = Theta,
            };
            piece.Fill(body, layers, particles, scale, spacing, v0);
            if (relax) piece.Relax(RelaxationSteps);

            int id = _bodyCounter++;
            int start = Count;
            EnsureCapacity(start + piece.Count);
            var offset = (body.Position - Origin) / _lu;
            var drift = (body.Velocity - FrameVelocity) / _vu;
            var spin = body.SpinPeriod == 0 ? Vector3D.Zero : body.SpinAxis.Normalized * (2 * Math.PI / body.SpinPeriod * _tu);
            if (Dimensions == 2) { offset.Z = 0; drift.Z = 0; spin = new Vector3D(0, 0, spin.Z); }
            for (int i = 0; i < piece.Count; i++)
            {
                int j = start + i;
                var local = new Vector3D(piece._x[i], piece._y[i], piece._z[i]);
                var velocity = drift + Vector3D.Cross(spin, local);
                _x[j] = (float)(local.X + offset.X); _y[j] = (float)(local.Y + offset.Y); _z[j] = (float)(local.Z + offset.Z);
                _vx[j] = (float)velocity.X; _vy[j] = (float)velocity.Y; _vz[j] = (float)velocity.Z;
                _u[j] = 0; _du[j] = 0;
                _m[j] = piece._m[i]; _v0[j] = piece._v0[i]; _sp[j] = piece._sp[i]; _b[j] = piece._b[i];
                _t0[j] = piece._t0[i]; _coh[j] = piece._coh[i]; _layer[j] = piece._layer[i]; _body[j] = id;
            }
            Count = start + piece.Count;
            _softening = start == 0 ? piece._softening : Math.Max(_softening, piece._softening);
            _dirty = _outputDirty = true;
            return id;
        }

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

        private void Relax(int steps)
        {
            for (int k = 0; k < steps; k++)
            {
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
