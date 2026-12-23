using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.Text;
using System.Threading;
using System.Threading.Tasks;
using Artemis.Core;

namespace Artemis.Planetary
{
    /// <summary>A relaxed body in SI units, ready to be copied into a simulation.</summary>
    internal sealed class BodyTemplate
    {
        public int Count;
        public double Mass, Radius;
        public float[] X = null!, Y = null!, Z = null!, M = null!, V0 = null!, Sp = null!, B = null!, Coh = null!;
        public byte[] Layer = null!;
    }

    /// <summary>
    /// Bodies being built and relaxed on a background task. Once <see cref="IsReady"/>, creating the
    /// particle simulation costs milliseconds.
    /// </summary>
    public sealed class ImpactPreparation
    {
        private readonly int[] _done;
        private readonly int _total;
        internal Task Work = Task.CompletedTask;
        internal BodyTemplate[] Templates = null!;
        internal double[] Masses = null!, Radii = null!;
        internal int[] Counts = null!;
        private readonly long _started = System.Diagnostics.Stopwatch.GetTimestamp();
        private volatile bool _urgent;

        internal ImpactPreparation(int bodies, int totalSteps)
        {
            _done = new int[1];
            _total = Math.Max(totalSteps, 1);
        }

        /// <summary>True when the bodies are built (or building failed).</summary>
        public bool IsReady => Work.IsCompleted;

        /// <summary>Fraction done, 0..1.</summary>
        public float Progress => IsReady ? 1 : Math.Min(0.99f, Volatile.Read(ref _done[0]) / (float)_total);

        /// <summary>
        /// Set when the simulation has nothing left to do but wait for this: the build may then use the cores
        /// that the simulation leaves idle.
        /// </summary>
        internal bool Urgent { get => _urgent; set => _urgent = value; }

        /// <summary>Wall seconds the rest of the build should take at the pace so far.</summary>
        public double Remaining
        {
            get
            {
                if (IsReady) return 0;
                double spent = (System.Diagnostics.Stopwatch.GetTimestamp() - _started) / (double)System.Diagnostics.Stopwatch.Frequency;
                float done = Progress;
                return done < 0.05f ? Math.Max(0.5, spent) : spent * (1 - done) / done;
            }
        }

        /// <summary>Blocks until ready; rethrows a build failure.</summary>
        public void Wait() => Work.GetAwaiter().GetResult();

        internal void Tick() => Interlocked.Increment(ref _done[0]);
    }

    public sealed partial class PlanetaryImpactSimulation
    {
        private static readonly ConcurrentDictionary<string, Lazy<BodyTemplate>> Cache = new();
        private const int CacheLimit = 32;

        /// <summary>Forgets all cached relaxed bodies.</summary>
        public static void ClearTemplateCache() => Cache.Clear();

        /// <summary>
        /// Builds the two bodies of <c>FromBodies</c> on a background task and caches them.
        /// Call <c>FromBodies</c> with the same arguments once ready: it then returns quickly.
        /// </summary>
        public static ImpactPreparation Prepare(CelestialBody a, CelestialBody b, int particleBudget, int dimensions)
        {
            SplitBudget(a, b, particleBudget, dimensions, out int na, out int nb);
            var r = b.Position - a.Position;
            double radii = a.Radius + b.Radius, gm = a.G * (a.Mass + b.Mass);
            double speed = ContactSpeed(gm, radii, r.Magnitude, (b.Velocity - a.Velocity).Magnitude);
            return StartPreparation(new[] { a, b }, new[] { na, nb }, speed, dimensions, DefaultRelaxationSteps, true);
        }

        internal static double ContactSpeed(double gm, double radii, double distance, double speed) =>
            Math.Sqrt(Math.Max(speed * speed - 2 * gm / Math.Max(distance, radii) + 2 * gm / radii, 2 * gm / radii));

        internal static void SplitBudget(CelestialBody a, CelestialBody b, int budget, int dimensions, out int na, out int nb)
        {
            double va = Math.Pow(a.Radius, dimensions), vb = Math.Pow(b.Radius, dimensions);
            int minimum = Math.Max(30, budget / 500);
            nb = (int)Math.Round(budget * vb / (va + vb));
            nb = Math.Max(minimum, Math.Min(budget - minimum, nb));
            na = budget - nb;
        }

        internal static ImpactPreparation StartPreparation(CelestialBody[] bodies, int[] counts, double referenceSpeed,
            int dimensions, int steps, bool background)
        {
            var copies = new CelestialBody[bodies.Length];
            var job = new ImpactPreparation(bodies.Length, bodies.Length * Math.Max(steps, 1))
            {
                Templates = new BodyTemplate[bodies.Length], Masses = new double[bodies.Length],
                Radii = new double[bodies.Length], Counts = (int[])counts.Clone(),
            };
            for (int i = 0; i < bodies.Length; i++)
            {
                copies[i] = bodies[i].Clone();
                copies[i].Primary = null;
                job.Masses[i] = bodies[i].Mass;
                job.Radii[i] = bodies[i].Radius;
            }
            // Background builds must not touch the thread pool. Even from a dedicated thread, every
            // Parallel.For waits for the helpers it queued, and those wait behind the loops of the running
            // simulation, so a busy machine would starve the build while simulated time is held for it.
            // Hence one dedicated thread per body, each working serially until the simulation itself stops to wait.
            void Build(int i) =>
                job.Templates[i] = GetTemplate(copies[i], counts[i], dimensions, steps, referenceSpeed, background ? 1 : -1, job);
            if (background)
            {
                var work = new Task[copies.Length];
                for (int i = 0; i < work.Length; i++)
                {
                    int body = i;
                    work[i] = Task.Factory.StartNew(() => Build(body), CancellationToken.None,
                        TaskCreationOptions.LongRunning, TaskScheduler.Default);
                }
                job.Work = work.Length == 1 ? work[0] : Task.WhenAll(work);
            }
            else
            {
                for (int i = 0; i < copies.Length; i++) Build(i);
            }
            return job;
        }

        private static BodyTemplate GetTemplate(CelestialBody body, int particles, int dimensions, int steps,
            double referenceSpeed, int degree, ImpactPreparation? job)
        {
            var layers = Layers(body, referenceSpeed);
            var key = new StringBuilder();
            key.Append(dimensions).Append('|').Append(particles).Append('|').Append(steps).Append('|')
               .Append(body.Mass.ToString("E2")).Append('|').Append(body.Radius.ToString("E2"));
            foreach (var l in layers)
                key.Append('|').Append((int)l.Layer).Append(':').Append(l.MassFraction.ToString("F3")).Append(':').Append(l.Speed.ToString("E1"));
            if (body.GravityMultiplier != 1) key.Append("|g").Append(body.GravityMultiplier.ToString("R"));
            string k = key.ToString();
            if (Cache.Count > CacheLimit) Cache.Clear();
            var copy = body.Clone();
            var lazy = Cache.GetOrAdd(k, _ => new Lazy<BodyTemplate>(
                () => BuildTemplate(copy, layers, particles, dimensions, steps, degree, job)));
            var template = lazy.Value;
            if (job != null && template.Count > 0) job.Tick();
            return template;
        }

        private static BodyTemplate BuildTemplate(CelestialBody body, List<LayerSpec> layers, int particles, int dimensions,
            int steps, int degree, ImpactPreparation? job)
        {
            var piece = new PlanetaryImpactSimulation(dimensions);
            piece._parallel.MaxDegreeOfParallelism = degree;
            piece.GravityMultiplier = body.GravityMultiplier;
            double radius = body.Radius, mass = body.Mass;

            // Density scale that gives exactly this mass inside this radius.
            double lo = Math.Log(1e-4), hi = Math.Log(1e4);
            for (int i = 0; i < 50; i++)
            {
                double mid = 0.5 * (lo + hi);
                if (piece.Profile(layers, mass, radius, Math.Exp(mid), null, null) > 0) lo = mid; else hi = mid;
            }
            double scale = Math.Exp(0.5 * (lo + hi));
            double v0 = piece.ReferenceVolume(layers, mass, radius, scale) / particles;
            double spacing = piece.Spacing(v0);
            double speed = body.EscapeVelocity;
            foreach (var l in layers) speed = Math.Max(speed, l.Speed);
            piece.SetUnits(spacing, speed, mass / particles);
            piece._softening = 0.6f;
            piece.Fill(body, layers, particles, scale, spacing, v0);
            piece.Relax(steps, job);

            var t = new BodyTemplate
            {
                Count = particles, Mass = mass, Radius = radius,
                X = new float[particles], Y = new float[particles], Z = new float[particles], M = new float[particles],
                V0 = new float[particles], Sp = new float[particles], B = new float[particles], Coh = new float[particles],
                Layer = new byte[particles],
            };
            double lu = piece._lu, volume = Math.Pow(lu, dimensions), pressure = piece._mu * piece._vu * piece._vu / volume;
            for (int i = 0; i < particles; i++)
            {
                t.X[i] = (float)(piece._x[i] * lu); t.Y[i] = (float)(piece._y[i] * lu); t.Z[i] = (float)(piece._z[i] * lu);
                t.M[i] = (float)(piece._m[i] * piece._mu); t.V0[i] = (float)(piece._v0[i] * volume);
                t.Sp[i] = (float)(piece._sp[i] * lu); t.B[i] = (float)(piece._b[i] * pressure);
                t.Coh[i] = (float)(piece._coh[i] * pressure); t.Layer[i] = piece._layer[i];
            }
            return t;
        }

        private double ReferenceVolume(List<LayerSpec> layers, double mass, double radius, double scale)
        {
            double thickness = Dimensions == 3 ? 1 : 4.0 / 3.0 * radius;
            double volume = 0;
            foreach (var l in layers) volume += l.MassFraction * mass / (scale * l.Density * thickness);
            return volume;
        }

        private double Spacing(double cell) =>
            Dimensions == 2 ? Math.Sqrt(cell * 2 / Math.Sqrt(3)) : Math.Pow(cell * Math.Sqrt(2), 1.0 / 3.0);

        private void SetUnits(double length, double speed, double mass)
        {
            _lu = length; _vu = speed; _mu = mass;
            _tu = _lu / _vu;
            _g = (float)(G * _mu / (_lu * _vu * _vu));
            _unitsSet = true;
        }

        // Copies a template into this simulation, rescaled to the exact mass and radius of the body.
        private int Insert(BodyTemplate t, CelestialBody body, double referenceSpeed)
        {
            double size = body.Radius / t.Radius, weight = body.Mass / t.Mass;
            double volumeScale = Math.Pow(size, Dimensions);
            if (!_unitsSet)
            {
                if (body.GravityMultiplier != 1) GravityMultiplier = body.GravityMultiplier;
                double speed = body.EscapeVelocity;
                foreach (var l in Layers(body, referenceSpeed)) speed = Math.Max(speed, l.Speed);
                SetUnits(t.Sp[0] * size, Math.Max(speed, referenceSpeed), body.Mass / t.Count);
                if (Count == 0 && Origin == Vector3D.Zero) Origin = body.Position;
            }
            int id = _bodyCounter++, start = Count;
            EnsureCapacity(start + t.Count);
            var offset = (body.Position - Origin) / _lu;
            var drift = (body.Velocity - FrameVelocity) / _vu;
            var spin = body.SpinPeriod == 0 ? Vector3D.Zero : body.SpinAxis.Normalized * (2 * Math.PI / body.SpinPeriod * _tu);
            if (Dimensions == 2) { offset.Z = 0; drift.Z = 0; spin = new Vector3D(0, 0, spin.Z); }
            double volume = Math.Pow(_lu, Dimensions), pressure = _mu * _vu * _vu / volume, softest = 0;
            var shape = ShapeOf != null ? ShapeOf(body) : BodyOutline.Of(body);
            double mean = shape != null ? MeanFactor(shape, Dimensions) : 1, cx = 0, cy = 0, cz = 0, total = 0;
            for (int i = 0; i < t.Count; i++)
            {
                int j = start + i;
                var local = new Vector3D(t.X[i] * size / _lu, t.Y[i] * size / _lu, t.Z[i] * size / _lu);
                double stretch = 1;
                if (shape != null && local.MagnitudeSquared > 0) stretch = Factor(shape, local.Normalized) / mean;
                double cell = Math.Pow(stretch, Dimensions);
                local *= stretch;
                var velocity = drift + Vector3D.Cross(spin, local);
                _x[j] = (float)(local.X + offset.X); _y[j] = (float)(local.Y + offset.Y); _z[j] = (float)(local.Z + offset.Z);
                _vx[j] = (float)velocity.X; _vy[j] = (float)velocity.Y; _vz[j] = (float)velocity.Z;
                _u[j] = 0; _du[j] = 0; _eta[j] = 1;
                _m[j] = (float)(t.M[i] * weight / _mu);
                _v0[j] = (float)(t.V0[i] * volumeScale * cell / volume);
                _sp[j] = (float)(t.Sp[i] * size * stretch / _lu);
                _b[j] = (float)(t.B[i] * weight / volumeScale / cell / pressure);
                _coh[j] = (float)(t.Coh[i] * weight / volumeScale / cell / pressure);
                double depth = 1 - local.Magnitude / stretch * _lu / body.Radius;
                _t0[j] = (float)(body.SurfaceTemperature + (body.CoreTemperature - body.SurfaceTemperature) * Math.Max(0, depth));
                _layer[j] = t.Layer[i]; _body[j] = id;
                softest = Math.Max(softest, _sp[j]);
                cx += _m[j] * local.X; cy += _m[j] * local.Y; cz += _m[j] * local.Z; total += _m[j];
            }
            // An irregular shape need not have its centre of mass where the body is: put it there.
            if (shape != null)
                for (int j = start; j < start + t.Count; j++)
                {
                    _x[j] -= (float)(cx / total); _y[j] -= (float)(cy / total); _z[j] -= (float)(cz / total);
                }
            Count = start + t.Count;
            float softening = (float)(0.6 * softest);
            _softening = start == 0 ? softening : Math.Max(_softening, softening);
            _dirty = _outputDirty = true;
            return id;
        }
    }
}
