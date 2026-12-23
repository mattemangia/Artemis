using System;
using System.Collections.Generic;
using System.Threading.Tasks;
using Artemis.Core;

namespace Artemis.Planetary
{
    public sealed partial class PlanetarySystem
    {
        /// <summary>Particle group: asteroid belt.</summary>
        public const byte ParticleBelt = 0;
        /// <summary>Particle group: Kuiper belt.</summary>
        public const byte ParticleKuiper = 1;
        /// <summary>Particle group: planetary rings.</summary>
        public const byte ParticleRing = 2;
        /// <summary>Particle group: impact and tidal debris.</summary>
        public const byte ParticleDebris = 3;
        /// <summary>Particle group: stellar ejecta.</summary>
        public const byte ParticleEjecta = 4;

        /// <summary>Particle group: comets, lumps of ice and dust on long orbits.</summary>
        public const byte ParticleComet = 5;

        /// <summary>Largest step of the particles (their Kepler motion is exact).</summary>
        public double ParticleStep { get; set; } = 3 * Kepler.Day;

        /// <summary>Number of particles.</summary>
        public int ParticleCount { get; private set; }

        private Vector3D[] _pr = Array.Empty<Vector3D>(), _pv = Array.Empty<Vector3D>(), _pa = Array.Empty<Vector3D>();
        private Vector3D[] _last = Array.Empty<Vector3D>();   // absolute velocity at the last sync
        private Vector3D[] _kicks = Array.Empty<Vector3D>();  // per chunk and perturber
        private Vector3D[] _direct = Array.Empty<Vector3D>(); // velocity change paid by perturbers
        private CelestialBody?[] _host = Array.Empty<CelestialBody?>();
        private CelestialBody?[] _sink = Array.Empty<CelestialBody?>();
        private double[] _pm = Array.Empty<double>();
        private byte[] _group = Array.Empty<byte>();
        private Composition[] _mix = Array.Empty<Composition>();   // what massive particles are made of
        private float[] _px = Array.Empty<float>(), _py = Array.Empty<float>(), _pz = Array.Empty<float>();
        private double _particleLag;
        private bool _particleDirty;

        /// <summary>Particle X positions in metres.</summary>
        public ReadOnlySpan<float> ParticleX => Positions(ref _px);
        /// <summary>Particle Y positions in metres.</summary>
        public ReadOnlySpan<float> ParticleY => Positions(ref _py);
        /// <summary>Particle Z positions in metres.</summary>
        public ReadOnlySpan<float> ParticleZ => Positions(ref _pz);
        /// <summary>Particle group tags (Particle* constants).</summary>
        public ReadOnlySpan<byte> ParticleGroup => new ReadOnlySpan<byte>(_group, 0, ParticleCount);
        /// <summary>Particle masses in kg (they are attracted but do not attract).</summary>
        public ReadOnlySpan<double> ParticleMass => new ReadOnlySpan<double>(_pm, 0, ParticleCount);

        private ReadOnlySpan<float> Positions(ref float[] a)
        {
            if (_particleDirty) SyncParticles();
            return new ReadOnlySpan<float>(a, 0, ParticleCount);
        }

        /// <summary>Adds a particle with an absolute state, orbiting <paramref name="host"/>.</summary>
        public void AddParticle(CelestialBody host, Vector3D position, Vector3D velocity, byte group = 0, double mass = 0,
            Composition? composition = null)
        {
            if (ParticleCount == _pr.Length)
            {
                int cap = Math.Max(1024, ParticleCount * 2);
                Array.Resize(ref _pr, cap); Array.Resize(ref _pv, cap); Array.Resize(ref _pa, cap); Array.Resize(ref _last, cap); Array.Resize(ref _direct, cap);
                Array.Resize(ref _host, cap); Array.Resize(ref _sink, cap); Array.Resize(ref _pm, cap);
                Array.Resize(ref _group, cap); Array.Resize(ref _mix, cap);
                Array.Resize(ref _px, cap); Array.Resize(ref _py, cap); Array.Resize(ref _pz, cap);
            }
            int i = ParticleCount++;
            _pv[i] = velocity - host.Velocity;
            // The others are this much behind: they will be moved together.
            _pr[i] = position - host.Position - _pv[i] * _particleLag;
            _pa[i] = Vector3D.Zero;
            _host[i] = host;
            _sink[i] = null;
            _pm[i] = mass;
            _group[i] = group;
            _mix[i] = composition ?? Composition.For(group == ParticleEjecta ? BodyKind.Star : group == ParticleKuiper || group == ParticleRing || group == ParticleComet ? BodyKind.Comet : BodyKind.Asteroid);
            _last[i] = velocity;
            _particleDirty = true;
        }

        /// <summary>What a particle is made of.</summary>
        public Composition ParticleComposition(int index) => _mix[index];

        /// <summary>User deletion of all particles.</summary>
        public void ClearParticles() => ParticleCount = 0;

        /// <summary>Absolute state of a particle.</summary>
        public void GetParticle(int index, out Vector3D position, out Vector3D velocity)
        {
            var h = _host[index];
            position = _pr[index] + _pv[index] * _particleLag + (h?.Position ?? Vector3D.Zero);
            velocity = _pv[index] + (h?.Velocity ?? Vector3D.Zero);
        }

        private void SyncParticles()
        {
            for (int i = 0; i < ParticleCount; i++)
            {
                var h = _host[i];
                var p = _pr[i] + _pv[i] * _particleLag + (h?.Position ?? Vector3D.Zero);
                _px[i] = (float)p.X; _py[i] = (float)p.Y; _pz[i] = (float)p.Z;
            }
            _particleDirty = false;
        }

        private readonly List<int> _rebased = new();

        // Particle states are relative to the host. Used around changes of the host: first store
        // absolute states (release), later make them relative to the new host again.
        private void RehostParticles(CelestialBody body, CelestialBody? into, bool release)
        {
            if (release)
            {
                _rebased.Clear();
                for (int i = 0; i < ParticleCount; i++)
                {
                    if (_host[i] != body) continue;
                    _pr[i] += body.Position;
                    _pv[i] += body.Velocity;
                    _host[i] = null;
                    _rebased.Add(i);
                }
            }
            else
            {
                foreach (int i in _rebased)
                {
                    _host[i] = into;
                    _pr[i] -= into?.Position ?? Vector3D.Zero;
                    _pv[i] -= into?.Velocity ?? Vector3D.Zero;
                }
                _rebased.Clear();
                _particleDirty = true;
            }
        }

        private void RehostParticles(CelestialBody gone, CelestialBody? into)
        {
            var target = into;
            if (target == null)
                foreach (var b in _bodies)
                    if (b != gone && (target == null || b.Mass > target.Mass)) target = b;
            for (int i = 0; i < ParticleCount; i++)
            {
                if (_host[i] != gone) continue;
                var p = _pr[i] + gone.Position;
                var v = _pv[i] + gone.Velocity;
                _host[i] = target;
                _pr[i] = p - (target?.Position ?? Vector3D.Zero);
                _pv[i] = v - (target?.Velocity ?? Vector3D.Zero);
            }
            _particleDirty = true;
        }

        private void AccumulateParticles(double dt)
        {
            _particleDirty = true;
            if (ParticleCount == 0) return;
            _particleLag += dt;
            if (_particleLag >= ParticleStep) FlushParticles();
        }

        private struct Perturber { public CelestialBody Body; public Vector3D Position; public double Mass; }
        private Perturber[] _perturbers = new Perturber[32];
        private int _perturberCount;
        private Action<int>? _particleJob;
        private double _particleDt;
        private const int Chunk = 512;

        // A collision advances by tenths of a second: moving thousands of asteroids along their orbits after
        // each would cost as much as the collision. Until this much time has passed a straight line is right
        // to about a hundred thousandth of the radius of the body they circle, however close.
        private double ParticleLagLimit()
        {
            if (_clusters.Count == 0) return 0;
            double quickest = double.MaxValue;
            foreach (var b in _bodies)
                quickest = Math.Min(quickest, b.Radius * b.Radius * b.Radius / (G * b.Mass + 1e-30));
            return 0.005 * Math.Sqrt(quickest);
        }

        private void FlushParticles()
        {
            if (ParticleCount == 0 || _particleLag <= 0) { _particleLag = 0; return; }
            _perturberCount = 0;
            foreach (var b in _bodies)
            {
                if (b.Mass <= 1e22) continue;
                if (_perturberCount == _perturbers.Length) Array.Resize(ref _perturbers, _perturberCount * 2);
                _perturbers[_perturberCount++] = new Perturber { Body = b, Position = b.Position, Mass = b.Mass };
            }
            _particleDt = _particleLag;
            _particleLag = 0;
            _particleJob ??= ParticleChunk;
            int chunks = (ParticleCount + Chunk - 1) / Chunk;
            if (_kicks.Length < chunks * _perturberCount) _kicks = new Vector3D[chunks * _perturberCount * 2];
            Array.Clear(_kicks, 0, chunks * _perturberCount);
            Parallel.For(0, chunks, _particleJob);

            // Reaction: every change of momentum of a massive particle is taken from the bodies that
            // pull it: each perturber pays for its own kick, the host for the rest.
            for (int i = 0; i < ParticleCount; i++)
            {
                if (_pm[i] <= 0) continue;
                var host = _host[i];
                var velocity = _pv[i] + (host?.Velocity ?? Vector3D.Zero);
                if (host != null) host.Recoil += (velocity - _last[i] - _direct[i]) * _pm[i];
                _last[i] = velocity;
            }
            for (int k = 0; k < _perturberCount; k++)
            {
                var kick = Vector3D.Zero;
                for (int c = 0; c < chunks; c++) kick += _kicks[c * _perturberCount + k];
                _perturbers[k].Body.Velocity -= kick / _perturbers[k].Body.Mass;
            }
            foreach (var b in _bodies)
            {
                if (b.Recoil == Vector3D.Zero) continue;
                b.Velocity -= b.Recoil / b.Mass;
                b.Recoil = Vector3D.Zero;
            }
            // Absolute particle states are unchanged by the recoil.
            for (int i = 0; i < ParticleCount; i++)
                if (_pm[i] > 0) _pv[i] = _last[i] - (_host[i]?.Velocity ?? Vector3D.Zero);

            // Particles that hit a body give it their mass and momentum.
            int n = 0;
            var central = Central;
            double far = 0;
            for (int i = 0; i < ParticleCount; i++)
            {
                var sink = _sink[i];
                if (sink != null)
                {
                    _sink[i] = null;
                    if (_pm[i] > 0)
                    {
                        double total = sink.Mass + _pm[i];
                        sink.Velocity = (sink.Velocity * sink.Mass + _last[i] * _pm[i]) / total;
                        if (!Grow(sink, _pm[i], _mix[i], 0)) sink.Mass = total;
                        if (IsCompact(sink)) { sink.AccretedMass += _pm[i]; AccretedMass += _pm[i]; }
                    }
                    continue;
                }
                if (central != null && _group[i] == ParticleEjecta)
                {
                    far = (_pr[i] + (_host[i]?.Position ?? Vector3D.Zero) - central.Position).Magnitude;
                    if (far > 2000 * Kepler.AU)
                    {
                        EscapedMass += _pm[i];
                        LedgerMomentum += _last[i] * _pm[i];
                        continue;
                    }
                }
                if (n != i)
                {
                    _pr[n] = _pr[i]; _pv[n] = _pv[i]; _pa[n] = _pa[i]; _last[n] = _last[i]; _host[n] = _host[i];
                    _pm[n] = _pm[i]; _group[n] = _group[i]; _mix[n] = _mix[i]; _sink[n] = null;
                }
                n++;
            }
            ParticleCount = n;
            _particleDirty = true;
            AccreteDebris(_particleDt);
        }

        private void ParticleChunk(int chunk)
        {
            double dt = _particleDt;
            int end = Math.Min(ParticleCount, (chunk + 1) * Chunk);
            for (int i = chunk * Chunk; i < end; i++)
            {
                var host = _host[i];
                _direct[i] = Vector3D.Zero;
                if (host == null) { _pr[i] += _pv[i] * dt; continue; }
                var r = _pr[i];
                var v = _pv[i] + _pa[i] * (0.5 * dt);
                Kepler.Propagate(G * host.Mass, ref r, ref v, dt);

                var pos = host.Position + r;
                var a = Vector3D.Zero;
                for (int k = 0; k < _perturberCount; k++)
                {
                    var p = _perturbers[k];
                    if (p.Body == host) continue;
                    var d = p.Position - pos;
                    double d2 = d.MagnitudeSquared;
                    double capture = CaptureRadius(p.Body);
                    if (d2 < capture * capture && !p.Body.IsCluster) { _sink[i] = p.Body; break; }
                    var direct = d * (G * p.Mass / (d2 * Math.Sqrt(d2)));
                    a += direct;
                    if (_pm[i] > 0)
                    {
                        _direct[i] += direct * dt;
                        _kicks[chunk * _perturberCount + k] += direct * (_pm[i] * dt);
                    }
                    var h = p.Position - host.Position;
                    double h2 = h.MagnitudeSquared;
                    // Indirect term: the host is accelerated too.
                    a -= h * (G * p.Mass / (h2 * Math.Sqrt(h2) + 1));
                }
                // Inside the host, or falling back on a path that crosses its surface.
                double r2 = r.MagnitudeSquared, hr = host.IsCluster ? 0 : CaptureRadius(host);
                if (r2 < hr * hr) _sink[i] = host;
                else if (r2 < 400 * hr * hr)
                {
                    double mu = G * host.Mass;
                    Kepler.ToShape(mu, r, v, out double sa, out double se);
                    if (sa > 0 && sa * (1 - se) < hr && (Vector3D.Dot(r, v) < 0 || 2 * Math.PI * Math.Sqrt(sa * sa * sa / mu) < 2 * dt))
                        _sink[i] = host;
                }
                v += a * (0.5 * dt);
                _pr[i] = r;
                _pv[i] = v;
                _pa[i] = a;
            }
        }

        /// <summary>Turns a body into a ring of debris particles around <paramref name="primary"/>.</summary>
        public void DisruptIntoDebris(CelestialBody body, CelestialBody primary, int count, int seed = 1)
        {
            var rnd = new Random(seed);
            bool flat = body.Velocity.Z == primary.Velocity.Z && body.Position.Z == primary.Position.Z;
            double m = body.Mass / count;
            Detach(body, primary);
            for (int i = 0; i < count; i++)
            {
                Vector3D o;
                do o = new Vector3D(rnd.NextDouble() * 2 - 1, rnd.NextDouble() * 2 - 1, flat ? 0 : rnd.NextDouble() * 2 - 1);
                while (o.MagnitudeSquared > 1);
                AddParticle(primary, body.Position + o * body.Radius, body.Velocity, ParticleDebris, m, body.Composition);
            }
        }
    }
}
