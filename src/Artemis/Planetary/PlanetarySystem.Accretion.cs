using System;
using System.Collections.Generic;
using Artemis.Core;

namespace Artemis.Planetary
{
    public sealed partial class PlanetarySystem
    {
        /// <summary>Lets massive debris on neighbouring orbits collide and stick.</summary>
        public bool DebrisAccretion { get; set; } = true;
        /// <summary>Simulated seconds between accretion passes.</summary>
        public double AccretionInterval { get; set; } = Kepler.Day;
        /// <summary>Debris lumps reaching this mass become moons (bodies), kg.</summary>
        public double MoonletMass { get; set; } = 1e21;

        private const double LumpDensity = 3000;
        private double _accretionLag;
        private int _moonlets;
        private readonly Random _accretionRandom = new(12345);
        private long _accretionDraws;   // lets a saved state bring the generator to the same point

        private struct Orbit
        {
            public int Index;                  // particle, or -1 for a moonlet body
            public CelestialBody Host;
            public CelestialBody? Body;
            public double A, E, Mass;
            public Vector3D Normal;
        }

        private readonly List<Orbit> _orbits = new();
        private static readonly Comparison<Orbit> ByHostAndSize = (p, q) =>
        {
            int c = string.CompareOrdinal(p.Host.Id, q.Host.Id);
            return c != 0 ? c : p.A.CompareTo(q.A);
        };

        private static double LumpRadius(double mass) => Math.Pow(3 * mass / (4 * Math.PI * LumpDensity), 1.0 / 3.0);

        private void AccreteDebris(double dt)
        {
            _accretionLag += dt;
            if (!DebrisAccretion || _accretionLag < AccretionInterval) return;
            double span = _accretionLag;
            _accretionLag = 0;

            _orbits.Clear();
            for (int i = 0; i < ParticleCount; i++)
                if (_group[i] == ParticleDebris && _pm[i] > 0 && _host[i] != null)
                    AddOrbit(_host[i]!, _pr[i], _pv[i], _pm[i], i, null);
            if (_orbits.Count == 0) return;
            foreach (var b in _bodies)
                if (b.Primary != null && b.Mass < 1e22 && !b.IsCluster)
                    AddOrbit(b.Primary, b.Position - b.Primary.Position, b.Velocity - b.Primary.Velocity, b.Mass, -1, b);
            _orbits.Sort(ByHostAndSize);

            bool removed = false;
            for (int i = 0; i < _orbits.Count; i++)
            {
                var p = _orbits[i];
                if (p.Mass <= 0) continue;
                for (int j = i + 1; j < _orbits.Count && j <= i + 12; j++)
                {
                    var q = _orbits[j];
                    if (q.Host != p.Host || q.A - p.A > 0.1 * p.A) break;
                    if (q.Mass <= 0 || (p.Body != null && q.Body != null)) continue;
                    double tilt = Vector3D.Cross(p.Normal, q.Normal).Magnitude;
                    if (Vector3D.Dot(p.Normal, q.Normal) < 0 || tilt > 0.3) continue;

                    double a = 0.5 * (p.A + q.A);
                    double mu = G * p.Host.Mass;
                    double radii = LumpRadius(p.Mass) + LumpRadius(q.Mass);
                    double escape2 = 2 * G * (p.Mass + q.Mass) / radii;
                    double speed = Math.Sqrt(mu / a * (p.E * p.E + q.E * q.E + tilt * tilt + 0.0025));
                    double section = Math.PI * radii * radii * (1 + escape2 / (speed * speed));
                    // Both orbits fill a torus of width and height 0.1 a.
                    double volume = 2 * Math.PI * a * (0.1 * a) * (0.1 * a);
                    _accretionDraws++;
                    if (_accretionRandom.NextDouble() > 1 - Math.Exp(-section * speed * span / volume)) continue;

                    int big = p.Body != null || (q.Body == null && p.Mass >= q.Mass) ? i : j;
                    int small = big == i ? j : i;
                    Stick(big, small);
                    removed = true;
                    p = _orbits[i];
                    if (p.Mass <= 0) break;
                }
            }
            if (Promote() || removed) CompactParticles();
        }

        private void AddOrbit(CelestialBody host, Vector3D r, Vector3D v, double mass, int index, CelestialBody? body)
        {
            if (host.IsCluster) return;
            double mu = G * host.Mass;
            Kepler.ToShape(mu, r, v, out double a, out double e);
            if (a <= 0 || e >= 1) return;
            // Inside the Roche limit lumps cannot hold together: rings stay rings.
            double roche = Kepler.RocheLimit(host.Radius, host.Density, LumpDensity);
            if (a * (1 - e) < Math.Max(roche, CaptureRadius(host))) return;
            _orbits.Add(new Orbit
            {
                Index = index, Host = host, Body = body, A = a, E = e, Mass = mass, Normal = Vector3D.Cross(r, v).Normalized,
            });
        }

        private void Stick(int big, int small)
        {
            var p = _orbits[big];
            var q = _orbits[small];
            var host = p.Host;
            var rp = p.Body != null ? p.Body.Position - host.Position : _pr[p.Index];
            var vp = p.Body != null ? p.Body.Velocity - host.Velocity : _pv[p.Index];
            var rq = q.Body != null ? q.Body.Position - host.Position : _pr[q.Index];
            var vq = q.Body != null ? q.Body.Velocity - host.Velocity : _pv[q.Index];

            // The two meet somewhere along the orbit: rotate the smaller velocity to the meeting point.
            var from = rq.Normalized;
            var to = rp.Normalized;
            var axis = Vector3D.Cross(from, to);
            double sine = axis.Magnitude, cosine = Vector3D.Dot(from, to);
            var turned = vq;
            if (sine > 1e-9)
            {
                axis /= sine;
                turned = vq * cosine + Vector3D.Cross(axis, vq) * sine + axis * (Vector3D.Dot(axis, vq) * (1 - cosine));
            }
            double mass = p.Mass + q.Mass;
            var merged = (vp * p.Mass + turned * q.Mass) / mass;
            var absolute = merged + host.Velocity;
            if (p.Body != null)
            {
                p.Body.Velocity = absolute;
                p.Body.Mass = mass;
                p.Body.Radius = LumpRadius(mass);
            }
            else
            {
                _pv[p.Index] = merged;
                _pm[p.Index] = mass;
                _last[p.Index] = absolute;
            }
            // Momentum not carried by the merged lump goes to the host.
            host.Velocity += (vq - turned) * (q.Mass / host.Mass);
            p.Mass = mass;
            q.Mass = 0;
            _orbits[big] = p;
            _orbits[small] = q;
            if (q.Body == null) _pm[q.Index] = -1;
        }

        private bool Promote()
        {
            bool any = false;
            foreach (var o in _orbits)
            {
                if (o.Body != null || o.Mass < MoonletMass || o.Mass <= 0) continue;
                int i = o.Index;
                _moonlets++;
                var moon = new CelestialBody
                {
                    Id = "moonlet-" + _moonlets, Name = "Moonlet " + _moonlets, NameIt = "Lunetta " + _moonlets,
                    Kind = BodyKind.Moon, Mass = o.Mass, Radius = LumpRadius(o.Mass), Position = o.Host.Position + _pr[i],
                    Velocity = _last[i], SurfaceTemperature = 400, SpinPeriod = 0.5 * Kepler.Day,
                };
                Add(moon, false);
                if (o.Host != Central) moon.Primary = o.Host;
                _pm[i] = -1;
                any = true;
            }
            return any;
        }

        // Drops particles marked with a negative mass.
        private void CompactParticles()
        {
            int n = 0;
            for (int i = 0; i < ParticleCount; i++)
            {
                if (_pm[i] < 0) continue;
                if (n != i)
                {
                    _pr[n] = _pr[i]; _pv[n] = _pv[i]; _pa[n] = _pa[i]; _last[n] = _last[i]; _host[n] = _host[i];
                    _pm[n] = _pm[i]; _group[n] = _group[i];
                }
                n++;
            }
            ParticleCount = n;
            _particleDirty = true;
        }
    }
}
