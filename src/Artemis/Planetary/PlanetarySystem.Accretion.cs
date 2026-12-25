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

        /// <summary>
        /// How many times faster than in nature lumps on neighbouring orbits meet. Planets take millions of
        /// years to gather; everything else keeps its pace.
        /// </summary>
        public double AccretionTimeScale { get; set; } = 1;
        /// <summary>Most bodies born from debris at one time; other lumps stay particles that feed them.</summary>
        public int MaxMoonlets { get; set; } = 40;

        /// <summary>Mass from which a body that rules its orbit counts as a planet, kg (between Pluto and Mercury).</summary>
        public const double PlanetMass = 2e23;

        private const double LumpDensity = 3000;
        private const int Tries = 12;
        private double _accretionLag;
        private int _moonlets;
        private readonly Random _accretionRandom = new(12345);
        private long _accretionDraws;   // lets a saved state bring the generator to the same point

        private struct Orbit
        {
            public int Index;                  // particle, or -1 for a body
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

        private static bool Gathers(CelestialBody b) =>
            !b.IsCluster && b.Kind != BodyKind.Star && b.Kind != BodyKind.BlackHole && b.Mass > 0;

        private void AccreteDebris(double dt)
        {
            _accretionLag += dt;
            if (!DebrisAccretion || _accretionLag < AccretionInterval) return;
            double span = _accretionLag * AccretionTimeScale;
            _accretionLag = 0;
            HitByComets(span);

            _orbits.Clear();
            var central = Central;
            for (int i = 0; i < ParticleCount; i++)
            {
                if (_group[i] != ParticleDebris || _pm[i] <= 0 || _host[i] == null) continue;
                Release(i, central);
                AddOrbit(_host[i]!, _pr[i], _pv[i], _pm[i], i, null);
            }
            if (_orbits.Count == 0) return;
            foreach (var b in _bodies)
            {
                var around = b.Primary ?? central;
                if (around != null && around != b && Gathers(b))
                    AddOrbit(around, b.Position - around.Position, b.Velocity - around.Velocity, b.Mass, -1, b);
            }
            _orbits.Sort(ByHostAndSize);

            bool removed = false;
            // Bodies first: each sweeps the whole zone it can reach.
            for (int i = 0; i < _orbits.Count; i++)
            {
                if (_orbits[i].Body == null || _orbits[i].Mass <= 0) continue;
                for (int side = -1; side <= 1; side += 2)
                    for (int j = i + side; j >= 0 && j < _orbits.Count && Neighbours(i, j); j += side)
                        if (_orbits[j].Body == null && _orbits[j].Mass > 0 && Meet(i, j, span)) { Stick(i, j); removed = true; }
            }
            // Then those born here among themselves.
            _encounters.Clear();
            for (int i = 0; i < _orbits.Count; i++)
            {
                if (!Newborn(_orbits[i].Body) || _orbits[i].Mass <= 0) continue;
                for (int j = i + 1; j < _orbits.Count && Neighbours(i, j); j++)
                {
                    if (!Newborn(_orbits[j].Body) || _orbits[j].Mass <= 0 || !Meet(i, j, span)) continue;
                    var p = _orbits[i];
                    var q = _orbits[j];
                    _encounters.Add(p.Mass >= q.Mass ? (p.Body!, q.Body!, p.Host) : (q.Body!, p.Body!, p.Host));
                    p.Mass = q.Mass = 0;
                    _orbits[i] = p;
                    _orbits[j] = q;
                    break;
                }
            }
            // Lumps among themselves: a few neighbours stand for all of those in reach.
            int last = 0;
            for (int i = 0; i < _orbits.Count; i++)
            {
                if (_orbits[i].Mass <= 0 || _orbits[i].Body != null) continue;
                last = Math.Max(last, i);
                while (last + 1 < _orbits.Count && Neighbours(i, last + 1)) last++;
                int near = last - i, tries = Math.Min(near, Tries);
                for (int k = 0; k < tries; k++)
                {
                    int j = i + 1 + (int)((long)k * near / tries);
                    if (_orbits[j].Mass <= 0 || _orbits[j].Body != null || !Meet(i, j, span * near / tries)) continue;
                    bool first = _orbits[i].Mass >= _orbits[j].Mass;
                    Stick(first ? i : j, first ? j : i);
                    removed = true;
                    if (!first) break;
                }
            }
            if (Promote() || removed) CompactParticles();
            // The hosts have recoiled, the lumps have not.
            for (int i = 0; i < ParticleCount; i++)
                if (_pm[i] > 0) _pv[i] = _last[i] - (_host[i]?.Velocity ?? Vector3D.Zero);
            foreach (var (big, small, host) in _encounters) Encounter(big, small, host);
            Name(central);
        }

        private readonly List<(CelestialBody Big, CelestialBody Small, CelestialBody Host)> _encounters = new();

        private static bool Newborn(CelestialBody? b) => b != null && b.Id.StartsWith("moonlet-", StringComparison.Ordinal);

        // While the gathering is sped up, unfinished worlds simply join, dozens in a few minutes; the particles
        // are kept for the impacts between planets.
        private bool Embryos(CelestialBody a, CelestialBody b) =>
            AccretionTimeScale > 1 && Newborn(a) && Newborn(b) && !(a.Kind == BodyKind.Rocky && b.Kind == BodyKind.Rocky);

        // Two bodies whose orbits have brought them together. Embryos join; two planets collide for real.
        private void Encounter(CelestialBody big, CelestialBody small, CelestialBody host)
        {
            var r = big.Position - host.Position;
            var v = big.Velocity - host.Velocity;
            var out1 = r.Normalized;
            var along = Vector3D.Cross(Vector3D.Cross(r, v), r).Normalized;
            // The smaller one arrives with its own radial and tangential speed, turned to the meeting point.
            var rs = small.Position - host.Position;
            var vs = small.Velocity - host.Velocity;
            double radial = Vector3D.Dot(vs, rs.Normalized), across = Math.Sqrt(Math.Max(0, vs.MagnitudeSquared - radial * radial));
            var relative = out1 * radial + along * across - v;
            double radii = big.Radius + small.Radius, escape2 = 2 * G * (big.Mass + small.Mass) / radii;
            var inward = relative.Magnitude > 1 ? relative.Normalized : along;
            var side = Vector3D.Cross(inward, Vector3D.Cross(r, v)).Normalized;
            _accretionDraws++;
            double offset = Math.Sqrt(_accretionRandom.NextDouble());
            var place = side * offset - inward * Math.Sqrt(1 - offset * offset);
            var velocity = big.Velocity + inward * Math.Sqrt(relative.MagnitudeSquared + escape2);
            RehostParticles(host, host, true);
            host.Velocity += (small.Velocity - velocity) * (small.Mass / host.Mass);
            RehostParticles(host, host, false);
            RehostParticles(small, small, true);
            small.Position = big.Position + place * (radii * 1.0001);
            small.Velocity = velocity;
            RehostParticles(small, small, false);
            if (big.Kind == BodyKind.Rocky && small.Kind == BodyKind.Rocky && ImpactBehavior == GiantImpactBehavior.Simulate) return;   // found by the next step
            _events.Add(new PlanetaryEvent { Kind = PlanetaryEventKind.Merge, Time = Time, Target = big, Impactor = small.Clone(), Position = small.Position, RelativeSpeed = (velocity - big.Velocity).Magnitude });
            Merge(big, small);
        }

        // Debris that has left its planet without escaping the star orbits the star from now on. What is
        // faster than that is gone for good: it is never gathered.
        private void Release(int i, CelestialBody? central)
        {
            var host = _host[i]!;
            if (central == null || host == central) return;
            double r = _pr[i].Magnitude;
            if (_pv[i].MagnitudeSquared / 2 < G * host.Mass / r && r < HillRadius(host)) return;
            _pr[i] += host.Position - central.Position;
            _pv[i] += host.Velocity - central.Velocity;
            _pa[i] = Vector3D.Zero;
            _host[i] = central;
        }

        private bool Neighbours(int i, int j)
        {
            var p = _orbits[i];
            var q = _orbits[j];
            return p.Host == q.Host && Math.Abs(q.A - p.A) <= 0.1 * Math.Min(p.A, q.A);
        }

        // Whether two lumps on neighbouring orbits run into each other within a span of time.
        private bool Meet(int i, int j, double span)
        {
            var p = _orbits[i];
            var q = _orbits[j];
            double tilt = Vector3D.Cross(p.Normal, q.Normal).Magnitude;
            if (Vector3D.Dot(p.Normal, q.Normal) < 0 || tilt > 0.3) return false;
            double a = 0.5 * (p.A + q.A);
            double mu = G * p.Host.Mass;
            double radii = (p.Body?.Radius ?? LumpRadius(p.Mass)) + (q.Body?.Radius ?? LumpRadius(q.Mass));
            double escape2 = 2 * G * (p.Mass + q.Mass) / radii;
            double speed = Math.Sqrt(mu / a * (p.E * p.E + q.E * q.E + tilt * tilt + 0.0025));
            double section = Math.PI * radii * radii * (1 + escape2 / (speed * speed));
            // Both orbits fill a torus of width and height 0.1 a.
            double volume = 2 * Math.PI * a * (0.1 * a) * (0.1 * a);
            _accretionDraws++;
            return _accretionRandom.NextDouble() <= 1 - Math.Exp(-section * speed * span / volume);
        }

        // ---------------------------------------------------------------- growth

        /// <summary>The rock and ice of a body without its core: what impacts and tides throw off.</summary>
        private static Composition Mantle(Composition c) => new Composition(0.1 * c.Iron, c.Silicate, c.Water, c.Gas);

        // Takes matter off a body and tells what it is made of. What stays behind is richer in iron by as much as the
        // debris is poorer, so no material is made or lost.
        private static Composition Shed(CelestialBody b, double mass)
        {
            var own = b.Composition;
            double rest = b.Mass - mass, light = 0.1 * own.Iron + own.Silicate + own.Water + own.Gas;
            // Too much to come from the mantle alone: the core goes with it.
            var gone = mass < 0.9 * light * b.Mass ? Mantle(own) : own;
            if (rest > 0) b.Composition = Blend(own, b.Mass, gone, -mass);
            b.Mass = rest;
            return gone;
        }

        internal static Composition Material(PlanetLayer layer)
        {
            switch (layer)
            {
                case PlanetLayer.IronCore: return new Composition(1, 0, 0, 0);
                case PlanetLayer.Water: case PlanetLayer.Ice: return new Composition(0, 0, 1, 0);
                case PlanetLayer.Gas: case PlanetLayer.MetallicHydrogen: case PlanetLayer.Plasma: return new Composition(0, 0, 0, 1);
                default: return new Composition(0, 1, 0, 0);
            }
        }

        /// <summary>
        /// Mean density of solid matter in a body of a given mass, kg/m^3: that of its materials, squeezed by
        /// its own weight (about right from asteroids to several Earths).
        /// </summary>
        public static double SolidDensity(Composition c, double mass)
        {
            double loose = 1 / Math.Max(1e-9, c.Iron / 7800 + (c.Silicate + c.Gas) / 3200 + c.Water / 950);
            return loose * (1 + 0.4 * Math.Pow(Math.Min(mass, 6e25) / 5.972e24, 0.6));
        }

        private static Composition Blend(Composition a, double ma, Composition b, double mb) => new Composition(
            a.Iron * ma + b.Iron * mb, a.Silicate * ma + b.Silicate * mb, a.Water * ma + b.Water * mb, a.Gas * ma + b.Gas * mb);

        // Adds matter to a solid body: composition, size and inner heat follow the mass. False for stars and the like.
        private bool Grow(CelestialBody b, double mass, Composition mix, double impactSpeed)
        {
            if (!Gathers(b) || b.Kind == BodyKind.GasGiant || b.Kind == BodyKind.IceGiant) return false;
            var before = b.Composition;
            double total = b.Mass + mass, old = SolidDensity(before, b.Mass);
            // A fifth of the energy of the fall stays inside.
            double speed2 = Math.Max(impactSpeed * impactSpeed, 2 * G * b.Mass / b.Radius);
            b.CoreTemperature = Math.Min(Math.Max(b.CoreTemperature, 6000), b.CoreTemperature + 0.2 * 0.5 * speed2 * mass / (total * 1200));
            b.Composition = Blend(before, b.Mass, mix, mass);
            // Its own density is kept as the reference, so a real planet does not change size by itself.
            b.Radius *= Math.Pow(total / b.Mass * old / SolidDensity(b.Composition, total), 1.0 / 3.0);
            b.Mass = total;
            // Grown too heavy to stay irregular.
            if (b.Radius > 3.8e5) b.Outline = null;
            return true;
        }

        // Lumps born from debris change name and kind as they grow: planetesimal, dwarf planet, planet.
        private void Name(CelestialBody? central)
        {
            foreach (var b in _bodies)
            {
                if (b.Primary != null || b == central || !b.Id.StartsWith("moonlet-", StringComparison.Ordinal) || b.IsCluster) continue;
                if (b.Kind == BodyKind.Rocky) continue;
                string number = b.Id.Substring("moonlet-".Length);
                bool planet = b.Mass >= PlanetMass && Rules(b, central);
                var kind = planet ? BodyKind.Rocky : b.Radius >= 2e5 ? BodyKind.Dwarf : BodyKind.Asteroid;
                // A name given by the user stays.
                bool own = b.Name.StartsWith("Moonlet ", StringComparison.Ordinal) || b.Name.StartsWith("Protoplanet ", StringComparison.Ordinal)
                           || b.Name.StartsWith("Planetesimal ", StringComparison.Ordinal);
                if (own)
                {
                    b.Name = (planet ? "Planet " : kind == BodyKind.Dwarf ? "Protoplanet " : "Planetesimal ") + number;
                    b.NameIt = (planet ? "Pianeta " : kind == BodyKind.Dwarf ? "Protopianeta " : "Planetesimo ") + number;
                }
                b.Kind = kind;
                b.Color = Tint(b.Composition);
                if (planet) _events.Add(new PlanetaryEvent { Kind = PlanetaryEventKind.PlanetFormed, Time = Time, Target = b, Position = b.Position });
            }
        }

        // A planet outweighs everything else on the orbits around its own.
        private bool Rules(CelestialBody b, CelestialBody? central)
        {
            if (central == null) return false;
            double size = 0, rest = 0;
            foreach (var o in _orbits) if (o.Body == b) size = o.A;
            foreach (var o in _orbits)
                if (o.Body != b && o.Host == central && o.Mass > 0 && Math.Abs(o.A - size) <= 0.1 * size) rest += o.Mass;
            return size > 0 && b.Mass > 2 * rest;
        }

        private static uint Tint(Composition c)
        {
            // Dark metal, warm rock, pale ice.
            uint Channel(double iron, double rock, double ice) => (uint)Math.Min(255, iron * c.Iron + rock * (c.Silicate + c.Gas) + ice * c.Water);
            return 0xFF000000u | Channel(108, 150, 205) << 16 | Channel(94, 122, 220) << 8 | Channel(88, 98, 232);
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
            var vp = p.Body != null ? p.Body.Velocity - host.Velocity : _last[p.Index] - host.Velocity;
            var rq = q.Body != null ? q.Body.Position - host.Position : _pr[q.Index];
            var vq = q.Body != null ? q.Body.Velocity - host.Velocity : _last[q.Index] - host.Velocity;

            // Absolute velocities are the exact ones: the host has moved with every lump joined before.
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
                if (!Grow(p.Body, q.Mass, _mix[q.Index], (vp - turned).Magnitude)) p.Body.Mass = mass;
            }
            else
            {
                _pv[p.Index] = merged;
                _pm[p.Index] = mass;
                _mix[p.Index] = Blend(_mix[p.Index], p.Mass, _mix[q.Index], q.Mass);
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

        private readonly List<double> _masses = new();
        private static readonly Comparison<Orbit> HeaviestFirst = (p, q) => q.Mass.CompareTo(p.Mass);

        private bool Promote()
        {
            bool any = false;
            int born = 0;
            foreach (var b in _bodies) if (b.Id.StartsWith("moonlet-", StringComparison.Ordinal)) born++;
            // Only what has outgrown its surroundings: a disc of heavy particles is not a thousand moons.
            _masses.Clear();
            foreach (var o in _orbits) if (o.Body == null && o.Mass > 0) _masses.Add(o.Mass);
            _masses.Sort();
            double least = _masses.Count > 3 ? Math.Max(MoonletMass, 3 * _masses[_masses.Count / 2]) : MoonletMass;
            _orbits.Sort(HeaviestFirst);
            foreach (var o in _orbits)
            {
                if (o.Mass < least || o.Mass <= 0 || born >= MaxMoonlets) break;
                if (o.Body != null) continue;
                born++;
                int i = o.Index;
                _moonlets++;
                var moon = new CelestialBody
                {
                    Id = "moonlet-" + _moonlets, Name = "Moonlet " + _moonlets, NameIt = "Lunetta " + _moonlets,
                    Kind = BodyKind.Moon, Mass = o.Mass, Composition = _mix[i], Color = Tint(_mix[i]),
                    Radius = Math.Pow(3 * o.Mass / (4 * Math.PI * SolidDensity(_mix[i], o.Mass)), 1.0 / 3.0), Position = o.Host.Position + _pr[i],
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
                    _pm[n] = _pm[i]; _group[n] = _group[i]; _mix[n] = _mix[i];
                }
                n++;
            }
            ParticleCount = n;
            _particleDirty = true;
        }
    }
}
