using System;
using System.Collections.Generic;
using Artemis.Core;

namespace Artemis.Planetary
{
    // Comets on long orbits that cross those of the planets, and the water they bring.
    public sealed partial class PlanetarySystem
    {
        /// <summary>
        /// Adds a swarm of icy comets around a star: closest to it between <paramref name="nearest"/> and
        /// <paramref name="farthest"/>, farthest from it a few times beyond.
        /// </summary>
        public void AddComets(CelestialBody star, int count, double totalMass, double nearest, double farthest, int seed = 1, bool flat = false)
        {
            var random = new Random(seed);
            for (int i = 0; i < count; i++)
            {
                double near = nearest + (farthest - nearest) * random.NextDouble(), far = farthest * (3 + 4 * random.NextDouble());
                double a = 0.5 * (near + far), e = (far - near) / (far + near);
                Kepler.ToState(G * star.Mass, a, e, flat ? 0 : 0.02 + 0.3 * random.NextDouble(), 2 * Math.PI * random.NextDouble(),
                    2 * Math.PI * random.NextDouble(), 2 * Math.PI * random.NextDouble(), out var r, out var v);
                if (flat) { r.Z = 0; v.Z = 0; }
                AddParticle(star, star.Position + r, star.Velocity + v, ParticleComet, totalMass / count);
            }
        }

        private readonly List<(int Index, CelestialBody Target, double Speed)> _cometHits = new();

        // A comet meets a planet once in many millions of orbits: the chance is Opik's, for a planet on a
        // round orbit and a comet whose nodes and perihelion drift. The impact itself is a real one.
        private void HitByComets(double span)
        {
            var star = Central;
            if (star == null) return;
            _cometHits.Clear();
            double mu = G * star.Mass;
            for (int i = 0; i < ParticleCount; i++)
            {
                if (_group[i] != ParticleComet || _pm[i] <= 0 || _host[i] != star) continue;
                Kepler.ToShape(mu, _pr[i], _pv[i], out double a, out double e);
                if (a <= 0 || e >= 1) continue;
                var normal = Vector3D.Cross(_pr[i], _pv[i]).Normalized;
                double period = 2 * Math.PI * Math.Sqrt(a * a * a / mu);
                foreach (var b in _bodies)
                {
                    // Too large a comet for the body would be a collision of two worlds.
                    if (b == star || b.Primary != null || !Gathers(b) || b.Radius < SmallBody || _pm[i] >= GiantImpactMassRatio * b.Mass) continue;
                    var r = b.Position - star.Position;
                    var v = b.Velocity - star.Velocity;
                    Kepler.ToShape(mu, r, v, out double size, out double round);
                    if (size <= a * (1 - e) || size >= a * (1 + e) || round >= 1) continue;
                    double cosine = Vector3D.Dot(normal, Vector3D.Cross(r, v).Normalized);
                    double sine = Math.Max(0.02, Math.Sqrt(Math.Max(0, 1 - cosine * cosine)));
                    double k = a / size * (1 - e * e), orbital = mu / size;
                    double u2 = Math.Max(0.01, 3 - size / a - 2 * Math.Sqrt(k) * cosine);
                    double radial = Math.Sqrt(Math.Max(0.01 * u2, 2 - size / a - k));
                    double escape2 = 2 * G * b.Mass / b.Radius;
                    double reach = b.Radius / size;
                    double each = reach * reach * (1 + escape2 / (u2 * orbital)) * Math.Sqrt(u2) / (Math.PI * sine * radial);
                    _accretionDraws++;
                    if (_accretionRandom.NextDouble() > 1 - Math.Exp(-each * span / period)) continue;
                    _cometHits.Add((i, b, Math.Sqrt(u2 * orbital + escape2)));
                    break;
                }
            }
            if (_cometHits.Count == 0) return;
            foreach (var (index, target, speed) in _cometHits) Strike(index, target, speed, star);
            CompactParticles();
        }

        private void Strike(int index, CelestialBody target, double speed, CelestialBody star)
        {
            bool flat = _pr[index].Z == 0 && _pv[index].Z == 0 && target.Position.Z == star.Position.Z;
            double Next() { _accretionDraws++; return _accretionRandom.NextDouble(); }
            Vector3D Any()
            {
                double around = 2 * Math.PI * Next(), z = flat ? 0 : 2 * Next() - 1, flatness = Math.Sqrt(1 - z * z);
                return new Vector3D(flatness * Math.Cos(around), flatness * Math.Sin(around), z);
            }
            var place = Any();
            // Steepness of the fall: 45 degrees is the most likely, grazing and vertical are rare.
            double steep = Math.Asin(Math.Sqrt(Next()));
            var side = Vector3D.Cross(place, flat ? new Vector3D(0, 0, 1) : Any());
            side = side.Magnitude > 1e-6 ? side.Normalized : Vector3D.Cross(place, new Vector3D(0.6, 0.8, 0)).Normalized;
            double mass = _pm[index];
            var mix = _mix[index];
            var comet = new CelestialBody
            {
                Id = "comet", Name = "Comet", NameIt = "Cometa", Kind = BodyKind.Comet, Mass = mass, Composition = mix, SpinPeriod = 0,
                Radius = Math.Pow(3 * mass / (4 * Math.PI * SolidDensity(mix, mass)), 1.0 / 3.0), SurfaceTemperature = 200,
            };
            comet.Position = target.Position + place * (target.Radius + comet.Radius);
            comet.Velocity = target.Velocity - (place * Math.Sin(steep) + side * Math.Cos(steep)) * speed;
            // It has been turned to the meeting point: the difference in momentum is the star's.
            RehostParticles(star, star, true);
            star.Velocity += (_last[index] - comet.Velocity) * (mass / star.Mass);
            RehostParticles(star, star, false);
            _pm[index] = -1;
            Add(comet, false);
            Collide(target, comet);
        }
    }
}
