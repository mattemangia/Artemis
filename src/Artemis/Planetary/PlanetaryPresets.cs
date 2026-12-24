using System;
using Artemis.Core;

namespace Artemis.Planetary
{
    /// <summary>Ready made scenes. Planet elements are the JPL approximate J2000 values.</summary>
    public static class PlanetaryPresets
    {
        private const double Deg = Math.PI / 180;

        private static CelestialBody Body(string name, string it, BodyKind kind, double mass, double radiusKm, double spinHours,
            double temperature, uint color, uint color2)
        {
            return new CelestialBody
            {
                Id = name.ToLowerInvariant(), Name = name, NameIt = it, Kind = kind, Mass = mass, Radius = radiusKm * 1000,
                SpinPeriod = spinHours * 3600, SurfaceTemperature = temperature, Color = color, Color2 = color2,
            };
        }

        /// <summary>The Sun.</summary>
        public static CelestialBody Sun()
        {
            var s = Body("Sun", "Sole", BodyKind.Star, Stars.SolarMass, 695700, 609, 5772, 0xFFFFF1D0, 0xFFFFC860);
            s.Stage = StellarStage.MainSequence; s.Luminosity = Stars.SolarLuminosity; s.Age = 4.6e9; s.CoreTemperature = 1.57e7;
            return s;
        }

        // North pole from its right ascension and declination (J2000, degrees) to the ecliptic frame.
        private static Vector3D Pole(double rightAscension, double declination)
        {
            const double e = 23.4393 * Deg;
            double x = Math.Cos(declination * Deg) * Math.Cos(rightAscension * Deg);
            double y = Math.Cos(declination * Deg) * Math.Sin(rightAscension * Deg), z = Math.Sin(declination * Deg);
            return new Vector3D(x, y * Math.Cos(e) + z * Math.Sin(e), z * Math.Cos(e) - y * Math.Sin(e)).Normalized;
        }

        /// <summary>A planet of the solar system by English name (Mercury .. Neptune, Pluto, Ceres).</summary>
        public static CelestialBody Planet(string name)
        {
            CelestialBody b;
            Vector3D pole;
            switch (name)
            {
                case "Mercury": b = Body(name, "Mercurio", BodyKind.Rocky, 3.3011e23, 2439.7, 1407.6, 440, 0xFF9C9288, 0xFF6F665E); pole = Pole(281.01, 61.41); b.Albedo = 0.09; b.Composition = new Composition(0.68, 0.32, 0, 0); b.CoreTemperature = 2000; break;
                case "Venus": b = Body(name, "Venere", BodyKind.Rocky, 4.8675e24, 6051.8, -5832.5, 737, 0xFFE6C27A, 0xFFC79A55); pole = Pole(272.76, 67.16); b.Albedo = 0.76; b.Greenhouse = 114; b.AtmosphereColor = 0x80F0D890; b.Composition = new Composition(0.31, 0.6899, 0, 0.0001); b.CoreTemperature = 5200; break;
                case "Earth": b = Body(name, "Terra", BodyKind.Rocky, 5.9722e24, 6371, 23.9345, 288, 0xFF2F6FCB, 0xFF4C8A4A); pole = Pole(0, 90); b.Albedo = 0.3; b.Greenhouse = 0.63; b.AtmosphereColor = 0x6060A0FF; b.Composition = new Composition(0.32, 0.6797, 0.00023, 0.000001); b.CoreTemperature = 5700; b.MagneticField = 5e-5; break;
                case "Mars": b = Body(name, "Marte", BodyKind.Rocky, 6.4171e23, 3389.5, 24.6229, 210, 0xFFC1582F, 0xFF8A3B22); pole = Pole(317.68, 52.89); b.Albedo = 0.25; b.Greenhouse = 0.02; b.AtmosphereColor = 0x30E0A080; b.Composition = new Composition(0.24, 0.759, 0.001, 4e-8); b.CoreTemperature = 2200; break;
                case "Jupiter": b = Body(name, "Giove", BodyKind.GasGiant, 1.89813e27, 69911, 9.925, 134, 0xFFD8B58A, 0xFFA87850); pole = Pole(268.06, 64.5); b.Albedo = 0.5; b.Greenhouse = 0.9; b.CoreTemperature = 24000; b.MagneticField = 4.2e-4; break;
                case "Saturn": b = Body(name, "Saturno", BodyKind.GasGiant, 5.6834e26, 58232, 10.656, 105, 0xFFE3CC96, 0xFFC2A468); pole = Pole(40.59, 83.54); b.Albedo = 0.34; b.Greenhouse = 1.4; b.RingRadius = 1.4e8; b.CoreTemperature = 11000; break;
                case "Uranus": b = Body(name, "Urano", BodyKind.IceGiant, 8.681e25, 25362, -17.24, 76, 0xFF9FD8DC, 0xFF7FB8C8); pole = Pole(257.31, -15.18); b.Albedo = 0.3; b.Greenhouse = 0.3; b.CoreTemperature = 5000; break;
                case "Neptune": b = Body(name, "Nettuno", BodyKind.IceGiant, 1.02413e26, 24622, 16.11, 72, 0xFF4A74E0, 0xFF3350B0); pole = Pole(299.36, 43.46); b.Albedo = 0.29; b.Greenhouse = 1.5; b.CoreTemperature = 5400; break;
                case "Pluto": b = Body(name, "Plutone", BodyKind.Dwarf, 1.303e22, 1188.3, 153.3, 44, 0xFFD9C3A5, 0xFF8F6F52); pole = Pole(132.99, -6.16); b.Albedo = 0.5; break;
                case "Ceres": b = Body(name, "Cerere", BodyKind.Dwarf, 9.38e20, 469.7, 9.07, 170, 0xFF8D8A85, 0xFF6C6964); pole = Pole(291.42, 66.76); b.Albedo = 0.09; break;
                default: throw new ArgumentException("Unknown body " + name, nameof(name));
            }
            b.SpinAxis = pole;
            return b;
        }

        // a (AU), e, i, mean longitude, longitude of perihelion, ascending node (degrees).
        private static readonly (string Name, double A, double E, double I, double L, double Peri, double Node)[] Elements =
        {
            ("Mercury", 0.38709927, 0.20563593, 7.00497902, 252.25032350, 77.45779628, 48.33076593),
            ("Venus", 0.72333566, 0.00677672, 3.39467605, 181.97909950, 131.60246718, 76.67984255),
            ("Earth", 1.00000261, 0.01671123, -0.00001531, 100.46457166, 102.93768193, 0),
            ("Mars", 1.52371034, 0.09339410, 1.84969142, -4.55343205, -23.94362959, 49.55953891),
            ("Jupiter", 5.20288700, 0.04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909),
            ("Saturn", 9.53667594, 0.05386179, 2.48599187, 49.95424423, 92.59887831, 113.66242448),
            ("Uranus", 19.18916464, 0.04725744, 0.77263783, 313.23810451, 170.95427630, 74.01692503),
            ("Neptune", 30.06992276, 0.00859048, 1.77004347, -55.12002969, 44.96476227, 131.78422574),
            ("Pluto", 39.48211675, 0.24882730, 17.14001206, 238.92903833, 224.06891629, 110.30393684),
            ("Ceres", 2.7675, 0.0758, 10.593, 153.9, 153.9 - 9.0, 80.31),
        };

        /// <summary>Places a body on an orbit around a primary (angles in degrees, ecliptic frame).</summary>
        public static void SetOrbit(CelestialBody body, CelestialBody primary, double a, double e, double inclination,
            double node, double argPeri, double meanAnomaly, bool flat = false)
        {
            if (flat) { inclination = inclination > 90 ? 180 : 0; }
            Kepler.ToState(Kepler.G * (primary.Mass + body.Mass), a, e, inclination * Deg, node * Deg, argPeri * Deg,
                meanAnomaly * Deg, out var r, out var v);
            if (flat) { r.Z = 0; v.Z = 0; }
            body.Position = primary.Position + r;
            body.Velocity = primary.Velocity + v;
        }

        /// <summary>The solar system at J2000.</summary>
        public static PlanetarySystem SolarSystem(bool moons = true, int asteroids = 0, int kuiper = 0, bool flat = false, int seed = 1)
        {
            var sys = new PlanetarySystem { ImpactDimensions = flat ? 2 : 3 };
            var sun = sys.Add(Sun());
            foreach (var el in Elements)
            {
                var p = Planet(el.Name);
                // Elements give the Earth-Moon barycentre; the offset is applied with the Moon.
                SetOrbit(p, sun, el.A * Kepler.AU, el.E, el.I, el.Node, el.Peri - el.Node, el.L - el.Peri, flat);
                sys.Add(p, false);
            }
            if (moons) AddMoons(sys, flat);
            var rnd = new Random(seed);
            AddBelt(sys, sun, asteroids, 2.1, 3.3, 0.12, PlanetarySystem.ParticleBelt, 2.4e21, rnd, flat);
            AddBelt(sys, sun, kuiper, 39, 48, 0.1, PlanetarySystem.ParticleKuiper, 1.2e23, rnd, flat);
            sys.ZeroMomentum();
            return sys;
        }

        private static void AddBelt(PlanetarySystem sys, CelestialBody sun, int count, double inner, double outer, double spread,
            byte group, double totalMass, Random rnd, bool flat)
        {
            for (int i = 0; i < count; i++)
            {
                double a = (inner + (outer - inner) * rnd.NextDouble()) * Kepler.AU;
                double inc = flat ? 0 : spread * (rnd.NextDouble() + rnd.NextDouble() - 1);
                Kepler.ToState(Kepler.G * sun.Mass, a, 0.12 * rnd.NextDouble(), inc, rnd.NextDouble() * 2 * Math.PI,
                    rnd.NextDouble() * 2 * Math.PI, rnd.NextDouble() * 2 * Math.PI, out var r, out var v);
                if (flat) { r.Z = 0; v.Z = 0; }
                sys.AddParticle(sun, sun.Position + r, sun.Velocity + v, group, totalMass / count);
            }
        }

        private static void Moon(PlanetarySystem sys, string planet, CelestialBody moon, double aKm, double e, double inclination,
            double node, double argPeri, double anomaly, bool equatorial, bool flat)
        {
            var p = sys.Find(planet)!;
            if (flat) { inclination = inclination > 90 ? 180 : 0; equatorial = false; }
            Kepler.ToState(Kepler.G * (p.Mass + moon.Mass), aKm * 1000, e, inclination * Deg, node * Deg, argPeri * Deg,
                anomaly * Deg, out var r, out var v);
            if (equatorial) { r = Tilt(r, p.SpinAxis); v = Tilt(v, p.SpinAxis); }
            if (flat) { r.Z = 0; v.Z = 0; }
            moon.Position = p.Position + r;
            moon.Velocity = p.Velocity + v;
            moon.SpinPeriod = 2 * Math.PI * Math.Sqrt(Math.Pow(aKm * 1000, 3) / (Kepler.G * (p.Mass + moon.Mass)));
            moon.Primary = p;
            sys.Add(moon, false);
        }

        // Rotates the reference plane onto the planet's equator.
        private static Vector3D Tilt(Vector3D v, Vector3D axis)
        {
            var z = new Vector3D(0, 0, 1);
            var k = Vector3D.Cross(z, axis.Normalized);
            double s = k.Magnitude, c = Vector3D.Dot(z, axis.Normalized);
            if (s < 1e-9) return v;
            k /= s;
            return v * c + Vector3D.Cross(k, v) * s + k * (Vector3D.Dot(k, v) * (1 - c));
        }

        private static void AddMoons(PlanetarySystem sys, bool flat)
        {
            CelestialBody M(string n, string it, double mass, double radius, double t, uint color)
            {
                var b = Body(n, it, BodyKind.Moon, mass, radius, 24, t, color, 0xFF5E5850);
                b.Albedo = 0.3;
                b.CoreTemperature = 1500;
                return b;
            }
            var earth = sys.Find("earth")!;
            var oldEarth = (earth.Position, earth.Velocity);
            var luna = M("Moon", "Luna", 7.342e22, 1737.4, 220, 0xFFB8B4AE);
            luna.Albedo = 0.12;
            Moon(sys, "earth", luna, 383397, 0.0549, 5.145, 125.08, 318.15, 135.27, false, flat);
            // Shift the pair so that their barycentre is on the tabulated orbit.
            double f = luna.Mass / (earth.Mass + luna.Mass);
            var dr = (luna.Position - oldEarth.Position) * f;
            var dv = (luna.Velocity - oldEarth.Velocity) * f;
            earth.Position -= dr; luna.Position -= dr; earth.Velocity -= dv; luna.Velocity -= dv;

            Moon(sys, "mars", M("Phobos", "Fobos", 1.066e16, 11.27, 233, 0xFF8A7B6C), 9376, 0.0151, 1.08, 0, 0, 10, true, flat);
            Moon(sys, "mars", M("Deimos", "Deimos", 1.476e15, 6.2, 233, 0xFF9A8B7C), 23463, 0.0003, 1.79, 0, 0, 200, true, flat);
            var io = M("Io", "Io", 8.932e22, 1821.6, 110, 0xFFE8D060); io.CoreTemperature = 2200;
            Moon(sys, "jupiter", io, 421700, 0.0041, 0.05, 0, 84, 342, true, flat);
            var europa = M("Europa", "Europa", 4.8e22, 1560.8, 102, 0xFFD8D0C0); europa.Composition = new Composition(0.12, 0.8, 0.08, 0); europa.Albedo = 0.67;
            Moon(sys, "jupiter", europa, 671100, 0.009, 0.47, 0, 89, 171, true, flat);
            var ganymede = M("Ganymede", "Ganimede", 1.4819e23, 2634.1, 110, 0xFFA8A098); ganymede.Composition = new Composition(0.08, 0.47, 0.45, 0);
            Moon(sys, "jupiter", ganymede, 1070400, 0.0013, 0.2, 0, 192, 317, true, flat);
            var callisto = M("Callisto", "Callisto", 1.0759e23, 2410.3, 134, 0xFF7A7068); callisto.Composition = new Composition(0, 0.55, 0.45, 0);
            Moon(sys, "jupiter", callisto, 1882700, 0.0074, 0.19, 0, 52, 181, true, flat);
            var enceladus = M("Enceladus", "Encelado", 1.08e20, 252.1, 75, 0xFFF4F6F8); enceladus.Composition = new Composition(0, 0.4, 0.6, 0); enceladus.Albedo = 0.9;
            Moon(sys, "saturn", enceladus, 238040, 0.0047, 0.02, 0, 0, 200, true, flat);
            Moon(sys, "saturn", M("Rhea", "Rea", 2.307e21, 763.8, 76, 0xFFC8C4BC), 527070, 0.0013, 0.35, 0, 0, 80, true, flat);
            var titan = M("Titan", "Titano", 1.3452e23, 2574.7, 94, 0xFFD89A40); titan.Composition = new Composition(0, 0.55, 0.449, 0.001); titan.AtmosphereColor = 0x90D09030;
            Moon(sys, "saturn", titan, 1221870, 0.0288, 0.35, 0, 180, 163, true, flat);
            var triton = M("Triton", "Tritone", 2.14e22, 1353.4, 38, 0xFFD0C0C0); triton.Composition = new Composition(0.1, 0.55, 0.35, 0);
            Moon(sys, "neptune", triton, 354759, 0.000016, 157, 177, 0, 264, true, flat);
            var charon = M("Charon", "Caronte", 1.586e21, 606, 53, 0xFF9A948E); charon.Composition = new Composition(0, 0.55, 0.45, 0);
            Moon(sys, "pluto", charon, 19591, 0.0002, 0.08, 0, 0, 100, true, flat);
        }

        /// <summary>Earth and Moon alone.</summary>
        public static PlanetarySystem EarthMoon(bool flat = false)
        {
            var sys = new PlanetarySystem { ImpactDimensions = flat ? 2 : 3, TrailInterval = 0.5 * Kepler.Day, MaxStep = 3600 };
            var earth = sys.Add(Planet("Earth"));
            var moon = Body("Moon", "Luna", BodyKind.Moon, 7.342e22, 1737.4, 655.7, 220, 0xFFB8B4AE, 0xFF5E5850);
            SetOrbit(moon, earth, 383397e3, 0.0549, 5.145, 125.08, 318.15, 135.27, flat);
            moon.Primary = earth;
            sys.Add(moon, false);
            sys.ZeroMomentum();
            return sys;
        }

        /// <summary>A proto-Earth and a Mars sized impactor (Theia) at a multiple of the escape speed.</summary>
        public static (CelestialBody Target, CelestialBody Impactor) Theia(double speedFactor = 1.05, double angleDegrees = 45)
        {
            var earth = Body("Proto-Earth", "Proto-Terra", BodyKind.Rocky, 5.35e24, 6150, 30, 1800, 0xFF8C6A55, 0xFF5E4638);
            earth.CoreTemperature = 6000;
            var theia = Body("Theia", "Theia", BodyKind.Rocky, 6.4e23, 3390, 40, 1600, 0xFF9C8070, 0xFF6E5648);
            theia.CoreTemperature = 3500;
            Aim(earth, theia, speedFactor, angleDegrees);
            return (earth, theia);
        }

        /// <summary>
        /// Places two bodies about to touch: speed at contact as a multiple of the mutual escape speed,
        /// angle from head on (0) to grazing (90).
        /// </summary>
        public static void Aim(CelestialBody target, CelestialBody impactor, double speedFactor, double angleDegrees)
        {
            double radii = target.Radius + impactor.Radius;
            double speed = speedFactor * Math.Sqrt(2 * Kepler.G * (target.Mass + impactor.Mass) / radii);
            double a = angleDegrees * Deg;
            var r = new Vector3D(Math.Cos(a), Math.Sin(a), 0) * radii;
            var v = new Vector3D(-speed, 0, 0);
            double m = target.Mass + impactor.Mass;
            target.Position = -r * (impactor.Mass / m); target.Velocity = -v * (impactor.Mass / m);
            impactor.Position = r * (target.Mass / m); impactor.Velocity = v * (target.Mass / m);
        }

        /// <summary>Theia about to hit the young Earth inside a running system.</summary>
        public static PlanetarySystem TheiaImpact(bool flat = false, int particles = 8000)
        {
            var sys = new PlanetarySystem { ImpactDimensions = flat ? 2 : 3, ImpactParticles = particles, MaxStep = 600, TrailInterval = 3600 };
            var (earth, theia) = Theia();
            var r = theia.Position - earth.Position;
            var v = theia.Velocity - earth.Velocity;
            // One hour before contact.
            Kepler.Propagate(Kepler.G * (earth.Mass + theia.Mass), ref r, ref v, -3600);
            double m = earth.Mass + theia.Mass;
            earth.Position = -r * (theia.Mass / m); earth.Velocity = -v * (theia.Mass / m);
            theia.Position = r * (earth.Mass / m); theia.Velocity = v * (earth.Mass / m);
            sys.Add(earth, false);
            sys.Add(theia, false);
            return sys;
        }

        /// <summary>Two stars orbiting their barycentre, with a circumbinary planet.</summary>
        public static PlanetarySystem BinaryStar(bool flat = false)
        {
            var sys = new PlanetarySystem { ImpactDimensions = flat ? 2 : 3 };
            var a = Stars.Create(1.1 * Stars.SolarMass, name: "Alpha", nameIt: "Alfa");
            var b = Stars.Create(0.7 * Stars.SolarMass, name: "Beta", nameIt: "Beta");
            double d = 0.3 * Kepler.AU, m = a.Mass + b.Mass;
            double v = Math.Sqrt(Kepler.G * m / d);
            a.Position = new Vector3D(-d * b.Mass / m, 0, 0); a.Velocity = new Vector3D(0, -v * b.Mass / m, 0);
            b.Position = new Vector3D(d * a.Mass / m, 0, 0); b.Velocity = new Vector3D(0, v * a.Mass / m, 0);
            sys.Add(a, false);
            sys.Add(b, false);
            var planet = Planet("Earth");
            planet.Position = new Vector3D(1.4 * Kepler.AU, 0, 0);
            planet.Velocity = new Vector3D(0, Math.Sqrt(Kepler.G * m / (1.4 * Kepler.AU)), 0);
            sys.Add(planet, false);
            sys.ZeroMomentum();
            return sys;
        }

        /// <summary>Mars and a large asteroid on a collision course.</summary>
        public static PlanetarySystem MarsVsAsteroid(bool flat = false, double asteroidRadius = 120e3)
        {
            var sys = new PlanetarySystem { ImpactDimensions = flat ? 2 : 3, MaxStep = 600, TrailInterval = 900 };
            var mars = sys.Add(Planet("Mars"));
            var rock = Body("Asteroid", "Asteroide", BodyKind.Asteroid, 2700 * 4.0 / 3 * Math.PI * Math.Pow(asteroidRadius, 3),
                asteroidRadius / 1000, 7, 180, 0xFF807568, 0xFF5A5048);
            rock.Position = new Vector3D(6e7, 9e6, 0);
            rock.Velocity = new Vector3D(-9000, 0, 0);
            sys.Add(rock, false);
            return sys;
        }

        /// <summary>Saturn with rings and its main moons.</summary>
        public static PlanetarySystem SaturnRings(int particles = 20000, bool flat = false, int seed = 3)
        {
            var sys = new PlanetarySystem { ImpactDimensions = flat ? 2 : 3, MaxStep = 1800, TrailInterval = 3600, ParticleStep = 600 };
            var saturn = Planet("Saturn");
            if (flat) saturn.Obliquity = 0;
            sys.Add(saturn);
            Moon(sys, "saturn", Body("Enceladus", "Encelado", BodyKind.Moon, 1.08e20, 252.1, 33, 75, 0xFFF4F6F8, 0xFFC0C8D0), 238040, 0.0047, 0, 0, 0, 200, !flat, flat);
            Moon(sys, "saturn", Body("Titan", "Titano", BodyKind.Moon, 1.3452e23, 2574.7, 382, 94, 0xFFD89A40, 0xFF906020), 1221870, 0.0288, 0.3, 0, 180, 163, !flat, flat);
            var rnd = new Random(seed);
            for (int i = 0; i < particles; i++)
            {
                double a = 7.45e7 + (1.367e8 - 7.45e7) * rnd.NextDouble();
                if (a > 1.175e8 && a < 1.222e8) a -= 1.0e7; // Cassini division
                Kepler.ToState(Kepler.G * saturn.Mass, a, 0, 0, 0, 0, rnd.NextDouble() * 2 * Math.PI, out var r, out var v);
                if (!flat) { r = Tilt(r, saturn.SpinAxis); v = Tilt(v, saturn.SpinAxis); }
                sys.AddParticle(saturn, saturn.Position + r, saturn.Velocity + v, PlanetarySystem.ParticleRing, 1.5e19 / particles);
            }
            return sys;
        }

        /// <summary>A rack of small planets and a fast cue planet, in a plane.</summary>
        public static PlanetarySystem PlanetaryBilliards()
        {
            var sys = new PlanetarySystem { ImpactDimensions = 2, ImpactParticles = 2500, MaxStep = 600, TrailInterval = 600 };
            double radius = 2.0e6, gap = 2.6 * radius;
            uint[] colors = { 0xFFD04030, 0xFF3070D0, 0xFFE0B030, 0xFF40A060, 0xFF9050B0, 0xFFE07030 };
            int k = 0;
            for (int row = 0; row < 3; row++)
                for (int i = 0; i <= row; i++, k++)
                {
                    var b = Body("Ball " + (k + 1), "Palla " + (k + 1), BodyKind.Rocky, 1.8e23, radius / 1000, 24, 300, colors[k], 0xFF404040);
                    b.Position = new Vector3D(row * gap * 2, (i - row * 0.5) * gap * 1.6, 0);
                    sys.Add(b, false);
                }
            var cue = Body("Cue", "Battente", BodyKind.Rocky, 3.6e23, radius * 1.2 / 1000, 24, 300, 0xFFF0F0F0, 0xFFC0C0C0);
            cue.Position = new Vector3D(-2.5e7, 1e5, 0);
            cue.Velocity = new Vector3D(6000, 0, 0);
            sys.Add(cue, false);
            return sys;
        }
    }
}
