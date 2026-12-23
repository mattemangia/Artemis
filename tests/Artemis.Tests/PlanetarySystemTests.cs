using System;
using System.Linq;
using Artemis.Core;
using Artemis.Planetary;

namespace Artemis.Tests
{
    public class PlanetarySystemTests
    {
        [Fact]
        public void EjectaLeavesAsACurtainAndKeepsMassAndMomentum()
        {
            var sys = new PlanetarySystem { MaxStep = 1 };
            var earth = sys.Add(PlanetaryPresets.Planet("Earth"), false);
            earth.Position = earth.Velocity = Vector3D.Zero;
            var rock = new CelestialBody { Id = "rock", Name = "rock", Kind = BodyKind.Asteroid, Radius = 5000, Mass = 1.4e15 };
            rock.Position = new Vector3D(earth.Radius + 40e3, 0, 0);
            rock.Velocity = new Vector3D(-20e3, 0, 0);
            sys.Add(rock, false);
            double mass = earth.Mass + rock.Mass, push = rock.Mass * 20e3;
            for (int i = 0; i < 20 && sys.ParticleCount == 0; i++) sys.Advance(0.5);
            Assert.True(sys.ParticleCount > 500);

            double slow = 0, slowRadius = 0, fastRadius = 0, thrown = 0, momentum = 0;
            int fast = 0;
            for (int i = 0; i < sys.ParticleCount; i++)
            {
                sys.GetParticle(i, out var x, out var v);
                double m = sys.ParticleMass[i];
                thrown += m;
                momentum += m * v.X;
                double off = Math.Sqrt(x.Y * x.Y + x.Z * x.Z), speed = (v - earth.Velocity).Magnitude;
                Assert.InRange(speed, 0, 0.6 * 20.1e3 * 1.2);
                if (speed < 1600) { slow++; slowRadius += off; }
                else if (speed > 6000) { fast++; fastRadius += off; }
            }
            // Most of the material is slow and comes from near the rim, a little is fast and comes from the centre.
            Assert.True(slow > 4 * fast && fast > 0, $"{slow} slow, {fast} fast");
            Assert.Equal(mass, earth.Mass + thrown, mass * 1e-12);
            Assert.InRange(momentum + earth.Mass * earth.Velocity.X, -push * 1.25, -push * 0.75);
        }

        [Fact]
        public void KeplerPropagationClosesAnEllipseAndReverses()
        {
            double mu = Kepler.G * Stars.SolarMass;
            Kepler.ToState(mu, Kepler.AU, 0.6, 0.3, 1, 2, 0.5, out var r, out var v);
            var r0 = r; var v0 = v;
            double period = 2 * Math.PI * Math.Sqrt(Math.Pow(Kepler.AU, 3) / mu);
            Kepler.Propagate(mu, ref r, ref v, period * 3);
            Assert.True((r - r0).Magnitude < 1e-6 * Kepler.AU);
            v *= 2; // hyperbolic
            var r1 = r; var v1 = v;
            Kepler.Propagate(mu, ref r, ref v, 3e7);
            Kepler.Propagate(mu, ref r, ref v, -3e7);
            Assert.True((r - r1).Magnitude < 1e-6 * Kepler.AU && (v - v1).Magnitude < 1e-3);
        }

        [Fact]
        public void SolarSystemKeepsYearMonthAndMoons()
        {
            var sys = PlanetaryPresets.SolarSystem(moons: true, asteroids: 200, kuiper: 100);
            var sun = sys.Find("sun")!;
            var earth = sys.Find("earth")!;
            var moon = sys.Find("moon")!;
            var moons = sys.Bodies.Where(b => b.Primary != null).ToList();
            Assert.Equal(12, moons.Count);
            var hosts = moons.ToDictionary(m => m, m => m.Primary!);
            double mass = sys.TotalMass();

            double earthAngle = 0, moonAngle = 0;
            var e = earth.Position - sun.Position;
            var l = moon.Position - earth.Position;
            const double step = Kepler.Day;
            for (int day = 0; day < 365; day++)
            {
                Assert.Equal(step, sys.Advance(step), 3);
                var e2 = earth.Position - sun.Position;
                var l2 = moon.Position - earth.Position;
                earthAngle += Math.Atan2(Vector3D.Cross(e, e2).Z, Vector3D.Dot(e, e2));
                moonAngle += Math.Atan2(Vector3D.Cross(l, l2).Z, Vector3D.Dot(l, l2));
                e = e2; l = l2;
            }
            Assert.InRange(365.0 * 2 * Math.PI / earthAngle, 363.5, 367.0);
            Assert.InRange(365.0 * 2 * Math.PI / moonAngle, 27.0, 27.65);
            foreach (var m in moons)
            {
                Assert.Same(hosts[m], m.Primary);
                Assert.True((m.Position - m.Primary!.Position).Magnitude < 0.6 * sys.HillRadius(m.Primary));
            }
            Assert.InRange(sys.TotalMass() / mass, 1 - 1e-9, 1 + 1e-9);
            Assert.InRange((earth.Position - sun.Position).Magnitude / Kepler.AU, 0.975, 1.025);
            Assert.InRange(earth.SurfaceTemperature, 275, 300);
            Assert.InRange(sys.Find("venus")!.SurfaceTemperature, 650, 800);
            Assert.True(sys.Find("io")!.TidalHeating > 2e13);
            Assert.True(sys.Find("mars")!.State.Frozen > 0.9f);
        }

        [Fact]
        public void AsteroidImpactLeavesSaneCraterAndConservesMassAndMomentum()
        {
            var earth = PlanetaryPresets.Planet("Earth");
            var rock = new CelestialBody
            {
                Kind = BodyKind.Asteroid, Radius = 5000, Mass = 2700 * 4.0 / 3 * Math.PI * 125e9,
                Position = new Vector3D(1.2e7, 0, 0), Velocity = new Vector3D(-20000, 0, 0),
            };
            var sys = new PlanetarySystem { MaxStep = 60 };
            sys.Add(earth);
            sys.Add(rock, false);
            double mass = sys.TotalMass();
            var p = sys.TotalMomentum();

            sys.Advance(600);

            var ev = sys.DrainEvents().Single(x => x.Kind == PlanetaryEventKind.Crater);
            Assert.Single(sys.Bodies);
            // Chicxulub class: a rim of 100-220 km.
            Assert.InRange(ev.Crater!.Diameter, 1.0e5, 2.2e5);
            Assert.Single(earth.Craters);
            Assert.True(sys.ParticleCount > 0);
            Assert.InRange(sys.TotalMass() / mass, 1 - 1e-12, 1 + 1e-12);
            Assert.True((sys.TotalMomentum() - p).Magnitude < 0.02 * p.Magnitude);
            sys.Advance(30 * Kepler.Day);
            Assert.InRange(sys.TotalMass() / mass, 1 - 1e-12, 1 + 1e-12);
        }

        [Fact]
        public void CollisionRunsAsParticlesInPlaceAndSettlesWithoutLosingMass()
        {
            var sys = new PlanetarySystem { BlockingPreparation = true, ImpactParticles = 700, ImpactDimensions = 2, MaxStep = 600, ClusterSubSteps = 100 };
            var sun = sys.Add(PlanetaryPresets.Sun(), false);
            var (earth, theia) = PlanetaryPresets.Theia(1.05, 30);
            var at = new Vector3D(Kepler.AU, 0, 0);
            var v = new Vector3D(0, Math.Sqrt(Kepler.G * sun.Mass / Kepler.AU), 0);
            earth.Position += at; theia.Position += at; earth.Velocity += v; theia.Velocity += v;
            sys.Add(earth, false);
            sys.Add(theia, false);
            double mass = sys.TotalMass();
            var momentum = sys.TotalMomentum();

            sys.Advance(60, 10000);
            var cluster = Assert.Single(sys.Clusters);
            Assert.Equal(2, sys.Bodies.Count);
            Assert.True(cluster.Proxy.IsCluster);
            var saved = sys.Save();
            cluster.MinimumAge = 2 * 3600;
            cluster.MaximumAge = 4 * 3600;
            for (int i = 0; i < 100 && sys.Clusters.Count > 0; i++) sys.Advance(600, 10000);

            Assert.Empty(sys.Clusters);
            var events = sys.DrainEvents();
            Assert.Contains(events, x => x.Kind == PlanetaryEventKind.GiantImpact);
            Assert.Contains(events, x => x.Kind == PlanetaryEventKind.ClusterSettled);
            var merged = sys.Find("proto-earth")!;
            Assert.False(merged.IsCluster);
            Assert.InRange(merged.Mass / 6e24, 0.85, 1.0);
            Assert.InRange(sys.TotalMass() / mass, 1 - 1e-6, 1 + 1e-6);
            Assert.True((sys.TotalMomentum() - momentum).Magnitude < 3e-3 * momentum.Magnitude, "drift " + (sys.TotalMomentum() - momentum).Magnitude / momentum.Magnitude);
            Assert.InRange((merged.Position - sun.Position).Magnitude / Kepler.AU, 0.98, 1.02);
            Assert.True(merged.SurfaceTemperature > 2000);
            Assert.True(merged.State.Molten > 0.5f);

            sys.Restore(saved);
            Assert.Single(sys.Clusters);
            Assert.InRange(sys.TotalMass() / mass, 1 - 1e-6, 1 + 1e-6);
        }

        [Fact]
        public void BodyInsideRocheLimitIsTornApart()
        {
            var sys = new PlanetarySystem { BlockingPreparation = true, ImpactParticles = 500, MaxStep = 300, ClusterSubSteps = 50 };
            var saturn = sys.Add(PlanetaryPresets.Planet("Saturn"), false);
            var moon = new CelestialBody { Name = "Icy", Kind = BodyKind.Moon, Mass = 4e20, Radius = 4.5e5, Composition = new Composition(0, 0.2, 0.8, 0) };
            double d = 8e7;
            moon.Position = new Vector3D(d, 0, 0);
            moon.Velocity = new Vector3D(0, Math.Sqrt(Kepler.G * saturn.Mass / d), 0);
            sys.Add(moon);
            double mass = sys.TotalMass();

            sys.Advance(1800, 5000);

            Assert.Contains(sys.DrainEvents(), x => x.Kind == PlanetaryEventKind.RocheDisruption);
            var cluster = Assert.Single(sys.Clusters);
            sys.Advance(2 * 3600, 5000);
            var x = cluster.Simulation.X.ToArray();
            var y = cluster.Simulation.Y.ToArray();
            double extent = x.Zip(y, (a, b) => Math.Sqrt(a * a + b * b)).Max();
            Assert.True(extent > 2 * moon.Radius, "extent " + extent);
            sys.Collapse(cluster);
            Assert.InRange(sys.TotalMass() / mass, 1 - 1e-6, 1 + 1e-6);
        }

        [Fact]
        public void EditingKeepsBodiesConsistentAndHeatChangesState()
        {
            var earth = PlanetaryPresets.Planet("Earth");
            double density = earth.Density;
            earth.SetMass(8 * earth.Mass);
            Assert.InRange(earth.Density / density, 0.999, 1.001);
            Assert.InRange(earth.Radius / 6371e3, 1.999, 2.001);
            earth.Lock = EditLock.Radius;
            earth.SetDensity(density / 2);
            Assert.InRange(earth.Radius / 6371e3, 1.999, 2.001);
            double m = earth.Mass, water = earth.WaterMass;
            earth.SetWaterMass(water + 1e22);
            Assert.InRange(earth.Mass - m, 0.99e22, 1.01e22);

            var sys = new PlanetarySystem { MaxStep = Kepler.Day };
            var sun = sys.Add(PlanetaryPresets.Sun(), false);
            var planet = PlanetaryPresets.Planet("Earth");
            PlanetaryPresets.SetOrbit(planet, sun, 0.02 * Kepler.AU, 0, 0, 0, 0, 0);
            sys.Add(planet, false);
            double total = sys.TotalMass();
            sys.Advance(2 * Kepler.Year, 100000);
            Assert.True(planet.State.Molten > 0.9f);
            Assert.True(planet.State.AtmosphereStripped > 0);
            Assert.True(sys.EvaporatedMass > 0);
            Assert.InRange(sys.TotalMass() / total, 1 - 1e-12, 1 + 1e-12);

            planet.Position = sun.Position + new Vector3D(30 * Kepler.AU, 0, 0);
            planet.Velocity = sun.Velocity + new Vector3D(0, 5400, 0);
            sys.Advance(3000 * Kepler.Year, 2000000);
            Assert.True(planet.State.Frozen > 0.9f, "T " + planet.SurfaceTemperature);
        }

        [Fact]
        public void FastSpinFlattensAndShedsMass()
        {
            var sys = new PlanetarySystem { MaxStep = 600 };
            var earth = sys.Add(PlanetaryPresets.Planet("Earth"));
            earth.SpinPeriod = 0.8 * earth.BreakUpPeriod;
            Assert.True(earth.Oblateness > 0.3);
            double mass = sys.TotalMass();
            sys.Advance(6000);
            Assert.True(earth.SpinPeriod >= earth.BreakUpPeriod);
            Assert.True(sys.ParticleCount > 0);
            Assert.InRange(sys.TotalMass() / mass, 1 - 1e-12, 1 + 1e-12);
        }

        [Fact]
        public void StarsEvolveExplodeAndSwallow()
        {
            Assert.InRange(Stars.Temperature(Stars.Luminosity(Stars.SolarMass), Stars.Radius(Stars.SolarMass)), 5600, 5900);
            var sys = new PlanetarySystem { MaxStep = Kepler.Day, StellarTimeScale = 1e8 };
            var star = sys.Add(Stars.Create(12 * Stars.SolarMass));
            double mass = sys.TotalMass();
            sys.Advance(Kepler.Year, 1000);
            Assert.Equal(StellarStage.NeutronStar, star.Stage);
            Assert.Contains(sys.DrainEvents(), x => x.Kind == PlanetaryEventKind.Supernova);
            Assert.InRange(star.Mass / Stars.SolarMass, 1.4, 1.6);
            Assert.InRange(sys.TotalMass() / mass, 1 - 1e-12, 1 + 1e-12);

            var system = new PlanetarySystem { MaxStep = Kepler.Day };
            var sun = system.Add(PlanetaryPresets.Sun(), false);
            var planet = PlanetaryPresets.Planet("Mercury");
            PlanetaryPresets.SetOrbit(planet, sun, 0.1 * Kepler.AU, 0, 0, 0, 0, 0);
            system.Add(planet, false);
            double total = system.TotalMass();
            system.ChangeStage(sun, StellarStage.Giant); // radius 0.56 AU
            system.Advance(3600);
            Assert.Single(system.Bodies);
            Assert.InRange(system.TotalMass() / total, 1 - 1e-12, 1 + 1e-12);
        }

        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void PresetsRun(bool flat)
        {
            var systems = new[]
            {
                PlanetaryPresets.EarthMoon(flat), PlanetaryPresets.BinaryStar(flat), PlanetaryPresets.MarsVsAsteroid(flat),
                PlanetaryPresets.SaturnRings(500, flat), PlanetaryPresets.PlanetaryBilliards(),
                PlanetaryPresets.TheiaImpact(flat, 500),
            };
            foreach (var s in systems)
            {
                double mass = s.TotalMass();
                s.Advance(3600, 100);
                Assert.True(s.Time > 0);
                Assert.InRange(s.TotalMass() / mass, 1 - 1e-6, 1 + 1e-6);
                Assert.All(s.Bodies, b => Assert.False(double.IsNaN(b.Position.X + b.Velocity.X + b.Mass)));
            }
        }
    }
}
