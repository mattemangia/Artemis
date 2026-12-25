using System;
using System.Linq;
using Artemis.Core;
using Artemis.Planetary;
using Xunit;
using Xunit.Abstractions;

namespace Artemis.Tests
{
    public class PlanetaryAccretionTests
    {
        private readonly ITestOutputHelper _output;
        public PlanetaryAccretionTests(ITestOutputHelper output) => _output = output;

        private static PlanetarySystem Disc(int count = 1500)
        {
            var sys = new PlanetarySystem { MaxStep = Kepler.Day, MoonletMass = 5e22, MaxMoonlets = 24, AccretionTimeScale = 1e6, AccretionInterval = 2 * Kepler.Day, TrailInterval = 0, ImpactBehavior = GiantImpactBehavior.Merge };
            var sun = sys.Add(PlanetaryPresets.Sun(), false);
            var random = new Random(5);
            for (int i = 0; i < count; i++)
            {
                double a = (0.6 + 0.9 * random.NextDouble()) * Kepler.AU;
                Kepler.ToState(sys.G * sun.Mass, a, 0.03 * random.NextDouble(), 0.02 * random.NextDouble(), 6.28 * random.NextDouble(), 6.28 * random.NextDouble(),
                    6.28 * random.NextDouble(), out var r, out var v);
                double water = a > Kepler.AU ? 0.3 : 0;
                sys.AddParticle(sun, r, v, PlanetarySystem.ParticleDebris, 2 * 5.972e24 / count, new Composition(0.3 * (1 - water), 0.7 * (1 - water), water, 0));
            }
            return sys;
        }

        [Fact]
        public void RubbleAroundAStarGathersIntoPlanets()
        {
            var sys = Disc();
            double mass = sys.TotalMass(), water = 0;
            for (int i = 0; i < sys.ParticleCount; i++) water += sys.ParticleMass[i] * sys.ParticleComposition(i).Water;
            // Faster than the escape speed: gone for good.
            var sun = sys.Bodies[0];
            var away = new Vector3D(0, 60e3, 0);
            sys.AddParticle(sun, new Vector3D(Kepler.AU, 0, 0), away, PlanetarySystem.ParticleDebris, 1e21);
            var formed = 0;
            for (int year = 0; year < 12; year++)
            {
                sys.Advance(Kepler.Year, 1_000_000);
                formed += sys.DrainEvents().Count(e => e.Kind == PlanetaryEventKind.PlanetFormed);
                _output.WriteLine($"{year + 1} years: {sys.ParticleCount} lumps, " + string.Join(", ", sys.Bodies.Skip(1).OrderByDescending(b => b.Mass).Take(6)
                    .Select(b => $"{b.NameIt} {b.Mass / 5.972e24:0.000} Me {b.Radius / 1e3:0} km {b.Kind} {(b.Position - sys.Bodies[0].Position).Magnitude / Kepler.AU:0.00} AU")));
            }
            Assert.True(formed > 0);
            var planets = sys.Bodies.Where(b => b.Kind == BodyKind.Rocky).ToList();
            Assert.NotEmpty(planets);
            Assert.True(planets.Max(b => b.Mass) > 0.1 * 5.972e24);
            Assert.All(planets, b => Assert.InRange(b.Density, 1500, 7000));
            Assert.InRange((sys.TotalMass() - 1e21) / mass, 1 - 1e-9, 1 + 1e-9);
            // The materials are where the matter went; seas boiled by impacts are steam in the atmosphere.
            double now = sys.Bodies.Skip(1).Sum(b => b.Mass * (b.Composition.Water + b.Composition.Gas));
            for (int i = 0; i < sys.ParticleCount; i++) now += sys.ParticleMass[i] * sys.ParticleComposition(i).Water;
            Assert.InRange(now / water, 1 - 1e-6, 1 + 1e-6);
            bool free = false;
            for (int i = 0; i < sys.ParticleCount; i++)
            {
                sys.GetParticle(i, out var p, out _);
                free |= p.Magnitude > 20 * Kepler.AU;
            }
            Assert.True(free, "the lump that escaped is still on its way out");
        }

        [Fact]
        public void DebrisThatLeavesItsPlanetOrbitsTheStar()
        {
            var sys = PlanetaryPresets.SolarSystem(false, 0, 0, false);
            sys.AccretionInterval = Kepler.Day;
            var earth = sys.Find("earth")!;
            var sun = sys.Find("sun")!;
            var outward = (earth.Position - sun.Position).Normalized;
            for (int i = 0; i < 20; i++)
                sys.AddParticle(earth, earth.Position + outward * (2e7 + i * 1e5), earth.Velocity + outward * 9000, PlanetarySystem.ParticleDebris, 1e18);
            var momentum = sys.TotalMomentum();
            double mass = sys.TotalMass();
            sys.Advance(200 * Kepler.Day, 100000);
            int bound = 0;
            for (int i = 0; i < sys.ParticleCount; i++)
            {
                sys.GetParticle(i, out var p, out var v);
                var r = p - sun.Position;
                if ((v - sun.Velocity).MagnitudeSquared / 2 < sys.G * sun.Mass / r.Magnitude && r.Magnitude > 0.5 * Kepler.AU) bound++;
            }
            Assert.True(bound > 10, bound + " bound to the star");
            Assert.InRange(sys.TotalMass() / mass, 1 - 1e-9, 1 + 1e-9);
            Assert.True((sys.TotalMomentum() - momentum).Magnitude < 1e-6 * earth.Mass * 3e4);
        }

        [Fact]
        public void CometsBringWaterToDryPlanets()
        {
            var sys = PlanetaryPresets.SolarSystem(false, 0, 0, false);
            foreach (var b in sys.Bodies) if (b.Kind == BodyKind.Rocky) b.SetWaterMass(0);
            sys.ThermalEvolution = false;
            sys.AccretionTimeScale = 3e6;
            var sun = sys.Find("sun")!;
            sys.AddComets(sun, 4000, 2e22, 0.4 * Kepler.AU, 1.8 * Kepler.AU);
            double mass = sys.TotalMass();
            var momentum = sys.TotalMomentum();
            int hits = 0;
            for (int i = 0; i < 6; i++)
            {
                sys.Advance(Kepler.Year / 2, 100000);
                hits += sys.DrainEvents().Count(e => e.Kind == PlanetaryEventKind.Crater && e.Impactor!.Kind == BodyKind.Comet);
            }
            var earth = sys.Find("earth")!;
            _output.WriteLine($"{hits} hits, water of the Earth {earth.WaterMass:e2} kg, momentum {(sys.TotalMomentum() - momentum).Magnitude / (2e22 * 3e4):e1}");
            Assert.InRange(hits, 5, 400);
            Assert.True(earth.WaterMass > 1e18);
            Assert.InRange(sys.TotalMass() / mass, 1 - 1e-9, 1 + 1e-9);
            Assert.True((sys.TotalMomentum() - momentum).Magnitude < 1e-3 * 2e22 * 3e4);
            Assert.Null(sys.Find("comet"));
        }

        [Theory]
        [InlineData(1)]
        [InlineData(2)]
        public void OlderStatesStillLoad(int version)
        {
            var a = Disc(50);
            using var stream = new System.IO.MemoryStream();
            // Only the writer for tests can still write an older version.
            typeof(PlanetarySystem).GetMethod("WriteState", System.Reflection.BindingFlags.NonPublic | System.Reflection.BindingFlags.Instance)!
                .Invoke(a, new object[] { new StateWriter(stream), version });
            var b = PlanetarySystem.ReadState(new StateReader(stream.ToArray()));
            Assert.Equal(a.ParticleCount, b.ParticleCount);
            Assert.Equal(1, b.AccretionTimeScale);
            Assert.Equal(Composition.For(BodyKind.Asteroid).Iron, b.ParticleComposition(0).Iron, 9);
        }

        [Fact]
        public void AHalfGrownDiscContinuesFromItsState()
        {
            var a = Disc(400);
            a.Advance(Kepler.Year, 100000);
            using var stream = new System.IO.MemoryStream();
            var w = new StateWriter(stream);
            a.WriteState(w);
            var b = PlanetarySystem.ReadState(new StateReader(stream.ToArray()));
            a.Advance(Kepler.Year, 100000);
            b.Advance(Kepler.Year, 100000);
            Assert.Equal(a.AccretionTimeScale, b.AccretionTimeScale);
            Assert.Equal(a.ParticleCount, b.ParticleCount);
            Assert.Equal(a.Bodies.Select(x => (x.Id, x.Kind, Math.Round(x.Mass / 1e18))), b.Bodies.Select(x => (x.Id, x.Kind, Math.Round(x.Mass / 1e18))));
        }
    }
}
