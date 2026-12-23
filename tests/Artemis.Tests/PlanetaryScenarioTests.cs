using System;
using System.Linq;
using Artemis.Core;
using Artemis.Planetary;

namespace Artemis.Tests
{
    public class PlanetaryScenarioTests
    {
        private static void AssertConserved(PlanetarySystem sys, double mass, Vector3D momentum, double scale, double tolerance = 3e-3)
        {
            Assert.InRange(sys.TotalMass() / mass, 1 - 1e-6, 1 + 1e-6);
            double drift = (sys.TotalMomentum() - momentum).Magnitude;
            Assert.True(drift <= tolerance * scale, "momentum drift " + drift / scale);
        }

        private static PlanetarySystem Blocking(int particles = 600, int dimensions = 3) => new()
        {
            BlockingPreparation = true, ImpactParticles = particles, ImpactDimensions = dimensions, ClusterSubSteps = 100,
        };

        private static void Run(PlanetarySystem sys, double seconds, double chunk)
        {
            double end = sys.Time + seconds;
            for (int i = 0; i < 1000 && sys.Time < end - 1e-6; i++) sys.Advance(Math.Min(chunk, end - sys.Time), 20000);
        }

        [Fact]
        public void CollisionIsBuiltInTheBackgroundAndTimeHoldsUntilReady()
        {
            PlanetaryImpactSimulation.ClearTemplateCache();
            var sys = PlanetaryPresets.TheiaImpact(false, 1200);
            sys.MaxStep = 60;
            double mass = sys.TotalMass(), longest = 0;
            bool waited = false;
            var clock = System.Diagnostics.Stopwatch.StartNew();
            while (sys.Clusters.Count == 0 && clock.Elapsed.TotalSeconds < 30)
            {
                var frame = System.Diagnostics.Stopwatch.StartNew();
                double done = sys.Advance(3600, 4);
                if (sys.Clusters.Count == 0) longest = Math.Max(longest, frame.Elapsed.TotalMilliseconds);
                if (sys.WaitingForPreparation)
                {
                    waited |= done == 0;
                    Assert.Equal(2, sys.Bodies.Count);
                    Assert.InRange(sys.PreparationProgress, 0, 1);
                    System.Threading.Thread.Sleep(5);
                }
            }
            Assert.Single(sys.Clusters);
            Assert.True(waited, "an hour of approach per frame must outrun the build");
            // Generous bound: the machine running the tests may be busy.
            Assert.True(longest < 500, "frame " + longest + " ms");
            Assert.InRange(sys.TotalMass() / mass, 1 - 1e-6, 1 + 1e-6);
            Assert.True(sys.Time < 2 * 3600);
        }

        [Fact]
        public void BackgroundBuildDoesNotNeedTheThreadPool()
        {
            // Every pool thread is blocked: a build relying on the pool would never finish.
            var release = new System.Threading.ManualResetEventSlim();
            System.Threading.ThreadPool.GetMinThreads(out int workers, out _);
            var blockers = new System.Threading.Tasks.Task[workers * 4];
            for (int i = 0; i < blockers.Length; i++) blockers[i] = System.Threading.Tasks.Task.Run(() => release.Wait());
            try
            {
                var sys = PlanetaryPresets.TheiaImpact(false, 1000);
                var clock = System.Diagnostics.Stopwatch.StartNew();
                var job = PlanetaryImpactSimulation.Prepare(sys.Bodies[0], sys.Bodies[1], 1037, 3);
                while (!job.IsReady && clock.Elapsed.TotalSeconds < 10) System.Threading.Thread.Sleep(5);
                Assert.True(job.IsReady, "stuck at " + job.Progress);
                job.Wait();
            }
            finally { release.Set(); }
        }

        [Theory]
        [InlineData("mercury", 0.03, 0.1)]
        [InlineData("venus", 2.64, 0.3)]
        [InlineData("earth", 23.44, 0.1)]
        [InlineData("mars", 25.19, 0.3)]
        [InlineData("jupiter", 3.13, 0.3)]
        [InlineData("saturn", 26.73, 0.3)]
        [InlineData("uranus", 82.23, 0.5)]
        [InlineData("neptune", 28.32, 1.5)]
        [InlineData("pluto", 122.5, 3.5)]
        [InlineData("ceres", 4, 1)]
        public void PolesHaveTheKnownObliquityToTheOrbit(string id, double degrees, double tolerance)
        {
            var sys = PlanetaryPresets.SolarSystem(true);
            var sun = sys.Find("sun")!;
            var b = sys.Find(id)!;
            var normal = Vector3D.Cross(b.Position - sun.Position, b.Velocity - sun.Velocity).Normalized;
            double angle = Math.Acos(Vector3D.Dot(normal, b.SpinAxis.Normalized)) * 180 / Math.PI;
            Assert.InRange(angle, degrees - tolerance, degrees + tolerance);
            if (id != "earth") return;
            // 1 January: northern winter.
            double sunLatitude = Math.Asin(Vector3D.Dot((sun.Position - b.Position).Normalized, b.SpinAxis)) * 180 / Math.PI;
            Assert.InRange(sunLatitude, -23.5, -22);
        }

        [Fact]
        public void StarsMerge()
        {
            var sys = Blocking(700);
            var a = sys.Add(Stars.Create(Stars.SolarMass, name: "A"), false);
            var b = sys.Add(Stars.Create(0.6 * Stars.SolarMass, name: "B"), false);
            PlanetaryPresets.Aim(a, b, 1.0, 20);
            double mass = sys.TotalMass();
            var momentum = sys.TotalMomentum();
            double scale = b.Mass * b.Velocity.Magnitude;

            sys.Advance(60, 20000);
            var cluster = Assert.Single(sys.Clusters);
            cluster.MinimumAge = 4 * 3600;
            cluster.MaximumAge = 8 * 3600;
            Run(sys, 9 * 3600, 600);

            Assert.Empty(sys.Clusters);
            var star = sys.Bodies.OrderByDescending(x => x.Mass).First();
            Assert.Equal(BodyKind.Star, star.Kind);
            Assert.InRange(star.Mass / mass, 0.8, 1.0);
            Assert.True(star.Luminosity > 2 * Stars.SolarLuminosity);
            AssertConserved(sys, mass, momentum, scale);
        }

        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void BlackHoleShredsAndSwallows(bool star)
        {
            var sys = Blocking(600);
            var hole = sys.Add(new CelestialBody { Name = "Hole", Kind = BodyKind.BlackHole, Stage = StellarStage.BlackHole, Mass = 10 * Stars.SolarMass, Radius = 3e4 }, false);
            var victim = star ? Stars.Create(Stars.SolarMass) : PlanetaryPresets.Planet("Earth");
            double tidal = victim.Radius * Math.Pow(hole.Mass / victim.Mass, 1.0 / 3.0);
            // Parabolic pass with periapsis at a third of the tidal radius.
            double q = 0.3 * tidal, mu = Kepler.G * (hole.Mass + victim.Mass);
            var r = new Vector3D(q, 0, 0);
            var v = new Vector3D(0, Math.Sqrt(2 * mu / q), 0);
            double fall = 4 * Math.Sqrt(tidal * tidal * tidal / mu);
            Kepler.Propagate(mu, ref r, ref v, -fall);
            victim.Position = r;
            victim.Velocity = v;
            sys.Add(victim, false);
            double mass = sys.TotalMass(), hole0 = hole.Mass, victimMass = victim.Mass;
            var momentum = sys.TotalMomentum();
            double scale = victimMass * Math.Sqrt(mu / q);

            Run(sys, 6 * fall, fall / 10);

            Assert.Contains(sys.DrainEvents(), x => x.Kind == PlanetaryEventKind.RocheDisruption);
            Assert.True(sys.AccretedMass > 0.02 * victimMass, "accreted " + sys.AccretedMass / victimMass);
            Assert.Equal(sys.AccretedMass, hole.AccretedMass, hole.AccretedMass * 1e-9);
            Assert.InRange((hole.Mass - hole0) / sys.AccretedMass, 0.99, 1.01);
            AssertConserved(sys, mass, momentum, scale, 0.01);
        }

        [Fact]
        public void RocheLobeOverflowFeedsTheCompanion()
        {
            var sys = new PlanetarySystem { MaxStep = 0.5 * Kepler.Day };
            var donor = Stars.Create(1.5 * Stars.SolarMass, StellarStage.Giant, "Donor");
            donor.Age = Stars.Lifetime(donor.Mass);
            var dwarf = Stars.Create(1.0 * Stars.SolarMass, StellarStage.WhiteDwarf, "Dwarf");
            double d = 1.8 * donor.Radius, m = donor.Mass + dwarf.Mass, v = Math.Sqrt(Kepler.G * m / d);
            donor.Position = new Vector3D(-d * dwarf.Mass / m, 0, 0); donor.Velocity = new Vector3D(0, -v * dwarf.Mass / m, 0);
            dwarf.Position = new Vector3D(d * donor.Mass / m, 0, 0); dwarf.Velocity = new Vector3D(0, v * donor.Mass / m, 0);
            sys.Add(donor, false);
            sys.Add(dwarf, false);
            double mass = sys.TotalMass(), m0 = dwarf.Mass;
            var momentum = sys.TotalMomentum();

            sys.Advance(90 * Kepler.Day);

            Assert.Equal(2, sys.Bodies.Count);
            Assert.True(dwarf.Mass > 1.0001 * m0);
            Assert.True(donor.MassLossRate > 0);
            AssertConserved(sys, mass, momentum, dwarf.Mass * v, 1e-9);
        }

        [Fact]
        public void CometEvaporatesIntoTheLedger()
        {
            var sys = new PlanetarySystem();
            var sun = sys.Add(PlanetaryPresets.Sun(), false);
            var comet = new CelestialBody { Name = "Comet", Kind = BodyKind.Comet, Mass = 1e14, Radius = 4000 };
            PlanetaryPresets.SetOrbit(comet, sun, 0.8 * Kepler.AU, 0.1, 0, 0, 0, 0);
            sys.Add(comet, false);
            double mass = sys.TotalMass();
            var momentum = sys.TotalMomentum();

            sys.Advance(Kepler.Year);

            Assert.True(comet.Mass < 0.97e14, "mass " + comet.Mass);
            Assert.True(comet.MassLossRate > 0);
            Assert.InRange(sys.EvaporatedMass / (1e14 - comet.Mass), 0.99, 1.01);
            Assert.InRange(sys.TotalMass() / mass, 1 - 1e-12, 1 + 1e-12);
            Assert.True((sys.TotalMomentum() - momentum).Magnitude < 1e-9 * comet.Mass * 40000 + 1e-12 * sun.Mass);
        }

        [Fact]
        public void TwoClustersMergeIntoOne()
        {
            var sys = Blocking(500, 2);
            sys.MaxStep = 300;
            double radius = 2e6;
            CelestialBody Ball(string name, double x, double y, double vx)
            {
                var b = new CelestialBody { Name = name, Mass = 1.8e23, Radius = radius, Position = new Vector3D(x, y, 0), Velocity = new Vector3D(vx, 0, 0) };
                return sys.Add(b, false);
            }
            // Two pairs colliding head on, then flying into each other.
            Ball("a", -1.6e7, 0, 6000); Ball("b", -1.0e7, 0, 2000);
            Ball("c", 1.0e7, 0, -2000); Ball("d", 1.6e7, 0, -6000);
            double mass = sys.TotalMass();
            var momentum = sys.TotalMomentum();
            int most = 0;
            bool both = false;
            for (int i = 0; i < 100 && !(both && sys.Clusters.Count < 2); i++)
            {
                sys.Advance(120, 20000);
                foreach (var c in sys.Clusters) c.MinimumAge = c.MaximumAge = 1e6;
                most = Math.Max(most, sys.Clusters.Count);
                both |= sys.Clusters.Count == 2;
            }
            Assert.True(both);
            var merged = Assert.Single(sys.Clusters);
            Assert.Equal(4, merged.Sources.Count);
            AssertConserved(sys, mass, momentum, 1.8e23 * 6000);
        }

        [Fact]
        public void PausedImpactIsResolvedWithoutLosingMass()
        {
            var sys = PlanetaryPresets.TheiaImpact(true, 600);
            sys.ImpactBehavior = GiantImpactBehavior.Pause;
            double mass = sys.TotalMass();
            var momentum = sys.TotalMomentum();
            sys.Advance(2 * 3600);
            Assert.True(sys.HasPendingImpact);
            Assert.Equal(0, sys.Advance(100));
            var impact = sys.DrainEvents().Single(x => x.Kind == PlanetaryEventKind.GiantImpact);

            var sim = PlanetaryImpactSimulation.FromBodies(impact.Target, impact.Impactor!, 600, 2);
            sim.Advance(3 * 3600, 100000);
            sys.ResolveImpact(impact, sim.ToCelestialBodies());

            Assert.False(sys.HasPendingImpact);
            AssertConserved(sys, mass, momentum, 6.4e23 * 9000);
            Assert.Equal(100, sys.Advance(100), 6);
        }

        [Fact]
        public void DyingStarShedsAPlanetaryNebula()
        {
            var sys = new PlanetarySystem { StellarTimeScale = 1e9 };
            var star = Stars.Create(2 * Stars.SolarMass);
            star.Age = 0.99 * Stars.Lifetime(star.Mass);
            sys.Add(star);
            double mass = sys.TotalMass();

            sys.Advance(2 * Kepler.Year);

            Assert.Equal(StellarStage.WhiteDwarf, star.Stage);
            Assert.InRange(star.Mass / Stars.SolarMass, 0.5, 0.8);
            Assert.True(sys.ParticleCount > 500, "particles " + sys.ParticleCount);
            Assert.InRange(sys.TotalMass() / mass, 1 - 1e-12, 1 + 1e-12);
            Assert.True(sys.TotalMomentum().Magnitude < 1e-9 * mass * 1e4);
        }

        [Fact]
        public void SaveAndRestoreAnActiveCluster()
        {
            var sys = PlanetaryPresets.TheiaImpact(true, 600);
            sys.BlockingPreparation = true;
            sys.ClusterSubSteps = 100;
            Run(sys, 2 * 3600, 600);
            var cluster = Assert.Single(sys.Clusters);
            var saved = sys.Save();
            double mass = sys.TotalMass(), time = sys.Time, age = cluster.Age;
            var x = cluster.Simulation.X.ToArray();
            var position = cluster.Proxy.Position;

            Run(sys, 1800, 600);
            sys.Collapse(cluster);
            sys.Restore(saved);

            var restored = Assert.Single(sys.Clusters);
            Assert.Equal(time, sys.Time);
            Assert.Equal(age, restored.Age);
            Assert.Equal(x, restored.Simulation.X.ToArray());
            Assert.Equal(position, restored.Proxy.Position);
            Assert.InRange(sys.TotalMass() / mass, 1 - 1e-9, 1 + 1e-9);
            Run(sys, 600, 600);
            Assert.Equal(time + 600, sys.Time, 3);
        }

        [Fact]
        public void MassiveDebrisRecoilKeepsMomentumExact()
        {
            var sys = PlanetaryPresets.EarthMoon();
            var earth = sys.Find("earth")!;
            sys.DebrisAccretion = false;
            var rnd = new Random(2);
            for (int i = 0; i < 200; i++)
            {
                double a = 3e7 + 3e7 * rnd.NextDouble();
                Kepler.ToState(Kepler.G * earth.Mass, a, 0.1, 0.1, rnd.NextDouble() * 6, rnd.NextDouble() * 6, rnd.NextDouble() * 6, out var r, out var v);
                sys.AddParticle(earth, earth.Position + r, earth.Velocity + v, PlanetarySystem.ParticleDebris, 3e20);
            }
            double mass = sys.TotalMass();
            var momentum = sys.TotalMomentum();
            double scale = 200 * 3e20 * 3000;
            sys.Advance(40 * Kepler.Day, 100000);
            AssertConserved(sys, mass, momentum, scale, 1e-9);
        }

        [Fact]
        public void DebrisDiscGrowsMoonlets()
        {
            var sys = new PlanetarySystem { MaxStep = 3600, ParticleStep = 6 * 3600, AccretionInterval = 6 * 3600 };
            var earth = sys.Add(PlanetaryPresets.Planet("Earth"), false);
            var rnd = new Random(7);
            const int n = 300;
            const double each = 2.5e20;
            for (int i = 0; i < n; i++)
            {
                double a = 2.6e7 + 1.4e7 * rnd.NextDouble();
                Kepler.ToState(Kepler.G * earth.Mass, a, 0.03 * rnd.NextDouble(), 0.04 * rnd.NextDouble(), rnd.NextDouble() * 6, rnd.NextDouble() * 6, rnd.NextDouble() * 6, out var r, out var v);
                sys.AddParticle(earth, r, v, PlanetarySystem.ParticleDebris, each);
            }
            double mass = sys.TotalMass();
            var momentum = sys.TotalMomentum();

            sys.Advance(60 * Kepler.Day, 100000);

            var moons = sys.Bodies.Where(b => b != earth).OrderByDescending(b => b.Mass).ToList();
            Assert.NotEmpty(moons);
            Assert.True(moons[0].Mass > 5 * each, "largest " + moons[0].Mass / each);
            Assert.All(moons, b => Assert.InRange((b.Position - earth.Position).Magnitude, earth.Radius, 2e8));
            Assert.InRange(sys.TotalMass() / mass, 1 - 1e-9, 1 + 1e-9);
            AssertConserved(sys, mass, momentum, n * each * 3000, 1e-9);
        }
    }
}
