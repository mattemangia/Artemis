using System;
using System.Linq;
using Artemis.Core;
using Artemis.Planetary;

namespace Artemis.Tests
{
    public class PlanetaryImpactTests
    {
        private static float MeanRadius(PlanetaryImpactSimulation s)
        {
            var x = s.X; var y = s.Y; var z = s.Z;
            double sum = 0;
            for (int i = 0; i < s.Count; i++) sum += Math.Sqrt(x[i] * x[i] + y[i] * y[i] + z[i] * z[i]);
            return (float)(sum / s.Count);
        }

        [Fact]
        public void TreeGravityMatchesDirectSum()
        {
            const int n = 4000;
            var rnd = new Random(5);
            float[] x = new float[n], y = new float[n], z = new float[n], m = new float[n];
            for (int i = 0; i < n; i++)
            {
                // Two clumps of different size plus a diffuse halo.
                float scale = i % 10 == 0 ? 40 : 6;
                x[i] = (float)(rnd.NextDouble() - 0.5) * scale + (i % 3 == 0 ? 15 : 0);
                y[i] = (float)(rnd.NextDouble() - 0.5) * scale;
                z[i] = (float)(rnd.NextDouble() - 0.5) * scale;
                m[i] = 0.5f + (float)rnd.NextDouble();
            }
            var tree = new BarnesHutTree();
            tree.Build(x, y, z, m, n);
            float[] ax = new float[n], ay = new float[n], az = new float[n], phi = new float[n];
            const float eps = 0.1f;
            tree.ComputeAccelerations(1, eps, ax, ay, az, phi);

            double error = 0, norm = 0;
            for (int i = 0; i < n; i += 7)
            {
                double dax = 0, day = 0, daz = 0;
                for (int j = 0; j < n; j++)
                {
                    if (i == j) continue;
                    double dx = x[j] - x[i], dy = y[j] - y[i], dz = z[j] - z[i];
                    double r2 = dx * dx + dy * dy + dz * dz + eps * eps;
                    double f = m[j] / (r2 * Math.Sqrt(r2));
                    dax += dx * f; day += dy * f; daz += dz * f;
                }
                error += (ax[i] - dax) * (ax[i] - dax) + (ay[i] - day) * (ay[i] - day) + (az[i] - daz) * (az[i] - daz);
                norm += dax * dax + day * day + daz * daz;
            }
            Assert.True(Math.Sqrt(error / norm) < 0.015, "relative RMS error " + Math.Sqrt(error / norm));
        }

        [Theory]
        [InlineData(2)]
        [InlineData(3)]
        public void EquilibriumPlanetStaysRoundAndQuiet(int dimensions)
        {
            var earth = PlanetaryPresets.Planet("Earth");
            earth.SpinPeriod = 0;
            var sim = new PlanetaryImpactSimulation(dimensions);
            sim.AddBody(earth, 1500);
            float r0 = MeanRadius(sim);
            double e0 = sim.TotalEnergy();

            sim.Advance(3 * 3600, 100000);

            Assert.Equal(3 * 3600, sim.Time, 0);
            Assert.InRange(MeanRadius(sim) / r0, 0.97f, 1.03f);
            Assert.True(Math.Abs(sim.TotalEnergy() - e0) < 0.005 * Math.Abs(e0));
            var clumps = sim.FindClumps();
            Assert.Single(clumps);
            Assert.InRange(clumps[0].Radius / earth.Radius, 0.9, 1.1);
            Assert.InRange(clumps[0].Mass / earth.Mass, 0.999, 1.001);
            Assert.True(clumps[0].Agitation < 0.03);
            // Dense iron centre, lighter outside.
            var density = sim.Density.ToArray();
            Assert.InRange(density.Max(), 9000, 20000);
        }

        [Theory]
        [InlineData(2)]
        [InlineData(3)]
        public void GasGiantAndStarStayBound(int dimensions)
        {
            foreach (var body in new[] { PlanetaryPresets.Planet("Jupiter"), PlanetaryPresets.Sun() })
            {
                body.SpinPeriod = 0;
                var sim = new PlanetaryImpactSimulation(dimensions);
                sim.AddBody(body, 800);
                double e0 = sim.TotalEnergy();
                sim.Energy(out _, out double gravity, out _, out _);
                sim.Advance(1800, 100000);
                var main = sim.FindClumps()[0];
                Assert.True(main.Mass > 0.98 * body.Mass);
                Assert.InRange(main.Radius / body.Radius, 0.9, 1.1);
                Assert.True(Math.Abs(sim.TotalEnergy() - e0) < 0.02 * Math.Abs(gravity));
            }
        }

        private static (PlanetaryImpactSimulation Sim, ImpactOutcome Outcome) Impact(double speed, double angle, int dimensions,
            int particles, double hours)
        {
            var (a, b) = PlanetaryPresets.Theia(speed, angle);
            var sim = PlanetaryImpactSimulation.FromBodies(a, b, particles, dimensions);
            sim.Advance(hours * 3600, 1000000);
            return (sim, sim.AnalyzeDebris());
        }

        [Fact]
        public void ObliqueImpactAtEscapeSpeedLeavesOneRemnantAndOrbitingDebris()
        {
            var (a, b) = PlanetaryPresets.Theia(1.05, 45);
            var sim = PlanetaryImpactSimulation.FromBodies(a, b, 1500, 2);
            double mass = sim.TotalMass, energy = sim.TotalEnergy();
            var momentum = sim.Momentum();
            var angular = sim.AngularMomentum();
            sim.Energy(out _, out double gravity, out _, out double heat0);
            var t0 = sim.Temperature.ToArray().Average();

            sim.Advance(6 * 3600, 1000000);

            var o = sim.AnalyzeDebris();
            Assert.InRange(o.LargestMass / mass, 0.85, 0.995);
            Assert.True(o.SecondMass < 0.08 * mass);
            Assert.True(o.OrbitingMass > 0.002 * mass, "orbiting " + o.OrbitingMass / mass);
            Assert.True(Math.Abs(sim.TotalMass - mass) < 1e-6 * mass);
            Assert.True(Math.Abs(sim.TotalEnergy() - energy) < 0.02 * Math.Abs(gravity));
            Assert.True((sim.Momentum() - momentum).Magnitude < 0.01 * mass * 9000, $"p {(sim.Momentum() - momentum).Magnitude / (mass * 9000)} orb {o.OrbitingMass / mass}");
            Assert.True((sim.AngularMomentum() - angular).Magnitude < 0.03 * angular.Magnitude);
            // Shock heating.
            sim.Energy(out _, out _, out _, out double heat);
            Assert.True(heat > heat0 + 0.01 * Math.Abs(gravity));
            Assert.True(sim.Temperature.ToArray().Average() > t0 + 1000);

            var remnants = sim.ToCelestialBodies();
            Assert.InRange(remnants[0].Radius, 5.5e6, 8e6);
            Assert.InRange(remnants[0].Composition.Iron, 0.2, 0.45);
            Assert.InRange(remnants[0].SpinPeriod / 3600, 1, 30);
        }

        [Fact]
        public void SlowHeadOnCollisionMerges()
        {
            var (sim, o) = Impact(0.95, 0, 3, 1200, 5);
            Assert.True(o.LargestMass > 0.95 * sim.TotalMass);
        }

        [Fact]
        public void HypervelocityCollisionDisrupts()
        {
            var (sim, o) = Impact(4, 0, 3, 1200, 1.5);
            Assert.True(o.LargestMass < 0.75 * sim.TotalMass);
            Assert.True(o.EscapingMass > 0.2 * sim.TotalMass);
        }

        [Fact]
        public void FromBodiesKeepsOrbitAndAddBodySnapshotsAndToolsWork()
        {
            var (a, b) = PlanetaryPresets.Theia(1.2, 30);
            var sim = PlanetaryImpactSimulation.FromBodies(a, b, 800, 3);
            var relative = b.Velocity - a.Velocity;
            var h = Vector3D.Cross(b.Position - a.Position, relative);
            var clumps = sim.FindClumps();
            Assert.Equal(2, clumps.Count);
            var h2 = Vector3D.Cross(clumps[1].Position - clumps[0].Position, clumps[1].Velocity - clumps[0].Velocity);
            Assert.True((h2 - h).Magnitude < 0.05 * h.Magnitude);

            var saved = sim.Save();
            int count = sim.Count;
            var rock = new CelestialBody
            {
                Kind = BodyKind.Asteroid, Mass = 1e22, Radius = 1e6,
                Position = sim.Origin + new Vector3D(0, 3e7, 0), Velocity = sim.FrameVelocity,
            };
            sim.AddBody(rock, 60);
            Assert.Equal(count + 60, sim.Count);
            var p = sim.Momentum();
            var push = new Vector3D(0, 0, 1e26);
            sim.ApplyImpulse(rock.Position, 3e6, push);
            Assert.True((sim.Momentum() - p - push).Magnitude < 0.02 * push.Magnitude);
            sim.SetPull(rock.Position, 5e7, 1);
            sim.Advance(200, 1000);
            sim.Restore(saved);
            Assert.Equal(count, sim.Count);
            Assert.Equal(0, sim.Time);
            Assert.Equal(sim.Count, sim.X.Length);
            Assert.Equal(sim.Count, sim.SmoothingRadius.Length);
            Assert.Contains((byte)PlanetLayer.IronCore, sim.Layer.ToArray());
            Assert.Contains((byte)PlanetLayer.Mantle, sim.Layer.ToArray());
        }
    }
}
