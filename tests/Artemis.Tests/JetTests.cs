using System;
using Artemis.Core;
using Artemis.Particles;
using Xunit;

namespace Artemis.Tests
{
    /// <summary>
    /// A thin jet: a handful of particles, poured a few at a time and taken away where they land. It is the
    /// hardest case for an SPH fluid, because almost every particle is alone.
    /// </summary>
    public class JetTests
    {
        private static FluidSimulation Jet(double negativePressure)
            => new(AABB.FromCenterSize(new Vector3D(0, 0.5, 0), new Vector3D(2, 2, 2)), 0.016)
            {
                RestDensity = 1000,
                GasConstant = 120,
                Viscosity = 0.02,
                SurfaceTension = 0.09,
                ParticleMass = 0.00011,
                BoundaryRestitution = 0,
                NegativePressureScale = negativePressure,
            };

        /// <summary>Pours from (0, 1, 0) for the given steps, removing what falls below 0,88 m.</summary>
        private static int Pour(FluidSimulation sph, int steps)
        {
            var rnd = new Random(7);
            double emit = 0, flow = 0.088, dt = 1.0 / 60;
            for (int step = 0; step < steps; step++)
            {
                emit += flow * dt / 0.00011;
                while (emit >= 1 && sph.ParticleCount < 240)
                {
                    emit -= 1;
                    var jitter = new Vector3D((rnd.NextDouble() - 0.5) * 0.002, 0, (rnd.NextDouble() - 0.5) * 0.002);
                    sph.AddParticle(new Vector3D(0, 1, 0) + jitter, new Vector3D(0.06, -0.55, 0));
                }
                sph.Update(dt, 1);
                for (int i = sph.ParticleCount - 1; i >= 0; i--)
                {
                    var p = sph.PositionOf(i);
                    bool landed = p.Y <= 0.884;
                    bool gone = Math.Abs(p.X) > 0.9 || Math.Abs(p.Z) > 0.9 || p.Y < -0.5 || double.IsNaN(p.Y);
                    if (landed || gone) sph.RemoveParticle(i);
                }
            }
            return sph.ParticleCount;
        }

        [Fact]
        public void Removing_a_particle_keeps_the_others()
        {
            var sph = Jet(0);
            sph.AddParticle(new Vector3D(0, 1.0, 0));
            sph.AddParticle(new Vector3D(0, 1.1, 0));
            sph.AddParticle(new Vector3D(0, 1.2, 0));
            Assert.Equal(3, sph.ParticleCount);

            sph.RemoveParticle(0);                       // the last one takes its place
            Assert.Equal(2, sph.ParticleCount);
            Assert.Equal(1.2, sph.PositionOf(0).Y, 6);
            Assert.Equal(1.1, sph.PositionOf(1).Y, 6);

            sph.RemoveParticle(5);                       // out of range: nothing happens
            Assert.Equal(2, sph.ParticleCount);
        }

        [Fact]
        public void A_sparse_jet_holds_together_when_negative_pressure_is_clamped()
        {
            int alive = Pour(Jet(0), 90);
            Assert.InRange(alive, 20, 240);
        }

        [Fact]
        public void The_textbook_state_equation_tears_a_sparse_jet_apart()
        {
            // not a defect of the library: it is why NegativePressureScale exists. With the full negative
            // pressure the particles pull on each other hard enough to leave the jet within a step or two.
            int alive = Pour(Jet(1), 90);
            Assert.True(alive < 20, $"{alive} particles left: the tensile instability did not show");
        }

        [Fact]
        public void Negative_pressure_scale_is_clamped_to_zero_one()
        {
            var sph = Jet(4);
            sph.NegativePressureScale = 4;               // read back as given, clamped where it is used
            sph.AddParticle(new Vector3D(0, 1, 0));
            sph.Update(1.0 / 60, 1);
            Assert.True(double.IsFinite(sph.PositionOf(0).Y));
        }
    }
}
