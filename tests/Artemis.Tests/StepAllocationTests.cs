using System;
using Artemis.Bodies;
using Artemis.Core;
using Artemis.Simulation;
using Xunit;

namespace Artemis.Tests
{
    public class StepAllocationTests
    {
        /// <summary>
        /// A settled scene stepped on the calling thread, with pooled manifolds,
        /// allocates nothing at all.
        /// </summary>
        [Fact]
        public void Step_AtRegime_DoesNotAllocate()
        {
            var w = new PhysicsWorld
            {
                Gravity = new Vector3D(0, -9.81, 0),
                UseCCD = true,
                PoolManifolds = true,
                ParallelThreshold = int.MaxValue
            };
            w.AddBody(RigidBody.CreateStaticBox(new Vector3D(0, -0.5, 0), new Vector3D(10, 0.5, 10)));
            for (int i = 0; i < 20; i++)
            {
                var at = new Vector3D(i % 5 * 0.5, 0.1 + i / 5 * 0.2, 0);
                var body = i % 7 == 0 ? RigidBody.CreateSphere(at, 0.1, 0.5) : RigidBody.CreateBox(at, new Vector3D(0.1, 0.1, 0.1), 0.5);
                body.CanSleep = false;
                w.AddBody(body);
            }

            // A sphere whose centre is inside a wall, and a capsule on the floor.
            w.AddBody(RigidBody.CreateStaticBox(new Vector3D(-3, 1, 0), new Vector3D(0.5, 1, 1)));
            var inside = RigidBody.CreateSphere(new Vector3D(-2.6, 1, 0), 0.2, 1);
            var capsule = RigidBody.CreateCapsule(new Vector3D(-1.5, 0.88, 0), 0.22, 0.875, 72);
            inside.CanSleep = capsule.CanSleep = false;
            w.AddBody(inside);
            w.AddBody(capsule);

            for (int i = 0; i < 1200; i++) w.Step(1.0 / 60);
            long before = GC.GetAllocatedBytesForCurrentThread();
            for (int i = 0; i < 300; i++)
            {
                if (i % 60 == 0) inside.Position = new Vector3D(-2.6, 1, 0);
                w.Step(1.0 / 60);
            }

            Assert.Equal(0, GC.GetAllocatedBytesForCurrentThread() - before);
        }
    }
}
