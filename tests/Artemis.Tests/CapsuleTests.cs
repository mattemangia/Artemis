using System;
using Artemis.Bodies;
using Artemis.Collision;
using Artemis.Core;
using Artemis.Simulation;
using Xunit;

namespace Artemis.Tests
{
    public class CapsuleTests
    {
        private static RigidBody Box(double x, double y, double z, double hx, double hy, double hz)
            => RigidBody.CreateStaticBox(new Vector3D(x, y, z), new Vector3D(hx, hy, hz));

        private static RigidBody Capsule(double x, double y, double z, double radius = 0.22, double half = 0.875)
            => RigidBody.CreateCapsule(new Vector3D(x, y, z), radius, half, 72);

        private static PhysicsWorld World() => new() { Gravity = new Vector3D(0, -9.81, 0), UseCCD = true };

        private static void Run(PhysicsWorld w, int steps)
        {
            for (int i = 0; i < steps; i++) w.Step(1.0 / 60);
        }

        [Fact]
        public void Capsule_BoundingBoxIsAsTallAsItsHalfHeight()
        {
            var c = Capsule(0, 1, 0);
            Assert.Equal(1 - 0.875, c.BoundingBox.Min.Y, 9);
            Assert.Equal(1 + 0.875, c.BoundingBox.Max.Y, 9);
            Assert.Equal(0.22, c.BoundingBox.Max.X, 9);
        }

        [Fact]
        public void Capsule_NearABoxCornerDoesNotTouch_UnlikeTheBoxAroundIt()
        {
            var corner = Box(0, 1, 0, 0.5, 1, 0.5);
            var c = Capsule(0.68, 1, 0.68); // 0.255 m dallo spigolo, raggio 0.22
            Assert.True(c.BoundingBox.Intersects(corner.BoundingBox));
            Assert.False(CollisionDetector.Detect(c, corner).HasCollision);
        }

        [Fact]
        public void Capsule_AgainstAFace_PushesStraightOutWithTwoPoints()
        {
            var wall = Box(1, 1, 0, 0.5, 2, 2);
            var info = CollisionDetector.Detect(Capsule(0.3, 1, 0), wall);
            Assert.True(info.HasCollision);
            Assert.Equal(1, info.Normal.X, 6);
            Assert.Equal(0.02, info.Penetration, 6);
            Assert.Equal(2, info.ContactCount);
        }

        [Fact]
        public void Capsule_WithItsAxisInsideTheBox_LeavesByTheShortestWay()
        {
            var wall = Box(1, 1, 0, 0.5, 2, 2);
            var info = CollisionDetector.Detect(Capsule(0.6, 1, 0), wall);
            Assert.True(info.HasCollision);
            Assert.Equal(1, info.Normal.X, 6);
            Assert.Equal(0.32, info.Penetration, 6);
        }

        [Fact]
        public void Capsule_StandsOnTheFloor()
        {
            var w = World();
            w.AddBody(Box(0, -0.5, 0, 10, 0.5, 10));
            var c = Capsule(0, 1.2, 0);
            c.InertiaTensor = Matrix3x3.Diagonal(1e12);
            w.AddBody(c);
            Run(w, 240);
            Assert.InRange(c.Position.Y, 0.86, 0.88);
            Assert.InRange(c.Velocity.Magnitude, 0, 0.05);
        }

        [Fact]
        public void Capsule_LyingDown_RestsOnTwoPointsWithoutRolling()
        {
            var w = World();
            w.AddBody(Box(0, -0.5, 0, 10, 0.5, 10));
            var c = Capsule(0, 0.3, 0);
            c.Rotation = Quaternion.FromAxisAngle(new Vector3D(0, 0, 1), Math.PI / 2);
            w.AddBody(c);
            Run(w, 240);
            Assert.InRange(c.Position.Y, 0.20, 0.23);
            Assert.InRange(Math.Abs((c.Rotation * Vector3D.Up).Y), 0, 0.02);
        }

        [Fact]
        public void Capsule_WalkingIntoAWall_StopsAndSlidesAlongIt()
        {
            var w = World();
            w.AddBody(Box(0, -0.5, 0, 10, 0.5, 10));
            var wall = Box(2, 1, 0, 0.1, 1, 5);
            wall.Material.Restitution = 0;
            w.AddBody(wall);
            var c = Capsule(0, 0.877, 0);
            c.InertiaTensor = Matrix3x3.Diagonal(1e12);
            c.CanSleep = false;
            // come il giocatore: né attrito né rimbalzo, si scivola lungo il muro
            c.Material.StaticFriction = c.Material.DynamicFriction = c.Material.Restitution = 0;
            w.AddBody(c);
            for (int i = 0; i < 180; i++)
            {
                c.Velocity = new Vector3D(1.9, c.Velocity.Y, 1.0);
                w.Step(1.0 / 60);
            }
            Assert.InRange(c.Position.X, 1.64, 1.70);
            Assert.InRange(c.Position.Z, 2.8, 3.1);
        }

        [Fact]
        public void Capsule_RaycastHitsWallAndCaps()
        {
            var c = Capsule(0, 1, 0);
            Assert.True(CollisionDetector.Raycast(new Vector3D(-2, 1, 0), new Vector3D(1, 0, 0), c, 10, out double side, out _, out var n));
            Assert.Equal(1.78, side, 9);
            Assert.Equal(-1, n.X, 9);
            Assert.True(CollisionDetector.Raycast(new Vector3D(0, 5, 0), new Vector3D(0, -1, 0), c, 10, out double top, out _, out n));
            Assert.Equal(5 - 1.875, top, 9);
            Assert.Equal(1, n.Y, 9);
            Assert.False(CollisionDetector.Raycast(new Vector3D(-2, 1, 0.23), new Vector3D(1, 0, 0), c, 10, out _, out _, out _));
        }

        [Fact]
        public void Capsule_TouchesSpheresAndCapsules()
        {
            var c = Capsule(0, 1, 0);
            var ball = RigidBody.CreateSphere(new Vector3D(0.3, 1.5, 0), 0.1, 1);
            var info = CollisionDetector.Detect(ball, c);
            Assert.True(info.HasCollision);
            Assert.Equal(-1, info.Normal.X, 9);
            Assert.Equal(0.02, info.Penetration, 9);
            Assert.True(CollisionDetector.Detect(c, Capsule(0.4, 1.2, 0)).HasCollision);
            Assert.False(CollisionDetector.Detect(c, Capsule(0.45, 1.2, 0)).HasCollision);
        }
    }
}
