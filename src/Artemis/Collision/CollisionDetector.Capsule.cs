using System;
using Artemis.Bodies;
using Artemis.Core;

namespace Artemis.Collision
{
    // Capsules: a segment along the local Y axis, thickened by a radius. Nothing here
    // allocates, except the manifold of two points (which comes from the pool).
    public static partial class CollisionDetector
    {
        /// <summary>
        /// Detects collision between a capsule (first body) and a box (second body).
        /// A capsule lying along a face gets two contact points.
        /// </summary>
        public static CollisionInfo CapsuleBox(RigidBody capsule, RigidBody box)
        {
            var toWorld = box.Rotation;
            var toLocal = toWorld.Conjugate;
            var axis = capsule.Rotation * new Vector3D(0, capsule.CapsuleSegmentHalfLength, 0);
            var centre = toLocal * (capsule.Position - box.Position);
            var half = toLocal * axis;
            var h = box.HalfExtents;
            double radius = capsule.Radius;

            var p0 = centre - half;
            var d = half * 2.0;
            double distanceSquared = SegmentBoxClosest(p0, d, h, out double t);

            Vector3D normal; // box space, from the box towards the capsule
            Vector3D onBox;
            double penetration;

            if (distanceSquared > 1e-12)
            {
                if (distanceSquared >= radius * radius)
                    return CollisionInfo.NoCollision;

                var onSegment = p0 + d * t;
                onBox = ClampToBox(onSegment, h);
                double distance = Math.Sqrt(distanceSquared);
                normal = (onSegment - onBox) / distance;
                penetration = radius - distance;
            }
            else
            {
                // The axis itself is inside the box: leave by the shallowest way out.
                double overlap = double.MaxValue;
                normal = Vector3D.Up;
                for (int i = 0; i < 3; i++)
                    TestCapsuleAxis(Unit(i), centre, half, h, 0, ref overlap, ref normal);
                for (int i = 0; i < 3; i++)
                {
                    var cross = Vector3D.Cross(d, Unit(i));
                    // Face axes win ties: they give a steadier contact.
                    if (cross.MagnitudeSquared > 1e-10)
                        TestCapsuleAxis(cross.Normalized, centre, half, h, EdgeAxisAbsoluteTolerance, ref overlap, ref normal);
                }

                onBox = ClampToBox(p0 + d * t, h);
                penetration = overlap + radius;
            }

            var worldNormal = -(toWorld * normal);
            var contact = box.Position + toWorld * onBox;

            // Resting along a face: clip the axis to the face and keep both ends.
            int face = FaceOf(normal);
            if (face >= 0 && ClipToFace(p0, d, h, face, out double from, out double to) &&
                (to - from) * (to - from) * d.MagnitudeSquared > 1e-6)
            {
                double side = SignNonZero(Component(normal, face));
                double surface = Component(h, face);
                var a = p0 + d * from;
                var b = p0 + d * to;
                double depthA = radius + surface - side * Component(a, face);
                double depthB = radius + surface - side * Component(b, face);
                if (depthA > 0 && depthB > 0)
                {
                    var points = Pool?.Rent(2) ?? new ManifoldPoint[2];
                    points[0] = new ManifoldPoint { Position = box.Position + toWorld * ClampToBox(a, h), Penetration = depthA };
                    points[1] = new ManifoldPoint { Position = box.Position + toWorld * ClampToBox(b, h), Penetration = depthB };
                    return CollisionInfo.Create(capsule, box, worldNormal, points);
                }
            }

            return CollisionInfo.Create(capsule, box, worldNormal, penetration, contact);
        }

        /// <summary>
        /// Detects collision between a capsule (first body) and a sphere (second body).
        /// </summary>
        public static CollisionInfo CapsuleSphere(RigidBody capsule, RigidBody sphere)
            => Rounded(capsule, sphere, ClosestPointOnAxis(capsule, sphere.Position), sphere.Position);

        /// <summary>
        /// Detects collision between two capsules.
        /// </summary>
        public static CollisionInfo CapsuleCapsule(RigidBody capsuleA, RigidBody capsuleB)
        {
            ClosestPointsOnLines(
                capsuleA.Position, capsuleA.Rotation * Vector3D.Up, capsuleA.CapsuleSegmentHalfLength,
                capsuleB.Position, capsuleB.Rotation * Vector3D.Up, capsuleB.CapsuleSegmentHalfLength,
                out var onA, out var onB);
            return Rounded(capsuleA, capsuleB, onA, onB);
        }

        // Two shapes reduced to one sphere each, at the closest points of their cores.
        private static CollisionInfo Rounded(RigidBody a, RigidBody b, Vector3D centreA, Vector3D centreB)
        {
            var delta = centreB - centreA;
            double distanceSquared = delta.MagnitudeSquared;
            double radiusSum = a.Radius + b.Radius;

            if (distanceSquared >= radiusSum * radiusSum)
                return CollisionInfo.NoCollision;

            double distance = Math.Sqrt(distanceSquared);
            var normal = distance < PhysicsConstants.Epsilon ? Vector3D.Up : delta / distance;
            double penetration = radiusSum - distance;
            return CollisionInfo.Create(a, b, normal, penetration, centreA + normal * (a.Radius - penetration * 0.5));
        }

        private static Vector3D ClosestPointOnAxis(RigidBody capsule, Vector3D point)
        {
            var direction = capsule.Rotation * Vector3D.Up;
            double length = capsule.CapsuleSegmentHalfLength;
            double s = Math.Clamp(Vector3D.Dot(point - capsule.Position, direction), -length, length);
            return capsule.Position + direction * s;
        }

        /// <summary>
        /// Smallest squared distance between the segment p0 + t d, t in [0, 1], and the
        /// box [-h, h]. Between two crossings of the face planes the squared distance is
        /// a plain parabola, so each piece is minimised exactly.
        /// </summary>
        private static double SegmentBoxClosest(Vector3D p0, Vector3D d, Vector3D h, out double best)
        {
            Span<double> cuts = stackalloc double[8];
            int count = 0;
            cuts[count++] = 0;
            cuts[count++] = 1;
            for (int i = 0; i < 3; i++)
            {
                double step = Component(d, i);
                if (Math.Abs(step) < 1e-12) continue;
                for (int side = -1; side <= 1; side += 2)
                {
                    double t = (side * Component(h, i) - Component(p0, i)) / step;
                    if (t > 0 && t < 1) cuts[count++] = t;
                }
            }
            // At most eight values: an insertion sort (Span.Sort is not in netstandard2.1).
            for (int i = 1; i < count; i++)
            {
                double value = cuts[i];
                int j = i - 1;
                for (; j >= 0 && cuts[j] > value; j--) cuts[j + 1] = cuts[j];
                cuts[j + 1] = value;
            }

            best = 0.5;
            double bestDistance = double.MaxValue;
            for (int k = 0; k + 1 < count; k++)
            {
                double lo = cuts[k], hi = cuts[k + 1], mid = 0.5 * (lo + hi);
                double slope = 0, curve = 0;
                for (int i = 0; i < 3; i++)
                {
                    double p = Component(p0, i), step = Component(d, i), limit = Component(h, i);
                    double at = p + step * mid;
                    if (Math.Abs(at) <= limit) continue;
                    double offset = p - (at > 0 ? limit : -limit);
                    slope += step * offset;
                    curve += step * step;
                }

                // A flat piece (parallel to a face, or inside): take its middle.
                double t = curve > 1e-18 ? Math.Clamp(-slope / curve, lo, hi) : mid;
                var point = p0 + d * t;
                double distance = (point - ClampToBox(point, h)).MagnitudeSquared;
                if (distance < bestDistance - 1e-15)
                {
                    bestDistance = distance;
                    best = t;
                }
            }

            return bestDistance;
        }

        private static void TestCapsuleAxis(Vector3D axis, Vector3D centre, Vector3D half, Vector3D h,
            double handicap, ref double overlap, ref Vector3D normal)
        {
            double box = h.X * Math.Abs(axis.X) + h.Y * Math.Abs(axis.Y) + h.Z * Math.Abs(axis.Z);
            double at = Vector3D.Dot(centre, axis);
            double extent = Math.Abs(Vector3D.Dot(half, axis));
            double forwards = box - (at - extent);
            double backwards = box + (at + extent);
            double depth = Math.Min(forwards, backwards);
            if (depth + handicap < overlap)
            {
                overlap = depth;
                normal = forwards <= backwards ? axis : -axis;
            }
        }

        private static bool ClipToFace(Vector3D p0, Vector3D d, Vector3D h, int face, out double from, out double to)
        {
            from = 0;
            to = 1;
            for (int i = 0; i < 3; i++)
            {
                if (i == face) continue;
                double p = Component(p0, i), step = Component(d, i), limit = Component(h, i);
                if (Math.Abs(step) < 1e-12)
                {
                    if (Math.Abs(p) > limit) return false;
                    continue;
                }

                double a = (-limit - p) / step, b = (limit - p) / step;
                from = Math.Max(from, Math.Min(a, b));
                to = Math.Min(to, Math.Max(a, b));
            }

            return to > from;
        }

        private static int FaceOf(Vector3D normal)
            => Math.Abs(normal.X) > 0.9999 ? 0 : Math.Abs(normal.Y) > 0.9999 ? 1 : Math.Abs(normal.Z) > 0.9999 ? 2 : -1;

        private static Vector3D Unit(int index)
            => index == 0 ? new Vector3D(1, 0, 0) : index == 1 ? new Vector3D(0, 1, 0) : new Vector3D(0, 0, 1);

        private static Vector3D ClampToBox(Vector3D p, Vector3D h)
            => new(Math.Clamp(p.X, -h.X, h.X), Math.Clamp(p.Y, -h.Y, h.Y), Math.Clamp(p.Z, -h.Z, h.Z));

        private static bool RaycastCapsule(
            Vector3D origin,
            Vector3D direction,
            RigidBody capsule,
            double maxDistance,
            out double hitDistance,
            out Vector3D hitPoint,
            out Vector3D hitNormal)
        {
            hitDistance = 0;
            hitPoint = Vector3D.Zero;
            hitNormal = Vector3D.Zero;

            var axis = capsule.Rotation * Vector3D.Up;
            double half = capsule.CapsuleSegmentHalfLength, radius = capsule.Radius;
            var offset = origin - capsule.Position;
            double best = double.MaxValue;

            // The wall of the cylinder, only between the two ends of the segment.
            var flatDirection = direction - axis * Vector3D.Dot(direction, axis);
            var flatOffset = offset - axis * Vector3D.Dot(offset, axis);
            double a = flatDirection.MagnitudeSquared;
            double b = 2 * Vector3D.Dot(flatDirection, flatOffset);
            double discriminant = b * b - 4 * a * (flatOffset.MagnitudeSquared - radius * radius);
            if (a > 1e-12 && discriminant >= 0)
            {
                double root = Math.Sqrt(discriminant);
                for (int sign = -1; sign <= 1; sign += 2)
                {
                    double t = (-b + sign * root) / (2 * a);
                    if (t >= 0 && t < best && Math.Abs(Vector3D.Dot(offset + direction * t, axis)) <= half)
                        best = t;
                }
            }

            // The two caps, only their outer halves.
            for (int end = -1; end <= 1; end += 2)
            {
                var oc = offset - axis * (end * half);
                double qa = direction.MagnitudeSquared;
                double qb = 2 * Vector3D.Dot(oc, direction);
                double q = qb * qb - 4 * qa * (oc.MagnitudeSquared - radius * radius);
                if (q < 0) continue;
                double root = Math.Sqrt(q);
                for (int sign = -1; sign <= 1; sign += 2)
                {
                    double t = (-qb + sign * root) / (2 * qa);
                    if (t >= 0 && t < best && end * Vector3D.Dot(offset + direction * t, axis) >= half)
                        best = t;
                }
            }

            if (best > maxDistance)
                return false;

            hitDistance = best;
            hitPoint = origin + direction * best;
            hitNormal = (hitPoint - ClosestPointOnAxis(capsule, hitPoint)).Normalized;
            return true;
        }
    }
}
