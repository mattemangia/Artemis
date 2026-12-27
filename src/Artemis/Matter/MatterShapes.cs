using System;
using System.Numerics;
using Quaternion = System.Numerics.Quaternion;
using Vector2 = System.Numerics.Vector2;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter
{
    /// <summary>
    /// A solid described in its own frame, centred on the origin. Shapes of revolution
    /// use +X as their axis, which is also the direction projectiles fly in. In a 2D
    /// world only the z = 0 section is used.
    /// </summary>
    public interface IMatterShape
    {
        /// <summary>Whether a local point is inside the solid.</summary>
        bool Contains(Vector3 local);
        /// <summary>Half size of the bounding box centred on the origin.</summary>
        Vector3 HalfExtents { get; }
    }

    /// <summary>
    /// A shape with members thinner than the lattice can hold rigid: two layers of touching particles
    /// fold like a chain, so their faces get the long bonds that slender wood has.
    /// </summary>
    public interface ISlenderShape : IMatterShape
    {
        /// <summary>Whether the particle at a local point belongs to such a member.</summary>
        bool Stiffened(Vector3 local);
    }

    /// <summary>
    /// A shape that knows the timber it is built of. Without it the grain runs the long way of the wood around
    /// each particle, and what touches is of one piece.
    /// </summary>
    public interface ITimberShape : IMatterShape
    {
        /// <summary>
        /// The board or beam a local point belongs to, any number of its own, and the direction of its grain
        /// (zero: the long way of the wood around it). Where two of them meet the wood is only nailed, unless both are
        /// <c>Framed</c>: beams joined by a carpenter hold like the wood itself.
        /// </summary>
        (int Member, Vector3 Grain, bool Framed) TimberAt(Vector3 local);
    }

    /// <summary>Axis aligned box given by its full size.</summary>
    public sealed class BoxShape : IMatterShape
    {
        /// <inheritdoc/>
        public Vector3 HalfExtents { get; }
        /// <summary>Creates a box from its full width, height and depth.</summary>
        public BoxShape(float width, float height, float depth = 0f) => HalfExtents = new Vector3(width, height, depth) * 0.5f;
        /// <inheritdoc/>
        public bool Contains(Vector3 p) =>
            Math.Abs(p.X) <= HalfExtents.X && Math.Abs(p.Y) <= HalfExtents.Y && Math.Abs(p.Z) <= HalfExtents.Z;
    }

    /// <summary>Sphere (a disc in 2D).</summary>
    public sealed class SphereShape : IMatterShape
    {
        private readonly float _r;
        /// <summary>Creates a sphere.</summary>
        public SphereShape(float radius) => _r = radius;
        /// <inheritdoc/>
        public Vector3 HalfExtents => new Vector3(_r);
        /// <inheritdoc/>
        public bool Contains(Vector3 p) => p.LengthSquared() <= _r * _r;
    }

    /// <summary>Surface of revolution about +X given by radius against x.</summary>
    public sealed class LatheShape : IMatterShape
    {
        private readonly float[] _x, _outer, _inner;

        /// <summary>
        /// Creates a lathe solid. The profile lists (x, outerRadius, innerRadius) with
        /// increasing x; radii are interpolated linearly.
        /// </summary>
        public LatheShape(params (float x, float outer, float inner)[] profile)
        {
            if (profile.Length < 2) throw new ArgumentException("A profile needs two points.", nameof(profile));
            _x = new float[profile.Length];
            _outer = new float[profile.Length];
            _inner = new float[profile.Length];
            float r = 0;
            for (int i = 0; i < profile.Length; i++)
            {
                _x[i] = profile[i].x;
                _outer[i] = profile[i].outer;
                _inner[i] = profile[i].inner;
                r = Math.Max(r, profile[i].outer);
            }
            HalfExtents = new Vector3(Math.Max(Math.Abs(_x[0]), Math.Abs(_x[_x.Length - 1])), r, r);
        }

        /// <inheritdoc/>
        public Vector3 HalfExtents { get; }

        /// <inheritdoc/>
        public bool Contains(Vector3 p)
        {
            if (p.X < _x[0] || p.X > _x[_x.Length - 1]) return false;
            int i = 1;
            while (i < _x.Length - 1 && p.X > _x[i]) i++;
            float span = _x[i] - _x[i - 1];
            float t = span > 0 ? (p.X - _x[i - 1]) / span : 0;
            float outer = _outer[i - 1] + t * (_outer[i] - _outer[i - 1]);
            float inner = _inner[i - 1] + t * (_inner[i] - _inner[i - 1]);
            float r = (float)Math.Sqrt(p.Y * p.Y + p.Z * p.Z);
            return r <= outer && (inner <= 0 || r >= inner);
        }
    }

    /// <summary>Factories for the common shapes of revolution (axis +X).</summary>
    public static class MatterShapes
    {
        /// <summary>Solid cylinder.</summary>
        public static IMatterShape Cylinder(float radius, float length) =>
            new LatheShape((-length / 2, radius, 0), (length / 2, radius, 0));

        /// <summary>Hollow tube.</summary>
        public static IMatterShape Tube(float outerRadius, float innerRadius, float length) =>
            new LatheShape((-length / 2, outerRadius, innerRadius), (length / 2, outerRadius, innerRadius));

        /// <summary>Cone or truncated cone, base at -X.</summary>
        public static IMatterShape Cone(float baseRadius, float length, float tipRadius = 0f) =>
            new LatheShape((-length / 2, baseRadius, 0), (length / 2, tipRadius, 0));

        /// <summary>Capsule of total length <paramref name="length"/>.</summary>
        public static IMatterShape Capsule(float radius, float length) => new CapsuleShape(radius, length);

        /// <summary>Bullet: a cylinder closed towards +X by a rounded ogive nose.</summary>
        public static IMatterShape Ogive(float radius, float length, float noseLength, float tipRadius = 0f)
        {
            noseLength = Math.Min(noseLength, length);
            const int steps = 10;
            var profile = new (float, float, float)[steps + 2];
            profile[0] = (-length / 2, radius, 0);
            for (int i = 0; i <= steps; i++)
            {
                float t = i / (float)steps;
                float r = tipRadius + (radius - tipRadius) * (float)Math.Sqrt(Math.Max(0, 1 - t * t));
                profile[i + 1] = (length / 2 - noseLength + noseLength * t, r, 0);
            }
            return new LatheShape(profile);
        }

        private sealed class CapsuleShape : IMatterShape
        {
            private readonly float _r, _half;
            public CapsuleShape(float r, float length) { _r = r; _half = Math.Max(0, length / 2 - r); }
            public Vector3 HalfExtents => new Vector3(_half + _r, _r, _r);
            public bool Contains(Vector3 p)
            {
                float x = p.X - Math.Max(-_half, Math.Min(_half, p.X));
                return x * x + p.Y * p.Y + p.Z * p.Z <= _r * _r;
            }
        }
    }

    /// <summary>A polygon in the XY plane extruded along Z.</summary>
    public sealed class PolygonShape : IMatterShape
    {
        private readonly Vector2[] _points;
        private readonly float _halfDepth;

        /// <summary>Creates an extruded polygon.</summary>
        public PolygonShape(Vector2[] points, float depth = 0f)
        {
            _points = (Vector2[])points.Clone();
            _halfDepth = depth * 0.5f;
            float x = 0, y = 0;
            foreach (var p in _points) { x = Math.Max(x, Math.Abs(p.X)); y = Math.Max(y, Math.Abs(p.Y)); }
            HalfExtents = new Vector3(x, y, _halfDepth);
        }

        /// <inheritdoc/>
        public Vector3 HalfExtents { get; }

        /// <inheritdoc/>
        public bool Contains(Vector3 p)
        {
            if (Math.Abs(p.Z) > _halfDepth) return false;
            bool inside = false;
            for (int i = 0, j = _points.Length - 1; i < _points.Length; j = i++)
            {
                Vector2 a = _points[i], b = _points[j];
                if ((a.Y > p.Y) != (b.Y > p.Y) && p.X < (b.X - a.X) * (p.Y - a.Y) / (b.Y - a.Y) + a.X)
                    inside = !inside;
            }
            return inside;
        }
    }

    /// <summary>A shape moved and rotated inside its parent frame.</summary>
    public sealed class TransformedShape : IMatterShape
    {
        private readonly IMatterShape _shape;
        private readonly Vector3 _offset;
        private readonly Quaternion _inverse;

        /// <summary>Places a shape at an offset with a rotation.</summary>
        public TransformedShape(IMatterShape shape, Vector3 offset, Quaternion? rotation = null)
        {
            _shape = shape;
            _offset = offset;
            var q = rotation ?? Quaternion.Identity;
            _inverse = Quaternion.Conjugate(q);
            var h = shape.HalfExtents;
            var x = Vector3.Abs(Vector3.Transform(new Vector3(h.X, 0, 0), q));
            var y = Vector3.Abs(Vector3.Transform(new Vector3(0, h.Y, 0), q));
            var z = Vector3.Abs(Vector3.Transform(new Vector3(0, 0, h.Z), q));
            HalfExtents = Vector3.Abs(offset) + x + y + z;
        }

        /// <inheritdoc/>
        public Vector3 HalfExtents { get; }
        /// <inheritdoc/>
        public bool Contains(Vector3 p) => _shape.Contains(Vector3.Transform(p - _offset, _inverse));
    }

    /// <summary>
    /// The outer wall of a shape, a given thickness deep: hollow tanks, barrels and
    /// vehicle hulls that cost only their surface in particles.
    /// </summary>
    public sealed class ShellShape : IMatterShape
    {
        private readonly IMatterShape _solid;
        private readonly float _t;
        private readonly bool _planar;

        /// <summary>Creates a shell. Use <paramref name="planar"/> in 2D worlds so the flat faces are not walls.</summary>
        public ShellShape(IMatterShape solid, float thickness, bool planar = false)
        {
            _solid = solid;
            _t = thickness;
            _planar = planar;
        }

        /// <inheritdoc/>
        public Vector3 HalfExtents => _solid.HalfExtents;

        /// <inheritdoc/>
        public bool Contains(Vector3 p)
        {
            if (!_solid.Contains(p)) return false;
            if (!_solid.Contains(p + new Vector3(_t, 0, 0)) || !_solid.Contains(p - new Vector3(_t, 0, 0))) return true;
            if (!_solid.Contains(p + new Vector3(0, _t, 0)) || !_solid.Contains(p - new Vector3(0, _t, 0))) return true;
            return !_planar && (!_solid.Contains(p + new Vector3(0, 0, _t)) || !_solid.Contains(p - new Vector3(0, 0, _t)));
        }
    }

    /// <summary>Union of shapes.</summary>
    public sealed class UnionShape : IMatterShape
    {
        private readonly IMatterShape[] _parts;
        /// <summary>Creates a union.</summary>
        public UnionShape(params IMatterShape[] parts)
        {
            _parts = parts;
            var h = Vector3.Zero;
            foreach (var p in parts) h = Vector3.Max(h, p.HalfExtents);
            HalfExtents = h;
        }
        /// <inheritdoc/>
        public Vector3 HalfExtents { get; }
        /// <inheritdoc/>
        public bool Contains(Vector3 p)
        {
            foreach (var part in _parts)
                if (part.Contains(p)) return true;
            return false;
        }
    }

    /// <summary>One shape minus another.</summary>
    public sealed class SubtractShape : IMatterShape
    {
        private readonly IMatterShape _a, _b;
        /// <summary>Creates a - b.</summary>
        public SubtractShape(IMatterShape a, IMatterShape b) { _a = a; _b = b; }
        /// <inheritdoc/>
        public Vector3 HalfExtents => _a.HalfExtents;
        /// <inheritdoc/>
        public bool Contains(Vector3 p) => _a.Contains(p) && !_b.Contains(p);
    }
}
