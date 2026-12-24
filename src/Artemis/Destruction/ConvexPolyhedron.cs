using System;
using System.Collections.Generic;
using Artemis.Core;

namespace Artemis.Destruction
{
    /// <summary>One planar face of a <see cref="ConvexPolyhedron"/>.</summary>
    public readonly struct ConvexFace
    {
        /// <summary>Vertex indices, counter-clockwise when seen from outside.</summary>
        public int[] Indices { get; }

        /// <summary>Unit normal, pointing outwards.</summary>
        public Vector3D Normal { get; }

        /// <summary>
        /// Where the face comes from. Faces of the starting solid keep the tag they were built with; a face made by
        /// <see cref="ConvexPolyhedron.Clip"/> takes the tag passed to the cut.
        /// </summary>
        public int Tag { get; }

        /// <summary>Creates a face.</summary>
        public ConvexFace(int[] indices, Vector3D normal, int tag)
        {
            Indices = indices;
            Normal = normal;
            Tag = tag;
        }
    }

    /// <summary>
    /// Immutable convex solid that can be cut by planes: the building block of true Voronoi fracture.
    /// Only additions, multiplications, divisions and square roots are used, so the same input gives the same bits on
    /// every IEEE 754 machine (useful for lockstep networking and replays).
    /// </summary>
    public sealed class ConvexPolyhedron
    {
        private readonly Vector3D[] _vertices;
        private readonly ConvexFace[] _faces;

        private ConvexPolyhedron(Vector3D[] vertices, ConvexFace[] faces)
        {
            _vertices = vertices;
            _faces = faces;
            var min = vertices[0];
            var max = vertices[0];
            foreach (var v in vertices)
            {
                min = new Vector3D(Math.Min(min.X, v.X), Math.Min(min.Y, v.Y), Math.Min(min.Z, v.Z));
                max = new Vector3D(Math.Max(max.X, v.X), Math.Max(max.Y, v.Y), Math.Max(max.Z, v.Z));
            }
            Min = min;
            Max = max;

            // Tetrahedra from the first vertex: relative coordinates keep the sums accurate far from the origin.
            var origin = vertices[0];
            double six = 0;
            var weighted = Vector3D.Zero;
            foreach (var f in faces)
            {
                var a = vertices[f.Indices[0]] - origin;
                for (int i = 2; i < f.Indices.Length; i++)
                {
                    var b = vertices[f.Indices[i - 1]] - origin;
                    var c = vertices[f.Indices[i]] - origin;
                    double v = Vector3D.Dot(a, Vector3D.Cross(b, c));
                    six += v;
                    weighted += (a + b + c) * v;
                }
            }
            Volume = six / 6;
            Centroid = six > 1e-30 ? origin + weighted / (4 * six) : (min + max) * 0.5;
        }

        /// <summary>Vertices.</summary>
        public IReadOnlyList<Vector3D> Vertices => _vertices;

        /// <summary>Faces.</summary>
        public IReadOnlyList<ConvexFace> Faces => _faces;

        /// <summary>Volume.</summary>
        public double Volume { get; }

        /// <summary>Centre of mass at uniform density.</summary>
        public Vector3D Centroid { get; }

        /// <summary>Lower corner of the axis-aligned bounding box.</summary>
        public Vector3D Min { get; }

        /// <summary>Upper corner of the axis-aligned bounding box.</summary>
        public Vector3D Max { get; }

        /// <summary>
        /// Builds a solid from vertices and faces. Each face must be planar and convex; its winding is fixed so that
        /// normals point outwards. The solid must be convex: this is not checked.
        /// </summary>
        /// <param name="vertices">Vertices.</param>
        /// <param name="faces">Vertex loops; face <c>i</c> gets tag <c>i</c>.</param>
        public static ConvexPolyhedron Create(IReadOnlyList<Vector3D> vertices, IReadOnlyList<int[]> faces)
        {
            if (vertices == null) throw new ArgumentNullException(nameof(vertices));
            if (faces == null) throw new ArgumentNullException(nameof(faces));
            if (vertices.Count < 4 || faces.Count < 4) throw new ArgumentException("A solid needs at least 4 vertices and 4 faces.");
            var v = new Vector3D[vertices.Count];
            var centre = Vector3D.Zero;
            for (int i = 0; i < v.Length; i++)
            {
                v[i] = vertices[i];
                centre += v[i];
            }
            centre /= v.Length;
            var list = new ConvexFace[faces.Count];
            for (int i = 0; i < list.Length; i++)
            {
                var loop = (int[])faces[i].Clone();
                if (loop.Length < 3) throw new ArgumentException("A face needs at least 3 vertices.");
                var n = LoopNormal(v, loop);
                if (Vector3D.Dot(n, v[loop[0]] - centre) < 0)
                {
                    Array.Reverse(loop);
                    n = -n;
                }
                list[i] = new ConvexFace(loop, n, i);
            }
            return new ConvexPolyhedron(v, list);
        }

        /// <summary>Axis-aligned box. Face tags: 0 +X, 1 -X, 2 +Y, 3 -Y, 4 +Z, 5 -Z.</summary>
        public static ConvexPolyhedron Box(Vector3D min, Vector3D max)
        {
            var v = new Vector3D[8];
            for (int i = 0; i < 8; i++)
                v[i] = new Vector3D((i & 1) == 0 ? min.X : max.X, (i & 2) == 0 ? min.Y : max.Y, (i & 4) == 0 ? min.Z : max.Z);
            return Create(v, new[]
            {
                new[] { 1, 3, 7, 5 }, new[] { 0, 4, 6, 2 }, new[] { 2, 6, 7, 3 },
                new[] { 0, 1, 5, 4 }, new[] { 4, 5, 7, 6 }, new[] { 0, 2, 3, 1 },
            });
        }

        /// <summary>
        /// The part of the solid on the inner side of a plane, i.e. where <c>dot(normal, p) &lt;= distance</c>.
        /// </summary>
        /// <param name="normal">Plane normal (any length but zero).</param>
        /// <param name="distance">Plane distance, in units of <paramref name="normal"/>.</param>
        /// <param name="tag">Tag of the new face.</param>
        /// <returns>The same object if the plane does not touch it, null if nothing is left.</returns>
        public ConvexPolyhedron? Clip(Vector3D normal, double distance, int tag = -1)
        {
            double length = normal.Magnitude;
            if (length < 1e-300) return this;
            normal /= length;
            distance /= length;

            var size = Max - Min;
            double eps = 1e-9 * Math.Max(size.X, Math.Max(size.Y, size.Z));
            int n = _vertices.Length;
            var side = new double[n];
            double lowest = double.MaxValue, highest = double.MinValue;
            for (int i = 0; i < n; i++)
            {
                double s = Vector3D.Dot(normal, _vertices[i]) - distance;
                if (Math.Abs(s) <= eps) s = 0;
                side[i] = s;
                lowest = Math.Min(lowest, s);
                highest = Math.Max(highest, s);
            }
            if (highest <= 0) return this;
            if (lowest >= 0) return null;

            var vertices = new List<Vector3D>(n + 4);
            var map = new int[n];
            var cap = new List<int>();
            for (int i = 0; i < n; i++)
            {
                map[i] = -1;
                if (side[i] > 0) continue;
                map[i] = vertices.Count;
                if (side[i] == 0) cap.Add(vertices.Count);
                vertices.Add(_vertices[i]);
            }

            var cuts = new Dictionary<long, int>();
            var faces = new List<ConvexFace>(_faces.Length + 1);
            var loop = new List<int>();
            foreach (var f in _faces)
            {
                loop.Clear();
                var idx = f.Indices;
                for (int i = 0; i < idx.Length; i++)
                {
                    int a = idx[i], b = idx[(i + 1) % idx.Length];
                    if (side[a] <= 0) loop.Add(map[a]);
                    if (side[a] * side[b] >= 0) continue;
                    // Each edge belongs to two faces: the shared cut point must be one vertex.
                    int lo = Math.Min(a, b), hi = Math.Max(a, b);
                    long key = ((long)lo << 32) | (uint)hi;
                    if (!cuts.TryGetValue(key, out int k))
                    {
                        double t = side[lo] / (side[lo] - side[hi]);
                        k = vertices.Count;
                        vertices.Add(_vertices[lo] + (_vertices[hi] - _vertices[lo]) * t);
                        cap.Add(k);
                        cuts[key] = k;
                    }
                    loop.Add(k);
                }
                if (loop.Count >= 3) faces.Add(new ConvexFace(loop.ToArray(), f.Normal, f.Tag));
            }

            if (cap.Count < 3 || faces.Count < 3) return null;
            faces.Add(new ConvexFace(Around(vertices, cap, normal), normal, tag));
            var result = new ConvexPolyhedron(vertices.ToArray(), faces.ToArray());
            return result.Volume > 1e-12 * size.X * size.Y * size.Z ? result : null;
        }

        /// <summary>True if the point is inside or on the surface.</summary>
        public bool Contains(Vector3D p, double tolerance = 1e-9)
        {
            foreach (var f in _faces)
                if (Vector3D.Dot(f.Normal, p - _vertices[f.Indices[0]]) > tolerance) return false;
            return true;
        }

        /// <summary>The same solid stretched along the axes (positive factors) and then moved.</summary>
        public ConvexPolyhedron Transformed(Vector3D scale, Vector3D offset)
        {
            var v = new Vector3D[_vertices.Length];
            for (int i = 0; i < v.Length; i++)
                v[i] = new Vector3D(_vertices[i].X * scale.X, _vertices[i].Y * scale.Y, _vertices[i].Z * scale.Z) + offset;
            var faces = new ConvexFace[_faces.Length];
            for (int i = 0; i < faces.Length; i++)
            {
                var n = _faces[i].Normal;
                faces[i] = new ConvexFace(_faces[i].Indices, new Vector3D(n.X / scale.X, n.Y / scale.Y, n.Z / scale.Z).Normalized, _faces[i].Tag);
            }
            return new ConvexPolyhedron(v, faces);
        }

        /// <summary>Area-weighted normal of a loop (Newell), robust to nearly collinear corners.</summary>
        private static Vector3D LoopNormal(IReadOnlyList<Vector3D> v, int[] loop)
        {
            var sum = Vector3D.Zero;
            var o = v[loop[0]];
            for (int i = 2; i < loop.Length; i++) sum += Vector3D.Cross(v[loop[i - 1]] - o, v[loop[i]] - o);
            return sum.Normalized;
        }

        /// <summary>Orders the points of a convex polygon counter-clockwise around the normal, without trigonometry.</summary>
        private static int[] Around(List<Vector3D> v, List<int> points, Vector3D normal)
        {
            var centre = Vector3D.Zero;
            foreach (int i in points) centre += v[i];
            centre /= points.Count;
            var u = Math.Abs(normal.X) < 0.6 ? new Vector3D(1, 0, 0) : new Vector3D(0, 1, 0);
            u = Vector3D.Cross(normal, u).Normalized;
            var w = Vector3D.Cross(normal, u);
            var order = new int[points.Count];
            var angle = new double[order.Length];
            for (int i = 0; i < order.Length; i++)
            {
                order[i] = points[i];
                var d = v[points[i]] - centre;
                double x = Vector3D.Dot(d, u), y = Vector3D.Dot(d, w), r = Math.Abs(x) + Math.Abs(y);
                // "Diamond angle": grows like the true angle, 0..4.
                angle[i] = r < 1e-300 ? 0 : y >= 0 ? 1 - x / r : 3 + x / r;
            }
            Array.Sort(angle, order);
            return order;
        }
    }
}
