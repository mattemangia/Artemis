using System;
using System.Collections.Generic;
using System.IO;
using System.Numerics;
using Artemis.Matter.Meshes;

namespace Artemis.Particles
{
    /// <summary>
    /// A triangle mesh: vertex positions plus three vertex indices per triangle.
    /// </summary>
    public sealed class TriangleMesh
    {
        /// <summary>Vertex positions.</summary>
        public List<Vector3> Vertices { get; } = new();

        /// <summary>Triangle list: three indices into <see cref="Vertices"/> per triangle.</summary>
        public List<int> Indices { get; } = new();

        /// <summary>Number of triangles.</summary>
        public int TriangleCount => Indices.Count / 3;

        /// <summary>
        /// Problems met while loading or sampling the mesh: rejected faces, unusable
        /// triangles, parts thinner than the sampling distance.
        /// </summary>
        public List<string> Warnings { get; } = new();

        /// <summary>
        /// Axis-aligned bounds of the vertices used by triangles (all vertices when there
        /// are none). Non-finite and absurdly large coordinates are ignored.
        /// </summary>
        public (Vector3 Min, Vector3 Max) GetBounds()
        {
            var min = new Vector3(float.MaxValue);
            var max = new Vector3(float.MinValue);
            int count = Indices.Count > 0 ? Indices.Count : Vertices.Count;
            for (int i = 0; i < count; i++)
            {
                int v = Indices.Count > 0 ? Indices[i] : i;
                if (v < 0 || v >= Vertices.Count || !MeshTopology.Usable(Vertices[v]))
                    continue;
                min = Vector3.Min(min, Vertices[v]);
                max = Vector3.Max(max, Vertices[v]);
            }
            return min.X > max.X ? (Vector3.Zero, Vector3.Zero) : (min, max);
        }

        /// <summary>
        /// Scales and moves the mesh in place: <c>v = v * scale + offset</c>.
        /// </summary>
        public TriangleMesh Transform(float scale, Vector3 offset)
        {
            for (int i = 0; i < Vertices.Count; i++)
                Vertices[i] = Vertices[i] * scale + offset;
            return this;
        }

        /// <summary>
        /// Loads the geometry of a Wavefront OBJ file. Only the geometry is kept;
        /// polygons are split into triangles (concave ones by ear clipping) and faces
        /// with invalid vertex indices are dropped and listed in <see cref="Warnings"/>.
        /// Use <see cref="MeshImporter"/> to also get groups, materials and colours.
        /// </summary>
        /// <exception cref="FormatException">A number cannot be read; the message gives the line.</exception>
        public static TriangleMesh LoadObj(string path)
        {
            using var reader = new StreamReader(path);
            return ParseObj(reader);
        }

        /// <summary>
        /// Parses Wavefront OBJ text. See <see cref="LoadObj"/>.
        /// </summary>
        public static TriangleMesh ParseObj(string text)
        {
            using var reader = new StringReader(text);
            return ParseObj(reader);
        }

        /// <summary>
        /// Parses Wavefront OBJ text from a reader. See <see cref="LoadObj"/>.
        /// </summary>
        public static TriangleMesh ParseObj(TextReader reader)
        {
            var model = new ImportedMesh { Format = "obj" };
            var unlimited = new MeshImportOptions { MaxVertices = int.MaxValue, MaxTriangles = int.MaxValue };
            ObjReader.Parse(reader, model, unlimited, keepVertices: true);
            var mesh = new TriangleMesh();
            mesh.Vertices.AddRange(model.Positions);
            mesh.Indices.AddRange(model.Indices);
            mesh.Warnings.AddRange(model.Warnings);
            return mesh;
        }

        /// <summary>
        /// Creates an axis-aligned box mesh (12 triangles).
        /// </summary>
        public static TriangleMesh CreateBox(Vector3 min, Vector3 max)
        {
            var mesh = new TriangleMesh();
            for (int i = 0; i < 8; i++)
            {
                mesh.Vertices.Add(new Vector3(
                    (i & 1) == 0 ? min.X : max.X,
                    (i & 2) == 0 ? min.Y : max.Y,
                    (i & 4) == 0 ? min.Z : max.Z));
            }

            mesh.Indices.AddRange(new[]
            {
                0, 2, 1, 1, 2, 3,  4, 5, 6, 5, 7, 6,
                0, 1, 4, 1, 5, 4,  2, 6, 3, 3, 6, 7,
                0, 4, 2, 2, 4, 6,  1, 3, 5, 3, 7, 5
            });
            return mesh;
        }

        /// <summary>
        /// Creates a closed surface of revolution around the Y axis from a profile of
        /// (radius, height) points, for example a vase or a drinking glass. With
        /// <paramref name="wallThickness"/> greater than zero the shape is hollow: the
        /// profile is the outer wall and an inner wall is added, leaving the top open
        /// and a solid base of the same thickness.
        /// </summary>
        public static TriangleMesh CreateLathe(IReadOnlyList<Vector2> profile, int segments = 32, float wallThickness = 0)
        {
            if (profile == null || profile.Count < 2)
                throw new ArgumentException("The profile needs at least two points.", nameof(profile));
            if (segments < 3)
                throw new ArgumentOutOfRangeException(nameof(segments));

            // Closed outline in the (radius, height) half plane, starting and ending
            // on the axis: outer wall bottom-up, then the inner wall top-down.
            var outline = new List<Vector2> { new(0, profile[0].Y) };
            outline.AddRange(profile);

            if (wallThickness > 0)
            {
                float floor = profile[0].Y + wallThickness;
                for (int i = profile.Count - 1; i >= 0; i--)
                {
                    float radius = Math.Max(profile[i].X - wallThickness, 0);
                    float height = Math.Max(profile[i].Y, floor);
                    if (radius > 0)
                        outline.Add(new Vector2(radius, height));
                }
                outline.Add(new Vector2(0, floor));
            }
            else
            {
                outline.Add(new Vector2(0, profile[profile.Count - 1].Y));
            }

            var mesh = new TriangleMesh();
            for (int p = 0; p < outline.Count; p++)
            {
                for (int s = 0; s < segments; s++)
                {
                    double angle = 2 * Math.PI * s / segments;
                    mesh.Vertices.Add(new Vector3(
                        outline[p].X * (float)Math.Cos(angle),
                        outline[p].Y,
                        outline[p].X * (float)Math.Sin(angle)));
                }
            }

            for (int p = 0; p + 1 < outline.Count; p++)
            {
                for (int s = 0; s < segments; s++)
                {
                    int a = p * segments + s;
                    int b = p * segments + (s + 1) % segments;
                    int c = a + segments;
                    int d = b + segments;

                    // Rings on the axis collapse to a point: skip the empty triangle.
                    if (outline[p].X > 0) { mesh.Indices.Add(a); mesh.Indices.Add(c); mesh.Indices.Add(b); }
                    if (outline[p + 1].X > 0) { mesh.Indices.Add(b); mesh.Indices.Add(c); mesh.Indices.Add(d); }
                }
            }

            return mesh;
        }
    }

    /// <summary>
    /// Turns triangle meshes into particle positions, so that a model can be rebuilt
    /// out of grains and then crumble, erode or shatter.
    /// </summary>
    public static class MeshSampler
    {
        /// <summary>
        /// Fills the volume enclosed by a mesh with points on a regular grid.
        /// <para>
        /// Rays are cast along all three axes and each point is judged by majority, using
        /// the winding number (overlapping parts stay full, inner shells stay hollow,
        /// inverted parts are corrected) backed by parity, so small holes and wrongly
        /// oriented faces are tolerated. Large open surfaces enclose nothing: use
        /// <see cref="SampleSurface"/> for those. Features thinner than the spacing are
        /// reported in <see cref="TriangleMesh.Warnings"/>.
        /// </para>
        /// </summary>
        /// <param name="mesh">The mesh to fill.</param>
        /// <param name="spacing">Distance between neighbouring points (one particle diameter).</param>
        /// <param name="maxPoints">Stop after this many points.</param>
        /// <exception cref="ArgumentException">The spacing is too small for the size of the mesh.</exception>
        public static List<Vector3> FillVolume(TriangleMesh mesh, float spacing, int maxPoints = int.MaxValue) =>
            FillVolume(mesh, spacing, maxPoints, keepThinSheets: false);

        /// <summary>
        /// Like <see cref="FillVolume(TriangleMesh, float, int)"/>; with
        /// <paramref name="keepThinSheets"/>, pieces thinner than the spacing are kept as a
        /// layer of points along their surface instead of vanishing.
        /// </summary>
        public static List<Vector3> FillVolume(TriangleMesh mesh, float spacing, int maxPoints, bool keepThinSheets)
        {
            if (mesh == null) throw new ArgumentNullException(nameof(mesh));
            if (!(spacing > 0) || float.IsInfinity(spacing)) throw new ArgumentOutOfRangeException(nameof(spacing));

            var points = new List<Vector3>();
            var clean = MeshTopology.Build(mesh.Vertices, mesh.Indices);
            if (clean.Defects.InvalidTriangles > 0)
                Warn(mesh, $"{clean.Defects.InvalidTriangles} triangles with invalid vertices ignored.");
            if (clean.Count == 0 || maxPoints <= 0)
                return points;

            Vector3 size = clean.Max - clean.Min;
            double cx = Math.Max(1, Math.Ceiling(size.X / (double)spacing));
            double cy = Math.Max(1, Math.Ceiling(size.Y / (double)spacing));
            double cz = Math.Max(1, Math.Ceiling(size.Z / (double)spacing));
            if (cx * cy * cz > SampleGrid.MaxCells)
                throw new ArgumentException(
                    $"A spacing of {spacing} needs {cx * cy * cz:E1} grid cells for this mesh (limit {SampleGrid.MaxCells:E0}): use a larger spacing.",
                    nameof(spacing));

            var grid = new SampleGrid(clean.Min + new Vector3(spacing * 0.5f), spacing, (int)cx, (int)cy, (int)cz);
            bool[] inside = MeshRaster.Inside(clean.Vertices, clean.Triangles, grid);

            // Pieces whose mean thickness is below the spacing may fall between the samples.
            var thin = new bool[clean.Defects.Components];
            int pieces = 0;
            for (int c = 0; c < thin.Length; c++)
                if (2 * Math.Abs(clean.ComponentVolume[c]) < spacing * clean.ComponentArea[c])
                {
                    thin[c] = true;
                    pieces++;
                }
            if (pieces > 0 && keepThinSheets)
                AddSurfaceCells(clean, thin, grid, inside);

            for (int z = 0; z < grid.Nz; z++)
                for (int y = 0; y < grid.Ny; y++)
                    for (int x = 0; x < grid.Nx; x++)
                    {
                        if (!inside[grid.Index(x, y, z)]) continue;
                        points.Add(grid.Point(x, y, z));
                        if (points.Count >= maxPoints) return points;
                    }

            if (pieces > 0 && !keepThinSheets)
                Warn(mesh, $"{pieces} pieces thinner than the spacing may be missing; keep them as surface layers or use a smaller spacing.");
            else if (points.Count == 0)
                Warn(mesh, "The mesh encloses no volume at this spacing.");
            return points;
        }

        private static void Warn(TriangleMesh mesh, string text)
        {
            if (!mesh.Warnings.Contains(text)) mesh.Warnings.Add(text);
        }

        private static void AddSurfaceCells(MeshTopology clean, bool[] thin, in SampleGrid grid, bool[] inside)
        {
            for (int t = 0; t < clean.Count; t++)
            {
                if (!thin[clean.Component[t]]) continue;
                Vector3 a = clean.Vertices[clean.Triangles[3 * t]];
                Vector3 b = clean.Vertices[clean.Triangles[3 * t + 1]];
                Vector3 c = clean.Vertices[clean.Triangles[3 * t + 2]];
                float longest = Math.Max((b - a).Length(), Math.Max((c - a).Length(), (c - b).Length()));
                int steps = Math.Max(1, (int)Math.Min(8192, Math.Ceiling(longest / (grid.Step * 0.5f))));
                for (int i = 0; i <= steps; i++)
                    for (int j = 0; i + j <= steps; j++)
                    {
                        Vector3 p = a + (b - a) * ((float)i / steps) + (c - a) * ((float)j / steps) - grid.Origin;
                        int x = Math.Max(0, Math.Min(grid.Nx - 1, (int)Math.Floor(p.X / grid.Step + 0.5f)));
                        int y = Math.Max(0, Math.Min(grid.Ny - 1, (int)Math.Floor(p.Y / grid.Step + 0.5f)));
                        int z = Math.Max(0, Math.Min(grid.Nz - 1, (int)Math.Floor(p.Z / grid.Step + 0.5f)));
                        inside[grid.Index(x, y, z)] = true;
                    }
            }
        }

        /// <summary>
        /// Covers the surface of a mesh with points roughly <paramref name="spacing"/>
        /// apart. Works for open meshes as well; use it for shells, or when a model is
        /// too large to fill solid.
        /// </summary>
        public static List<Vector3> SampleSurface(TriangleMesh mesh, float spacing, int maxPoints = int.MaxValue)
        {
            if (mesh == null) throw new ArgumentNullException(nameof(mesh));
            if (!(spacing > 0) || float.IsInfinity(spacing)) throw new ArgumentOutOfRangeException(nameof(spacing));

            var points = new List<Vector3>();
            var (low, high) = mesh.GetBounds();
            float farthest = Math.Max(Vector3.Abs(low).Length(), Vector3.Abs(high).Length());
            if (farthest / spacing > 5e8f || (high - low).Length() / spacing > 5e7f)
                throw new ArgumentException("The spacing is too small for the size of the mesh.", nameof(spacing));
            var occupied = new HashSet<(int, int, int)>();
            float inv = 1f / spacing;
            var vertices = mesh.Vertices;
            var indices = mesh.Indices;

            for (int t = 0; t < indices.Count; t += 3)
            {
                int i0 = indices[t], i1 = indices[t + 1], i2 = indices[t + 2];
                if (i0 < 0 || i1 < 0 || i2 < 0 || i0 >= vertices.Count || i1 >= vertices.Count || i2 >= vertices.Count)
                    continue;
                var a = vertices[i0];
                var b = vertices[i1];
                var c = vertices[i2];
                if (!MeshTopology.Usable(a) || !MeshTopology.Usable(b) || !MeshTopology.Usable(c))
                    continue;

                float longest = Math.Max((b - a).Length(), Math.Max((c - a).Length(), (c - b).Length()));
                int steps = Math.Max(1, (int)Math.Ceiling(longest / (spacing * 0.5f)));

                for (int i = 0; i <= steps; i++)
                {
                    for (int j = 0; i + j <= steps; j++)
                    {
                        float u = (float)i / steps, v = (float)j / steps;
                        var p = a + (b - a) * u + (c - a) * v;

                        // One point per grid cell keeps the density even where
                        // triangles are small or overlap.
                        var cell = ((int)MathF.Floor(p.X * inv), (int)MathF.Floor(p.Y * inv), (int)MathF.Floor(p.Z * inv));
                        if (!occupied.Add(cell))
                            continue;

                        points.Add(new Vector3((cell.Item1 + 0.5f) * spacing, (cell.Item2 + 0.5f) * spacing, (cell.Item3 + 0.5f) * spacing));
                        if (points.Count >= maxPoints)
                            return points;
                    }
                }
            }

            return points;
        }
    }
}
