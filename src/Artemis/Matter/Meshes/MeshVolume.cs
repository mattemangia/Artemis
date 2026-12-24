using System;
using System.Collections.Generic;
using System.Threading;
using System.Threading.Tasks;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter.Meshes
{
    /// <summary>How a 3D model becomes a 2D body (the view is along Z).</summary>
    public enum MeshPlanarMode
    {
        /// <summary>The cross-section by a plane of constant Z.</summary>
        Section,
        /// <summary>Everything the model covers when seen along Z.</summary>
        Silhouette,
    }

    /// <summary>How a model is turned into a solid.</summary>
    public sealed class MeshVolumeSettings
    {
        /// <summary>Particle spacing the body will be built with, metres.</summary>
        public float Spacing { get; set; } = 0.05f;
        /// <summary>0 for a solid, otherwise the shell thickness, metres (at least two particles).</summary>
        public float Wall { get; set; }
        /// <summary>2 or 3.</summary>
        public int Dimensions { get; set; } = 3;
        /// <summary>Used in 2D.</summary>
        public MeshPlanarMode Planar { get; set; }
        /// <summary>Position of the section plane from the middle of the model, metres.</summary>
        public float SectionOffset { get; set; }
    }

    /// <summary>
    /// A model turned into voxels a third of the particle spacing wide: which part fills each
    /// one. Holes, flipped faces and overlapping parts are tolerated; sheets and walls thinner
    /// than two particles are thickened to two.
    /// </summary>
    public sealed class MeshVolume
    {
        private const int MaxVoxels3 = 12_000_000, MaxVoxels2 = 4_000_000;

        private SampleGrid _grid;
        private ushort[] _label = Array.Empty<ushort>(); // part + 1
        private int[] _owner = Array.Empty<int>();       // nearest model triangle

        private MeshVolume(MeshVolumeSettings settings) => Settings = settings;

        /// <summary>The settings used.</summary>
        public MeshVolumeSettings Settings { get; }
        /// <summary>Voxel size, metres.</summary>
        public float Voxel => _grid.Step;
        /// <summary>Defects of the surface.</summary>
        public MeshDefects Defects { get; private set; } = new MeshDefects();
        /// <summary>Filled volume in m³ (2D: area in m²).</summary>
        public float Volume { get; private set; }
        /// <summary>Fraction of the surface that had to be thickened to two particles.</summary>
        public float ThickenedFraction { get; private set; }
        /// <summary>Lower corner of the filled voxels.</summary>
        public Vector3 Min { get; private set; }
        /// <summary>Upper corner of the filled voxels.</summary>
        public Vector3 Max { get; private set; }
        private Vector3[] _partMin = Array.Empty<Vector3>(), _partMax = Array.Empty<Vector3>();

        /// <summary>Bounds of the voxels filled by one part; false when it fills none.</summary>
        public bool TryGetPartBounds(int part, out Vector3 min, out Vector3 max)
        {
            min = max = default;
            if (part < 0 || part >= _partMin.Length || _partMin[part].X > _partMax[part].X) return false;
            float v = _grid.Step;
            var half = new Vector3(v / 2, v / 2, Settings.Dimensions == 2 ? 0 : v / 2);
            min = _partMin[part] - half;
            max = _partMax[part] + half;
            return true;
        }

        /// <summary>Parts of the model that fill no voxel.</summary>
        public List<int> EmptyParts { get; } = new List<int>();

        /// <summary>The part filling a point of the model frame, or -1.</summary>
        public int PartAt(Vector3 p)
        {
            if (Settings.Dimensions == 2) p.Z = _grid.Origin.Z;
            return _grid.Find(p, out int i, out int j, out int k) ? _label[_grid.Index(i, j, k)] - 1 : -1;
        }

        /// <summary>The model triangle nearest to a filled point, or -1.</summary>
        public int TriangleAt(Vector3 p)
        {
            if (Settings.Dimensions == 2) p.Z = _grid.Origin.Z;
            if (!_grid.Find(p, out int i, out int j, out int k)) return -1;
            return _owner[_grid.Index(i, j, k)];
        }

        private struct Seed
        {
            public Vector3 Point, Normal;
            public float Distance;
            public int Cell, Triangle;
        }

        /// <summary>
        /// Voxelises a model already in metres (see <see cref="ImportedMesh.Transformed"/>).
        /// </summary>
        public static MeshVolume Build(ImportedMesh model, MeshVolumeSettings settings, CancellationToken cancel = default,
            IProgress<float>? progress = null)
        {
            if (model == null) throw new ArgumentNullException(nameof(model));
            if (settings == null) throw new ArgumentNullException(nameof(settings));
            float h = settings.Spacing;
            if (!(h > 0) || float.IsInfinity(h)) throw new MeshImportException("The particle spacing must be positive.");
            bool planar = settings.Dimensions == 2;

            progress?.Report(0);
            MeshTopology clean = MeshTopology.Build(model.Positions, model.Indices);
            if (clean.Count == 0) throw new MeshImportException("The model has no usable triangles.");
            var volume = new MeshVolume(settings) { Defects = clean.Defects };
            cancel.ThrowIfCancellationRequested();
            progress?.Report(0.15f);

            Vector3 min = clean.Min, max = clean.Max;
            float plane = (min.Z + max.Z) / 2 + settings.SectionOffset;
            float v = h / (planar ? 4f : 3f);
            float pad = 2 * h;
            Vector3 size = max - min + new Vector3(2 * pad);
            double limit = planar ? MaxVoxels2 : MaxVoxels3;
            double cells = planar ? (double)size.X * size.Y / ((double)v * v) : (double)size.X * size.Y * size.Z / ((double)v * v * v);
            if (cells > limit) v *= (float)Math.Pow(cells / limit, planar ? 0.5 : 1.0 / 3) * 1.001f;
            if (v > 1.5f * h) throw new MeshImportException("The model is too large for this particle spacing: use a larger spacing.");
            int nx = (int)Math.Ceiling(size.X / v), ny = (int)Math.Ceiling(size.Y / v), nz = planar ? 1 : (int)Math.Ceiling(size.Z / v);
            Vector3 centre = (min + max) / 2;
            // Off the round numbers, so that no sample sits exactly on a flat face of a regular model.
            var origin = centre - new Vector3(nx - 1, ny - 1, nz - 1) * (v / 2) - new Vector3(v * 0.0137f);
            if (planar) origin.Z = plane;
            var grid = volume._grid = new SampleGrid(origin, v, nx, ny, nz);

            var inside = planar ? new bool[grid.Length] : MeshRaster.Inside(clean.Vertices, clean.Triangles, grid, 3, cancel);
            var seeds = new List<Seed>();
            var seedOf = new int[grid.Length];
            for (int i = 0; i < seedOf.Length; i++) seedOf[i] = -1;
            long samples = 0;

            void AddSeed(Vector3 p, Vector3 n, int triangle)
            {
                Vector3 q = p;
                if (planar) q.Z = plane;
                if (!grid.Find(q, out int i, out int j, out int k)) return;
                int cell = grid.Index(i, j, k);
                float d = Vector3.DistanceSquared(q, grid.Point(i, j, k));
                var seed = new Seed { Point = q, Normal = n, Distance = d, Cell = cell, Triangle = triangle };
                int at = seedOf[cell];
                if (at < 0) { seedOf[cell] = seeds.Count; seeds.Add(seed); }
                else if (d < seeds[at].Distance) seeds[at] = seed;
            }

            void SampleSegment(Vector3 a, Vector3 b, int triangle)
            {
                Vector3 along = b - a;
                along.Z = 0;
                if (!(along.LengthSquared() > 0)) return;
                var n = Vector3.Normalize(new Vector3(along.Y, -along.X, 0));
                int steps = Math.Max(1, (int)Math.Min(100_000, Math.Ceiling(along.Length() / (0.7f * v))));
                samples += steps;
                if (samples > 40_000_000) throw new MeshImportException("The model has too much surface for this particle spacing.");
                for (int i = 0; i <= steps; i++) AddSeed(a + (b - a) * ((float)i / steps), n, triangle);
            }

            var walls = new List<Vector3>();           // 2D section: outline extruded along Z
            var wallTriangles = new List<int>();
            var wallSource = new List<int>();
            float[]? front = null;
            var silhouette = planar && settings.Planar == MeshPlanarMode.Silhouette ? new int[grid.Length] : null;
            if (silhouette != null)
            {
                front = new float[grid.Length];
                for (int i = 0; i < silhouette.Length; i++) { silhouette[i] = -1; front[i] = float.MinValue; }
            }

            for (int t = 0; t < clean.Count; t++)
            {
                if ((t & 4095) == 0) cancel.ThrowIfCancellationRequested();
                Vector3 a = clean.Vertices[clean.Triangles[3 * t]];
                Vector3 b = clean.Vertices[clean.Triangles[3 * t + 1]];
                Vector3 c = clean.Vertices[clean.Triangles[3 * t + 2]];
                int source = clean.Source[t];
                if (!planar)
                {
                    float longest = Math.Max((b - a).Length(), Math.Max((c - a).Length(), (c - b).Length()));
                    int steps = Math.Max(1, (int)Math.Min(20_000, Math.Ceiling(longest / (0.7f * v))));
                    samples += (long)(steps + 1) * (steps + 2) / 2;
                    if (samples > 40_000_000) throw new MeshImportException("The model has too much surface for this particle spacing.");
                    Vector3 n = Vector3.Normalize(Vector3.Cross(b - a, c - a));
                    for (int i = 0; i <= steps; i++)
                        for (int j = 0; i + j <= steps; j++)
                            AddSeed(a + (b - a) * ((float)i / steps) + (c - a) * ((float)j / steps), n, source);
                }
                else if (silhouette != null)
                {
                    Cover(grid, a, b, c, source, silhouette, front!, inside);
                    SampleSegment(a, b, source);
                    SampleSegment(b, c, source);
                    SampleSegment(c, a, source);
                }
                else if (Cut(a, b, c, plane, out Vector3 p, out Vector3 q))
                {
                    SampleSegment(p, q, source);
                    int first = walls.Count;
                    walls.Add(new Vector3(p.X, p.Y, plane - 1)); walls.Add(new Vector3(q.X, q.Y, plane - 1));
                    walls.Add(new Vector3(q.X, q.Y, plane + 1)); walls.Add(new Vector3(p.X, p.Y, plane + 1));
                    // Wound so that the wall faces the same way as the triangle it was cut from.
                    foreach (int i in new[] { 0, 1, 2, 0, 2, 3 }) wallTriangles.Add(first + i);
                    wallSource.Add(source);
                }
            }
            if (planar && silhouette == null)
            {
                if (walls.Count == 0) throw new MeshImportException("The section plane does not cross the model.");
                inside = MeshRaster.Inside(walls, wallTriangles, grid, 2, cancel);
            }
            cancel.ThrowIfCancellationRequested();
            progress?.Report(0.55f);

            // Thin pieces: measured along the normal from every surface point, and widened to
            // two particles around their middle.
            bool Filled(Vector3 p) => grid.Find(planar ? new Vector3(p.X, p.Y, plane) : p, out int i, out int j, out int k)
                && inside[grid.Index(i, j, k)];
            int reach = (int)Math.Ceiling(2 * h / v);
            var added = new List<(int Cell, int Triangle)>();
            var cores = new HashSet<int>();
            int thinSeeds = 0;
            foreach (Seed seed in seeds)
            {
                int down = 0, up = 0;
                while (down < reach && Filled(seed.Point - seed.Normal * ((down + 0.5f) * v))) down++;
                while (up < reach && down + up < reach && Filled(seed.Point + seed.Normal * ((up + 0.5f) * v))) up++;
                if ((down + up) * v >= 1.75f * h) continue;
                thinSeeds++;
                Vector3 middle = seed.Point + seed.Normal * ((up - down) * v / 2);
                if (!planar && seed.Normal.LengthSquared() > 0.5f && Rod(ref middle, seed.Normal))
                {
                    // Thin across the normal too, a bar or a wire: widened only along the normals it would be
                    // a cross with nothing at the corners, which the lattice fills by chance. Round, then.
                    if (grid.Find(middle, out int ci, out int cj, out int ck) && cores.Add(grid.Index(ci, cj, ck)))
                    {
                        int r = (int)Math.Ceiling(h / v);
                        var empty = new List<int>();
                        int around = 0;
                        for (int z = -r; z <= r; z++)
                            for (int y = -r; y <= r; y++)
                                for (int x = -r; x <= r; x++)
                                {
                                    if ((x * x + y * y + z * z) * v * v > h * h || !grid.Find(middle + new Vector3(x, y, z) * v, out int i, out int j, out int k))
                                        continue;
                                    around++;
                                    if (!inside[grid.Index(i, j, k)]) empty.Add(grid.Index(i, j, k));
                                }
                        // Where a third of the ball is solid already, this is the skin of something thick.
                        if (empty.Count > 0.67f * around)
                            foreach (int cell in empty) added.Add((cell, seed.Triangle));
                    }
                    continue;
                }
                int half = (int)Math.Ceiling((2 * h - v) / v);
                for (int s = 0; s <= half; s++)
                {
                    Vector3 p = middle + seed.Normal * (-h + v / 2 + s * (2 * h - v) / Math.Max(1, half));
                    if (planar) p.Z = plane;
                    if (grid.Find(p, out int i, out int j, out int k) && !inside[grid.Index(i, j, k)])
                        added.Add((grid.Index(i, j, k), seed.Triangle));
                }
            }
            // Inside, or on the surface itself: a sheet has no inside, yet it goes on along its plane.
            bool Held(Vector3 p) => grid.Find(p, out int i, out int j, out int k)
                && (inside[grid.Index(i, j, k)] || seedOf[grid.Index(i, j, k)] >= 0);
            // Whether the solid at a point is also thin in a direction across the normal; the point moves to its middle.
            bool Rod(ref Vector3 p, Vector3 normal)
            {
                Vector3 first = Vector3.Normalize(Vector3.Cross(normal, Math.Abs(normal.Y) < 0.9f ? Vector3.UnitY : Vector3.UnitX));
                Vector3 from = p;
                bool rod = false;
                foreach (Vector3 t in new[] { first, Vector3.Cross(normal, first) })
                {
                    int down = 0, up = 0;
                    while (down < reach && Held(from - t * ((down + 0.5f) * v))) down++;
                    while (up < reach && down + up < reach && Held(from + t * ((up + 0.5f) * v))) up++;
                    if ((down + up) * v >= 1.75f * h) continue;
                    p += t * ((up - down) * v / 2);
                    rod = true;
                }
                return rod;
            }
            volume.ThickenedFraction = seeds.Count > 0 ? thinSeeds / (float)seeds.Count : 0;

            var owner = volume._owner = new int[grid.Length];
            for (int i = 0; i < owner.Length; i++) owner[i] = -1;
            var queue = new Queue<int>();
            foreach (Seed seed in seeds) { owner[seed.Cell] = seed.Triangle; queue.Enqueue(seed.Cell); }
            foreach ((int cell, int triangle) in added)
            {
                inside[cell] = true;
                if (owner[cell] < 0) { owner[cell] = triangle; queue.Enqueue(cell); }
            }
            Spread(grid, queue, inside, owner);
            if (silhouette != null)
                for (int i = 0; i < silhouette.Length; i++)
                    if (silhouette[i] >= 0) owner[i] = silhouette[i];
            cancel.ThrowIfCancellationRequested();
            progress?.Report(0.75f);

            var label = volume._label = new ushort[grid.Length];
            int parts = Math.Max(1, model.Parts.Count);
            int fallback = owner.Length > 0 && seeds.Count > 0 ? seeds[0].Triangle : 0;
            for (int i = 0; i < label.Length; i++)
            {
                if (!inside[i]) continue;
                if (owner[i] < 0) owner[i] = fallback;
                int part = owner[i] < model.TrianglePart.Count ? model.TrianglePart[owner[i]] : 0;
                label[i] = (ushort)(Math.Max(0, Math.Min(parts - 1, part)) + 1);
            }
            if (parts > 1 && silhouette == null)
                LabelClosedParts(clean, model, grid, planar ? (walls, wallTriangles, wallSource) : default, inside, label, cancel);
            progress?.Report(0.9f);

            if (settings.Wall > 0) Hollow(grid, inside, label, Math.Max(settings.Wall, 1.75f * h), planar);
            volume.Measure(parts);
            progress?.Report(1);
            return volume;
        }

        private void Measure(int parts)
        {
            var found = new bool[parts];
            _partMin = new Vector3[parts];
            _partMax = new Vector3[parts];
            for (int p = 0; p < parts; p++) { _partMin[p] = new Vector3(float.MaxValue); _partMax[p] = new Vector3(float.MinValue); }
            var low = new Vector3(float.MaxValue);
            var high = new Vector3(float.MinValue);
            long filled = 0;
            for (int k = 0; k < _grid.Nz; k++)
                for (int j = 0; j < _grid.Ny; j++)
                    for (int i = 0; i < _grid.Nx; i++)
                    {
                        int part = _label[_grid.Index(i, j, k)];
                        if (part == 0) continue;
                        found[part - 1] = true;
                        filled++;
                        Vector3 p = _grid.Point(i, j, k);
                        low = Vector3.Min(low, p);
                        high = Vector3.Max(high, p);
                        _partMin[part - 1] = Vector3.Min(_partMin[part - 1], p);
                        _partMax[part - 1] = Vector3.Max(_partMax[part - 1], p);
                    }
            if (filled == 0) throw new MeshImportException("The model fills nothing at this particle spacing.");
            float v = _grid.Step;
            var half = new Vector3(v / 2, v / 2, Settings.Dimensions == 2 ? 0 : v / 2);
            Min = low - half;
            Max = high + half;
            Volume = (float)(filled * (double)v * v * (Settings.Dimensions == 2 ? 1 : v));
            for (int p = 0; p < parts; p++)
                if (!found[p]) EmptyParts.Add(p);
        }

        // Where a part is a closed surface by itself it keeps its own inside, the smallest
        // part winning (a core inside a jacket); elsewhere the nearest surface decides.
        private static void LabelClosedParts(MeshTopology clean, ImportedMesh model, SampleGrid grid,
            (List<Vector3>? Walls, List<int>? Triangles, List<int>? Source) section, bool[] inside, ushort[] label, CancellationToken cancel)
        {
            int parts = model.Parts.Count;
            var members = new List<int>[parts];
            for (int i = 0; i < parts; i++) members[i] = new List<int>();
            for (int t = 0; t < clean.Count; t++)
            {
                int part = model.TrianglePart[clean.Source[t]];
                if (part >= 0 && part < parts) members[part].Add(t);
            }
            var closed = new List<(double Volume, int Part)>();
            var edges = new Dictionary<long, int>();
            for (int p = 0; p < parts; p++)
            {
                if (members[p].Count < 4) continue;
                edges.Clear();
                double volume = 0;
                foreach (int t in members[p])
                {
                    for (int e = 0; e < 3; e++)
                    {
                        int a = clean.Triangles[3 * t + e], b = clean.Triangles[3 * t + (e + 1) % 3];
                        long key = (long)Math.Min(a, b) << 32 | (uint)Math.Max(a, b);
                        edges.TryGetValue(key, out int n);
                        edges[key] = n + 1;
                    }
                    volume += Vector3.Dot(clean.Vertices[clean.Triangles[3 * t]] - clean.Min,
                        Vector3.Cross(clean.Vertices[clean.Triangles[3 * t + 1]] - clean.Min, clean.Vertices[clean.Triangles[3 * t + 2]] - clean.Min)) / 6.0;
                }
                bool open = false;
                foreach (int n in edges.Values)
                    if ((n & 1) != 0) { open = true; break; }
                if (!open) closed.Add((Math.Abs(volume), p));
            }
            closed.Sort((a, b) => b.Volume.CompareTo(a.Volume));
            var tris = new List<int>();
            long budget = 4L * grid.Length; // files with thousands of overlapping parts fall back to the nearest surface
            foreach ((_, int part) in closed)
            {
                cancel.ThrowIfCancellationRequested();
                tris.Clear();
                IReadOnlyList<Vector3> vertices = clean.Vertices;
                if (section.Walls != null)
                {
                    vertices = section.Walls;
                    for (int w = 0; w < section.Source!.Count; w++)
                        if (model.TrianglePart[section.Source[w]] == part)
                            for (int i = 0; i < 6; i++) tris.Add(section.Triangles![6 * w + i]);
                }
                else
                    foreach (int t in members[part])
                        for (int e = 0; e < 3; e++) tris.Add(clean.Triangles[3 * t + e]);
                if (tris.Count == 0) continue;
                var min = new Vector3(float.MaxValue);
                var max = new Vector3(float.MinValue);
                foreach (int i in tris) { min = Vector3.Min(min, vertices[i]); max = Vector3.Max(max, vertices[i]); }
                float v = grid.Step;
                Vector3 a = (min - grid.Origin) / v, b = (max - grid.Origin) / v;
                int x0 = Math.Max(0, (int)a.X), y0 = Math.Max(0, (int)a.Y), z0 = grid.Nz == 1 ? 0 : Math.Max(0, (int)a.Z);
                int x1 = Math.Min(grid.Nx - 1, (int)b.X + 1), y1 = Math.Min(grid.Ny - 1, (int)b.Y + 1),
                    z1 = grid.Nz == 1 ? 0 : Math.Min(grid.Nz - 1, (int)b.Z + 1);
                if (x1 < x0 || y1 < y0 || z1 < z0) continue;
                var sub = new SampleGrid(grid.Point(x0, y0, z0), v, x1 - x0 + 1, y1 - y0 + 1, z1 - z0 + 1);
                if ((budget -= sub.Length) < 0) break;
                bool[] own = MeshRaster.Inside(vertices, tris, sub, section.Walls != null ? 2 : 3, cancel);
                for (int k = 0; k < sub.Nz; k++)
                    for (int j = 0; j < sub.Ny; j++)
                        for (int i = 0; i < sub.Nx; i++)
                        {
                            int cell = grid.Index(x0 + i, y0 + j, z0 + k);
                            if (inside[cell] && own[sub.Index(i, j, k)]) label[cell] = (ushort)(part + 1);
                        }
            }
        }

        // Nearest-surface ownership, flooded from the surface through the filled voxels.
        private static void Spread(SampleGrid grid, Queue<int> queue, bool[] inside, int[] owner)
        {
            int slab = grid.Nx * grid.Ny;
            while (queue.Count > 0)
            {
                int c = queue.Dequeue();
                int i = c % grid.Nx, j = c / grid.Nx % grid.Ny, k = c / slab;
                void Visit(int n)
                {
                    if (!inside[n] || owner[n] >= 0) return;
                    owner[n] = owner[c];
                    queue.Enqueue(n);
                }
                if (i > 0) Visit(c - 1);
                if (i < grid.Nx - 1) Visit(c + 1);
                if (j > 0) Visit(c - grid.Nx);
                if (j < grid.Ny - 1) Visit(c + grid.Nx);
                if (k > 0) Visit(c - slab);
                if (k < grid.Nz - 1) Visit(c + slab);
            }
        }

        // Keeps the voxels within the wall thickness of the outer surface of the solid.
        private static void Hollow(SampleGrid grid, bool[] inside, ushort[] label, float wall, bool planar)
        {
            int slab = grid.Nx * grid.Ny;
            var source = new int[grid.Length];
            for (int i = 0; i < source.Length; i++) source[i] = -1;
            var queue = new Queue<int>();
            for (int c = 0; c < inside.Length; c++)
            {
                if (!inside[c]) continue;
                int i = c % grid.Nx, j = c / grid.Nx % grid.Ny, k = c / slab;
                bool edge = i == 0 || j == 0 || i == grid.Nx - 1 || j == grid.Ny - 1 || !inside[c - 1] || !inside[c + 1]
                    || !inside[c - grid.Nx] || !inside[c + grid.Nx]
                    || !planar && (k == 0 || k == grid.Nz - 1 || !inside[c - slab] || !inside[c + slab]);
                if (edge) { source[c] = c; queue.Enqueue(c); }
            }
            float limit = Math.Max(0, wall / grid.Step - 0.5f);
            float limit2 = limit * limit;
            var keep = new bool[grid.Length];
            while (queue.Count > 0)
            {
                int c = queue.Dequeue();
                keep[c] = true;
                int i = c % grid.Nx, j = c / grid.Nx % grid.Ny, k = c / slab;
                int s = source[c], si = s % grid.Nx, sj = s / grid.Nx % grid.Ny, sk = s / slab;
                for (int dz = -1; dz <= 1; dz++)
                    for (int dy = -1; dy <= 1; dy++)
                        for (int dx = -1; dx <= 1; dx++)
                        {
                            int x = i + dx, y = j + dy, z = k + dz;
                            if (x < 0 || y < 0 || z < 0 || x >= grid.Nx || y >= grid.Ny || z >= grid.Nz) continue;
                            int n = grid.Index(x, y, z);
                            if (!inside[n] || source[n] >= 0) continue;
                            float d = (x - si) * (x - si) + (y - sj) * (y - sj) + (z - sk) * (z - sk);
                            if (d > limit2) continue;
                            source[n] = s;
                            queue.Enqueue(n);
                        }
            }
            for (int c = 0; c < label.Length; c++)
                if (!keep[c]) label[c] = 0;
        }

        // Where the plane z = const crosses a triangle, oriented so that the outside is on the
        // right of the segment (the side its wall triangles face).
        private static bool Cut(Vector3 a, Vector3 b, Vector3 c, float z, out Vector3 p, out Vector3 q)
        {
            p = q = default;
            bool sa = a.Z >= z, sb = b.Z >= z, sc = c.Z >= z;
            if (sa == sb && sb == sc) return false;
            // The vertex alone on its side.
            if (sa != sb && sa != sc) { }
            else if (sb != sa && sb != sc) { (a, b, c) = (b, c, a); }
            else { (a, b, c) = (c, a, b); }
            p = Vector3.Lerp(a, b, (z - a.Z) / (b.Z - a.Z));
            q = Vector3.Lerp(a, c, (z - a.Z) / (c.Z - a.Z));
            Vector3 n = Vector3.Cross(b - a, c - a);
            // A wall (p, q, q up) faces (q - p) x Z = (dy, -dx).
            if ((q.Y - p.Y) * n.X - (q.X - p.X) * n.Y < 0) (p, q) = (q, p);
            return true;
        }

        private static void Cover(SampleGrid grid, Vector3 a, Vector3 b, Vector3 c, int triangle, int[] silhouette, float[] front, bool[] inside)
        {
            double d = (double)(b.X - a.X) * (c.Y - a.Y) - (double)(c.X - a.X) * (b.Y - a.Y);
            if (d == 0) return;
            float v = grid.Step;
            int i0 = Math.Max(0, (int)Math.Ceiling((Math.Min(a.X, Math.Min(b.X, c.X)) - grid.Origin.X) / v));
            int i1 = Math.Min(grid.Nx - 1, (int)Math.Floor((Math.Max(a.X, Math.Max(b.X, c.X)) - grid.Origin.X) / v));
            int j0 = Math.Max(0, (int)Math.Ceiling((Math.Min(a.Y, Math.Min(b.Y, c.Y)) - grid.Origin.Y) / v));
            int j1 = Math.Min(grid.Ny - 1, (int)Math.Floor((Math.Max(a.Y, Math.Max(b.Y, c.Y)) - grid.Origin.Y) / v));
            for (int j = j0; j <= j1; j++)
                for (int i = i0; i <= i1; i++)
                {
                    double x = grid.Origin.X + i * (double)v - a.X, y = grid.Origin.Y + j * (double)v - a.Y;
                    double s = (x * (c.Y - a.Y) - (c.X - a.X) * y) / d, t = ((b.X - a.X) * y - x * (b.Y - a.Y)) / d;
                    if (s < -1e-6 || t < -1e-6 || s + t > 1 + 1e-6) continue;
                    int cell = grid.Index(i, j, 0);
                    inside[cell] = true;
                    float depth = (float)(a.Z + s * (b.Z - a.Z) + t * (c.Z - a.Z));
                    if (depth > front[cell]) { front[cell] = depth; silhouette[cell] = triangle; }
                }
        }
    }
}
