using System;
using System.Collections.Generic;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter.Meshes
{
    /// <summary>Defects found while cleaning a triangle mesh.</summary>
    public sealed class MeshDefects
    {
        /// <summary>Triangles with a missing, non-finite or absurdly large vertex (ignored).</summary>
        public int InvalidTriangles { get; internal set; }
        /// <summary>Triangles without area (ignored).</summary>
        public int DegenerateTriangles { get; internal set; }
        /// <summary>Repeated or back-to-back triangles (ignored).</summary>
        public int DuplicateTriangles { get; internal set; }
        /// <summary>Edges with a single triangle: holes or open sheets.</summary>
        public int BoundaryEdges { get; internal set; }
        /// <summary>Edges shared by more than two triangles.</summary>
        public int NonManifoldEdges { get; internal set; }
        /// <summary>Triangles whose winding disagreed with their neighbours or pointed inwards (corrected).</summary>
        public int FlippedTriangles { get; internal set; }
        /// <summary>Separate surface patches.</summary>
        public int Components { get; internal set; }
        /// <summary>Whether the surface has no holes and no non-manifold edges.</summary>
        public bool Watertight => BoundaryEdges == 0 && NonManifoldEdges == 0 && InvalidTriangles == 0;
    }

    // Cleans a triangle soup: welds vertices, drops unusable triangles and orients every
    // surface patch consistently, outwards unless it is a cavity of another one.
    internal sealed class MeshTopology
    {
        private const float Limit = 1e9f;

        public readonly List<Vector3> Vertices = new List<Vector3>();
        public int[] Triangles = Array.Empty<int>();   // welded vertex ids, three per kept triangle
        public int[] Source = Array.Empty<int>();      // index of each kept triangle in the input
        public int[] Component = Array.Empty<int>();
        public float[] ComponentArea = Array.Empty<float>(), ComponentVolume = Array.Empty<float>();
        public Vector3 Min, Max;
        public readonly MeshDefects Defects = new MeshDefects();

        public int Count => Source.Length;

        public static bool Usable(Vector3 v) => Math.Abs(v.X) < Limit && Math.Abs(v.Y) < Limit && Math.Abs(v.Z) < Limit;

        public static MeshTopology Build(IReadOnlyList<Vector3> positions, IReadOnlyList<int> indices)
        {
            var t = new MeshTopology();
            int triangles = indices.Count / 3;
            var min = new Vector3(float.MaxValue);
            var max = new Vector3(float.MinValue);
            var valid = new List<int>(triangles);
            for (int i = 0; i < triangles; i++)
            {
                bool ok = true;
                for (int k = 0; k < 3; k++)
                {
                    int v = indices[3 * i + k];
                    ok &= v >= 0 && v < positions.Count && Usable(positions[v]);
                }
                if (!ok) { t.Defects.InvalidTriangles++; continue; }
                valid.Add(i);
                for (int k = 0; k < 3; k++)
                {
                    Vector3 p = positions[indices[3 * i + k]];
                    min = Vector3.Min(min, p);
                    max = Vector3.Max(max, p);
                }
            }
            if (valid.Count == 0) return t;
            t.Min = min;
            t.Max = max;
            Vector3 size = max - min;
            double tolerance = Math.Max(Math.Max(size.X, size.Y), Math.Max(size.Z, 1e-12f)) * 1e-6;

            var welded = new Dictionary<(long, long, long), int>();
            var map = new int[positions.Count];
            for (int i = 0; i < map.Length; i++) map[i] = -1;
            int Weld(int v)
            {
                if (map[v] >= 0) return map[v];
                Vector3 p = positions[v];
                var key = ((long)Math.Round((p.X - min.X) / tolerance), (long)Math.Round((p.Y - min.Y) / tolerance),
                    (long)Math.Round((p.Z - min.Z) / tolerance));
                if (!welded.TryGetValue(key, out int id))
                {
                    id = t.Vertices.Count;
                    t.Vertices.Add(p);
                    welded[key] = id;
                }
                return map[v] = id;
            }

            var tris = new List<int>(valid.Count * 3);
            var source = new List<int>(valid.Count);
            var seen = new HashSet<(int, int, int)>();
            foreach (int i in valid)
            {
                int a = Weld(indices[3 * i]), b = Weld(indices[3 * i + 1]), c = Weld(indices[3 * i + 2]);
                if (a == b || b == c || a == c) { t.Defects.DegenerateTriangles++; continue; }
                Vector3 n = Vector3.Cross(t.Vertices[b] - t.Vertices[a], t.Vertices[c] - t.Vertices[a]);
                if (!(n.LengthSquared() > 0)) { t.Defects.DegenerateTriangles++; continue; }
                int lo = Math.Min(a, Math.Min(b, c)), hi = Math.Max(a, Math.Max(b, c));
                if (!seen.Add((lo, a + b + c - lo - hi, hi))) { t.Defects.DuplicateTriangles++; continue; }
                tris.Add(a); tris.Add(b); tris.Add(c);
                source.Add(i);
            }
            t.Triangles = tris.ToArray();
            t.Source = source.ToArray();
            t.Orient();
            return t;
        }

        private void Orient()
        {
            int n = Count;
            var keys = new long[n * 3];
            var owner = new int[n * 3];
            for (int i = 0; i < n * 3; i++)
            {
                int a = Triangles[i], b = Triangles[i % 3 == 2 ? i - 2 : i + 1];
                keys[i] = (long)Math.Min(a, b) << 32 | (uint)Math.Max(a, b);
                owner[i] = i;
            }
            Array.Sort(keys, owner);

            // Neighbour across each half edge, only over edges shared by exactly two triangles.
            var across = new int[n * 3];
            for (int i = 0; i < across.Length; i++) across[i] = -1;
            for (int i = 0; i < keys.Length;)
            {
                int j = i + 1;
                while (j < keys.Length && keys[j] == keys[i]) j++;
                if (j - i == 1) Defects.BoundaryEdges++;
                else if (j - i == 2) { across[owner[i]] = owner[i + 1]; across[owner[i + 1]] = owner[i]; }
                else Defects.NonManifoldEdges++;
                i = j;
            }

            Component = new int[n];
            for (int i = 0; i < n; i++) Component[i] = -1;
            var flip = new bool[n];
            var queue = new Queue<int>();
            var members = new List<List<int>>();
            for (int seed = 0; seed < n; seed++)
            {
                if (Component[seed] >= 0) continue;
                var list = new List<int>();
                Component[seed] = members.Count;
                queue.Enqueue(seed);
                while (queue.Count > 0)
                {
                    int t = queue.Dequeue();
                    list.Add(t);
                    for (int e = 0; e < 3; e++)
                    {
                        int other = across[3 * t + e];
                        if (other < 0) continue;
                        int o = other / 3;
                        if (Component[o] >= 0) continue;
                        // Consistent neighbours walk a shared edge in opposite directions.
                        bool same = Triangles[3 * t + e] == Triangles[other];
                        flip[o] = flip[t] ^ same;
                        Component[o] = members.Count;
                        queue.Enqueue(o);
                    }
                }
                members.Add(list);
            }
            Defects.Components = members.Count;

            int count = members.Count;
            ComponentArea = new float[count];
            ComponentVolume = new float[count];
            var low = new Vector3[count];
            var high = new Vector3[count];
            var inverted = new bool[count];
            for (int c = 0; c < count; c++)
            {
                List<int> list = members[c];
                int flipped = 0;
                Vector3 mean = Vector3.Zero;
                low[c] = new Vector3(float.MaxValue);
                high[c] = new Vector3(float.MinValue);
                foreach (int t in list)
                {
                    if (flip[t]) flipped++;
                    for (int k = 0; k < 3; k++)
                    {
                        Vector3 p = Vertices[Triangles[3 * t + k]];
                        low[c] = Vector3.Min(low[c], p);
                        high[c] = Vector3.Max(high[c], p);
                        mean += p / (3 * list.Count);
                    }
                }
                // Keep the winding of the majority.
                if (flipped * 2 > list.Count)
                {
                    foreach (int t in list) flip[t] = !flip[t];
                    flipped = list.Count - flipped;
                }
                Defects.FlippedTriangles += flipped;
                double volume = 0, area = 0;
                foreach (int t in list)
                {
                    Vector3 a = Vertices[Triangles[3 * t]] - mean, b = Vertices[Triangles[3 * t + 1]] - mean,
                        d = Vertices[Triangles[3 * t + 2]] - mean;
                    double v = Vector3.Dot(a, Vector3.Cross(b, d)) / 6.0;
                    volume += flip[t] ? -v : v;
                    area += Vector3.Cross(b - a, d - a).Length() / 2;
                }
                ComponentArea[c] = (float)area;
                ComponentVolume[c] = (float)volume;
                inverted[c] = volume < 0;
            }

            // A patch nested in another one may be a cavity: it follows the correction of its
            // container, so that only the relative orientation of the two counts. Others point out.
            var order = new int[count];
            for (int c = 0; c < count; c++) order[c] = c;
            Array.Sort(order, (a, b) => Math.Abs(ComponentVolume[b]).CompareTo(Math.Abs(ComponentVolume[a])));
            var reverse = new bool[count];
            for (int i = 0; i < count; i++)
            {
                int c = order[i];
                int container = -1;
                for (int j = i - 1; j >= 0 && j > i - 4096; j--)
                {
                    int o = order[j];
                    if (low[c].X > low[o].X && low[c].Y > low[o].Y && low[c].Z > low[o].Z
                        && high[c].X < high[o].X && high[c].Y < high[o].Y && high[c].Z < high[o].Z) { container = o; break; }
                }
                reverse[c] = container >= 0 ? reverse[container] : inverted[c];
                if (!reverse[c]) continue;
                ComponentVolume[c] = -ComponentVolume[c];
                Defects.FlippedTriangles += members[c].Count;
                foreach (int t in members[c]) flip[t] = !flip[t];
            }

            for (int t = 0; t < n; t++)
                if (flip[t])
                {
                    int s = Triangles[3 * t + 1];
                    Triangles[3 * t + 1] = Triangles[3 * t + 2];
                    Triangles[3 * t + 2] = s;
                }
        }
    }
}
