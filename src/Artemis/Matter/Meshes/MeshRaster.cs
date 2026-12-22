using System;
using System.Collections.Generic;
using System.Threading;
using System.Threading.Tasks;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter.Meshes
{
    // A regular grid of sample points: point (i, j, k) is Origin + (i, j, k) * Step.
    internal readonly struct SampleGrid
    {
        public const int MaxCells = 100_000_000;

        public readonly Vector3 Origin;
        public readonly float Step;
        public readonly int Nx, Ny, Nz;

        public SampleGrid(Vector3 origin, float step, int nx, int ny, int nz)
        {
            Origin = origin; Step = step; Nx = nx; Ny = ny; Nz = nz;
        }

        public int Length => Nx * Ny * Nz;
        public int Index(int i, int j, int k) => (k * Ny + j) * Nx + i;
        public Vector3 Point(int i, int j, int k) => Origin + new Vector3(i, j, k) * Step;

        public bool Find(Vector3 p, out int i, out int j, out int k)
        {
            float x = (p.X - Origin.X) / Step + 0.5f, y = (p.Y - Origin.Y) / Step + 0.5f, z = (p.Z - Origin.Z) / Step + 0.5f;
            i = j = k = 0;
            if (!(x >= 0 && y >= 0 && z >= 0 && x < Nx && y < Ny && z < Nz)) return false;
            i = (int)x; j = (int)y; k = (int)z;
            return true;
        }
    }

    // Inside test by ray voting. A ray is cast through every grid column along each axis and
    // every sample is judged in both directions: by the winding number (which is right for
    // overlapping parts and cavities) and by parity (which survives wrongly oriented patches).
    // Holes only spoil the few rays that pass through them, so the majority still holds.
    internal static class MeshRaster
    {
        // tris: oriented triangles, three vertex ids each.
        // axes: 3 for a volume; 2 to ignore rays along Z (extruded outlines).
        public static bool[] Inside(IReadOnlyList<Vector3> vertices, IReadOnlyList<int> tris, in SampleGrid grid, int axes = 3,
            CancellationToken cancel = default)
        {
            int length = grid.Length;
            var votes = new byte[axes][];
            SampleGrid g = grid;
            Parallel.For(0, axes, new ParallelOptions { CancellationToken = cancel }, axis =>
            {
                votes[axis] = new byte[length];
                Cast(vertices, tris, g, axis, votes[axis], cancel);
            });
            var inside = new bool[length];
            int winding = axes == 3 ? 4 : 3, parity = axes == 3 ? 5 : 4;
            for (int c = 0; c < length; c++)
            {
                int w = 0, p = 0;
                for (int a = 0; a < axes; a++) { w += votes[a][c] & 15; p += votes[a][c] >> 4; }
                inside[c] = w >= winding || p >= parity;
            }
            return inside;
        }

        private static void Cast(IReadOnlyList<Vector3> vertices, IReadOnlyList<int> tris, SampleGrid grid, int axis, byte[] votes,
            CancellationToken cancel)
        {
            int u = (axis + 1) % 3, v = (axis + 2) % 3;
            var size = new[] { grid.Nx, grid.Ny, grid.Nz };
            var origin = new double[] { grid.Origin.X, grid.Origin.Y, grid.Origin.Z };
            int na = size[axis], nu = size[u], nv = size[v];
            double step = grid.Step;
            // Irrational-looking offsets keep rays off the vertices and edges of regular models.
            double ou = origin[u] + step * 0.00037, ov = origin[v] + step * 0.00061;

            var columns = new List<int>();
            var depths = new List<float>();
            var signs = new List<sbyte>();
            var a = new double[3]; var b = new double[3]; var c = new double[3];
            for (int t = 0; t + 2 < tris.Count; t += 3)
            {
                if ((t & 4095) == 0) cancel.ThrowIfCancellationRequested();
                Copy(vertices[tris[t]], a); Copy(vertices[tris[t + 1]], b); Copy(vertices[tris[t + 2]], c);
                double d = (b[u] - a[u]) * (c[v] - a[v]) - (c[u] - a[u]) * (b[v] - a[v]);
                if (d == 0) continue;
                int u0 = Math.Max(0, (int)Math.Ceiling((Math.Min(a[u], Math.Min(b[u], c[u])) - ou) / step));
                int u1 = Math.Min(nu - 1, (int)Math.Floor((Math.Max(a[u], Math.Max(b[u], c[u])) - ou) / step));
                int v0 = Math.Max(0, (int)Math.Ceiling((Math.Min(a[v], Math.Min(b[v], c[v])) - ov) / step));
                int v1 = Math.Min(nv - 1, (int)Math.Floor((Math.Max(a[v], Math.Max(b[v], c[v])) - ov) / step));
                for (int q = v0; q <= v1; q++)
                {
                    double y = ov + q * step - a[v];
                    for (int p = u0; p <= u1; p++)
                    {
                        double x = ou + p * step - a[u];
                        double s = (x * (c[v] - a[v]) - (c[u] - a[u]) * y) / d;
                        double r = ((b[u] - a[u]) * y - x * (b[v] - a[v])) / d;
                        if (s < 0 || r < 0 || s + r > 1) continue;
                        columns.Add(q * nu + p);
                        depths.Add((float)(a[axis] + s * (b[axis] - a[axis]) + r * (c[axis] - a[axis])));
                        signs.Add((sbyte)(d > 0 ? 1 : -1));
                        if (columns.Count > 40_000_000)
                            throw new InvalidOperationException("The mesh has too many overlapping surfaces for this particle spacing.");
                    }
                }
            }

            var start = new int[nu * nv + 1];
            foreach (int column in columns) start[column + 1]++;
            for (int i = 1; i < start.Length; i++) start[i] += start[i - 1];
            var next = new int[nu * nv];
            var depth = new float[columns.Count];
            var sign = new sbyte[columns.Count];
            for (int i = 0; i < columns.Count; i++)
            {
                int column = columns[i];
                int at = start[column] + next[column]++;
                depth[at] = depths[i];
                sign[at] = signs[i];
            }

            var stride = new[] { 1, grid.Nx, grid.Nx * grid.Ny };
            for (int q = 0; q < nv; q++)
            {
                cancel.ThrowIfCancellationRequested();
                for (int p = 0; p < nu; p++)
                {
                    int from = start[q * nu + p], to = start[q * nu + p + 1];
                    if (from == to) continue;
                    Array.Sort(depth, sign, from, to - from);
                    int total = 0;
                    for (int i = from; i < to; i++) total += sign[i];
                    int below = 0, seen = 0, hit = from;
                    int cell = p * stride[u] + q * stride[v];
                    for (int k = 0; k < na; k++)
                    {
                        float x = (float)(origin[axis] + k * step);
                        while (hit < to && depth[hit] < x) { below += sign[hit]; seen++; hit++; }
                        int w = (total - below != 0 ? 1 : 0) + (below != 0 ? 1 : 0);
                        int parity = ((to - from - seen) & 1) + (seen & 1);
                        votes[cell + k * stride[axis]] = (byte)(w | parity << 4);
                    }
                }
            }
        }

        private static void Copy(Vector3 p, double[] to) { to[0] = p.X; to[1] = p.Y; to[2] = p.Z; }
    }
}
