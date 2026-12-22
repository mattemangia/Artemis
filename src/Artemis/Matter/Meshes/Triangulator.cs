using System;
using System.Collections.Generic;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter.Meshes
{
    // Splits a polygon face into triangles: ear clipping in the plane of its Newell normal,
    // so concave faces keep their outline; a fan when the outline crosses itself.
    internal static class Triangulator
    {
        public const int MaxCorners = 4096;
        private const int MaxClipped = 256;   // ear clipping grows with the cube of the corners

        /// <summary>Appends corner numbers (0..count-1), three per triangle.</summary>
        public static void Triangulate(IReadOnlyList<Vector3> corners, List<int> output)
        {
            int count = corners.Count;
            if (count < 3) return;
            if (count == 3) { output.Add(0); output.Add(1); output.Add(2); return; }

            double nx = 0, ny = 0, nz = 0;
            for (int i = 0; i < count; i++)
            {
                Vector3 a = corners[i], b = corners[(i + 1) % count];
                nx += (double)(a.Y - b.Y) * (a.Z + b.Z);
                ny += (double)(a.Z - b.Z) * (a.X + b.X);
                nz += (double)(a.X - b.X) * (a.Y + b.Y);
            }
            double ax = Math.Abs(nx), ay = Math.Abs(ny), az = Math.Abs(nz);
            int drop = ax > ay && ax > az ? 0 : ay > az ? 1 : 2;
            double orientation = Math.Sign(drop == 0 ? nx : drop == 1 ? ny : nz);
            var x = new double[count];
            var y = new double[count];
            for (int i = 0; i < count; i++)
            {
                Vector3 p = corners[i];
                x[i] = drop == 0 ? p.Y : drop == 1 ? p.Z : p.X;
                y[i] = drop == 0 ? p.Z : drop == 1 ? p.X : p.Y;
            }

            var left = new List<int>(count);
            for (int i = 0; i < count; i++) left.Add(i);
            double Cross(int a, int b, int c) => ((x[b] - x[a]) * (y[c] - y[a]) - (y[b] - y[a]) * (x[c] - x[a])) * orientation;
            // Convex faces are split as a fan from their first corner.
            bool convex = true;
            for (int i = 0; convex && i < count; i++) convex = Cross(i, (i + 1) % count, (i + 2) % count) >= 0;
            int guard = 0;
            for (int i = 0; !convex && count <= MaxClipped && left.Count > 3 && orientation != 0;)
            {
                int n = left.Count;
                int a = left[(i + n - 1) % n], b = left[i % n], c = left[(i + 1) % n];
                bool ear = Cross(a, b, c) > 0;
                for (int k = 0; ear && k < n; k++)
                {
                    int p = left[k];
                    if (p == a || p == b || p == c) continue;
                    ear = !(Cross(a, b, p) >= 0 && Cross(b, c, p) >= 0 && Cross(c, a, p) >= 0);
                }
                if (ear)
                {
                    output.Add(a); output.Add(b); output.Add(c);
                    left.RemoveAt(i % n);
                    guard = 0;
                }
                else
                {
                    i++;
                    if (++guard > n) break;
                }
                i %= left.Count;
            }
            for (int i = 1; i + 1 < left.Count; i++) { output.Add(left[0]); output.Add(left[i]); output.Add(left[i + 1]); }
        }
    }
}
