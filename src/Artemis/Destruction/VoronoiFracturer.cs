using System;
using System.Collections.Generic;
using Artemis.Core;

namespace Artemis.Destruction
{
    /// <summary>One piece of a solid broken by <see cref="VoronoiFracturer"/>.</summary>
    public sealed class VoronoiCell
    {
        /// <summary>Index of the seed this cell grew from.</summary>
        public int Seed { get; }

        /// <summary>
        /// Exact shape. Faces with a tag of 0 or more lie on the original surface; the others are fresh cracks, see
        /// <see cref="VoronoiFracturer.NeighbourOf"/>.
        /// </summary>
        public ConvexPolyhedron Shape { get; }

        /// <summary>Seeds of the cells that share a crack with this one.</summary>
        public int[] Neighbours { get; }

        internal VoronoiCell(int seed, ConvexPolyhedron shape, int[] neighbours)
        {
            Seed = seed;
            Shape = shape;
            Neighbours = neighbours;
        }
    }

    /// <summary>
    /// Breaks a convex solid into its true Voronoi cells by plane clipping: the pieces fill the solid exactly, with no
    /// gaps or overlaps, and know who their neighbours were.
    /// </summary>
    public static class VoronoiFracturer
    {
        /// <summary>The cell on the other side of a crack, or -1 if the face is part of the original surface.</summary>
        public static int NeighbourOf(in ConvexFace face) => face.Tag < 0 ? -1 - face.Tag : -1;

        /// <summary>Breaks <paramref name="solid"/> around the given seeds.</summary>
        /// <param name="solid">Solid to break.</param>
        /// <param name="seeds">Seed points. Seeds outside the solid are allowed: their cells may be empty and are skipped.</param>
        /// <param name="stretch">
        /// Optional weight of each axis when measuring distance. A smaller weight gives longer pieces along that axis:
        /// (0.3, 1, 1) turns a beam lying on X into splinters.
        /// </param>
        public static List<VoronoiCell> Fracture(ConvexPolyhedron solid, IReadOnlyList<Vector3D> seeds, Vector3D? stretch = null)
        {
            if (solid == null) throw new ArgumentNullException(nameof(solid));
            if (seeds == null) throw new ArgumentNullException(nameof(seeds));
            var m = stretch ?? Vector3D.One;
            int n = seeds.Count;
            var scaled = new Vector3D[n];
            for (int i = 0; i < n; i++) scaled[i] = Mul(seeds[i], m);

            var cells = new List<VoronoiCell>(n);
            var order = new int[n];
            var distance = new double[n];
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < n; j++)
                {
                    order[j] = j;
                    distance[j] = (scaled[j] - scaled[i]).MagnitudeSquared;
                }
                Array.Sort(distance, order);

                ConvexPolyhedron? shape = solid;
                double reach = Reach(solid, scaled[i], m);
                for (int k = 0; k < n && shape != null; k++)
                {
                    int j = order[k];
                    // A seed twice as far as the farthest corner cannot cut the cell any more.
                    if (distance[k] > 4 * reach) break;
                    if (j == i) continue;
                    var d = scaled[j] - scaled[i];
                    if (d.MagnitudeSquared < 1e-24)
                    {
                        // Twin seeds: the first one takes the cell.
                        if (j < i) shape = null;
                        continue;
                    }
                    double middle = Vector3D.Dot(d, (scaled[i] + scaled[j]) * 0.5);
                    var cut = shape.Clip(Mul(d, m), middle, -1 - j);
                    if (!ReferenceEquals(cut, shape) && cut != null) reach = Reach(cut, scaled[i], m);
                    shape = cut;
                }
                if (shape == null) continue;

                var near = new List<int>();
                foreach (var f in shape.Faces)
                    if (f.Tag < 0) near.Add(-1 - f.Tag);
                cells.Add(new VoronoiCell(i, shape, near.ToArray()));
            }
            return cells;
        }

        /// <summary>
        /// Evenly spread seeds inside a solid (best of several candidates), so that no piece is much smaller than the
        /// others.
        /// </summary>
        /// <param name="solid">Solid to fill.</param>
        /// <param name="count">Number of seeds.</param>
        /// <param name="random">Returns the next number in [0, 1).</param>
        /// <param name="stretch">Same meaning as in <see cref="Fracture"/>.</param>
        public static List<Vector3D> SpreadSeeds(ConvexPolyhedron solid, int count, Func<double> random, Vector3D? stretch = null)
        {
            if (solid == null) throw new ArgumentNullException(nameof(solid));
            if (random == null) throw new ArgumentNullException(nameof(random));
            const int Candidates = 12;
            var m = stretch ?? Vector3D.One;
            var seeds = new List<Vector3D>(count);
            for (int i = 0; i < count; i++)
            {
                var best = solid.Centroid;
                double bestScore = -1;
                for (int c = 0; c < Candidates; c++)
                {
                    var p = PointInside(solid, random);
                    double score = double.MaxValue;
                    foreach (var s in seeds) score = Math.Min(score, Mul(p - s, m).MagnitudeSquared);
                    if (score > bestScore)
                    {
                        bestScore = score;
                        best = p;
                    }
                    if (seeds.Count == 0) break;
                }
                seeds.Add(best);
            }
            return seeds;
        }

        /// <summary>
        /// Seeds crowded around an impact: small fragments where the blow lands, large ones far from it.
        /// </summary>
        /// <param name="solid">Solid to fill.</param>
        /// <param name="impact">Impact point, in the coordinates of the solid.</param>
        /// <param name="count">Number of seeds.</param>
        /// <param name="random">Returns the next number in [0, 1).</param>
        /// <param name="focus">0 = spread evenly, 1 = everything close to the impact.</param>
        public static List<Vector3D> ImpactSeeds(ConvexPolyhedron solid, Vector3D impact, int count, Func<double> random, double focus = 0.6)
        {
            if (solid == null) throw new ArgumentNullException(nameof(solid));
            if (random == null) throw new ArgumentNullException(nameof(random));
            var seeds = new List<Vector3D>(count);
            if (!solid.Contains(impact)) impact = Clamp(impact, solid.Min, solid.Max);
            if (!solid.Contains(impact)) impact = solid.Centroid;
            for (int i = 0; i < count; i++)
            {
                var p = PointInside(solid, random);
                // The solid is convex: any point of the segment towards the impact is still inside.
                double pull = focus * (0.35 + 0.65 * random());
                seeds.Add(p + (impact - p) * Math.Min(0.98, pull));
            }
            return seeds;
        }

        private static Vector3D PointInside(ConvexPolyhedron solid, Func<double> random)
        {
            var size = solid.Max - solid.Min;
            for (int i = 0; i < 24; i++)
            {
                double x = random(), y = random(), z = random();
                var p = solid.Min + new Vector3D(x * size.X, y * size.Y, z * size.Z);
                if (solid.Contains(p)) return p;
            }
            return solid.Centroid;
        }

        private static double Reach(ConvexPolyhedron p, Vector3D scaledSeed, Vector3D m)
        {
            double r = 0;
            foreach (var v in p.Vertices) r = Math.Max(r, (Mul(v, m) - scaledSeed).MagnitudeSquared);
            return r;
        }

        private static Vector3D Mul(Vector3D a, Vector3D b) => new(a.X * b.X, a.Y * b.Y, a.Z * b.Z);

        private static Vector3D Clamp(Vector3D p, Vector3D min, Vector3D max) =>
            new(Math.Max(min.X, Math.Min(max.X, p.X)), Math.Max(min.Y, Math.Min(max.Y, p.Y)), Math.Max(min.Z, Math.Min(max.Z, p.Z)));
    }
}
