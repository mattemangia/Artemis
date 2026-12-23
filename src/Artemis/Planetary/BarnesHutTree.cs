using System;
using System.Runtime.CompilerServices;
using System.Numerics;
using System.Threading.Tasks;

namespace Artemis.Planetary
{
    /// <summary>
    /// Octree (quadtree when all z are equal) over float SoA particles, built from Morton keys.
    /// Provides Barnes-Hut gravity with group walks and box queries. Arrays are reused between
    /// builds, so a steady particle count causes no further allocation.
    /// </summary>
    public sealed class BarnesHutTree
    {
        private const int Bits = 18;            // per axis
        private const int RadixBits = 11;
        private const int StackSize = 8 * Bits + 8;

        private struct Node
        {
            public float MinX, MinY, MinZ, MaxX, MaxY, MaxZ;
            public float Cx, Cy, Cz, Mass, Size;
            /// <summary>Distance of the centre of mass from the middle of the box.</summary>
            public float Offset;
            /// <summary>Largest reach of its particles, see <see cref="SetReach"/>.</summary>
            public float Reach;
            public int Start, Count, FirstChild, ChildCount;
        }

        /// <summary>Opening angle: smaller is more accurate and slower.</summary>
        public float Theta { get; set; } = 0.7f;
        /// <summary>Maximum particles in a leaf node.</summary>
        public int LeafSize { get; set; } = 10;
        /// <summary>Maximum particles in a walk group.</summary>
        public int GroupSize { get; set; } = 32;

        /// <summary>Number of particles in the last build.</summary>
        public int Count { get; private set; }
        /// <summary>Number of walk groups; each is a contiguous range of sorted particles.</summary>
        public int GroupCount { get; private set; }

        /// <summary>Sorted index to original index.</summary>
        public int[] Order = Array.Empty<int>();
        /// <summary>Sorted X positions (padded to the SIMD width).</summary>
        public float[] SX = Array.Empty<float>();
        /// <summary>Sorted Y positions.</summary>
        public float[] SY = Array.Empty<float>();
        /// <summary>Sorted Z positions.</summary>
        public float[] SZ = Array.Empty<float>();
        /// <summary>Sorted masses.</summary>
        public float[] SM = Array.Empty<float>();

        private long[] _keys = Array.Empty<long>(), _keys2 = Array.Empty<long>();
        private int[] _order2 = Array.Empty<int>();
        private readonly int[] _hist = new int[1 << RadixBits];
        private Node[] _nodes = new Node[64];
        private int _nodeCount;
        private Group[] _groups = new Group[64];

        private struct Group
        {
            public int Start, Count;
            public float MinX, MinY, MinZ, MaxX, MaxY, MaxZ;
        }

        /// <summary>Range of sorted particles belonging to a walk group.</summary>
        public void GetGroup(int group, out int start, out int count)
        {
            start = _groups[group].Start;
            count = _groups[group].Count;
        }

        /// <summary>Axis aligned bounds of a walk group.</summary>
        public void GetGroupBounds(int group, out Vector3 min, out Vector3 max)
        {
            ref var g = ref _groups[group];
            min = new Vector3(g.MinX, g.MinY, g.MinZ);
            max = new Vector3(g.MaxX, g.MaxY, g.MaxZ);
        }

        // Consecutive small sibling nodes share one walk, so groups stay near GroupSize
        // whatever the particle count.
        private void AddToGroup(int node, ref int open)
        {
            ref var n = ref _nodes[node];
            if (open >= 0 && _groups[open].Count + n.Count <= GroupSize)
            {
                ref var g = ref _groups[open];
                g.Count += n.Count;
                g.MinX = Math.Min(g.MinX, n.MinX); g.MaxX = Math.Max(g.MaxX, n.MaxX);
                g.MinY = Math.Min(g.MinY, n.MinY); g.MaxY = Math.Max(g.MaxY, n.MaxY);
                g.MinZ = Math.Min(g.MinZ, n.MinZ); g.MaxZ = Math.Max(g.MaxZ, n.MaxZ);
                return;
            }
            if (GroupCount == _groups.Length) Array.Resize(ref _groups, _groups.Length * 2);
            open = GroupCount++;
            _groups[open] = new Group
            {
                Start = n.Start, Count = n.Count, MinX = n.MinX, MinY = n.MinY, MinZ = n.MinZ,
                MaxX = n.MaxX, MaxY = n.MaxY, MaxZ = n.MaxZ,
            };
        }

        private void BuildGroups(int node)
        {
            var n = _nodes[node];
            if (n.Count <= GroupSize || n.ChildCount == 0)
            {
                int single = -1;
                AddToGroup(node, ref single);
                return;
            }
            int open = -1;
            for (int c = 0; c < n.ChildCount; c++)
            {
                int child = n.FirstChild + c;
                if (_nodes[child].Count <= GroupSize) AddToGroup(child, ref open);
                else { BuildGroups(child); open = -1; }
            }
        }

        /// <summary>Builds the tree over the first <paramref name="count"/> particles.</summary>
        public void Build(float[] x, float[] y, float[] z, float[] mass, int count)
        {
            Count = count;
            GroupCount = 0;
            _nodeCount = 0;
            if (count == 0) return;
            int padded = count + Math.Max(4, Vector<float>.Count);
            if (SX.Length < padded)
            {
                int cap = padded + padded / 4;
                Order = new int[cap]; _order2 = new int[cap];
                _keys = new long[cap]; _keys2 = new long[cap];
                SX = new float[cap]; SY = new float[cap]; SZ = new float[cap]; SM = new float[cap];
            }

            float minX = float.MaxValue, minY = float.MaxValue, minZ = float.MaxValue;
            float maxX = float.MinValue, maxY = float.MinValue, maxZ = float.MinValue;
            for (int i = 0; i < count; i++)
            {
                float px = x[i], py = y[i], pz = z[i];
                if (px < minX) minX = px;
                if (px > maxX) maxX = px;
                if (py < minY) minY = py;
                if (py > maxY) maxY = py;
                if (pz < minZ) minZ = pz;
                if (pz > maxZ) maxZ = pz;
            }
            float extent = Math.Max(maxX - minX, Math.Max(maxY - minY, maxZ - minZ));
            float scale = extent > 0 ? ((1 << Bits) - 1) / extent : 0;
            for (int i = 0; i < count; i++)
            {
                _keys[i] = Spread((int)((x[i] - minX) * scale))
                         | (Spread((int)((y[i] - minY) * scale)) << 1)
                         | (Spread((int)((z[i] - minZ) * scale)) << 2);
                Order[i] = i;
            }
            Sort(count);
            for (int s = 0; s < count; s++)
            {
                int i = Order[s];
                SX[s] = x[i]; SY[s] = y[i]; SZ[s] = z[i]; SM[s] = mass[i];
            }
            for (int s = count; s < count + Vector<float>.Count; s++) SX[s] = SY[s] = SZ[s] = SM[s] = 0;

            _nodeCount = 1;
            BuildNode(0, 0, count, 3 * (Bits - 1));
            BuildGroups(0);
        }

        private static long Spread(int value)
        {
            long v = Math.Min(Math.Max(value, 0), (1 << Bits) - 1);
            v = (v | (v << 32)) & 0x1f00000000ffffL;
            v = (v | (v << 16)) & 0x1f0000ff0000ffL;
            v = (v | (v << 8)) & 0x100f00f00f00f00fL;
            v = (v | (v << 4)) & 0x10c30c30c30c30c3L;
            v = (v | (v << 2)) & 0x1249249249249249L;
            return v;
        }

        [MethodImpl(Lanes.Optimized)]
        private void Sort(int count)
        {
            long[] keys = _keys, keys2 = _keys2;
            int[] order = Order, order2 = _order2;
            for (int shift = 0; shift < 3 * Bits; shift += RadixBits)
            {
                Array.Clear(_hist, 0, _hist.Length);
                for (int i = 0; i < count; i++) _hist[(int)(keys[i] >> shift) & ((1 << RadixBits) - 1)]++;
                int sum = 0;
                for (int b = 0; b < _hist.Length; b++) { int c = _hist[b]; _hist[b] = sum; sum += c; }
                for (int i = 0; i < count; i++)
                {
                    int p = _hist[(int)(keys[i] >> shift) & ((1 << RadixBits) - 1)]++;
                    keys2[p] = keys[i];
                    order2[p] = order[i];
                }
                var tk = keys; keys = keys2; keys2 = tk;
                var to = order; order = order2; order2 = to;
            }
            _keys = keys; _keys2 = keys2; Order = order; _order2 = order2;
        }

        [MethodImpl(Lanes.Optimized)]
        private void BuildNode(int index, int start, int count, int shift)
        {
            // Skip levels where every particle falls in the same octant.
            while (shift >= 0 && ((_keys[start] ^ _keys[start + count - 1]) >> shift) == 0) shift -= 3;

            bool leaf = count <= LeafSize || shift < 0;
            float minX = float.MaxValue, minY = float.MaxValue, minZ = float.MaxValue;
            float maxX = float.MinValue, maxY = float.MinValue, maxZ = float.MinValue;
            float m = 0, cx = 0, cy = 0, cz = 0;
            int firstChild = 0, childCount = 0;

            if (leaf)
            {
                for (int s = start; s < start + count; s++)
                {
                    float px = SX[s], py = SY[s], pz = SZ[s], pm = SM[s];
                    minX = Math.Min(minX, px); maxX = Math.Max(maxX, px);
                    minY = Math.Min(minY, py); maxY = Math.Max(maxY, py);
                    minZ = Math.Min(minZ, pz); maxZ = Math.Max(maxZ, pz);
                    m += pm; cx += pm * px; cy += pm * py; cz += pm * pz;
                }
            }
            else
            {
                Span<int> starts = stackalloc int[9];
                int end = start + count;
                int at = start;
                while (at < end)
                {
                    starts[childCount++] = at;
                    long prefix = _keys[at] >> shift;
                    int lo = at + 1, hi = end;
                    while (lo < hi)
                    {
                        int mid = (lo + hi) >> 1;
                        if ((_keys[mid] >> shift) == prefix) lo = mid + 1; else hi = mid;
                    }
                    at = lo;
                }
                starts[childCount] = end;
                firstChild = _nodeCount;
                _nodeCount += childCount;
                if (_nodeCount > _nodes.Length) Array.Resize(ref _nodes, Math.Max(_nodeCount, _nodes.Length * 2));
                for (int c = 0; c < childCount; c++)
                    BuildNode(firstChild + c, starts[c], starts[c + 1] - starts[c], shift - 3);
                for (int c = 0; c < childCount; c++)
                {
                    ref var ch = ref _nodes[firstChild + c];
                    minX = Math.Min(minX, ch.MinX); maxX = Math.Max(maxX, ch.MaxX);
                    minY = Math.Min(minY, ch.MinY); maxY = Math.Max(maxY, ch.MaxY);
                    minZ = Math.Min(minZ, ch.MinZ); maxZ = Math.Max(maxZ, ch.MaxZ);
                    m += ch.Mass; cx += ch.Mass * ch.Cx; cy += ch.Mass * ch.Cy; cz += ch.Mass * ch.Cz;
                }
            }

            if (m > 0) { cx /= m; cy /= m; cz /= m; }
            else { cx = 0.5f * (minX + maxX); cy = 0.5f * (minY + maxY); cz = 0.5f * (minZ + maxZ); }

            ref var node = ref _nodes[index];
            node.MinX = minX; node.MinY = minY; node.MinZ = minZ;
            node.MaxX = maxX; node.MaxY = maxY; node.MaxZ = maxZ;
            node.Cx = cx; node.Cy = cy; node.Cz = cz; node.Mass = m;
            node.Size = Math.Max(maxX - minX, Math.Max(maxY - minY, maxZ - minZ));
            float ox = cx - 0.5f * (minX + maxX), oy = cy - 0.5f * (minY + maxY), oz = cz - 0.5f * (minZ + maxZ);
            node.Offset = (float)Math.Sqrt(ox * ox + oy * oy + oz * oz);
            node.Start = start; node.Count = count;
            node.FirstChild = firstChild; node.ChildCount = childCount;
        }

        /// <summary>Growable per-thread work list.</summary>
        internal sealed class Scratch
        {
            public float[] X = new float[1024], Y = new float[1024], Z = new float[1024], M = new float[1024];
            public int[] Index = new int[1024];
            public int Count;
            /// <summary>Further columns gathered beside the positions by the particle solver.</summary>
            public readonly float[][] Extra = new float[8][];

            public Scratch()
            {
                for (int i = 0; i < Extra.Length; i++) Extra[i] = Array.Empty<float>();
            }

            /// <summary>Makes the first <paramref name="columns"/> extra columns as long as the others.</summary>
            public void EnsureColumns(int columns)
            {
                for (int i = 0; i < columns; i++)
                    if (Extra[i].Length < X.Length) Extra[i] = new float[X.Length];
            }

            public void EnsureRoom(int extra)
            {
                int need = Count + extra + Vector<float>.Count;
                if (need <= X.Length) return;
                int cap = Math.Max(need, X.Length * 2);
                Array.Resize(ref X, cap); Array.Resize(ref Y, cap); Array.Resize(ref Z, cap);
                Array.Resize(ref M, cap); Array.Resize(ref Index, cap);
            }
        }

        [ThreadStatic] private static Scratch? _scratch;
        internal static Scratch ThreadScratch => _scratch ??= new Scratch();

        /// <summary>
        /// Gravity on the particles of one group, written in sorted order. The potential is per
        /// unit mass. <paramref name="softening"/> is the Plummer length.
        /// </summary>
        [MethodImpl(Lanes.Optimized)]
        public void GroupGravity(int group, float g, float softening, float[] ax, float[] ay, float[] az, float[]? potential)
        {
            var list = ThreadScratch;
            list.Count = 0;
            var target = _groups[group];
            float bx = 0.5f * (target.MinX + target.MaxX), by = 0.5f * (target.MinY + target.MaxY), bz = 0.5f * (target.MinZ + target.MaxZ);
            float ex = 0.5f * (target.MaxX - target.MinX), ey = 0.5f * (target.MaxY - target.MinY), ez = 0.5f * (target.MaxZ - target.MinZ);
            float invTheta = 1f / Math.Max(Theta, 0.05f);

            Span<int> stack = stackalloc int[StackSize];
            int top = 0;
            stack[top++] = 0;
            while (top > 0)
            {
                ref var n = ref _nodes[stack[--top]];
                float dx = Math.Max(Math.Abs(n.Cx - bx) - ex, 0);
                float dy = Math.Max(Math.Abs(n.Cy - by) - ey, 0);
                float dz = Math.Max(Math.Abs(n.Cz - bz) - ez, 0);
                float open = n.Size * invTheta + n.Offset;
                if (dx * dx + dy * dy + dz * dz > open * open)
                {
                    list.EnsureRoom(1);
                    int k = list.Count++;
                    list.X[k] = n.Cx; list.Y[k] = n.Cy; list.Z[k] = n.Cz; list.M[k] = n.Mass;
                }
                else if (n.ChildCount == 0)
                {
                    // Whole vectors: both ends have room to spare, and leaves are too short for a block copy.
                    list.EnsureRoom(n.Count);
                    int from = n.Start, to = list.Count;
                    for (int s = 0; s < n.Count; s += Vector<float>.Count)
                    {
                        new Vector<float>(SX, from + s).CopyTo(list.X, to + s);
                        new Vector<float>(SY, from + s).CopyTo(list.Y, to + s);
                        new Vector<float>(SZ, from + s).CopyTo(list.Z, to + s);
                        new Vector<float>(SM, from + s).CopyTo(list.M, to + s);
                    }
                    list.Count += n.Count;
                }
                else
                {
                    for (int c = 0; c < n.ChildCount; c++) stack[top++] = n.FirstChild + c;
                }
            }

            int width = Vector<float>.Count;
            int count = list.Count;
            list.EnsureRoom(width);
            for (int k = count; k < count + width; k++) { list.X[k] = list.Y[k] = list.Z[k] = list.M[k] = 0; }

            float eps2 = Math.Max(softening * softening, 1e-12f);
            var veps = new Vector<float>(eps2);
            float[] X = list.X, Y = list.Y, Z = list.Z, M = list.M;
            float invEps = 1f / (float)Math.Sqrt(eps2);
            for (int s = target.Start; s < target.Start + target.Count; s++)
            {
                var px = new Vector<float>(SX[s]);
                var py = new Vector<float>(SY[s]);
                var pz = new Vector<float>(SZ[s]);
                var sx = Vector<float>.Zero; var sy = Vector<float>.Zero; var sz = Vector<float>.Zero; var sp = Vector<float>.Zero;
                for (int k = 0; k < count; k += width)
                {
                    var dx = Lanes.At(X, k) - px;
                    var dy = Lanes.At(Y, k) - py;
                    var dz = Lanes.At(Z, k) - pz;
                    var inv = Lanes.InverseRootFast(Lanes.MulAdd(dx, dx, Lanes.MulAdd(dy, dy, Lanes.MulAdd(dz, dz, veps))));
                    var mi = Lanes.At(M, k) * inv;
                    var mi3 = mi * inv * inv;
                    sx = Lanes.MulAdd(dx, mi3, sx); sy = Lanes.MulAdd(dy, mi3, sy); sz = Lanes.MulAdd(dz, mi3, sz); sp += mi;
                }
                ax[s] = g * Vector.Dot(sx, Vector<float>.One);
                ay[s] = g * Vector.Dot(sy, Vector<float>.One);
                az[s] = g * Vector.Dot(sz, Vector<float>.One);
                if (potential != null) potential[s] = -g * (Vector.Dot(sp, Vector<float>.One) - SM[s] * invEps);
            }
        }

        /// <summary>Notes in every node the largest reach (kernel support) of its particles, for <see cref="QueryNear"/>.</summary>
        [MethodImpl(Lanes.Optimized)]
        internal void SetReach(float[] reach)
        {
            // Children come after their parent.
            for (int k = _nodeCount - 1; k >= 0; k--)
            {
                ref var n = ref _nodes[k];
                float r = 0;
                if (n.ChildCount == 0) for (int s = n.Start; s < n.Start + n.Count; s++) r = Math.Max(r, reach[s]);
                else for (int c = 0; c < n.ChildCount; c++) r = Math.Max(r, _nodes[n.FirstChild + c].Reach);
                n.Reach = r;
            }
        }

        /// <summary>
        /// Collects the sorted indices and positions of all particles that may lie within the mean of the two
        /// reaches from one inside the box, given the largest reach there.
        /// </summary>
        [MethodImpl(Lanes.Optimized)]
        internal void QueryNear(Vector3 min, Vector3 max, float reach, Scratch list)
        {
            list.Count = 0;
            if (_nodeCount == 0) return;
            Span<int> stack = stackalloc int[StackSize];
            int top = 0;
            stack[top++] = 0;
            while (top > 0)
            {
                ref var n = ref _nodes[stack[--top]];
                float dx = Math.Max(Math.Max(n.MinX - max.X, min.X - n.MaxX), 0);
                float dy = Math.Max(Math.Max(n.MinY - max.Y, min.Y - n.MaxY), 0);
                float dz = Math.Max(Math.Max(n.MinZ - max.Z, min.Z - n.MaxZ), 0);
                // A little more than needed, so that rounding loses nobody.
                float r = 0.50001f * (reach + n.Reach), r2 = r * r;
                if (dx * dx + dy * dy + dz * dz > r2) continue;
                if (n.ChildCount == 0)
                {
                    list.EnsureRoom(n.Count + 4);
                    int length = Lanes.Near(SX, SY, SZ, n.Start, n.Count, min, max, r2, list.X, list.Y, list.Z, list.Index, list.Count);
                    if (length >= 0)
                    {
                        list.Count = length;
                        continue;
                    }
                    for (int s = n.Start; s < n.Start + n.Count; s++)
                    {
                        // Written in any case and kept only if near: about half are, which no branch can guess.
                        float x = SX[s], y = SY[s], z = SZ[s];
                        int k = list.Count;
                        list.Index[k] = s; list.X[k] = x; list.Y[k] = y; list.Z[k] = z;
                        float ex = Math.Max(Math.Max(x - max.X, min.X - x), 0);
                        float ey = Math.Max(Math.Max(y - max.Y, min.Y - y), 0);
                        float ez = Math.Max(Math.Max(z - max.Z, min.Z - z), 0);
                        list.Count = k + (ex * ex + ey * ey + ez * ez <= r2 ? 1 : 0);
                    }
                }
                else
                {
                    for (int c = 0; c < n.ChildCount; c++) stack[top++] = n.FirstChild + c;
                }
            }
        }

        private float _g, _softening;
        private float[] _ax = Array.Empty<float>(), _ay = Array.Empty<float>(), _az = Array.Empty<float>(), _pot = Array.Empty<float>();
        private Action<int>? _walk;

        /// <summary>Parallel gravity for all built particles, written in original particle order.</summary>
        public void ComputeAccelerations(float g, float softening, float[] ax, float[] ay, float[] az, float[]? potential = null)
        {
            if (_ax.Length < Count)
            {
                _ax = new float[Order.Length]; _ay = new float[Order.Length]; _az = new float[Order.Length]; _pot = new float[Order.Length];
            }
            _g = g; _softening = softening;
            _walk ??= i => GroupGravity(i, _g, _softening, _ax, _ay, _az, _pot);
            Parallel.For(0, GroupCount, _walk);
            for (int s = 0; s < Count; s++)
            {
                int i = Order[s];
                ax[i] = _ax[s]; ay[i] = _ay[s]; az[i] = _az[s];
                if (potential != null) potential[i] = _pot[s];
            }
        }
    }
}
