using System;
using System.Collections.Generic;

namespace Artemis.Matter
{
    // Fracture patterns of glass. A lattice of a few particles cannot grow the many cracks
    // of a sheet by itself: they need stress at crack tips far below the spacing. So the
    // first break of a piece cuts it at once along the pattern the material is known for.
    // Cutting only removes bonds: momentum is untouched and the energy stored in them is lost.
    public sealed partial class MatterWorld
    {
        // Stone and concrete come apart in blocks with flat faces, not grain by grain, and never in blocks all of a
        // size: large ones where the load is small, lumps and crumbs of those where it is great, and here and there a
        // block without flaws that comes through whole. The pieces are there from the start as Voronoi cells of three
        // sizes, one over the other, and a crack finds its way along their joints. The joints of the largest have the
        // strength of the material; those inside them are stronger, each by what its block is worth.
        // Wood does the same in splinters: blocks drawn out along the grain, which runs the long way of a plank. Its
        // largest are as long as they are wide, so that a beam still snaps across at the strength it has. And it comes
        // apart along the grain far more easily than across it: bonds square to the grain hold only a part.
        private static readonly float[] BlockSizes = { 2.1f, 1f, 0.5f };
        private static readonly float[] BlockInside = { 1.4f, 2.4f, 5f };
        private static readonly float[] BlockWorth = { 1f, 1f, 1.25f, 1.6f, 1f, 2.2f, 1.25f, 3f };
        private static readonly float[] SplinterInside = { 1.2f, 2.2f, 12f };
        private static readonly float[] SplinterWorth = { 1f, 1f, 1.1f, 1.2f, 1f, 1.3f, 1.1f, 1.4f };
        private static readonly float[] SplinterLength = { 1f, 2.5f, 4f };   // against the width
        private const float SmallestBlock = 1.9f;    // spacings
        private const float SplinterWidth = 0.1f;    // m
        private const float AcrossTheGrain = 0.7f;   // strength of a bond square to the grain
        private const float Nailed = 0.6f;           // and of one between two boards
        private const float SplinterHolds = 3f;      // bonds stronger than this lie inside a splinter: a crack goes round it

        /// <summary>Every bond with the strength it has against that of the material, for the tests.</summary>
        internal IEnumerable<(int A, int B, float Strength)> BondStrengths()
        {
            for (int i = 0; i < _count; i++)
                for (int s = 0; s < _nBonds[i]; s++)
                    if (_bonds[i * _slots + s] is { J: >= 0 } b) yield return (i, b.J, b.Strength);
        }

        private void DivideIntoBlocks(List<int> particles, int[] keep, List<System.Numerics.Vector3> points, ITimberShape? timber = null)
        {
            if (particles.Count == 0) return;
            const int levels = 3;
            Dictionary<int, int>? places = null;
            var cells = new List<(int, int, int)>();
            var ways = new List<(System.Numerics.Vector3 At, System.Numerics.Vector3 Grain, int Member, bool Framed)>();
            var fields = new Destruction.VoronoiField[levels];
            float size = 0;
            HashSet<(int, int, int)>? wood = null;
            float step = 1.5f * _h;
            (int, int, int) Box(System.Numerics.Vector3 q) =>
                ((int)Math.Floor(q.X / step), (int)Math.Floor(q.Y / step), _dim == 2 ? 0 : (int)Math.Floor(q.Z / step));
            for (int n = 0; n < keep.Length; n++)
            {
                int i = keep[n];
                if (i < 0) continue;
                bool splinters = _info[_mx[i]].Splinters;
                if (!splinters && !(_info[_mx[i]].Block > 0)) continue;
                float wanted = splinters ? Math.Max(SplinterWidth, 2.4f * _h) : Math.Max(_info[_mx[i]].Block, 3.2f * _h);
                if (wanted != size)
                {
                    size = wanted;
                    for (int k = 0; k < levels; k++)
                        fields[k] = new Destruction.VoronoiField(Math.Max(BlockSizes[k] * size, SmallestBlock * _h), _uid[particles[0]] + 7919 * k, _dim == 2);
                }
                (places ??= new Dictionary<int, int>())[i] = cells.Count;
                var at = points[n];
                var grain = System.Numerics.Vector3.Zero;
                int member = 0;
                bool framed = false;
                if (splinters && timber != null) (member, grain, framed) = timber.TimberAt(at);
                if (splinters && !(grain.LengthSquared() > 0.25f))
                {
                    if (wood == null)
                    {
                        wood = new HashSet<(int, int, int)>();
                        for (int m = 0; m < keep.Length; m++)
                            if (keep[m] >= 0 && _info[_mx[keep[m]]].Splinters) wood.Add(Box(points[m]));
                    }
                    int Run(System.Numerics.Vector3 way)
                    {
                        int run = 0;
                        for (int sign = -1; sign <= 1; sign += 2)
                            for (int k = 1; k <= 6 && wood.Contains(Box(at + way * (sign * k * step))); k++) run++;
                        return run;
                    }
                    int x = Run(System.Numerics.Vector3.UnitX), y = Run(System.Numerics.Vector3.UnitY),
                        z = _dim == 2 ? 0 : Run(System.Numerics.Vector3.UnitZ);
                    grain = x >= y && x >= z ? System.Numerics.Vector3.UnitX : y >= z ? System.Numerics.Vector3.UnitY : System.Numerics.Vector3.UnitZ;
                }
                ways.Add((at, grain, member, framed));
                for (int k = 0; k < levels; k++)
                {
                    var p = at - grain * (System.Numerics.Vector3.Dot(at, grain) * (1f - 1f / SplinterLength[k]));
                    cells.Add(fields[k].CellOf(new Core.Vector3D(p.X, p.Y, p.Z)));
                }
            }
            if (places == null) return;
            foreach (var (i, own) in places)
            {
                bool wooden = _info[_mx[i]].Splinters;
                float[] inside = wooden ? SplinterInside : BlockInside, worths = wooden ? SplinterWorth : BlockWorth;
                for (int s = 0; s < _nBonds[i]; s++)
                {
                    ref Bond bond = ref _bonds[i * _slots + s];
                    if (_mx[bond.J] != _mx[i] || !places.TryGetValue(bond.J, out int other)) continue;
                    int shared = 0;
                    if (wooden)
                    {
                        var (at, grain, member, framed) = ways[own / levels];
                        var (there, turned, next, joined) = ways[other / levels];
                        if (member != next)
                        {
                            if (!framed || !joined) bond.Strength *= Nailed;
                            continue;
                        }
                        // The bonds askew to the grain carry the load along it too, and hold as they are.
                        var way = System.Numerics.Vector3.Normalize(there - at);
                        float along = Math.Min(Math.Abs(System.Numerics.Vector3.Dot(way, grain)), Math.Abs(System.Numerics.Vector3.Dot(way, turned)));
                        bond.Strength *= AcrossTheGrain + (1f - AcrossTheGrain) * Math.Min(1f, 1.4142f * along);
                    }
                    while (shared < levels && cells[own + shared] == cells[other + shared]) shared++;
                    if (shared == 0) continue;
                    var (x, y, z) = cells[own + shared - 1];
                    uint worth = unchecked(((uint)x * 73856093u ^ (uint)y * 19349663u ^ (uint)z * 83492791u) * 2654435761u) >> 29;
                    bond.Strength *= inside[shared - 1] * worths[worth];
                }
            }
        }

        private readonly List<int> _shatter = new List<int>();
        private readonly List<int> _piece = new List<int>();

        // The piece is the connected group of the same material around the first break.
        private void Shatter(int seed)
        {
            if (!Alive(seed) || _cracked[seed]) return;
            int material = _mx[seed];
            _piece.Clear();
            _piece.Add(seed);
            _cracked[seed] = true;
            for (int k = 0; k < _piece.Count; k++)
            {
                int i = _piece[k], first = i * _slots;
                for (int s = 0; s < _nBonds[i]; s++)
                {
                    int j = _bonds[first + s].J;
                    if (j < 0 || _cracked[j] || _mx[j] != material) continue;
                    _cracked[j] = true;
                    _piece.Add(j);
                }
            }
            // Particles lost by the first blow are still neighbours of the origin.
            var origin = _node[seed];
            var info = _info[material];
            var random = new Random(_uid[seed]);
            float phase0 = (float)(random.NextDouble() * 2 * Math.PI), phase1 = (float)(random.NextDouble() * 2 * Math.PI);
            float phase2 = (float)(random.NextDouble() * 2 * Math.PI);

            // The sheet lies across its thinnest direction, where the cracks are drawn.
            var normal = _dim == 2 ? System.Numerics.Vector3.UnitZ : ThinnestAxis(_piece);
            var u = System.Numerics.Vector3.Normalize(System.Numerics.Vector3.Cross(normal,
                Math.Abs(normal.X) < 0.8f ? System.Numerics.Vector3.UnitX : System.Numerics.Vector3.UnitY));
            var v = System.Numerics.Vector3.Cross(normal, u);

            float dice = info.Dice > 0 ? Math.Max(info.Dice, 1.8f * _h) : 0;
            float inner = Math.Max(info.Shard, 2f * _h);
            long Cell(int i)
            {
                float x = (float)(_node[i].X - origin.X), y = (float)(_node[i].Y - origin.Y), z = (float)(_node[i].Z - origin.Z);
                if (dice > 0)
                {
                    // Small irregular cubes, everywhere.
                    float wx = x / dice + 0.22f * (float)Math.Sin(3.1f * y / dice + phase0);
                    float wy = y / dice + 0.22f * (float)Math.Sin(2.7f * x / dice + phase1);
                    float wz = z / dice + 0.22f * (float)Math.Sin(2.9f * (x + y) / dice + phase2);
                    return Key((int)Math.Floor(wx + 0.25f), (int)Math.Floor(wy + 0.25f), (int)Math.Floor(wz + 0.25f));
                }
                // Radial cracks to the edges, and rings that widen away from the blow.
                var p = new System.Numerics.Vector3(x, y, z);
                float a = System.Numerics.Vector3.Dot(p, u), b = System.Numerics.Vector3.Dot(p, v);
                float r = (float)Math.Sqrt(a * a + b * b);
                float angle = (float)Math.Atan2(b, a);
                angle += 0.22f * (float)Math.Sin(3 * angle + phase0) + 0.12f * (float)Math.Sin(r / inner + phase1);
                float turn = angle / (float)(2 * Math.PI) + 2f;
                int sector = (int)((turn - (float)Math.Floor(turn)) * 9);
                float wavy = r * (1f + 0.2f * (float)Math.Sin(4 * angle + phase2));
                int ring = wavy < inner ? 0 : Math.Min(5, 1 + (int)(Math.Log(wavy / inner) / Math.Log(1.7)));
                return Key(ring, sector, 0);
            }

            foreach (int i in _piece)
            {
                int first = i * _slots, n = _nBonds[i];
                long cell = Cell(i);
                bool wasInterior = n >= FullBonds;
                for (int s = 0; s < n; s++)
                {
                    int j = _bonds[first + s].J;
                    // Each pair is seen from its lower end only, so both ends agree.
                    if (j < 0 || j < i || _mx[j] != material || Cell(j) == cell) continue;
                    bool inside = _nBonds[j] >= FullBonds;
                    _bonds[first + s] = _bonds[first + --n];
                    s--;
                    RemoveSlot(j, i);
                    AddContact(i, j);
                    AddContact(j, i);
                    Dirty(j);
                    if (inside) _exposed.Add(j);
                }
                _nBonds[i] = n;
                Dirty(i);
                if (wasInterior && n < FullBonds) _exposed.Add(i);
                Wake(i);
            }
        }

        // Smallest axis of the cloud of particles: power iteration on trace * I - covariance.
        private System.Numerics.Vector3 ThinnestAxis(List<int> piece)
        {
            double cx = 0, cy = 0, cz = 0;
            foreach (int i in piece) { cx += _node[i].X; cy += _node[i].Y; cz += _node[i].Z; }
            cx /= piece.Count; cy /= piece.Count; cz /= piece.Count;
            double xx = 0, yy = 0, zz = 0, xy = 0, xz = 0, yz = 0;
            foreach (int i in piece)
            {
                double x = _node[i].X - cx, y = _node[i].Y - cy, z = _node[i].Z - cz;
                xx += x * x; yy += y * y; zz += z * z; xy += x * y; xz += x * z; yz += y * z;
            }
            double t = xx + yy + zz;
            var axis = new System.Numerics.Vector3(0.577f, 0.578f, 0.576f);
            for (int k = 0; k < 40; k++)
            {
                var next = new System.Numerics.Vector3(
                    (float)((t - xx) * axis.X - xy * axis.Y - xz * axis.Z),
                    (float)(-xy * axis.X + (t - yy) * axis.Y - yz * axis.Z),
                    (float)(-xz * axis.X - yz * axis.Y + (t - zz) * axis.Z));
                float length = next.Length();
                if (!(length > 0)) break;
                axis = next / length;
            }
            return axis;
        }
    }
}
