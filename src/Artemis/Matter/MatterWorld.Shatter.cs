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
        // How much stronger a block is than the joints around it, which have the strength of the material.
        private const float BlockInside = 1.7f;

        // Stone and concrete come apart in blocks with flat faces, not grain by grain. The blocks are
        // there from the start as Voronoi cells, and a crack finds its way along their joints.
        private void DivideIntoBlocks(List<int> particles, int[] keep, List<System.Numerics.Vector3> points)
        {
            if (particles.Count == 0) return;
            Dictionary<int, (int, int, int)>? cells = null;
            Destruction.VoronoiField? field = null;
            float size = 0;
            for (int n = 0; n < keep.Length; n++)
            {
                int i = keep[n];
                if (i < 0 || !(_info[_mx[i]].Block > 0)) continue;
                float wanted = Math.Max(_info[_mx[i]].Block, 3.2f * _h);
                if (field == null || wanted != size) field = new Destruction.VoronoiField(size = wanted, _uid[particles[0]], _dim == 2);
                (cells ??= new Dictionary<int, (int, int, int)>())[i] = field.CellOf(new Core.Vector3D(points[n].X, points[n].Y, points[n].Z));
            }
            if (cells == null) return;
            foreach (var (i, cell) in cells)
                for (int s = 0; s < _nBonds[i]; s++)
                {
                    ref Bond bond = ref _bonds[i * _slots + s];
                    if (_mx[bond.J] == _mx[i] && cells.TryGetValue(bond.J, out var other) && cell == other) bond.Strength *= BlockInside;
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
