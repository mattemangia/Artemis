using System;
using Artemis.Core;

namespace Artemis.Destruction
{
    /// <summary>
    /// Voronoi cells that fill all of space: one seed at random in every cube of a grid. A point finds its cell among
    /// the cubes around it, so solids of any shape and size can be divided without listing the seeds. The cells are
    /// those <see cref="VoronoiFracturer"/> cuts exactly when given the same seeds.
    /// </summary>
    public sealed class VoronoiField
    {
        private readonly double _size;
        private readonly uint _salt;
        private readonly bool _flat;

        /// <summary>Creates a field.</summary>
        /// <param name="size">Mean size of a cell.</param>
        /// <param name="salt">Another number gives other cells.</param>
        /// <param name="flat">Cells of the xy plane: all seeds at z = 0.</param>
        public VoronoiField(double size, int salt = 0, bool flat = false)
        {
            if (!(size > 0)) throw new ArgumentOutOfRangeException(nameof(size));
            _size = size;
            _salt = unchecked((uint)salt * 2654435761u);
            _flat = flat;
        }

        /// <summary>The seed in one cube of the grid.</summary>
        public Vector3D Seed(int x, int y, int z)
        {
            if (_flat) z = 0;
            uint h = unchecked(Mix(Mix(Mix(_salt ^ (uint)x) + (uint)y) + (uint)z));
            // Kept off the walls of the cube, so that no two seeds nearly meet.
            double At(int k, uint r) => (k + 0.1 + 0.8 * ((r & 0xFFFF) / 65535.0)) * _size;
            uint more = Mix(h);
            return new Vector3D(At(x, h), At(y, h >> 16), _flat ? 0 : At(z, more));
        }

        /// <summary>The cube whose seed is nearest to a point: the name of its cell.</summary>
        public (int X, int Y, int Z) CellOf(Vector3D p)
        {
            int cx = (int)Math.Floor(p.X / _size), cy = (int)Math.Floor(p.Y / _size), cz = _flat ? 0 : (int)Math.Floor(p.Z / _size);
            // The seed of the point's own cube first: most cubes farther off cannot hold a nearer one.
            var best = (cx, cy, cz);
            double nearest = To(Seed(cx, cy, cz));
            int deep = _flat ? 0 : 2;
            for (int z = cz - deep; z <= cz + deep; z++)
            {
                double az = _flat ? 0 : Off(p.Z, z);
                for (int y = cy - 2; y <= cy + 2; y++)
                {
                    double ay = az + Off(p.Y, y);
                    if (ay >= nearest) continue;
                    for (int x = cx - 2; x <= cx + 2; x++)
                    {
                        if (ay + Off(p.X, x) >= nearest || x == cx && y == cy && z == cz) continue;
                        double d = To(Seed(x, y, z));
                        if (d < nearest) (nearest, best) = (d, (x, y, z));
                    }
                }
            }
            return best;

            double To(Vector3D s)
            {
                double dx = s.X - p.X, dy = s.Y - p.Y, dz = _flat ? 0 : s.Z - p.Z;
                return dx * dx + dy * dy + dz * dz;
            }

            // Square of how far the seeds of a row of cubes are at least.
            double Off(double at, int k)
            {
                double away = Math.Max((k + 0.1) * _size - at, at - (k + 0.9) * _size);
                return away > 0 ? away * away : 0;
            }
        }

        private static uint Mix(uint h)
        {
            unchecked
            {
                h ^= h >> 16; h *= 2246822519u;
                h ^= h >> 13; h *= 3266489917u;
                return h ^ h >> 16;
            }
        }
    }
}
