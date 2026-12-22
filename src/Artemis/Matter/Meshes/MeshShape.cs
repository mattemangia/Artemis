using System;
using System.Collections.Generic;
using Quaternion = System.Numerics.Quaternion;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter.Meshes
{
    /// <summary>
    /// The solid of a voxelised model, or of some of its parts, as a shape centred on a point
    /// of the model frame.
    /// </summary>
    public sealed class MeshShape : IMatterShape
    {
        private readonly bool[]? _parts;

        /// <summary>The whole solid, centred on the middle of its bounds.</summary>
        public MeshShape(MeshVolume volume) : this(volume, null, null) { }

        /// <summary>
        /// Some parts of the solid (null: all), centred on <paramref name="center"/> (null:
        /// the middle of the filled bounds).
        /// </summary>
        public MeshShape(MeshVolume volume, IEnumerable<int>? parts, Vector3? center = null, Vector3? halfExtents = null)
        {
            Volume = volume ?? throw new ArgumentNullException(nameof(volume));
            if (parts != null)
            {
                _parts = new bool[65536];
                foreach (int p in parts)
                    if (p >= 0 && p < _parts.Length) _parts[p] = true;
            }
            Center = center ?? (volume.Min + volume.Max) * 0.5f;
            if (volume.Settings.Dimensions == 2) Center = new Vector3(Center.X, Center.Y, 0);
            Vector3 reach = Vector3.Max(Vector3.Abs(volume.Max - Center), Vector3.Abs(volume.Min - Center));
            if (volume.Settings.Dimensions == 2) reach.Z = volume.Settings.Spacing / 2;
            HalfExtents = halfExtents ?? reach;
        }

        /// <summary>The voxelised model.</summary>
        public MeshVolume Volume { get; }
        /// <summary>Point of the model frame at the origin of the shape.</summary>
        public Vector3 Center { get; }
        /// <inheritdoc/>
        public Vector3 HalfExtents { get; }

        /// <inheritdoc/>
        public bool Contains(Vector3 local)
        {
            int part = Volume.PartAt(local + Center);
            return part >= 0 && (_parts == null || _parts[part]);
        }

        /// <summary>
        /// The lattice sites inside the shape, in its frame: the points
        /// <see cref="MatterWorld.AddBody(IMatterShape, MatterMaterial, Vector3, Quaternion, Vector3, bool, MatterOverlap)"/>
        /// fills with particles at spacing <paramref name="h"/>.
        /// </summary>
        public static List<Vector3> Lattice(IMatterShape shape, float h, int dimensions, int maxPoints = int.MaxValue)
        {
            if (shape == null) throw new ArgumentNullException(nameof(shape));
            if (!(h > 0)) throw new ArgumentOutOfRangeException(nameof(h));
            var points = new List<Vector3>();
            Vector3 half = shape.HalfExtents;
            if (dimensions == 2)
            {
                float row = h * (float)Math.Sqrt(3) / 2;
                int rows = Math.Max(1, (int)Math.Round(2 * half.Y / row));
                int columns = Math.Max(1, (int)Math.Round(2 * half.X / h));
                float y0 = -(rows - 1) * row / 2;
                float x0 = -(columns - 1) * h / 2 - h / 4;
                for (int r = 0; r < rows; r++)
                    for (int c = 0; c <= columns && points.Count < maxPoints; c++)
                    {
                        var p = new Vector3(x0 + c * h + ((r & 1) != 0 ? h / 2 : 0), y0 + r * row, 0);
                        if (shape.Contains(p)) points.Add(p);
                    }
            }
            else
            {
                float a = h / (float)Math.Sqrt(2);
                int nx = Math.Max(1, (int)Math.Round(2 * half.X / a));
                int ny = Math.Max(1, (int)Math.Round(2 * half.Y / a));
                int nz = Math.Max(1, (int)Math.Round(2 * half.Z / a));
                for (int k = 0; k < nz; k++)
                    for (int j = 0; j < ny; j++)
                        for (int i = (j + k) & 1; i < nx && points.Count < maxPoints; i += 2)
                        {
                            var p = new Vector3((i - (nx - 1) / 2f) * a, (j - (ny - 1) / 2f) * a, (k - (nz - 1) / 2f) * a);
                            if (shape.Contains(p)) points.Add(p);
                        }
            }
            return points;
        }

        /// <summary>Volume (2D: area times depth) one lattice particle stands for.</summary>
        public static float CellVolume(float h, int dimensions) =>
            dimensions == 2 ? (float)(Math.Sqrt(3) / 2) * h * h * h : h * h * h / (float)Math.Sqrt(2);

        /// <summary>
        /// Adds a voxelised model as one bonded body with a material per part (null leaves a
        /// part out). <paramref name="position"/> is where the middle of the solid goes.
        /// Returns the body id or -1.
        /// </summary>
        public static int AddBody(MatterWorld world, MeshVolume volume, Func<int, MatterMaterial?> materialOfPart, Vector3 position,
            Quaternion rotation, Vector3 velocity, bool anchored = false, MatterOverlap overlap = MatterOverlap.Reject)
        {
            if (world == null) throw new ArgumentNullException(nameof(world));
            if (materialOfPart == null) throw new ArgumentNullException(nameof(materialOfPart));
            var shape = new MeshShape(volume);
            return world.AddBody(shape, p =>
            {
                int part = volume.PartAt(p + shape.Center);
                return part < 0 ? null : materialOfPart(part);
            }, position, rotation, velocity, anchored, overlap);
        }
    }
}
