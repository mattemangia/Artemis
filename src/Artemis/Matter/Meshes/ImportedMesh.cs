using System;
using System.Collections.Generic;
using Vector2 = System.Numerics.Vector2;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter.Meshes
{
    /// <summary>A named piece of a model (object, group or material of the file).</summary>
    public sealed class MeshPart
    {
        /// <summary>Name from the file.</summary>
        public string Name { get; set; } = "";
        /// <summary>Base colour as 0xAARRGGBB (sRGB); 0 when the file gives none.</summary>
        public uint Color { get; set; }
        /// <summary>Index into <see cref="ImportedMesh.Textures"/>, or -1.</summary>
        public int Texture { get; set; } = -1;
    }

    /// <summary>Axis of a file that points up.</summary>
    public enum MeshUpAxis
    {
        /// <summary>+X.</summary>
        X,
        /// <summary>+Y, the convention of this library.</summary>
        Y,
        /// <summary>+Z, common for CAD files.</summary>
        Z,
    }

    /// <summary>A triangle model read from a file.</summary>
    public sealed class ImportedMesh
    {
        /// <summary>Vertex positions.</summary>
        public List<Vector3> Positions { get; } = new List<Vector3>();
        /// <summary>Three vertex indices per triangle.</summary>
        public List<int> Indices { get; } = new List<int>();
        /// <summary>Part of every triangle.</summary>
        public List<int> TrianglePart { get; } = new List<int>();
        /// <summary>The pieces of the model.</summary>
        public List<MeshPart> Parts { get; } = new List<MeshPart>();
        /// <summary>Colour per vertex (0xAARRGGBB, 0 = none), or empty.</summary>
        public List<uint> VertexColors { get; } = new List<uint>();
        /// <summary>Texture coordinate per vertex, origin top left, or empty.</summary>
        public List<Vector2> TexCoords { get; } = new List<Vector2>();
        /// <summary>Encoded images (PNG, JPEG...) referenced by the parts.</summary>
        public List<byte[]> Textures { get; } = new List<byte[]>();
        /// <summary>Problems met while reading.</summary>
        public List<string> Warnings { get; } = new List<string>();
        /// <summary>File format: obj, stl, ply or gltf.</summary>
        public string Format { get; set; } = "";

        /// <summary>Number of triangles.</summary>
        public int TriangleCount => Indices.Count / 3;

        /// <summary>Bounds of the vertices used by triangles.</summary>
        public (Vector3 Min, Vector3 Max) GetBounds() => BoundsOf(-1);

        /// <summary>Bounds of one part (-1: the whole model).</summary>
        public (Vector3 Min, Vector3 Max) BoundsOf(int part)
        {
            var min = new Vector3(float.MaxValue);
            var max = new Vector3(float.MinValue);
            for (int i = 0; i < Indices.Count; i++)
            {
                if (part >= 0 && TrianglePart[i / 3] != part) continue;
                int v = Indices[i];
                if (v < 0 || v >= Positions.Count || !MeshTopology.Usable(Positions[v])) continue;
                min = Vector3.Min(min, Positions[v]);
                max = Vector3.Max(max, Positions[v]);
            }
            return min.X > max.X ? (Vector3.Zero, Vector3.Zero) : (min, max);
        }

        /// <summary>Holes, flipped triangles and other defects.</summary>
        public MeshDefects Analyze() => MeshTopology.Build(Positions, Indices).Defects;

        /// <summary>Metres per file unit guessed from the format and the size; override when wrong.</summary>
        public float GuessUnitScale()
        {
            if (Format == "gltf") return 1f;
            (Vector3 min, Vector3 max) = GetBounds();
            Vector3 size = max - min;
            float extent = Math.Max(size.X, Math.Max(size.Y, size.Z));
            if (extent >= 200 || Format == "stl" && extent >= 5) return 0.001f;
            return extent >= 20 ? 0.01f : 1f;
        }

        /// <summary>Usual up axis of the format.</summary>
        public MeshUpAxis GuessUpAxis() => Format == "stl" ? MeshUpAxis.Z : MeshUpAxis.Y;

        /// <summary>
        /// A copy in this library's frame: the given axis turned to +Y, then turned about it by
        /// quarter turns, scaled, with the bounding box centred on the origin.
        /// </summary>
        public ImportedMesh Transformed(float scale, MeshUpAxis up, int quarterTurns = 0)
        {
            var result = new ImportedMesh { Format = Format };
            Vector3 Turn(Vector3 p)
            {
                if (up == MeshUpAxis.Z) p = new Vector3(p.X, p.Z, -p.Y);
                else if (up == MeshUpAxis.X) p = new Vector3(-p.Y, p.X, p.Z);
                for (int i = 0; i < (quarterTurns & 3); i++) p = new Vector3(p.Z, p.Y, -p.X);
                return p * scale;
            }
            foreach (Vector3 p in Positions) result.Positions.Add(Turn(p));
            result.Indices.AddRange(Indices);
            result.TrianglePart.AddRange(TrianglePart);
            result.Parts.AddRange(Parts);
            result.VertexColors.AddRange(VertexColors);
            result.TexCoords.AddRange(TexCoords);
            result.Textures.AddRange(Textures);
            result.Warnings.AddRange(Warnings);
            (Vector3 min, Vector3 max) = result.GetBounds();
            Vector3 centre = (min + max) * 0.5f;
            for (int i = 0; i < result.Positions.Count; i++) result.Positions[i] -= centre;
            return result;
        }
    }
}
