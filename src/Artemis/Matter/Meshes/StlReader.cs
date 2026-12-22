using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Text;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter.Meshes
{
    // STL, binary or ASCII. Stored normals are ignored: the winding gives the orientation.
    internal static class StlReader
    {
        public static void Read(byte[] data, ImportedMesh mesh, MeshImportOptions options)
        {
            bool text = data.Length >= 5 && Encoding.ASCII.GetString(data, 0, Math.Min(data.Length, 64)).TrimStart()
                .StartsWith("solid", StringComparison.OrdinalIgnoreCase);
            long count = data.Length >= 84 ? BitConverter.ToUInt32(data, 80) : -1;
            bool exact = count >= 0 && 84 + 50 * count == data.Length;
            if (exact || !text) Binary(data, count, mesh, options);
            else Ascii(data, mesh, options);
        }

        private static void Binary(byte[] data, long count, ImportedMesh mesh, MeshImportOptions options)
        {
            if (count < 0) throw new MeshImportException("Truncated STL: shorter than its header.");
            if (count > options.MaxTriangles) throw new MeshImportException($"Too many triangles (limit {options.MaxTriangles}).");
            if (84 + 50 * count > data.Length)
                throw new MeshImportException($"Truncated STL: {count} triangles declared, {(data.Length - 84) / 50} present.");
            mesh.Parts.Add(new MeshPart { Name = "model" });
            for (int t = 0; t < count; t++)
            {
                if ((t & 16383) == 0) options.Cancellation.ThrowIfCancellationRequested();
                int at = 84 + 50 * t + 12;
                for (int k = 0; k < 3; k++, at += 12)
                {
                    mesh.Indices.Add(mesh.Positions.Count);
                    mesh.Positions.Add(new Vector3(BitConverter.ToSingle(data, at), BitConverter.ToSingle(data, at + 4),
                        BitConverter.ToSingle(data, at + 8)));
                }
                mesh.TrianglePart.Add(0);
            }
            MeshImporter.CheckSize(mesh, options);
        }

        private static void Ascii(byte[] data, ImportedMesh mesh, MeshImportOptions options)
        {
            using var reader = new StreamReader(new MemoryStream(data, false), Encoding.UTF8, true);
            var loop = new List<Vector3>();
            var triangles = new List<int>();
            int part = -1, number = 0;
            bool closed = true;
            string? line;
            while ((line = reader.ReadLine()) != null)
            {
                number++;
                if (line.Length > 4096) throw new FormatException($"Line {number} is too long.");
                if ((number & 8191) == 0) options.Cancellation.ThrowIfCancellationRequested();
                string[] words = line.Split(new[] { ' ', '\t' }, StringSplitOptions.RemoveEmptyEntries);
                if (words.Length == 0) continue;
                switch (words[0].ToLowerInvariant())
                {
                    case "solid":
                        closed = false;
                        string name = line.Trim().Substring(5).Trim();
                        part = mesh.Parts.Count;
                        if (part >= 4096) part--;
                        else mesh.Parts.Add(new MeshPart { Name = name.Length > 0 ? name : "model" });
                        break;
                    case "endsolid":
                        closed = true;
                        break;
                    case "vertex":
                        var p = new Vector3();
                        if (words.Length < 4
                            || !float.TryParse(words[1], NumberStyles.Float, CultureInfo.InvariantCulture, out p.X)
                            || !float.TryParse(words[2], NumberStyles.Float, CultureInfo.InvariantCulture, out p.Y)
                            || !float.TryParse(words[3], NumberStyles.Float, CultureInfo.InvariantCulture, out p.Z))
                            throw new FormatException($"Line {number}: invalid vertex.");
                        if (loop.Count >= Triangulator.MaxCorners) throw new FormatException($"Line {number}: facet with too many vertices.");
                        loop.Add(p);
                        break;
                    case "endloop":
                        if (part < 0) { part = 0; mesh.Parts.Add(new MeshPart { Name = "model" }); }
                        triangles.Clear();
                        Triangulator.Triangulate(loop, triangles);
                        foreach (int corner in triangles)
                        {
                            mesh.Indices.Add(mesh.Positions.Count);
                            mesh.Positions.Add(loop[corner]);
                        }
                        for (int i = 0; i < triangles.Count / 3; i++) mesh.TrianglePart.Add(part);
                        loop.Clear();
                        MeshImporter.CheckSize(mesh, options);
                        break;
                }
            }
            if (!closed) throw new MeshImportException("Truncated STL: 'endsolid' is missing.");
        }
    }
}
