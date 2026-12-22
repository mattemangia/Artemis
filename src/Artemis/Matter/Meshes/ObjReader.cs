using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Text;
using Vector2 = System.Numerics.Vector2;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter.Meshes
{
    // Wavefront OBJ with groups and materials. Also the parser behind TriangleMesh.ParseObj.
    internal static class ObjReader
    {
        private const int MaxLine = 1 << 20;
        private const int MaxWarnings = 8;

        private sealed class Material
        {
            public string Name = "";
            public uint Color;
            public int Texture = -1;
        }

        public static void Read(byte[] data, ImportedMesh mesh, MeshImportOptions options)
        {
            using var reader = new StreamReader(new MemoryStream(data, false), Encoding.UTF8, true);
            Parse(reader, mesh, options, data.Length);
        }

        // keepVertices: the mesh vertices are exactly the 'v' records, in file order (no texture seams).
        public static void Parse(TextReader reader, ImportedMesh mesh, MeshImportOptions options, long length = 0, bool keepVertices = false)
        {
            var positions = new List<Vector3>();
            var colors = new List<uint>();
            var texture = new List<Vector2>();
            var vertices = new Dictionary<(int, int), int>();
            var parts = new Dictionary<(string, string), int>();
            var materials = new Dictionary<string, Material>(StringComparer.Ordinal);
            var face = new List<(int V, int T)>(8);
            var corners = new List<Vector3>(8);
            var triangles = new List<int>(24);
            var separators = new[] { ' ', '\t', '\r', '\f', '\v' };
            string group = "", material = "";
            int part = -1, lineNumber = 0, rejected = 0, strange = 0;
            long read = 0;
            bool anyColor = false, anyTexture = false;
            var joined = new StringBuilder();

            string? NextLine()
            {
                string? line = reader.ReadLine();
                if (line == null) return null;
                lineNumber++;
                read += line.Length + 1;
                if (line.Length > MaxLine) throw new FormatException($"Line {lineNumber} is too long.");
                return line;
            }

            float Number(string text, int line)
            {
                if (float.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out float v)) return v;
                string shown = text.Length > 24 ? text.Substring(0, 24) + "..." : text;
                throw new FormatException($"Line {line}: '{shown}' is not a number.");
            }

            string? current;
            while ((current = NextLine()) != null)
            {
                int first = lineNumber;
                // A trailing backslash joins the next line.
                if (current.TrimEnd().EndsWith("\\", StringComparison.Ordinal))
                {
                    joined.Clear();
                    while (current != null && current.TrimEnd().EndsWith("\\", StringComparison.Ordinal))
                    {
                        string kept = current.TrimEnd();
                        joined.Append(kept, 0, kept.Length - 1).Append(' ');
                        if (joined.Length > MaxLine) throw new FormatException($"Line {first} is too long.");
                        current = NextLine();
                    }
                    current = joined.Append(current).ToString();
                }
                current = current.Trim();
                if (current.Length < 2 || current[0] == '#') continue;
                if ((lineNumber & 8191) == 0)
                {
                    options.Cancellation.ThrowIfCancellationRequested();
                    if (length > 0) options.Progress?.Report(Math.Min(0.95f, read / (float)length));
                }

                string[] words = current.Split(separators, StringSplitOptions.RemoveEmptyEntries);
                switch (words[0])
                {
                    case "v":
                        {
                            if (words.Length < 4) throw new FormatException($"Line {first}: a vertex needs three coordinates.");
                            var p = new Vector3(Number(words[1], first), Number(words[2], first), Number(words[3], first));
                            if (!MeshTopology.Usable(p)) strange++;
                            positions.Add(p);
                            uint color = 0;
                            if (words.Length >= 7)
                            {
                                color = MeshImporter.Argb(Number(words[4], first), Number(words[5], first), Number(words[6], first));
                                anyColor = true;
                            }
                            colors.Add(color);
                            if (positions.Count > options.MaxVertices) throw new MeshImportException($"Too many vertices (limit {options.MaxVertices}).");
                            break;
                        }
                    case "vt":
                        if (words.Length >= 2)
                            texture.Add(new Vector2(Number(words[1], first), words.Length > 2 ? 1f - Number(words[2], first) : 0f));
                        if (texture.Count > options.MaxVertices) throw new MeshImportException("Too many texture coordinates.");
                        break;
                    case "f":
                        {
                            face.Clear();
                            corners.Clear();
                            bool bad = words.Length < 4 || words.Length - 1 > Triangulator.MaxCorners;
                            for (int i = 1; !bad && i < words.Length; i++)
                            {
                                // "v", "v/vt", "v//vn" or "v/vt/vn"; 1-based, negative counts from the end.
                                string[] fields = words[i].Split('/');
                                if (!int.TryParse(fields[0], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int v)) { bad = true; break; }
                                v = v > 0 ? v - 1 : v < 0 ? positions.Count + v : -1;
                                if (v < 0 || v >= positions.Count || !MeshTopology.Usable(positions[v])) { bad = true; break; }
                                int t = -1;
                                if (fields.Length > 1 && int.TryParse(fields[1], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int u))
                                {
                                    t = u > 0 ? u - 1 : texture.Count + u;
                                    if (t < 0 || t >= texture.Count) t = -1;
                                }
                                face.Add((v, t));
                                corners.Add(positions[v]);
                            }
                            if (bad)
                            {
                                // The whole face is dropped: keeping the other corners would change its shape.
                                if (++rejected <= MaxWarnings) mesh.Warnings.Add($"Line {first}: face with invalid vertices ignored.");
                                break;
                            }
                            if (part < 0)
                            {
                                if (!parts.TryGetValue((group, material), out part))
                                {
                                    if (mesh.Parts.Count >= 4096) part = mesh.Parts.Count - 1;
                                    else
                                    {
                                        part = mesh.Parts.Count;
                                        materials.TryGetValue(material, out Material? m);
                                        string name = group.Length > 0 && material.Length > 0 && group != material ? group + " / " + material
                                            : group.Length > 0 ? group : material.Length > 0 ? material : "model";
                                        mesh.Parts.Add(new MeshPart { Name = name, Color = m?.Color ?? 0, Texture = m?.Texture ?? -1 });
                                        parts[(group, material)] = part;
                                    }
                                }
                            }
                            triangles.Clear();
                            Triangulator.Triangulate(corners, triangles);
                            foreach (int corner in triangles)
                            {
                                var key = face[corner];
                                if (keepVertices) { mesh.Indices.Add(key.V); continue; }
                                if (!vertices.TryGetValue(key, out int index))
                                {
                                    index = mesh.Positions.Count;
                                    mesh.Positions.Add(positions[key.V]);
                                    mesh.VertexColors.Add(colors[key.V]);
                                    mesh.TexCoords.Add(key.T >= 0 ? texture[key.T] : Vector2.Zero);
                                    anyTexture |= key.T >= 0;
                                    vertices[key] = index;
                                }
                                mesh.Indices.Add(index);
                            }
                            for (int i = 0; i < triangles.Count / 3; i++) mesh.TrianglePart.Add(part);
                            MeshImporter.CheckSize(mesh, options);
                            break;
                        }
                    case "o":
                    case "g":
                        group = current.Substring(words[0].Length).Trim();
                        part = -1;
                        break;
                    case "usemtl":
                        material = current.Substring(words[0].Length).Trim();
                        part = -1;
                        break;
                    case "mtllib":
                        LoadMaterials(current.Substring(words[0].Length).Trim(), materials, mesh, options);
                        break;
                }
            }
            if (rejected > MaxWarnings) mesh.Warnings.Add($"{rejected} faces with invalid vertices ignored in total.");
            if (strange > 0) mesh.Warnings.Add($"{strange} vertices with non-finite or absurd coordinates.");
            if (keepVertices) { mesh.Positions.Clear(); mesh.Positions.AddRange(positions); }
            if (!anyColor) mesh.VertexColors.Clear();
            if (!anyTexture) mesh.TexCoords.Clear();
        }

        private static void LoadMaterials(string name, Dictionary<string, Material> materials, ImportedMesh mesh, MeshImportOptions options)
        {
            byte[]? data = options.Resolve?.Invoke(name);
            if (data == null)
            {
                if (options.Resolve != null) mesh.Warnings.Add("Material library not found: " + name);
                return;
            }
            using var reader = new StreamReader(new MemoryStream(data, false), Encoding.UTF8, true);
            var textures = new Dictionary<string, int>(StringComparer.Ordinal);
            Material? current = null;
            float alpha = 1;
            string? line;
            while ((line = reader.ReadLine()) != null && line.Length <= MaxLine)
            {
                string[] words = line.Split(new[] { ' ', '\t' }, StringSplitOptions.RemoveEmptyEntries);
                if (words.Length < 2) continue;
                if (words[0] == "newmtl")
                {
                    current = new Material { Name = line.Trim().Substring(6).Trim() };
                    alpha = 1;
                    if (materials.Count < 4096) materials[current.Name] = current;
                }
                else if (current == null) continue;
                else if (words[0] == "Kd" && words.Length >= 4
                    && float.TryParse(words[1], NumberStyles.Float, CultureInfo.InvariantCulture, out float r)
                    && float.TryParse(words[2], NumberStyles.Float, CultureInfo.InvariantCulture, out float g)
                    && float.TryParse(words[3], NumberStyles.Float, CultureInfo.InvariantCulture, out float b))
                    current.Color = MeshImporter.Argb(r, g, b, alpha);
                else if (words[0] == "d" && float.TryParse(words[1], NumberStyles.Float, CultureInfo.InvariantCulture, out float d))
                {
                    alpha = d;
                    if (current.Color != 0) current.Color = (current.Color & 0xFFFFFF) | MeshImporter.Argb(0, 0, 0, d);
                }
                else if (words[0] == "map_Kd")
                {
                    // Options may precede the file name: take the last word.
                    string file = words[words.Length - 1];
                    if (!textures.TryGetValue(file, out int index))
                    {
                        byte[]? image = mesh.Textures.Count < 64 ? options.Resolve?.Invoke(file) : null;
                        index = image == null ? -1 : mesh.Textures.Count;
                        if (image != null) mesh.Textures.Add(image);
                        else mesh.Warnings.Add("Texture not found: " + file);
                        textures[file] = index;
                    }
                    current.Texture = index;
                }
            }
        }
    }
}
