using System;
using System.Collections.Generic;
using System.Globalization;
using System.Text;
using Vector2 = System.Numerics.Vector2;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter.Meshes
{
    // Stanford PLY, ASCII and binary of both byte orders.
    internal static class PlyReader
    {
        private enum Kind { I8, U8, I16, U16, I32, U32, F32, F64 }

        private sealed class Property
        {
            public string Name = "";
            public Kind Type;
            public Kind? Count; // list length type
        }

        private sealed class Element
        {
            public string Name = "";
            public long Count;
            public readonly List<Property> Properties = new List<Property>();
        }

        // Reads values one after the other from the body.
        private sealed class Body
        {
            private readonly byte[] _data;
            private readonly bool _text, _big;
            private readonly byte[] _swap = new byte[8];
            public int At;

            public Body(byte[] data, int at, bool text, bool big) { _data = data; At = at; _text = text; _big = big; }

            public double Next(Kind kind)
            {
                if (_text) return Word();
                int size = kind switch { Kind.I8 or Kind.U8 => 1, Kind.I16 or Kind.U16 => 2, Kind.F64 => 8, _ => 4 };
                if (At > _data.Length - size) throw new MeshImportException("Truncated PLY: the data ends early.");
                byte[] source = _data;
                int at = At;
                At += size;
                if (_big && size > 1)
                {
                    for (int i = 0; i < size; i++) _swap[i] = source[at + size - 1 - i];
                    source = _swap;
                    at = 0;
                }
                return kind switch
                {
                    Kind.I8 => (sbyte)source[at],
                    Kind.U8 => source[at],
                    Kind.I16 => BitConverter.ToInt16(source, at),
                    Kind.U16 => BitConverter.ToUInt16(source, at),
                    Kind.I32 => BitConverter.ToInt32(source, at),
                    Kind.U32 => BitConverter.ToUInt32(source, at),
                    Kind.F32 => BitConverter.ToSingle(source, at),
                    _ => BitConverter.ToDouble(source, at),
                };
            }

            private double Word()
            {
                while (At < _data.Length && _data[At] <= ' ') At++;
                int start = At;
                while (At < _data.Length && _data[At] > ' ' && At - start < 64) At++;
                if (start == At) throw new MeshImportException("Truncated PLY: the data ends early.");
                string word = Encoding.ASCII.GetString(_data, start, At - start);
                if (double.TryParse(word, NumberStyles.Float, CultureInfo.InvariantCulture, out double v)) return v;
                if (word.Equals("nan", StringComparison.OrdinalIgnoreCase)) return double.NaN;
                throw new MeshImportException("PLY: '" + word + "' is not a number.");
            }
        }

        public static void Read(byte[] data, ImportedMesh mesh, MeshImportOptions options)
        {
            var elements = new List<Element>();
            string format = "", textureName = "";
            int at = 0;
            bool ended = false;
            for (int line = 0; line < 1000 && at < data.Length; line++)
            {
                int end = Array.IndexOf(data, (byte)'\n', at);
                if (end < 0 || end - at > 4096) break;
                string text = Encoding.ASCII.GetString(data, at, end - at).Trim();
                at = end + 1;
                string[] words = text.Split(new[] { ' ', '\t' }, StringSplitOptions.RemoveEmptyEntries);
                if (line == 0)
                {
                    if (text != "ply") throw new MeshImportException("Not a PLY file.");
                    continue;
                }
                if (words.Length == 0) continue;
                if (words[0] == "end_header") { ended = true; break; }
                if (words[0] == "format" && words.Length >= 2) format = words[1];
                else if (words[0] == "comment" && words.Length >= 3 && words[1] == "TextureFile") textureName = words[2];
                else if (words[0] == "element" && words.Length >= 3)
                {
                    if (!long.TryParse(words[2], NumberStyles.None, CultureInfo.InvariantCulture, out long count))
                        throw new MeshImportException("PLY: invalid element count.");
                    elements.Add(new Element { Name = words[1], Count = count });
                }
                else if (words[0] == "property" && elements.Count > 0 && words.Length >= 3)
                {
                    var p = new Property { Name = words[words.Length - 1] };
                    if (words[1] == "list")
                    {
                        if (words.Length < 5) throw new MeshImportException("PLY: invalid list property.");
                        p.Count = TypeOf(words[2]);
                        p.Type = TypeOf(words[3]);
                    }
                    else p.Type = TypeOf(words[1]);
                    if (elements[elements.Count - 1].Properties.Count >= 256) throw new MeshImportException("PLY: too many properties.");
                    elements[elements.Count - 1].Properties.Add(p);
                }
                if (elements.Count > 16) throw new MeshImportException("PLY: too many elements.");
            }
            if (!ended) throw new MeshImportException("Truncated PLY: the header does not end.");
            if (format is not ("ascii" or "binary_little_endian" or "binary_big_endian"))
                throw new MeshImportException("PLY: unknown format.");

            var body = new Body(data, at, format == "ascii", format == "binary_big_endian");
            mesh.Parts.Add(new MeshPart { Name = "model" });
            var face = new List<int>(8);
            var corners = new List<Vector3>(8);
            var triangles = new List<int>(24);
            int rejected = 0;
            foreach (Element element in elements)
            {
                bool vertex = element.Name == "vertex", faces = element.Name == "face";
                if (element.Properties.Count == 0) continue;
                // Every record takes at least one byte per property.
                if (element.Count > (data.Length - body.At) / element.Properties.Count + 1)
                    throw new MeshImportException($"Truncated PLY: {element.Count} '{element.Name}' records do not fit in the file.");
                if (vertex && element.Count > options.MaxVertices) throw new MeshImportException($"Too many vertices (limit {options.MaxVertices}).");
                int Find(params string[] names)
                {
                    foreach (string name in names)
                    {
                        int i = element.Properties.FindIndex(p => p.Name == name && p.Count == null);
                        if (i >= 0) return i;
                    }
                    return -1;
                }
                int x = Find("x"), y = Find("y"), z = Find("z"), r = Find("red", "diffuse_red"), g = Find("green", "diffuse_green"),
                    b = Find("blue", "diffuse_blue"), a = Find("alpha"), s = Find("s", "u", "texture_u"), t = Find("t", "v", "texture_v");
                if (vertex && (x < 0 || y < 0 || z < 0)) throw new MeshImportException("PLY: vertices without x, y, z.");
                var values = new double[element.Properties.Count];
                for (long n = 0; n < element.Count; n++)
                {
                    if ((n & 16383) == 0) options.Cancellation.ThrowIfCancellationRequested();
                    for (int k = 0; k < element.Properties.Count; k++)
                    {
                        Property p = element.Properties[k];
                        if (p.Count is not Kind countType) { values[k] = body.Next(p.Type); continue; }
                        double length = body.Next(countType);
                        if (!(length >= 0 && length <= 100_000)) throw new MeshImportException("PLY: invalid list length.");
                        bool indices = faces && p.Name is "vertex_indices" or "vertex_index";
                        if (indices) face.Clear();
                        for (int i = 0; i < (int)length; i++)
                        {
                            double value = body.Next(p.Type);
                            if (indices) face.Add(value >= 0 && value < int.MaxValue ? (int)value : -1);
                        }
                        if (indices) Face();
                    }
                    if (!vertex) continue;
                    mesh.Positions.Add(new Vector3((float)values[x], (float)values[y], (float)values[z]));
                    if (r >= 0 && g >= 0 && b >= 0)
                        mesh.VertexColors.Add(MeshImporter.Argb(Channel(r), Channel(g), Channel(b), a >= 0 ? Channel(a) : 1));
                    if (s >= 0 && t >= 0) mesh.TexCoords.Add(new Vector2((float)values[s], 1f - (float)values[t]));

                    float Channel(int k) => element.Properties[k].Type switch
                    {
                        Kind.F32 or Kind.F64 => (float)values[k],
                        Kind.U16 => (float)(values[k] / 65535),
                        _ => (float)(values[k] / 255),
                    };
                }
            }
            if (rejected > 0) mesh.Warnings.Add($"{rejected} faces with invalid vertices ignored.");
            if (textureName.Length > 0)
            {
                byte[]? image = options.Resolve?.Invoke(textureName);
                if (image != null) { mesh.Textures.Add(image); mesh.Parts[0].Texture = 0; }
                else mesh.Warnings.Add("Texture not found: " + textureName);
            }

            void Face()
            {
                corners.Clear();
                if (face.Count < 3 || face.Count > Triangulator.MaxCorners) { rejected++; return; }
                foreach (int v in face)
                {
                    if (v < 0 || v >= mesh.Positions.Count) { rejected++; return; }
                    corners.Add(mesh.Positions[v]);
                }
                triangles.Clear();
                Triangulator.Triangulate(corners, triangles);
                foreach (int corner in triangles) mesh.Indices.Add(face[corner]);
                for (int i = 0; i < triangles.Count / 3; i++) mesh.TrianglePart.Add(0);
                MeshImporter.CheckSize(mesh, options);
            }
        }

        private static Kind TypeOf(string name) => name switch
        {
            "char" or "int8" => Kind.I8,
            "uchar" or "uint8" => Kind.U8,
            "short" or "int16" => Kind.I16,
            "ushort" or "uint16" => Kind.U16,
            "int" or "int32" => Kind.I32,
            "uint" or "uint32" => Kind.U32,
            "float" or "float32" => Kind.F32,
            "double" or "float64" => Kind.F64,
            _ => throw new MeshImportException("PLY: unknown type " + name),
        };
    }
}
