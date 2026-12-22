using System;
using System.Collections.Generic;
using System.Numerics;
using System.Text;
using System.Text.Json;
using Vector2 = System.Numerics.Vector2;
using Vector3 = System.Numerics.Vector3;
using Vector4 = System.Numerics.Vector4;
using Quaternion = System.Numerics.Quaternion;

namespace Artemis.Matter.Meshes
{
    // glTF 2.0 and GLB: the node tree with its transforms, triangle primitives, embedded,
    // data-URI or neighbouring buffers, base colour factor, texture and vertex colours.
    // Skins and morph targets are read in their rest pose.
    internal sealed class GltfReader
    {
        private const int MaxNodes = 100_000, MaxDepth = 64;

        private readonly JsonElement _root;
        private readonly ImportedMesh _mesh;
        private readonly MeshImportOptions _options;
        private readonly byte[]? _binary;
        private readonly Dictionary<int, byte[]> _buffers = new Dictionary<int, byte[]>();
        private readonly Dictionary<int, int> _images = new Dictionary<int, int>();
        private readonly Dictionary<(string, int), int> _parts = new Dictionary<(string, int), int>();
        private readonly HashSet<int> _visited = new HashSet<int>();
        private long _loaded;
        private bool _anyColor, _anyUv;

        private GltfReader(JsonElement root, byte[]? binary, ImportedMesh mesh, MeshImportOptions options)
        {
            _root = root; _binary = binary; _mesh = mesh; _options = options;
        }

        public static void Read(byte[] data, ImportedMesh mesh, MeshImportOptions options)
        {
            byte[] json = data;
            int jsonStart = 0, jsonLength = data.Length;
            byte[]? binary = null;
            if (data.Length >= 12 && BitConverter.ToUInt32(data, 0) == 0x46546C67)
            {
                if (BitConverter.ToUInt32(data, 4) != 2) throw new MeshImportException("Only GLB version 2 is supported.");
                long total = BitConverter.ToUInt32(data, 8);
                if (total > data.Length) throw new MeshImportException("Truncated GLB: the file is shorter than declared.");
                jsonLength = 0;
                for (long at = 12; at + 8 <= total;)
                {
                    long length = BitConverter.ToUInt32(data, (int)at);
                    uint type = BitConverter.ToUInt32(data, (int)at + 4);
                    if (length > total - at - 8) throw new MeshImportException("Truncated GLB chunk.");
                    if (type == 0x4E4F534A && jsonLength == 0) { jsonStart = (int)at + 8; jsonLength = (int)length; }
                    else if (type == 0x004E4942 && binary == null)
                    {
                        binary = new byte[length];
                        Array.Copy(data, at + 8, binary, 0, length);
                    }
                    at += 8 + length;
                }
                if (jsonLength == 0) throw new MeshImportException("GLB without a scene description.");
            }
            else if (data.Length >= 3 && data[0] == 0xEF && data[1] == 0xBB && data[2] == 0xBF) { jsonStart = 3; jsonLength -= 3; }

            using JsonDocument document = JsonDocument.Parse(new ReadOnlyMemory<byte>(json, jsonStart, jsonLength),
                new JsonDocumentOptions { MaxDepth = 64 });
            new GltfReader(document.RootElement, binary, mesh, options).Scene();
        }

        private void Scene()
        {
            if (_root.ValueKind != JsonValueKind.Object || !_root.TryGetProperty("asset", out JsonElement asset)
                || !Text(asset, "version").StartsWith("2", StringComparison.Ordinal))
                throw new MeshImportException("Not a glTF 2.0 file.");
            if (_root.TryGetProperty("extensionsRequired", out JsonElement required) && required.ValueKind == JsonValueKind.Array)
                foreach (JsonElement e in required.EnumerateArray())
                {
                    string name = e.GetString() ?? "";
                    if (!name.StartsWith("KHR_materials_", StringComparison.Ordinal) && name != "KHR_mesh_quantization"
                        && name != "KHR_texture_transform")
                        throw new MeshImportException($"The file needs the glTF extension {name}, which is not supported (export without compression).");
                }

            int nodes = Count("nodes");
            var roots = new List<int>();
            if (Count("scenes") > 0)
            {
                JsonElement scene = Item("scenes", Int(_root, "scene", 0));
                if (scene.TryGetProperty("nodes", out JsonElement list) && list.ValueKind == JsonValueKind.Array)
                    foreach (JsonElement e in list.EnumerateArray()) roots.Add(e.GetInt32());
            }
            else if (nodes > 0)
            {
                var child = new HashSet<int>();
                foreach (JsonElement n in _root.GetProperty("nodes").EnumerateArray())
                    if (n.TryGetProperty("children", out JsonElement c))
                        foreach (JsonElement e in c.EnumerateArray()) child.Add(e.GetInt32());
                for (int i = 0; i < nodes && i < MaxNodes; i++)
                    if (!child.Contains(i)) roots.Add(i);
            }
            foreach (int node in roots) Node(node, Matrix4x4.Identity, 0);
            if (nodes == 0)
                for (int i = 0; i < Count("meshes"); i++) Mesh(i, Matrix4x4.Identity, "");
            if (!_anyColor) _mesh.VertexColors.Clear();
            if (!_anyUv) _mesh.TexCoords.Clear();
        }

        private void Node(int index, Matrix4x4 parent, int depth)
        {
            _options.Cancellation.ThrowIfCancellationRequested();
            if (depth > MaxDepth) throw new MeshImportException("The node tree is too deep.");
            // A node may have only one parent: a second visit means a cycle or a malformed tree.
            if (!_visited.Add(index) || _visited.Count > MaxNodes) return;
            JsonElement node = Item("nodes", index);
            Matrix4x4 local = Matrix4x4.Identity;
            if (node.TryGetProperty("matrix", out JsonElement m))
            {
                float[] v = Floats(m, 16);
                // Column major with column vectors is the same memory as System.Numerics' row vectors.
                local = new Matrix4x4(v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13], v[14], v[15]);
            }
            else
            {
                if (node.TryGetProperty("scale", out JsonElement s)) { float[] v = Floats(s, 3); local = Matrix4x4.CreateScale(v[0], v[1], v[2]); }
                if (node.TryGetProperty("rotation", out JsonElement r))
                {
                    float[] v = Floats(r, 4);
                    var q = new Quaternion(v[0], v[1], v[2], v[3]);
                    if (q.LengthSquared() > 1e-12f) local *= Matrix4x4.CreateFromQuaternion(Quaternion.Normalize(q));
                }
                if (node.TryGetProperty("translation", out JsonElement t)) { float[] v = Floats(t, 3); local *= Matrix4x4.CreateTranslation(v[0], v[1], v[2]); }
            }
            Matrix4x4 world = local * parent;
            int mesh = Int(node, "mesh", -1);
            if (mesh >= 0) Mesh(mesh, world, Text(node, "name"));
            if (node.TryGetProperty("children", out JsonElement children) && children.ValueKind == JsonValueKind.Array)
                foreach (JsonElement c in children.EnumerateArray()) Node(c.GetInt32(), world, depth + 1);
        }

        private void Mesh(int index, Matrix4x4 world, string nodeName)
        {
            JsonElement mesh = Item("meshes", index);
            string name = nodeName.Length > 0 ? nodeName : Text(mesh, "name");
            bool mirrored = Determinant3(world) < 0;
            foreach (JsonElement primitive in mesh.GetProperty("primitives").EnumerateArray())
            {
                _options.Cancellation.ThrowIfCancellationRequested();
                int mode = Int(primitive, "mode", 4);
                if (mode < 4) { _mesh.Warnings.Add("Points and lines ignored."); continue; }
                if (mode > 6) throw new MeshImportException("Unknown primitive mode.");
                JsonElement attributes = primitive.GetProperty("attributes");
                if (!attributes.TryGetProperty("POSITION", out JsonElement pa)) continue;
                float[] position = Accessor(pa.GetInt32(), out int components);
                if (components != 3) throw new MeshImportException("POSITION must have three components.");
                int vertices = position.Length / 3;
                float[]? color = null, uv = null;
                int colorSize = 0;
                if (attributes.TryGetProperty("COLOR_0", out JsonElement ca))
                {
                    color = Accessor(ca.GetInt32(), out colorSize);
                    if (colorSize < 3 || color.Length / colorSize != vertices) color = null;
                }

                int part = Part(name, Int(primitive, "material", -1), out float[] factor, out int uvSet);
                if (attributes.TryGetProperty("TEXCOORD_" + uvSet, out JsonElement ta))
                {
                    uv = Accessor(ta.GetInt32(), out int n);
                    if (n != 2 || uv.Length / 2 != vertices) uv = null;
                }

                int first = _mesh.Positions.Count;
                if ((long)first + vertices > _options.MaxVertices) throw new MeshImportException($"Too many vertices (limit {_options.MaxVertices}).");
                for (int i = 0; i < vertices; i++)
                {
                    var p = new Vector3(position[3 * i], position[3 * i + 1], position[3 * i + 2]);
                    _mesh.Positions.Add(Vector3.Transform(p, world));
                    uint c = 0;
                    if (color != null)
                    {
                        // Vertex colours are linear and multiply the base colour.
                        int k = i * colorSize;
                        c = MeshImporter.Argb(MeshImporter.LinearToSrgb(color[k] * factor[0]), MeshImporter.LinearToSrgb(color[k + 1] * factor[1]),
                            MeshImporter.LinearToSrgb(color[k + 2] * factor[2]), (colorSize > 3 ? color[k + 3] : 1) * factor[3]);
                        _anyColor = true;
                    }
                    _mesh.VertexColors.Add(c);
                    _mesh.TexCoords.Add(uv != null ? new Vector2(uv[2 * i], uv[2 * i + 1]) : Vector2.Zero);
                    _anyUv |= uv != null;
                }

                uint[] indices = primitive.TryGetProperty("indices", out JsonElement ia) ? Indices(ia.GetInt32()) : Sequence(vertices);
                int triangles = mode == 4 ? indices.Length / 3 : Math.Max(0, indices.Length - 2);
                if ((long)_mesh.Indices.Count / 3 + triangles > _options.MaxTriangles)
                    throw new MeshImportException($"Too many triangles (limit {_options.MaxTriangles}).");
                for (int t = 0; t < triangles; t++)
                {
                    uint a, b, c;
                    if (mode == 4) { a = indices[3 * t]; b = indices[3 * t + 1]; c = indices[3 * t + 2]; }
                    else if (mode == 5) { a = indices[t + (t & 1)]; b = indices[t + 1 - (t & 1)]; c = indices[t + 2]; }
                    else { a = indices[0]; b = indices[t + 1]; c = indices[t + 2]; }
                    if (a >= vertices || b >= vertices || c >= vertices) throw new MeshImportException("Vertex index out of range.");
                    if (a == b || b == c || a == c) continue;
                    if (mirrored) (b, c) = (c, b);
                    _mesh.Indices.Add(first + (int)a);
                    _mesh.Indices.Add(first + (int)b);
                    _mesh.Indices.Add(first + (int)c);
                    _mesh.TrianglePart.Add(part);
                }
            }
        }

        private int Part(string name, int material, out float[] factor, out int uvSet)
        {
            factor = new float[] { 1, 1, 1, 1 };
            uvSet = 0;
            string materialName = "";
            int image = -1;
            bool given = false;
            if (material >= 0)
            {
                JsonElement m = Item("materials", material);
                materialName = Text(m, "name");
                if (m.TryGetProperty("pbrMetallicRoughness", out JsonElement pbr))
                {
                    if (pbr.TryGetProperty("baseColorFactor", out JsonElement f)) factor = Floats(f, 4);
                    if (pbr.TryGetProperty("baseColorTexture", out JsonElement t))
                    {
                        uvSet = Math.Max(0, Math.Min(7, Int(t, "texCoord", 0)));
                        JsonElement texture = Item("textures", Int(t, "index", -1));
                        image = Image(Int(texture, "source", -1));
                    }
                    given = true;
                }
            }
            var key = (name, material);
            if (_parts.TryGetValue(key, out int part)) return part;
            if (_mesh.Parts.Count >= 4096) return _mesh.Parts.Count - 1;
            string label = name.Length > 0 && materialName.Length > 0 && name != materialName ? name + " / " + materialName
                : name.Length > 0 ? name : materialName.Length > 0 ? materialName : "part " + (_mesh.Parts.Count + 1);
            _parts[key] = part = _mesh.Parts.Count;
            _mesh.Parts.Add(new MeshPart
            {
                Name = label,
                Texture = image,
                Color = given ? MeshImporter.Argb(MeshImporter.LinearToSrgb(factor[0]), MeshImporter.LinearToSrgb(factor[1]),
                    MeshImporter.LinearToSrgb(factor[2]), factor[3]) : 0,
            });
            return part;
        }

        private int Image(int index)
        {
            if (index < 0) return -1;
            if (_images.TryGetValue(index, out int known)) return known;
            JsonElement image = Item("images", index);
            byte[]? bytes = null;
            if (image.TryGetProperty("uri", out JsonElement uri)) bytes = Uri(uri.GetString() ?? "");
            else if (image.TryGetProperty("bufferView", out JsonElement view))
            {
                (byte[] buffer, int offset, int length, _) = View(view.GetInt32());
                bytes = new byte[length];
                Array.Copy(buffer, offset, bytes, 0, length);
            }
            int result = -1;
            if (bytes != null && _mesh.Textures.Count < 64) { result = _mesh.Textures.Count; _mesh.Textures.Add(bytes); }
            else _mesh.Warnings.Add("A texture could not be read.");
            return _images[index] = result;
        }

        // Data URI or a file beside the model; anything else is refused.
        private byte[]? Uri(string uri)
        {
            if (uri.StartsWith("data:", StringComparison.Ordinal))
            {
                int comma = uri.IndexOf(',');
                if (comma < 0 || uri.LastIndexOf(";base64", comma, StringComparison.Ordinal) < 0) return null;
                return Convert.FromBase64String(uri.Substring(comma + 1));
            }
            byte[]? data = _options.Resolve?.Invoke(System.Uri.UnescapeDataString(uri));
            if (data != null && (_loaded += data.Length) > _options.MaxBytes) throw new MeshImportException("The referenced files are too large.");
            return data;
        }

        private byte[] Buffer(int index)
        {
            if (_buffers.TryGetValue(index, out byte[]? buffer)) return buffer;
            JsonElement b = Item("buffers", index);
            if (b.TryGetProperty("uri", out JsonElement uri))
                buffer = Uri(uri.GetString() ?? "")
                    ?? throw new MeshImportException("External buffer not found or not allowed: it must be next to the model.");
            else buffer = index == 0 && _binary != null ? _binary : throw new MeshImportException("Missing binary buffer.");
            if (Long(b, "byteLength", 0) > buffer.Length) throw new MeshImportException("Truncated buffer.");
            return _buffers[index] = buffer;
        }

        private (byte[] Data, int Offset, int Length, int Stride) View(int index)
        {
            JsonElement v = Item("bufferViews", index);
            byte[] data = Buffer(Int(v, "buffer", -1));
            long offset = Long(v, "byteOffset", 0), length = Long(v, "byteLength", -1), stride = Long(v, "byteStride", 0);
            if (offset < 0 || length < 0 || offset > data.Length || length > data.Length - offset || stride < 0 || stride > 252)
                throw new MeshImportException("A buffer view lies outside its buffer.");
            return (data, (int)offset, (int)length, (int)stride);
        }

        private static int Size(int type) => type switch
        {
            5120 or 5121 => 1,
            5122 or 5123 => 2,
            5125 or 5126 => 4,
            _ => throw new MeshImportException("Unknown accessor component type."),
        };

        private float[] Accessor(int index, out int components)
        {
            JsonElement a = Item("accessors", index);
            components = Text(a, "type") switch
            {
                "SCALAR" => 1, "VEC2" => 2, "VEC3" => 3, "VEC4" => 4,
                _ => throw new MeshImportException("Unsupported accessor type."),
            };
            long count = Long(a, "count", -1);
            int type = Int(a, "componentType", 0), size = Size(type);
            if (count < 0 || count > _options.MaxVertices) throw new MeshImportException("Invalid accessor count.");
            bool normalized = a.TryGetProperty("normalized", out JsonElement n) && n.ValueKind == JsonValueKind.True;
            if (a.TryGetProperty("sparse", out _)) throw new MeshImportException("Sparse accessors are not supported.");
            var result = new float[count * components];
            if (!a.TryGetProperty("bufferView", out JsonElement bv)) return result;
            (byte[] data, int offset, int length, int stride) = View(bv.GetInt32());
            long start = Long(a, "byteOffset", 0), element = size * components;
            if (stride == 0) stride = (int)element;
            if (start < 0 || count > 0 && start + (count - 1) * stride + element > length)
                throw new MeshImportException("An accessor reads past its buffer view.");
            for (long i = 0; i < count; i++)
                for (int c = 0; c < components; c++)
                {
                    int at = (int)(offset + start + i * stride + c * size);
                    float value = type switch
                    {
                        5120 => normalized ? Math.Max(-1, (sbyte)data[at] / 127f) : (sbyte)data[at],
                        5121 => normalized ? data[at] / 255f : data[at],
                        5122 => normalized ? Math.Max(-1, BitConverter.ToInt16(data, at) / 32767f) : BitConverter.ToInt16(data, at),
                        5123 => normalized ? BitConverter.ToUInt16(data, at) / 65535f : BitConverter.ToUInt16(data, at),
                        5125 => BitConverter.ToUInt32(data, at),
                        _ => BitConverter.ToSingle(data, at),
                    };
                    result[i * components + c] = value;
                }
            return result;
        }

        private uint[] Indices(int index)
        {
            JsonElement a = Item("accessors", index);
            long count = Long(a, "count", -1);
            int type = Int(a, "componentType", 0), size = Size(type);
            if (count < 0 || count > 3L * _options.MaxTriangles) throw new MeshImportException($"Too many triangles (limit {_options.MaxTriangles}).");
            if (type != 5121 && type != 5123 && type != 5125) throw new MeshImportException("Invalid index type.");
            (byte[] data, int offset, int length, int stride) = View(Int(a, "bufferView", -1));
            long start = Long(a, "byteOffset", 0);
            if (stride == 0) stride = size;
            if (start < 0 || count > 0 && start + (count - 1) * stride + size > length)
                throw new MeshImportException("Indices read past their buffer view.");
            var result = new uint[count];
            for (long i = 0; i < count; i++)
            {
                int at = (int)(offset + start + i * stride);
                result[i] = type == 5121 ? data[at] : type == 5123 ? BitConverter.ToUInt16(data, at) : BitConverter.ToUInt32(data, at);
            }
            return result;
        }

        private static uint[] Sequence(int count)
        {
            var result = new uint[count];
            for (int i = 0; i < count; i++) result[i] = (uint)i;
            return result;
        }

        private int Count(string name) =>
            _root.TryGetProperty(name, out JsonElement a) && a.ValueKind == JsonValueKind.Array ? a.GetArrayLength() : 0;

        private JsonElement Item(string name, int index)
        {
            if (index < 0 || index >= Count(name)) throw new MeshImportException($"Invalid reference into '{name}'.");
            return _root.GetProperty(name)[index];
        }

        private static string Text(JsonElement e, string name) =>
            e.TryGetProperty(name, out JsonElement v) && v.ValueKind == JsonValueKind.String ? v.GetString() ?? "" : "";

        private static int Int(JsonElement e, string name, int fallback) => e.TryGetProperty(name, out JsonElement v) ? v.GetInt32() : fallback;

        private static long Long(JsonElement e, string name, long fallback) => e.TryGetProperty(name, out JsonElement v) ? v.GetInt64() : fallback;

        private static float[] Floats(JsonElement e, int count)
        {
            if (e.ValueKind != JsonValueKind.Array || e.GetArrayLength() != count) throw new MeshImportException("Invalid array in the scene.");
            var result = new float[count];
            for (int i = 0; i < count; i++) result[i] = (float)e[i].GetDouble();
            return result;
        }

        private static float Determinant3(Matrix4x4 m) =>
            m.M11 * (m.M22 * m.M33 - m.M23 * m.M32) - m.M12 * (m.M21 * m.M33 - m.M23 * m.M31) + m.M13 * (m.M21 * m.M32 - m.M22 * m.M31);
    }
}
