using System.Globalization;
using System.Numerics;
using System.Text;

namespace Artemis.Tests;

/// <summary>Writes test models in every supported format.</summary>
internal sealed class TestModel
{
    public readonly List<Vector3> V = new();
    public readonly List<int> I = new();

    public TestModel Add(TestModel other)
    {
        int n = V.Count;
        V.AddRange(other.V);
        I.AddRange(other.I.Select(i => i + n));
        return this;
    }

    public TestModel Move(Vector3 by) { for (int i = 0; i < V.Count; i++) V[i] += by; return this; }

    public TestModel Invert() { for (int t = 0; t < I.Count; t += 3) (I[t + 1], I[t + 2]) = (I[t + 2], I[t + 1]); return this; }

    public static TestModel Box(Vector3 min, Vector3 max)
    {
        var m = new TestModel();
        for (int i = 0; i < 8; i++)
            m.V.Add(new Vector3((i & 1) == 0 ? min.X : max.X, (i & 2) == 0 ? min.Y : max.Y, (i & 4) == 0 ? min.Z : max.Z));
        m.I.AddRange(new[] { 0, 2, 1, 1, 2, 3, 4, 5, 6, 5, 7, 6, 0, 1, 4, 1, 5, 4, 2, 6, 3, 3, 6, 7, 0, 4, 2, 2, 4, 6, 1, 3, 5, 3, 7, 5 });
        return m;
    }

    // Grid of (u, v) over a torus or a sphere, outward winding.
    private static TestModel Surface(int nu, int nv, Func<double, double, Vector3> f, bool wrapV)
    {
        var m = new TestModel();
        int rows = wrapV ? nv : nv + 1;
        for (int j = 0; j < rows; j++)
            for (int i = 0; i < nu; i++) m.V.Add(f((double)i / nu, (double)j / nv));
        for (int j = 0; j < nv; j++)
            for (int i = 0; i < nu; i++)
            {
                int a = j * nu + i, b = j * nu + (i + 1) % nu, c = (j + 1) % rows * nu + i, d = (j + 1) % rows * nu + (i + 1) % nu;
                m.I.AddRange(new[] { a, c, b, b, c, d });
            }
        return m;
    }

    public static TestModel Torus(float big, float small, int nu = 64, int nv = 32) => Surface(nu, nv, (u, v) =>
    {
        double a = u * 2 * Math.PI, b = v * 2 * Math.PI, r = big + small * Math.Cos(b);
        return new Vector3((float)(r * Math.Cos(a)), (float)(small * Math.Sin(b)), (float)(r * Math.Sin(a)));
    }, true);

    public static TestModel Sphere(float radius, int nu = 64, int nv = 48) => Surface(nu, nv, (u, v) =>
    {
        double a = u * 2 * Math.PI, b = (v - 0.5) * Math.PI;
        return new Vector3((float)(radius * Math.Cos(b) * Math.Cos(a)), (float)(radius * Math.Sin(b)), (float)(radius * Math.Cos(b) * Math.Sin(a)));
    }, false);

    private static string F(float f) => f.ToString("R", CultureInfo.InvariantCulture);
    private static string P(Vector3 v) => $"{F(v.X)} {F(v.Y)} {F(v.Z)}";

    public byte[] Write(string format)
    {
        var s = new StringBuilder();
        switch (format)
        {
            case "obj":
                foreach (var v in V) s.Append("v ").Append(P(v)).Append('\n');
                for (int t = 0; t < I.Count; t += 3) s.Append($"f {I[t] + 1} {I[t + 1] + 1} {I[t + 2] + 1}\n");
                return Encoding.ASCII.GetBytes(s.ToString());
            case "stl-ascii":
                s.Append("solid test\n");
                for (int t = 0; t < I.Count; t += 3)
                {
                    s.Append("facet normal 0 0 0\n outer loop\n");
                    for (int k = 0; k < 3; k++) s.Append("  vertex ").Append(P(V[I[t + k]])).Append('\n');
                    s.Append(" endloop\nendfacet\n");
                }
                s.Append("endsolid test\n");
                return Encoding.ASCII.GetBytes(s.ToString());
            case "stl":
                {
                    var stream = new MemoryStream();
                    var w = new BinaryWriter(stream);
                    w.Write(new byte[80]);
                    w.Write(I.Count / 3);
                    for (int t = 0; t < I.Count; t += 3)
                    {
                        for (int k = 0; k < 3; k++) w.Write(0f);
                        for (int k = 0; k < 3; k++) { var v = V[I[t + k]]; w.Write(v.X); w.Write(v.Y); w.Write(v.Z); }
                        w.Write((ushort)0);
                    }
                    return stream.ToArray();
                }
            case "ply-ascii":
            case "ply":
            case "ply-be":
                {
                    string kind = format == "ply-ascii" ? "ascii" : format == "ply" ? "binary_little_endian" : "binary_big_endian";
                    var head = $"ply\nformat {kind} 1.0\nelement vertex {V.Count}\nproperty float x\nproperty float y\nproperty float z\n" +
                        "property uchar red\nproperty uchar green\nproperty uchar blue\n" +
                        $"element face {I.Count / 3}\nproperty list uchar int vertex_indices\nend_header\n";
                    var stream = new MemoryStream();
                    stream.Write(Encoding.ASCII.GetBytes(head));
                    if (format == "ply-ascii")
                    {
                        foreach (var v in V) s.Append(P(v)).Append(" 200 100 50\n");
                        for (int t = 0; t < I.Count; t += 3) s.Append($"3 {I[t]} {I[t + 1]} {I[t + 2]}\n");
                        stream.Write(Encoding.ASCII.GetBytes(s.ToString()));
                    }
                    else
                    {
                        var w = new BinaryWriter(stream);
                        void Raw(byte[] b) { if (format == "ply-be") Array.Reverse(b); w.Write(b); }
                        foreach (var v in V)
                        {
                            Raw(BitConverter.GetBytes(v.X)); Raw(BitConverter.GetBytes(v.Y)); Raw(BitConverter.GetBytes(v.Z));
                            w.Write((byte)200); w.Write((byte)100); w.Write((byte)50);
                        }
                        for (int t = 0; t < I.Count; t += 3)
                        {
                            w.Write((byte)3);
                            for (int k = 0; k < 3; k++) Raw(BitConverter.GetBytes(I[t + k]));
                        }
                    }
                    return stream.ToArray();
                }
            case "glb":
                return Glb(new[] { (this, Vector3.Zero, "part", new float[] { 1, 0, 0, 1 }) });
            case "gltf":
                {
                    var (json, bin) = Gltf(new[] { (this, Vector3.Zero, "part", new float[] { 1, 0, 0, 1 }) },
                        "data:application/octet-stream;base64,#");
                    return Encoding.UTF8.GetBytes(json.Replace("#", Convert.ToBase64String(bin)));
                }
            default: throw new ArgumentException(format);
        }
    }

    public static (string Json, byte[] Bin) Gltf((TestModel Model, Vector3 Translation, string Name, float[] Color)[] parts, string? uri)
    {
        var bin = new MemoryStream();
        var w = new BinaryWriter(bin);
        var views = new List<string>();
        var accessors = new List<string>();
        var meshes = new List<string>();
        var nodes = new List<string>();
        var materials = new List<string>();
        for (int p = 0; p < parts.Length; p++)
        {
            var (m, translation, name, color) = parts[p];
            long at = bin.Length;
            foreach (var v in m.V) { w.Write(v.X); w.Write(v.Y); w.Write(v.Z); }
            views.Add($"{{\"buffer\":0,\"byteOffset\":{at},\"byteLength\":{bin.Length - at}}}");
            at = bin.Length;
            foreach (int i in m.I) w.Write(i);
            views.Add($"{{\"buffer\":0,\"byteOffset\":{at},\"byteLength\":{bin.Length - at}}}");
            accessors.Add($"{{\"bufferView\":{2 * p},\"componentType\":5126,\"count\":{m.V.Count},\"type\":\"VEC3\"}}");
            accessors.Add($"{{\"bufferView\":{2 * p + 1},\"componentType\":5125,\"count\":{m.I.Count},\"type\":\"SCALAR\"}}");
            meshes.Add($"{{\"primitives\":[{{\"attributes\":{{\"POSITION\":{2 * p}}},\"indices\":{2 * p + 1},\"material\":{p}}}]}}");
            nodes.Add($"{{\"name\":\"{name}\",\"mesh\":{p},\"translation\":[{P(translation).Replace(' ', ',')}]}}");
            materials.Add($"{{\"name\":\"m{p}\",\"pbrMetallicRoughness\":{{\"baseColorFactor\":[{string.Join(",", color.Select(F))}]}}}}");
        }
        string buffer = uri == null ? $"{{\"byteLength\":{bin.Length}}}" : $"{{\"byteLength\":{bin.Length},\"uri\":\"{uri}\"}}";
        string json = "{\"asset\":{\"version\":\"2.0\"},\"scene\":0,\"scenes\":[{\"nodes\":[" + string.Join(",", Enumerable.Range(0, parts.Length)) +
            $"]}}],\"nodes\":[{string.Join(",", nodes)}],\"meshes\":[{string.Join(",", meshes)}],\"materials\":[{string.Join(",", materials)}]," +
            $"\"accessors\":[{string.Join(",", accessors)}],\"bufferViews\":[{string.Join(",", views)}],\"buffers\":[{buffer}]}}";
        return (json, bin.ToArray());
    }

    public static byte[] Glb((TestModel, Vector3, string, float[])[] parts)
    {
        var (json, bin) = Gltf(parts, null);
        var text = Encoding.UTF8.GetBytes(json + new string(' ', (4 - Encoding.UTF8.GetByteCount(json) % 4) % 4));
        var stream = new MemoryStream();
        var w = new BinaryWriter(stream);
        w.Write(0x46546C67u); w.Write(2u); w.Write((uint)(12 + 8 + text.Length + 8 + bin.Length));
        w.Write((uint)text.Length); w.Write(0x4E4F534Au); w.Write(text);
        w.Write((uint)bin.Length); w.Write(0x004E4942u); w.Write(bin);
        return stream.ToArray();
    }
}
