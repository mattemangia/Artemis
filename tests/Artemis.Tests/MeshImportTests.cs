using System.Diagnostics;
using Artemis.Matter;
using Artemis.Matter.Meshes;
using Artemis.Particles;
using Xunit.Abstractions;
using Quaternion = System.Numerics.Quaternion;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Tests;

public class MeshImportTests
{
    private readonly ITestOutputHelper _out;
    public MeshImportTests(ITestOutputHelper output) => _out = output;

    private static readonly string[] Formats = { "obj", "stl-ascii", "stl", "ply-ascii", "ply", "ply-be", "gltf", "glb" };

    private static string Extension(string format) => format.Split('-')[0];

    private static ImportedMesh Load(TestModel m, string format = "obj") => MeshImporter.Load(m.Write(format), Extension(format));

    private static MeshVolume Voxels(ImportedMesh m, float h = 0.05f, float wall = 0, int dim = 3, MeshPlanarMode planar = default) =>
        MeshVolume.Build(m, new MeshVolumeSettings { Spacing = h, Wall = wall, Dimensions = dim, Planar = planar });

    // Volume the particles stand for.
    private static float ParticleVolume(MeshVolume v, float h) =>
        MeshShape.Lattice(new MeshShape(v), h, v.Settings.Dimensions).Count * MeshShape.CellVolume(h, v.Settings.Dimensions)
        / (v.Settings.Dimensions == 2 ? h : 1);

    private static void Near(double expected, double actual, double tolerance) =>
        Assert.True(Math.Abs(actual - expected) <= expected * tolerance, $"expected {expected:G4} ±{tolerance:P0}, got {actual:G4}");

    [Fact]
    public void EveryFormatGivesTheSameSolid()
    {
        var sphere = TestModel.Sphere(0.5f);
        var torus = TestModel.Torus(0.5f, 0.2f);
        var box = TestModel.Box(new(0), new(1, 0.6f, 0.4f));
        foreach (string format in Formats)
        {
            ImportedMesh m = Load(sphere, format);
            Assert.Equal(sphere.I.Count / 3 - 128, m.Analyze().Watertight ? m.TriangleCount - 128 : -1); // poles give 128 empty triangles
            Near(4.0 / 3 * Math.PI * 0.125, ParticleVolume(Voxels(m, 0.04f), 0.04f), 0.04);
            Near(2 * Math.PI * Math.PI * 0.5 * 0.04, ParticleVolume(Voxels(Load(torus, format), 0.035f), 0.035f), 0.05);
            MeshVolume v = Voxels(Load(box, format), 0.03f);
            Near(0.24, v.Volume, 0.03);
            Near(0.24, ParticleVolume(v, 0.03f), 0.06);
        }
    }

    [Fact]
    public void ColoursComeFromTheFile()
    {
        ImportedMesh ply = Load(TestModel.Box(new(0), new(1)), "ply");
        Assert.Equal(0xFFC86432u, new MeshColors(ply).At(Voxels(ply), Vector3.Zero));
        ImportedMesh glb = Load(TestModel.Box(new(0), new(1)), "glb");
        Assert.Equal(0xFFFF0000u, new MeshColors(glb).At(Voxels(glb), Vector3.Zero));
        ImportedMesh stl = Load(TestModel.Box(new(0), new(1)), "stl");
        Assert.Equal(0u, new MeshColors(stl).At(Voxels(stl), Vector3.Zero));
    }

    [Fact]
    public void ImperfectMeshesStillFill()
    {
        // Holes: a missing face, and a sphere with some triangles gone.
        var box = TestModel.Box(new(-0.5f), new(0.5f));
        box.I.RemoveRange(box.I.Count - 6, 6);
        MeshVolume open = Voxels(Load(box));
        Near(1, open.Volume, 0.05);
        Assert.True(open.Defects.BoundaryEdges > 0);
        var holed = TestModel.Sphere(0.5f);
        for (int i = 0; i < 8; i++) holed.I.RemoveRange(i * 1500, 9);
        Near(0.5236, Voxels(Load(holed)).Volume, 0.05);

        // Inverted: the whole model, one part of two, and random triangles.
        Near(1, Voxels(Load(TestModel.Box(new(0), new(1)).Invert())).Volume, 0.03);
        var two = TestModel.Box(new(0), new(1)).Add(TestModel.Box(new(0.5f, 0, 0), new(1.5f, 1, 1)).Invert());
        Near(1.5, Voxels(Load(two)).Volume, 0.03);
        var noisy = TestModel.Sphere(0.5f);
        var random = new Random(3);
        for (int t = 0; t < noisy.I.Count; t += 3)
            if (random.Next(3) == 0) (noisy.I[t + 1], noisy.I[t + 2]) = (noisy.I[t + 2], noisy.I[t + 1]);
        MeshVolume fixedUp = Voxels(Load(noisy));
        Near(0.5236, fixedUp.Volume, 0.05);
        Assert.True(fixedUp.Defects.FlippedTriangles > 500);

        // A real cavity stays empty, also when the whole model is inside out.
        var hollow = TestModel.Box(new(-0.5f), new(0.5f)).Add(TestModel.Box(new(-0.3f), new(0.3f)).Invert());
        Near(1 - 0.216, Voxels(Load(hollow)).Volume, 0.04);
        Near(1 - 0.216, Voxels(Load(hollow.Invert())).Volume, 0.04);

        // Every face twice (double sided).
        var doubled = TestModel.Box(new(0), new(1)).Add(TestModel.Box(new(0), new(1)).Invert());
        Near(1, Voxels(Load(doubled)).Volume, 0.03);
    }

    [Fact]
    public void ThinSheetsAndShellsAreTwoParticlesThick()
    {
        const float h = 0.05f;
        var sheet = new TestModel();
        sheet.V.AddRange(new Vector3[] { new(0, 0, 0), new(1, 0, 0), new(1, 0, 1), new(0, 0, 1) });
        sheet.I.AddRange(new[] { 0, 2, 1, 0, 3, 2 });
        MeshVolume v = Voxels(Load(sheet), h);
        Near(2 * h, v.Max.Y - v.Min.Y, 0.25);
        Near(2 * h, v.Volume, 0.3);
        Assert.True(v.ThickenedFraction > 0.9f);

        MeshVolume plate = Voxels(Load(TestModel.Box(new(0), new(1, 0.01f, 1))), h);
        Near(2 * h, plate.Max.Y - plate.Min.Y, 0.25);

        MeshVolume shell = Voxels(Load(TestModel.Box(new(0), new(1))), h, wall: 0.15f);
        Near(1 - 0.7 * 0.7 * 0.7, shell.Volume, 0.08);
        Assert.Equal(-1, shell.PartAt(new Vector3(0.5f)));
        Assert.True(Voxels(Load(TestModel.Box(new(0), new(1))), h).ThickenedFraction < 0.05f);
    }

    [Fact]
    public void PartsKeepTheirOwnMaterialAndAreWelded()
    {
        // A core inside a jacket and a handle beside them.
        var glb = TestModel.Glb(new[]
        {
            (TestModel.Box(new(-0.2f), new(0.2f)), Vector3.Zero, "jacket", new float[] { 1, 0, 0, 1 }),
            (TestModel.Box(new(-0.1f), new(0.1f)), Vector3.Zero, "core", new float[] { 0, 1, 0, 1 }),
            (TestModel.Box(new(0, -0.05f, -0.05f), new(0.3f, 0.05f, 0.05f)), new Vector3(0.2f, 0, 0), "handle", new float[] { 0, 0, 1, 1 }),
        });
        ImportedMesh m = MeshImporter.Load(glb, ".glb");
        Assert.Equal(3, m.Parts.Count);
        m = m.Transformed(1, MeshUpAxis.Y);
        MeshVolume v = Voxels(m, 0.025f);
        var centre = new Vector3(-0.15f, 0, 0);
        Assert.Equal(1, v.PartAt(centre));
        Assert.Equal(0, v.PartAt(centre + new Vector3(0, 0.15f, 0)));
        Assert.Equal(2, v.PartAt(centre + new Vector3(0.4f, 0, 0)));
        Near(0.064 + 0.003, v.Volume, 0.04);

        using var world = new MatterWorld(new MatterWorldSettings { Spacing = 0.025f, SoundSpeedLimit = 100, Capacity = 40000, Threads = 2 });
        string[] materials = { "steel_mild", "lead", "oak" };
        int body = MeshShape.AddBody(world, v, p => MatterMaterials.ById(materials[p]), new(0, 1, 0), Quaternion.Identity, default);
        Assert.True(body >= 0);
        Assert.Equal(3, world.Material.ToArray().Distinct().Count());
        // The handle is one piece with the jacket: the body falls together.
        for (int i = 0; i < 20; i++) world.Advance(0.005f, 200);
        Assert.True(world.GetBodyStats(body).Max.X - world.GetBodyStats(body).Min.X < 0.75f);
    }

    [Fact]
    public void PlanarSectionAndSilhouette()
    {
        ImportedMesh torus = Load(TestModel.Torus(0.5f, 0.2f)).Transformed(1, MeshUpAxis.Y);
        // Section through the middle of a torus seen from the side: two discs.
        MeshVolume section = Voxels(torus, 0.02f, dim: 2);
        Near(2 * Math.PI * 0.04, section.Volume, 0.05);
        Near(2 * Math.PI * 0.04, ParticleVolume(section, 0.02f), 0.06);
        Assert.Equal(-1, section.PartAt(Vector3.Zero));
        // Silhouette: the whole side view (a stadium).
        MeshVolume seen = Voxels(torus, 0.02f, dim: 2, planar: MeshPlanarMode.Silhouette);
        Near(1.0 * 0.4 + Math.PI * 0.04, seen.Volume, 0.05);
        // From above the section has a hole and the silhouette too.
        ImportedMesh top = Load(TestModel.Torus(0.5f, 0.2f)).Transformed(1, MeshUpAxis.Z);
        Assert.Equal(-1, Voxels(top, 0.02f, dim: 2, planar: MeshPlanarMode.Silhouette).PartAt(Vector3.Zero));
        // A sheet seen edge on keeps two particles.
        var sheet = TestModel.Box(new(0), new(1, 0.001f, 1));
        Near(2 * 0.02, Voxels(Load(sheet), 0.02f, dim: 2).Volume, 0.3);
    }

    [Fact]
    public void UnitsAndUpAxis()
    {
        var millimetres = TestModel.Box(new(0), new(100, 40, 250));
        ImportedMesh stl = Load(millimetres, "stl");
        Assert.Equal(0.001f, stl.GuessUnitScale());
        Assert.Equal(MeshUpAxis.Z, stl.GuessUpAxis());
        (Vector3 min, Vector3 max) = stl.Transformed(stl.GuessUnitScale(), stl.GuessUpAxis()).GetBounds();
        Assert.True(Vector3.Distance(max - min, new Vector3(0.1f, 0.25f, 0.04f)) < 1e-4f);
        Assert.True((max + min).Length() < 1e-5f);
    }

    [Fact]
    public void ExternalReferencesStayInTheModelFolder()
    {
        string root = Directory.CreateTempSubdirectory("meshimport").FullName;
        string folder = Directory.CreateDirectory(Path.Combine(root, "model")).FullName;
        var (json, bin) = TestModel.Gltf(new[] { (TestModel.Box(new(0), new(1)), Vector3.Zero, "a", new float[] { 1, 1, 1, 1 }) }, "data.bin");
        File.WriteAllText(Path.Combine(folder, "ok.gltf"), json);
        File.WriteAllBytes(Path.Combine(folder, "data.bin"), bin);
        File.WriteAllBytes(Path.Combine(root, "data.bin"), bin);
        Assert.Equal(12, MeshImporter.Load(Path.Combine(folder, "ok.gltf")).TriangleCount);
        foreach (string bad in new[] { "../data.bin", "%2e%2e/data.bin", Path.Combine(root, "data.bin"), "file:///etc/passwd", "a/../../data.bin" })
        {
            File.WriteAllText(Path.Combine(folder, "bad.gltf"), json.Replace("data.bin", bad.Replace("\\", "/")));
            Assert.Throws<MeshImportException>(() => MeshImporter.Load(Path.Combine(folder, "bad.gltf")));
        }
        Assert.Null(MeshImporter.SafeReference(folder, "..\\data.bin"));
        Directory.Delete(root, true);
    }

    [Fact]
    public void DamagedFilesFailCleanly()
    {
        var model = TestModel.Sphere(1, 12, 8);
        var random = new Random(7);
        int failed = 0, read = 0;
        var clock = Stopwatch.StartNew();
        foreach (string format in Formats)
        {
            byte[] good = model.Write(format);
            var cases = new List<byte[]> { Array.Empty<byte>(), new byte[100], good.Take(good.Length / 2).ToArray(), good.Take(90).ToArray() };
            for (int n = 0; n < 150; n++)
            {
                byte[] bytes = (byte[])good.Clone();
                if (n % 3 == 0) Array.Resize(ref bytes, random.Next(bytes.Length));
                for (int k = random.Next(1, 12); k > 0 && bytes.Length > 0; k--)
                {
                    int at = random.Next(bytes.Length);
                    if (n % 5 == 0) // huge numbers where counts and offsets live
                        for (int b = at; b < Math.Min(bytes.Length, at + 4); b++) bytes[b] = 0xFF;
                    else bytes[at] = (byte)random.Next(256);
                }
                cases.Add(bytes);
            }
            foreach (byte[] bytes in cases)
            {
                try
                {
                    ImportedMesh m = MeshImporter.Load(bytes, Extension(format));
                    Voxels(m.Transformed(1f / Math.Max(1e-6f, (m.GetBounds().Max - m.GetBounds().Min).Length()), MeshUpAxis.Y), 0.05f);
                    read++;
                }
                catch (MeshImportException) { failed++; }
            }
            Assert.Throws<MeshImportException>(() => MeshImporter.Load(good.Take(good.Length / 2).ToArray(), Extension(format)));
        }
        _out.WriteLine($"{failed} rejected, {read} read, {clock.Elapsed.TotalSeconds:F1} s");
        Assert.Throws<MeshImportException>(() => MeshImporter.Load(new byte[10], ".fbx"));
        Assert.Throws<MeshImportException>(() => MeshImporter.Load(model.Write("stl"), ".stl", new MeshImportOptions { MaxTriangles = 10 }));
        Assert.Throws<MeshImportException>(() => MeshImporter.Load(model.Write("glb"), ".glb", new MeshImportOptions { MaxBytes = 10 }));
    }

    [Fact]
    public void ImportedObjectFallsAndBreaks()
    {
        const float h = 0.02f;
        ImportedMesh torus = Load(TestModel.Torus(0.2f, 0.06f), "glb").Transformed(1, MeshUpAxis.Z);
        MeshVolume v = Voxels(torus, h);
        using var world = new MatterWorld(new MatterWorldSettings
        {
            Spacing = h, SoundSpeedLimit = 150, Capacity = 30000, Gravity = new(0, -9.81f, 0),
            BoundsMin = new(-20, 0, -20), BoundsMax = new(20, 20, 20), SolidBounds = MatterBounds.MinY,
        });
        int body = MeshShape.AddBody(world, v, _ => MatterMaterials.ById("glass"), new(0, 0.5f, 0), Quaternion.Identity, new(0, -12, 0));
        Assert.True(body >= 0);
        int count = world.Count;
        float mass = count * MeshShape.CellVolume(h, 3) * MatterMaterials.ById("glass").Density;
        Near(2 * Math.PI * Math.PI * 0.2 * 0.0036 * MatterMaterials.ById("glass").Density, mass, 0.15);
        for (int i = 0; i < 100 && world.Time < 0.12f; i++) world.Advance(0.004f, 200);
        float damaged = world.Damage.ToArray().Count(d => d > 0.3f) / (float)count;
        _out.WriteLine($"{count} particles, {damaged:P0} damaged");
        Assert.True(damaged > 0.1f);
    }

    [Fact]
    public void LargeMeshIsQuickAndCancellable()
    {
        var sphere = TestModel.Sphere(0.5f, 400, 250); // 200k triangles
        byte[] file = sphere.Write("stl");
        const float h = 0.0247f; // about 50k particles
        var clock = Stopwatch.StartNew();
        ImportedMesh m = MeshImporter.Load(file, ".stl");
        double read = clock.Elapsed.TotalSeconds;
        MeshVolume v = Voxels(m, h);
        double voxels = clock.Elapsed.TotalSeconds - read;
        int particles = MeshShape.Lattice(new MeshShape(v), h, 3).Count;
        _out.WriteLine($"{m.TriangleCount} triangles: read {read:F2} s, voxels {voxels:F2} s, {particles} particles, total {clock.Elapsed.TotalSeconds:F2} s");
        Assert.InRange(particles, 40_000, 60_000);
        Assert.True(clock.Elapsed.TotalSeconds < 6, "far too slow");
        using var cancel = new CancellationTokenSource();
        cancel.Cancel();
        Assert.ThrowsAny<OperationCanceledException>(() => MeshVolume.Build(m, new MeshVolumeSettings { Spacing = h }, cancel.Token));
    }

    // ------------------------------------------------- regressions of MeshSampler

    private static string Cube()
    {
        var b = new System.Text.StringBuilder();
        for (int i = 0; i < 8; i++) b.Append($"v {i & 1} {i >> 1 & 1} {i >> 2 & 1}\n");
        return b + "f 1 3 4 2\nf 5 6 8 7\nf 1 2 6 5\nf 3 7 8 4\nf 1 5 7 3\nf 2 4 8 6\n";
    }

    private static float Filled(TriangleMesh m, float h = 0.05f) => MeshSampler.FillVolume(m, h).Count * h * h * h;

    [Fact]
    public void SamplerOverlappingPartsStayFull()
    {
        var m = TriangleMesh.CreateBox(new(0), new(1));
        var k = TriangleMesh.CreateBox(new(0.5f, 0, 0), new(1.5f, 1, 1));
        int n = m.Vertices.Count;
        m.Vertices.AddRange(k.Vertices);
        m.Indices.AddRange(k.Indices.Select(i => i + n));
        Near(1.5, Filled(m), 0.001);
    }

    [Fact]
    public void SamplerToleratesAMissingFace() =>
        Near(1, Filled(TriangleMesh.ParseObj(Cube().Replace("f 2 4 8 6\n", ""))), 0.001);

    [Fact]
    public void SamplerReadsIndentedAndContinuedLines()
    {
        Near(1, Filled(TriangleMesh.ParseObj("  " + Cube().TrimEnd().Replace("\n", "\n\t "))), 0.001);
        TriangleMesh m = TriangleMesh.ParseObj(Cube().Replace("f 1 3 4 2", "f 1 3 \\\n4 2"));
        Assert.Equal(12, m.TriangleCount);
    }

    [Fact]
    public void SamplerRejectsAWholeInvalidFaceAndSaysSo()
    {
        TriangleMesh m = TriangleMesh.ParseObj(Cube().Replace("f 1 3 4 2", "f 1 3 99 2"));
        Assert.Equal(10, m.TriangleCount);
        Assert.Contains(m.Warnings, w => w.Contains("Line 9"));
    }

    [Theory]
    [InlineData("NaN")]
    [InlineData("1e30")]
    public void SamplerIgnoresAbsurdVertices(string value)
    {
        Near(1, Filled(TriangleMesh.ParseObj(Cube() + $"v {value} 0 0\nf 1 2 9\n")), 0.001);
        var direct = TriangleMesh.CreateBox(new(0), new(1));
        direct.Vertices.Add(new Vector3(float.Parse(value, System.Globalization.CultureInfo.InvariantCulture)));
        direct.Indices.AddRange(new[] { 0, 1, 8 });
        Near(1, Filled(direct), 0.001);
        Assert.Equal(Vector3.One, direct.GetBounds().Max);
    }

    [Fact]
    public void SamplerReportsTheLineOfABadNumber()
    {
        var e = Assert.Throws<FormatException>(() => TriangleMesh.ParseObj(Cube() + "v 1 abc 3\n"));
        Assert.Contains("15", e.Message);
    }

    [Fact]
    public void SamplerRefusesATinySpacing()
    {
        var box = TriangleMesh.CreateBox(new(0), new(100));
        Assert.Throws<ArgumentException>(() => MeshSampler.FillVolume(box, 0.001f, 1000));
        Assert.Throws<ArgumentException>(() => MeshSampler.SampleSurface(box, 1e-9f, 1000));
    }

    [Fact]
    public void SamplerWarnsAboutThinSheetsAndCanKeepThem()
    {
        var sheet = TriangleMesh.CreateBox(new(0), new(1, 0.002f, 1));
        Assert.Empty(MeshSampler.FillVolume(sheet, 0.05f));
        Assert.Contains(sheet.Warnings, w => w.Contains("thinner"));
        Assert.InRange(MeshSampler.FillVolume(sheet, 0.05f, int.MaxValue, keepThinSheets: true).Count, 400, 441);
    }

    [Fact]
    public void SamplerKeepsTheOutlineOfAConcaveFaceAndIgnoresUnusedVertices()
    {
        TriangleMesh l = TriangleMesh.ParseObj("v 0 0 0\nv 1 0 0\nv 1 1 0\nv .9 .1 0\nv 0 .1 0\nv 50 50 50\nf 2 3 4 5 1\n");
        Assert.DoesNotContain(MeshSampler.SampleSurface(l, 0.05f), q => q.X < 0.8f && q.Y > 0.2f);
        Assert.Equal(new Vector3(1, 1, 0), l.GetBounds().Max);
    }
}
