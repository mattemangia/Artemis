using System.Numerics;
using System.Reflection;
using Artemis.Matter;

namespace Artemis.Tests;

// The parts of Matter that differ between processors. They reach private members by
// reflection, because what they check is one bond loop against another.
public class MatterPlatformTests
{
    private const BindingFlags Hidden = BindingFlags.NonPublic | BindingFlags.Public | BindingFlags.Instance | BindingFlags.Static;

    private static object Field(object owner, string name) => typeof(MatterWorld).GetField(name, Hidden)!.GetValue(owner)!;

    // Forces on particle i from one of the two bond loops: (fx, fy, fz, heat, conduction).
    private static float[] Sum(MatterWorld w, int i, bool wide)
    {
        Type chunkType = typeof(MatterWorld).GetNestedType("Chunk", BindingFlags.NonPublic)!;
        Type sumType = typeof(MatterWorld).GetNestedType("BondSum", BindingFlags.NonPublic)!;
        object node = ((Array)Field(w, "_node")).GetValue(i)!;
        int count = ((int[])Field(w, "_nBonds"))[i];
        object chunk = Activator.CreateInstance(chunkType, true)!;
        object sum = Activator.CreateInstance(sumType)!;
        object[] args = wide
            ? new[] { i, count, node, 1f, true, false, false, chunk, sum }
            : new[] { i, 0, count, node, 1f, true, false, false, chunk, sum };
        typeof(MatterWorld).GetMethod(wide ? "SumBondsWide" : "SumBonds", Hidden)!.Invoke(w, args);
        object result = args[^1];
        return new[] { "FX", "FY", "FZ", "Heat", "Conduction" }.Select(f => (float)sumType.GetField(f)!.GetValue(result)!).ToArray();
    }

    private static bool VectorBonds =>
        (bool)typeof(MatterWorld).GetProperty("VectorBondsSupported", Hidden)!.GetValue(null)!;

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void VectorAndScalarBondLoops_AgreeParticleByParticle(int dim)
    {
        if (!VectorBonds) return;   // nothing to compare on this processor
        using var w = new MatterWorld(new MatterWorldSettings { Dimensions = dim, Spacing = 0.04f, SoundSpeedLimit = 150, Capacity = 20000, AllowSleeping = false });
        // Two materials in stripes, so that neighbouring lanes need different constants.
        w.AddBody(new BoxShape(0.6f, 0.4f, 0.3f),
            p => MatterMaterials.ById((int)MathF.Floor(p.X / 0.08f) % 2 == 0 ? "steel_mild" : "oak"),
            new Vector3(0, 1, 0), Quaternion.Identity, Vector3.Zero);
        w.ApplyImpulse(new Vector3(-0.3f, 1.1f, 0), 0.15f, new Vector3(0.05f, 0.02f, dim == 3 ? 0.03f : 0));
        for (int k = 0; k < 40; k++) w.Advance(1f, 1);
        var nodes = (Array)Field(w, "_node");
        FieldInfo temperature = nodes.GetType().GetElementType()!.GetField("T")!;
        for (int i = 0; i < w.Count; i++)       // something to conduct
        {
            object n = nodes.GetValue(i)!;
            temperature.SetValue(n, 293f + i % 7 * 10f);
            nodes.SetValue(n, i);
        }

        var scalar = new float[w.Count][];
        var vector = new float[w.Count][];
        var largest = new float[5];
        for (int i = 0; i < w.Count; i++)
        {
            scalar[i] = Sum(w, i, false);
            vector[i] = Sum(w, i, true);
            for (int c = 0; c < 5; c++) largest[c] = Math.Max(largest[c], Math.Abs(scalar[i][c]));
        }
        Assert.True(largest[0] > 0 && largest[1] > 0 && largest[3] > 0 && largest[4] > 0, "nothing to compare: " + string.Join(", ", largest));
        for (int i = 0; i < w.Count; i++)
            for (int c = 0; c < 5; c++)
                Assert.True(Math.Abs(scalar[i][c] - vector[i][c]) <= 1e-5f * largest[c], $"particle {i}, component {c}: {scalar[i][c]} and {vector[i][c]}; largest {string.Join(", ", largest)}");
    }

    // At a strain of two parts in a hundred thousand, a bond length that is off by that
    // much (a bare hardware estimate on Arm64) ruins the force. The estimate's error
    // depends on the length, hence several spacings.
    public static IEnumerable<object[]> Lattices() =>
        from wide in new[] { false, true }
        from spacing in new[] { 0.031f, 0.035f, 0.04f, 0.047f, 0.053f }
        select new object[] { wide, spacing };

    [Theory]
    [MemberData(nameof(Lattices))]
    public void BondForces_MatchDoublePrecisionAtSmallStrain(bool wide, float spacing)
    {
        if (wide && !VectorBonds) return;
        using var w = new MatterWorld(new MatterWorldSettings { Dimensions = 3, Spacing = spacing, SoundSpeedLimit = 150, Capacity = 20000, AllowSleeping = false });
        w.AddBody(new BoxShape(10 * spacing, 7 * spacing, 7 * spacing), MatterMaterials.ById("steel_mild"), new Vector3(0, 1, 0), Quaternion.Identity, Vector3.Zero);

        var nodes = (Array)Field(w, "_node");
        Type nodeType = nodes.GetType().GetElementType()!;
        FieldInfo x = nodeType.GetField("X")!, y = nodeType.GetField("Y")!, z = nodeType.GetField("Z")!;
        for (int i = 0; i < w.Count; i++)
        {
            object n = nodes.GetValue(i)!;
            foreach (FieldInfo f in new[] { x, y, z }) f.SetValue(n, (double)f.GetValue(n)! * 1.00002);
            nodes.SetValue(n, i);
        }

        var bonds = (Array)Field(w, "_bonds");
        int[] counts = (int[])Field(w, "_nBonds");
        int slots = (int)Field(w, "_slots");
        object pair = ((Array)Field(w, "_pairs")).GetValue(0)!;
        double stiffness = (float)pair.GetType().GetField("K")!.GetValue(pair)!;
        Type bondType = bonds.GetType().GetElementType()!;

        double worst = 0, largest = 0;
        for (int i = 0; i < w.Count; i++)
        {
            object a = nodes.GetValue(i)!;
            double fx = 0, fy = 0, fz = 0;
            for (int s = 0; s < counts[i]; s++)
            {
                object bond = bonds.GetValue(i * slots + s)!;
                object n = nodes.GetValue((int)bondType.GetField("J")!.GetValue(bond)!)!;
                double dx = (double)x.GetValue(n)! - (double)x.GetValue(a)!, dy = (double)y.GetValue(n)! - (double)y.GetValue(a)!, dz = (double)z.GetValue(n)! - (double)z.GetValue(a)!;
                double length = Math.Sqrt(dx * dx + dy * dy + dz * dz);
                double force = stiffness * (length - (float)bondType.GetField("Rest")!.GetValue(bond)!) / length;
                fx += force * dx; fy += force * dy; fz += force * dz;
            }
            float[] got = Sum(w, i, wide);
            worst = Math.Max(worst, Math.Sqrt((got[0] - fx) * (got[0] - fx) + (got[1] - fy) * (got[1] - fy) + (got[2] - fz) * (got[2] - fz)));
            largest = Math.Max(largest, Math.Sqrt(fx * fx + fy * fy + fz * fz));
        }
        Assert.True(worst < 0.02 * largest, $"worst error {worst:g3} N against forces up to {largest:g3} N");
    }

    [Theory]
    [InlineData(8, 4, 4)]    // Apple M1: four fast and four slow cores
    [InlineData(8, 0, 8)]    // unknown
    [InlineData(8, -1, 8)]
    [InlineData(8, 8, 8)]
    [InlineData(4, 6, 4)]    // fewer processors granted than the machine has fast cores
    public void DefaultThreadCount_PrefersPerformanceCores(int processors, int performanceCores, int expected)
    {
        MethodInfo choose = typeof(MatterWorld).GetMethod("ChooseThreads", Hidden)!;
        Assert.Equal(expected, (int)choose.Invoke(null, new object[] { processors, performanceCores })!);
    }

    [Fact]
    public void PerformanceCoreQuery_FailsQuietlyOffMacOS()
    {
        int cores = (int)typeof(MatterWorld).GetMethod("ApplePerformanceCores", Hidden)!.Invoke(null, null)!;
        if (OperatingSystem.IsMacOS()) Assert.InRange(cores, 0, Environment.ProcessorCount);
        else Assert.Equal(0, cores);
    }
}
