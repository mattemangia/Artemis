using Artemis.Matter;
using Xunit.Abstractions;
using Quaternion = System.Numerics.Quaternion;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Tests;

/// <summary>The traces of fast contacts when the substeps run on an OpenCL device.</summary>
public class MatterScrapeGpuTests(ITestOutputHelper output)
{
    // A copper slug grazing a fixed steel plate, and another skidding on the floor beside it.
    private static MatterWorld Graze(bool gpu, bool tracing = true)
    {
        var w = new MatterWorld(new MatterWorldSettings
        {
            Dimensions = 3, Spacing = 0.05f, Capacity = 30000, Threads = 2, Gravity = new Vector3(0, -9.81f, 0),
            BoundsMin = new Vector3(-50, 0, -50), BoundsMax = new Vector3(50, 50, 50), SolidBounds = MatterBounds.MinY,
        }) { Tracing = tracing };
        if (gpu) { w.UseGpu = true; w.GpuAcceptsCpuDevice = true; w.GpuMinParticles = 0; }
        var plate = w.AddBody(new BoxShape(1.1f, 0.2f, 0.3f), MatterMaterials.ById("steel_rha"), new Vector3(0, 0.1f, 0), Quaternion.Identity, Vector3.Zero);
        w.SetAnchored(plate, true);
        float a = 8 * MathF.PI / 180;
        var way = new Vector3(MathF.Cos(a), -MathF.Sin(a), 0);
        w.AddBody(new BoxShape(0.15f, 0.1f, 0.1f), MatterMaterials.ById("copper"), new Vector3(-0.2f, 0.26f, 0) - way * 0.4f, Quaternion.Identity, way * 90);
        w.AddBody(new BoxShape(0.1f, 0.1f, 0.1f), MatterMaterials.ById("steel_mild"), new Vector3(-0.5f, 0.07f, 1), Quaternion.Identity, new Vector3(40, -3, 0));
        return w;
    }

    private static void Run(MatterWorld w, float seconds)
    {
        float target = w.Time + seconds;
        for (int i = 0; i < 100000 && w.Time < target - seconds * 1e-4f; i++)
            w.Advance(target - w.Time, 64);
    }

    private string Tell(MatterTrace t) =>
        $"surface {t.Surface} L {t.Length:0.000} W {t.Width:0.000} {t.Energy:0} J flash {t.Flash:0} heat {t.Heat:0} smear {MatterMaterials.ByIndex(t.Smear).Id}";

    [OpenCLFact]
    public void TracesComeBackFromTheDeviceAsOnTheProcessor()
    {
        using var cpu = Graze(false);
        using var gpu = Graze(true);
        Run(cpu, 0.05f);
        Run(gpu, 0.05f);
        Assert.Null(gpu.GpuError);
        Assert.True(gpu.GpuSteps > 0, gpu.GpuBlocker());
        foreach (var t in cpu.Traces) output.WriteLine("cpu " + Tell(t));
        foreach (var t in gpu.Traces) output.WriteLine("gpu " + Tell(t));
        foreach (int surface in new[] { 0, -1 })
        {
            var a = cpu.Traces.Where(t => t.Surface == surface).MaxBy(t => t.Energy);
            var b = gpu.Traces.Where(t => t.Surface == surface).MaxBy(t => t.Energy);
            Assert.True(a.Energy > 0 && b.Energy > 0, $"no trace on {surface}");
            Assert.InRange(b.Energy / a.Energy, 0.7f, 1.4f);
            Assert.InRange(b.Length - a.Length, -0.1f, 0.1f);
            Assert.True(Vector3.Dot(a.Way, b.Way) > 0.98f);
            Assert.Equal(a.Smear, b.Smear);
        }
    }

    [OpenCLFact]
    public void TracesFromTheDeviceAreTheSameEveryTime()
    {
        using var a = Graze(true);
        using var b = Graze(true);
        Run(a, 0.05f);
        Run(b, 0.05f);
        Assert.NotEmpty(a.Traces);
        Assert.Equal(a.Traces, b.Traces);
    }

    [OpenCLFact]
    public void KeepingTracesChangesNothingOnTheDevice()
    {
        using var a = Graze(true);
        using var b = Graze(true, tracing: false);
        Run(a, 0.05f);
        Run(b, 0.05f);
        Assert.NotEmpty(a.Traces);
        Assert.Empty(b.Traces);
        Assert.Equal(a.X.ToArray(), b.X.ToArray());
        Assert.Equal(a.VY.ToArray(), b.VY.ToArray());
        Assert.Equal(a.Temperature.ToArray(), b.Temperature.ToArray());
    }
}
