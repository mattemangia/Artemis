using System.Diagnostics;
using Artemis.Matter;
using Xunit.Abstractions;
using Quaternion = System.Numerics.Quaternion;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Tests;

/// <summary>
/// Performance measurements. They do nothing unless the environment variable
/// MATTER_BENCH is 1: run in Release with a detailed console logger.
/// </summary>
public class MatterBenchmarks
{
    private readonly ITestOutputHelper _output;
    public MatterBenchmarks(ITestOutputHelper output) => _output = output;

    private static bool Enabled => Environment.GetEnvironmentVariable("MATTER_BENCH") == "1";

    private static MatterWorld World(int dim, float h, bool sleeping) => new(new MatterWorldSettings
    {
        Dimensions = dim, Spacing = h, SoundSpeedLimit = 200, Capacity = 300_000, AllowSleeping = sleeping,
        BoundsMin = new Vector3(-500, 0, -500), BoundsMax = new Vector3(500, 500, 500),
    });

    private (double ms, double rate) Measure(MatterWorld w, string label, int substeps)
    {
        var watch = Stopwatch.StartNew();
        for (int i = 0; i < substeps; i++) w.Advance(1f, 1);
        double ms = watch.Elapsed.TotalMilliseconds / substeps;
        double rate = w.AwakeCount / ms / 1000.0;
        _output.WriteLine($"{label}: {w.Count} particles, {w.AwakeCount} awake, {ms:F3} ms/substep, {rate:F1} M awake particle-substeps/s");
        return (ms, rate);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void AwakeBondedSolid(int dim)
    {
        if (!Enabled) return;
        using var w = World(dim, 0.05f, sleeping: false);
        var shape = dim == 3 ? new BoxShape(2.3f, 1.6f, 1.6f) : new BoxShape(20f, 10f);
        w.AddBody(shape, MatterMaterials.ById("steel_mild"), new Vector3(0, shape.HalfExtents.Y + 0.03f, 0), Quaternion.Identity, Vector3.Zero);
        for (int i = 0; i < 50; i++) w.Advance(1f, 1);
        Measure(w, $"{dim}D bonded solid", 200);
    }

    // Bodies of many materials resting on the ground, then part of the scene is hit.
    [Theory]
    [InlineData(2, 300, 40, 110_000)]
    [InlineData(3, 160, 32, 210_000)]
    public void ManyBodies(int dim, int bodies, int materialCount, int particles)
    {
        if (!Enabled) return;
        float h = 0.05f;
        using var w = World(dim, h, sleeping: true);
        var materials = MatterMaterials.All.Where(m => m.Phase == MatterPhase.Solid && m.Category != MatterCategory.Special)
            .Take(materialCount).ToArray();
        float cell = dim == 2 ? h * h * 0.866f : h * h * h * 0.707f;
        float side = (float)Math.Pow(particles / (double)bodies * cell, 1.0 / dim);
        int perRow = dim == 2 ? 60 : 13;
        var spawn = Stopwatch.StartNew();
        for (int b = 0; b < bodies; b++)
        {
            int column = b % perRow, row = dim == 2 ? 0 : b / perRow;
            int level = dim == 2 ? b / perRow : 0;
            var at = new Vector3(column * side * 1.4f, side / 2 + 0.03f + level * (side + 0.02f), row * side * 1.4f);
            Assert.True(w.AddBody(new BoxShape(side, side, dim == 3 ? side : 0), materials[b % materials.Length], at, Quaternion.Identity, Vector3.Zero) >= 0);
        }
        _output.WriteLine($"spawned {bodies} bodies of {materials.Length} materials in {spawn.ElapsedMilliseconds} ms");

        int steps = 0;
        var settle = Stopwatch.StartNew();
        while (w.AwakeCount > w.Count / 50 && settle.Elapsed.TotalSeconds < 150) { w.Advance(1f, 100); steps += 100; }
        _output.WriteLine($"settling: {steps} substeps ({w.Time:F2} s simulated) in {settle.Elapsed.TotalSeconds:F0} s, {w.AwakeCount} still awake");

        var frame = Stopwatch.StartNew();
        for (int i = 0; i < 100; i++) w.Advance(1f, 1);
        _output.WriteLine($"rest: {w.AwakeCount} awake, {frame.Elapsed.TotalMilliseconds / 100:F4} ms/substep");

        // Disturb about 40k particles.
        float radius = (float)Math.Pow(40000 * cell / (dim == 2 ? 3.14 : 4.19), 1.0 / dim) * (dim == 2 ? 1.2f : 1.3f);
        var centre = new Vector3(perRow * side * 0.7f, radius * 0.5f, dim == 3 ? bodies / perRow * side * 0.7f : 0);
        w.ApplyExplosion(centre, 2000f * (dim == 3 ? 20 : 1), radius);
        for (int i = 0; i < 10; i++) w.Advance(1f, 1);
        Measure(w, "disturbed", 100);
    }
}
