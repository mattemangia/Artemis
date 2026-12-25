using Artemis.Matter;
using Quaternion = System.Numerics.Quaternion;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Tests;

/// <summary>Small things, with a contact size of their own, in worlds of coarse particles.</summary>
public class MatterSmallThingTests
{
    private const float H = 0.18f, Size = 0.035f;

    private static MatterWorld World(int dim, int threads = 1) => new(new MatterWorldSettings
    {
        Dimensions = dim, Spacing = H, SoundSpeedLimit = 200, Capacity = 20000, Threads = threads,
    });

    // A steel stand-in light enough for particles of a tenth of a kilogram.
    private static MatterMaterial Light()
    {
        if (MatterMaterials.TryGet("test_small_steel", out MatterMaterial m)) return m;
        m = MatterMaterials.ById("steel_tool").Clone();
        m.Id = "test_small_steel";
        m.Density = 15;
        MatterMaterials.Register(m);
        return m;
    }

    // A rod of particles along x, its front at x = 0 when at = 0.
    private static int Rod(MatterWorld w, Vector3 at, float speed, int count = 6)
    {
        var points = new Vector3[count];
        var materials = new MatterMaterial[count];
        var masses = new float[count];
        for (int i = 0; i < count; i++)
        {
            points[i] = at + new Vector3(-i * Size, 0, 0);
            materials[i] = Light();
            masses[i] = 0.9f / count;
        }
        return w.AddCluster(points, materials, masses, Size, 1f, new Vector3(speed, 0, 0));
    }

    private static void Run(MatterWorld w, float seconds)
    {
        float done = 0;
        while (done < seconds - 1e-5f) done += w.Advance(seconds - done, 4000);
    }

    private static int Wall(MatterWorld w, string material = "steel_mild") =>
        w.AddBody(new BoxShape(0.15f, 1.3f, 1.3f), MatterMaterials.ById(material), new Vector3(0, 1, 0), Quaternion.Identity, Vector3.Zero, anchored: true);

    [Fact]
    public void WeighsWhatItIsGiven()
    {
        using var w = World(3);
        int rod = Rod(w, new Vector3(0, 1, 0), 0);
        MatterBodyStats s = w.GetBodyStats(rod);
        Assert.Equal(6, s.Count);
        Assert.InRange(s.Mass, 0.89f, 0.91f);
        for (int i = 0; i < w.Count; i++) Assert.Equal(Size, w.SizeOf(i));
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void RestsOnItsOwnSizeAboveTheFloor(int dim)
    {
        using var w = World(dim);
        int rod = Rod(w, new Vector3(0, 0.2f, 0), 0);
        Run(w, 1.5f);
        MatterBodyStats s = w.GetBodyStats(rod);
        Assert.InRange(s.Min.Y, 0.4f * Size, 0.6f * Size);
        Assert.InRange(s.MeanVelocity.Length(), 0, 0.1f);
    }

    // A single particle aimed all over a wall one particle thick, above all at the middle of the
    // squares of its lattice: it must come back, never pass.
    [Theory]
    [InlineData(2, 10f)]
    [InlineData(2, 60f)]
    [InlineData(3, 10f)]
    [InlineData(3, 60f)]
    public void DoesNotSlipThroughAWallOneParticleThick(int dim, float speed)
    {
        float step = H / 8;
        for (int a = 0; a < 8; a++)
            for (int b = 0; b < (dim == 3 ? 8 : 1); b++)
            {
                using var w = World(dim);
                w.Settings.Gravity = Vector3.Zero;
                Wall(w);
                // One particle of the weight its springs are made for: a particle of the light material.
                int ball = w.AddCluster(new[] { new Vector3(-0.4f, 1 + a * step, dim == 3 ? b * step : 0) }, new[] { Light() },
                    Array.Empty<float>(), Size, 1f, new Vector3(speed, 0, 0));
                Run(w, 0.8f / speed);
                Assert.True(w.GetBodyStats(ball).CenterOfMass.X < 0, $"through at {a}, {b}");
            }
    }

    // A rod head first, the worst case: its weight stands behind the particle that meets the hole.
    [Theory]
    [InlineData(2, 60f)]
    [InlineData(3, 10f)]
    [InlineData(3, 40f)]
    [InlineData(3, 60f)]
    [InlineData(3, 90f)]
    public void ARodDoesNotPassBetweenTheParticlesOfAWall(int dim, float speed)
    {
        float step = H / 8;
        for (int a = 0; a < 8; a++)
            for (int b = 0; b < (dim == 3 ? 8 : 1); b++)
            {
                using var w = World(dim);
                w.Settings.Gravity = Vector3.Zero;
                Wall(w);
                int rod = Rod(w, new Vector3(-0.4f, 1 + a * step, dim == 3 ? b * step : 0), speed);
                Run(w, 0.8f / speed);
                Assert.True(w.GetBodyStats(rod).Max.X < 0.08f, $"through at {a}, {b}: {w.GetBodyStats(rod).Max.X}");
            }
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void ComesCloserThanAWorldParticle(int dim)
    {
        using var w = World(dim);
        w.Settings.Gravity = Vector3.Zero;
        float face = w.GetBodyStats(Wall(w)).Min.X;
        int wall = w.Count;
        Rod(w, new Vector3(face - 0.3f, 1, 0), 1);
        float closest = 1;
        for (int k = 0; k < 600; k++)
        {
            Run(w, 0.001f);
            for (int i = wall; i < w.Count; i++)
                for (int j = 0; j < wall; j++)
                    closest = MathF.Min(closest, Vector3.Distance(new Vector3(w.X[i], w.Y[i], w.Z[i]), new Vector3(w.X[j], w.Y[j], w.Z[j])));
        }
        Assert.InRange(closest, 0.08f, 0.14f);   // ordinary particles stop at 0.18
    }

    [Theory]
    [InlineData(2, "glass", 6f, true)]
    [InlineData(3, "glass", 6f, true)]
    [InlineData(2, "glass", 2.5f, false)]
    [InlineData(3, "brick", 6f, false)]
    [InlineData(3, "brick", 15f, true)]
    [InlineData(3, "pine", 4f, false)]
    [InlineData(3, "pine", 15f, true)]
    [InlineData(3, "steel_mild", 30f, false)]
    public void AHardBlowOnASpotDoesWhatTheLatticeCannotShow(int dim, string material, float speed, bool damaged)
    {
        using var w = World(dim);
        w.Settings.Gravity = Vector3.Zero;
        int wall = Wall(w, material);
        Rod(w, new Vector3(-0.3f, 1, 0), speed);
        Run(w, 0.15f);
        Assert.Equal(damaged, w.GetBodyStats(wall).Damage > 0);
    }

    // A pane two particles thick: a hole, and the thing goes through, a little slower.
    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void GoesThroughAWindowItBreaks(int dim)
    {
        using var w = World(dim);
        w.Settings.Gravity = Vector3.Zero;
        int pane = w.AddBody(new BoxShape(0.24f, 1.3f, 1.3f), MatterMaterials.ById("glass"), new Vector3(0, 1, 0), Quaternion.Identity, Vector3.Zero);
        int rod = Rod(w, new Vector3(-0.35f, 1, 0), 14);
        Run(w, 0.15f);
        MatterBodyStats s = w.GetBodyStats(rod);
        Assert.InRange(Shards(w), 1, 40);
        Assert.True(s.CenterOfMass.X > 0.2f, $"stopped at {s.CenterOfMass.X}");
        Assert.InRange(s.MeanVelocity.X, 1, 14);
    }

    private static int Shards(MatterWorld w)
    {
        int n = 0;
        for (int i = 0; i < w.Count; i++)
            if ((w.State[i] & (byte)MatterState.Alive) != 0 && w.Probe(i).Material.Id == "glass_shards") n++;
        return n;
    }

    private static (double Mass, double X, double Y, double Z) Totals(MatterWorld w)
    {
        double mass = 0, x = 0, y = 0, z = 0;
        for (int i = 0; i < w.Count; i++)
        {
            if ((w.State[i] & (byte)MatterState.Alive) == 0) continue;
            MatterProbe p = w.Probe(i);
            mass += p.Mass;
            x += p.Mass * p.Velocity.X;
            y += p.Mass * p.Velocity.Y;
            z += p.Mass * p.Velocity.Z;
        }
        return (mass, x, y, z);
    }

    // Broken glass does not vanish: the same mass goes on, with the momentum the striker lost.
    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void BrokenGlassKeepsMassAndMomentum(int dim)
    {
        using var w = World(dim);
        w.Settings.Gravity = Vector3.Zero;
        w.Settings.AirDensity = 0;
        w.AddBody(new BoxShape(0.24f, 1.3f, 1.3f), MatterMaterials.ById("glass"), new Vector3(0, 1, 0), Quaternion.Identity, Vector3.Zero);
        Rod(w, new Vector3(-0.35f, 1.02f, 0.01f), 14);
        var before = Totals(w);
        Run(w, 0.15f);
        var after = Totals(w);
        Assert.InRange(Shards(w), 1, 40);
        Assert.Equal(before.Mass, after.Mass, 3);
        Assert.InRange(after.X, before.X - 0.05, before.X + 0.05);
        Assert.InRange(after.Y, before.Y - 0.05, before.Y + 0.05);
        Assert.InRange(after.Z, before.Z - 0.05, before.Z + 0.05);
    }

    // Enough particles for more than one thread to work.
    private static MatterWorld Busy(int threads)
    {
        MatterWorld w = World(3, threads);
        w.AddBody(new BoxShape(3, 2, 3), MatterMaterials.ById("pine"), new Vector3(4, 1.01f, 0), Quaternion.Identity, Vector3.Zero);
        Wall(w, "glass");
        w.AddBody(new BoxShape(0.6f, 0.6f, 0.6f), MatterMaterials.ById("pine"), new Vector3(1, 0.3f, 0), Quaternion.Identity, Vector3.Zero);
        Rod(w, new Vector3(-0.3f, 1, 0), 14);
        Rod(w, new Vector3(0.4f, 0.5f, 0), 9);
        Run(w, 0.05f);
        return w;
    }

    private static byte[] Write(MatterWorld w)
    {
        var stream = new MemoryStream();
        w.WriteState(stream);
        return stream.ToArray();
    }

    [Fact]
    public void TheSameOnAnyNumberOfThreads()
    {
        using var one = Busy(1);
        using var four = Busy(4);
        byte[] expected = Write(one);
        Assert.True(expected.AsSpan().SequenceEqual(Write(four)), "threads");
    }

    // The whole of a kilogram behind its leading particles, into a wall that does not give.
    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void AKilogramThrownHardStaysOutOfAWall(int dim)
    {
        foreach (float speed in new[] { 10f, 20f, 40f })
            for (int a = 0; a < 6; a++)
            {
                using var w = World(dim);
                w.Settings.Gravity = Vector3.Zero;
                Wall(w);
                int rod = Rod(w, new Vector3(-0.4f, 1 + a * H / 6, a * H / 12), speed);
                Run(w, 1f / speed);
                Assert.True(w.GetBodyStats(rod).Max.X < 0, $"through at {speed}, {a}: {w.GetBodyStats(rod).Min} {w.GetBodyStats(rod).Max} {w.GetBodyStats(rod).Count}");
            }
    }

    [Fact]
    public void ItsSizeIsSavedAndRestored()
    {
        using var w = Busy(1);
        byte[] saved = Write(w);
        var snapshot = w.Save();
        using var read = World(3);
        read.ReadState(new MemoryStream(saved));
        Assert.Equal(saved, Write(read));
        Run(w, 0.05f);
        Run(read, 0.05f);
        byte[] after = Write(w);
        Assert.Equal(after, Write(read));
        w.Restore(snapshot);
        Assert.Equal(saved, Write(w));
        Run(w, 0.05f);
        Assert.Equal(after, Write(w));
    }

    [Fact]
    public void AWorldWithoutSmallThingsIsWrittenAsBefore()
    {
        using var w = World(3);
        Wall(w);
        byte[] state = Write(w);
        Assert.Equal(1, BitConverter.ToInt32(state, 4));
        Assert.Equal(H, w.SizeOf(0));
    }
}
