using Artemis.Matter;
using Quaternion = System.Numerics.Quaternion;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Tests;

public class MatterGlassTests
{
    private const float H = 0.03f;

    // A free pane 6 cm thick, 1 m tall and (in 3D) 0.6 m wide, seen edge on in the xy plane,
    // and optionally a granite ball flying at its middle.
    private static (MatterWorld World, int Pane) Pane(string material, int dim, float speed, bool gravity = false)
    {
        var w = new MatterWorld(new MatterWorldSettings
        {
            Dimensions = dim, Spacing = H, SoundSpeedLimit = 350, Capacity = 20_000, AirDensity = 0, Threads = 1,
            Gravity = gravity ? new Vector3(0, -9.81f, 0) : Vector3.Zero,
            // Only the test with gravity needs a floor; without it nothing outside takes momentum.
            BoundsMin = new Vector3(-100, gravity ? 0 : -100, -100), BoundsMax = new Vector3(100),
            SolidBounds = gravity ? MatterBounds.MinY : MatterBounds.None,
        });
        int pane = w.AddBody(new BoxShape(0.06f, 1f, 0.6f), MatterMaterials.ById(material), new Vector3(0, 0.51f, 0),
            Quaternion.Identity, Vector3.Zero);
        if (speed > 0)
            w.AddBody(new SphereShape(0.08f), MatterMaterials.ById("granite"), new Vector3(-0.16f, 0.55f, 0),
                Quaternion.Identity, new Vector3(speed, 0, 0));
        return (w, pane);
    }

    private static void Run(MatterWorld w, float seconds)
    {
        float end = w.Time + seconds;
        while (w.Time < end - 1e-5f) w.Advance(end - w.Time, 2000);
    }

    // The size of the largest fragment, as a share of the particles of the body.
    private static float Largest(MatterWorld w, int body)
    {
        int low = 0, high = w.GetBodyStats(body).Count + 1;
        while (high - low > 1)
        {
            int middle = (low + high) / 2;
            if (w.CountFragments(body, middle) > 0) low = middle;
            else high = middle;
        }
        return low / (float)w.GetBodyStats(body).Count;
    }

    [Theory]
    [InlineData(2, 6, 0.3f)]
    [InlineData(3, 20, 0.25f)]
    public void AStruckPane_BreaksIntoManyShards_AndKeepsItsMomentum(int dim, int pieces, float largest)
    {
        var (w, pane) = Pane("glass", dim, 16);
        using var _ = w;
        MatterVector before = w.TotalMomentum();
        Run(w, 0.15f);
        int shards = w.CountFragments(pane, 3);
        Assert.True(shards >= pieces, $"{shards} shards");
        Assert.True(Largest(w, pane) < largest, $"largest {Largest(w, pane)}");
        Assert.True(Math.Abs(w.TotalMomentum().X - before.X) < 1e-3 * before.X, $"{before} -> {w.TotalMomentum()}");
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void AStruckTemperedPane_CrumblesIntoDice(int dim)
    {
        var (w, pane) = Pane("glass_tempered", dim, 36);
        using var _ = w;
        Run(w, 0.15f);
        int count = w.GetBodyStats(pane).Count;
        // Nothing but dice of a few particles is left anywhere in the pane.
        Assert.True(Largest(w, pane) <= (dim == 2 ? 8f : 20f) / count, $"largest {Largest(w, pane) * count} particles");
        Assert.True(w.CountFragments(pane) >= count / 8, $"{w.CountFragments(pane)} pieces of {count} particles");
    }

    [Theory]
    [InlineData("glass", 2)]
    [InlineData("glass", 3)]
    [InlineData("glass_tempered", 2)]
    [InlineData("glass_tempered", 3)]
    public void APane_SurvivesItsOwnWeightAndAGentleTouch(string material, int dim)
    {
        var (w, pane) = Pane(material, dim, 1f, gravity: true);
        using var _ = w;
        Run(w, 0.3f);
        Assert.Equal(1, w.CountFragments(pane));
        Assert.Equal(0f, w.GetBodyStats(pane).Damage);
    }

    /// <summary>Concrete breaks into blocks rather than into loose grains.</summary>
    [Fact]
    public void AStruckConcreteWall_BreaksIntoBlocks()
    {
        (int Blocks, float Loose) Strike(float block, float speed)
        {
            var material = MatterMaterials.ById("concrete").Clone();
            material.Id = "concrete_blocks_" + block;
            material.BlockSize = block;
            if (!MatterMaterials.TryGet(material.Id, out _)) MatterMaterials.Register(material);
            using var w = new MatterWorld(new MatterWorldSettings { Dimensions = 2, Spacing = 0.05f, SoundSpeedLimit = 250, Capacity = 5000, Threads = 1 });
            int wall = w.AddBody(new BoxShape(0.35f, 2.4f), MatterMaterials.ById(material.Id), new Vector3(0, 1.25f, 0), Quaternion.Identity, Vector3.Zero);
            w.AddBody(new SphereShape(0.25f), MatterMaterials.ById("steel_mild"), new Vector3(-0.6f, 1.4f, 0), Quaternion.Identity, new Vector3(speed, 0, 0));
            Run(w, 1);
            int count = w.GetBodyStats(wall).Count, loose = 0;
            for (int i = 0; i < w.Count; i++)
                if (w.Body[i] == wall && w.Probe(i).Bonds <= 1) loose++;
            return (w.CountFragments(wall, 8), loose / (float)count);
        }

        // How one wall breaks is chaotic, and rounding differs between processors: several blows are averaged.
        (float Blocks, float Loose) Average(float block)
        {
            float[] speeds = { 7, 7.5f, 8, 8.5f, 9 };
            var all = speeds.Select(v => Strike(block, v)).ToArray();
            return ((float)all.Average(x => x.Blocks), all.Average(x => x.Loose));
        }

        var grains = Average(0);
        var blocks = Average(0.22f);
        Assert.True(blocks.Blocks >= 1.5f * grains.Blocks, $"{blocks} against {grains}");
        Assert.True(blocks.Loose < 0.7f * grains.Loose, $"{blocks} against {grains}");
    }
}
