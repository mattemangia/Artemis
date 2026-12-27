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

    // The connected groups of a body, as indices.
    private static List<List<int>> Pieces(MatterWorld w, IReadOnlySet<int> uids, float h)
    {
        var mine = Enumerable.Range(0, w.Count).Where(i => uids.Contains(w.Uid[i]) && (w.State[i] & (byte)MatterState.Alive) != 0).ToArray();
        var grid = mine.GroupBy(i => Cell(i)).ToDictionary(g => g.Key, g => g.ToList());
        (int, int, int) Cell(int i) => ((int)MathF.Floor(w.X[i] / (2 * h)), (int)MathF.Floor(w.Y[i] / (2 * h)), (int)MathF.Floor(w.Z[i] / (2 * h)));
        var seen = new HashSet<int>();
        var pieces = new List<List<int>>();
        foreach (int seed in mine)
        {
            if (!seen.Add(seed)) continue;
            var piece = new List<int> { seed };
            for (int k = 0; k < piece.Count; k++)
            {
                var (x, y, z) = Cell(piece[k]);
                for (int n = 0; n < 27; n++)
                    if (grid.TryGetValue((x + n % 3 - 1, y + n / 3 % 3 - 1, z + n / 9 - 1), out var near))
                        foreach (int j in near)
                            if (w.AreBonded(piece[k], j) && seen.Add(j)) piece.Add(j);
            }
            pieces.Add(piece);
        }
        return pieces;
    }

    private static (MatterWorld World, List<List<int>> Pieces) Blast(int dim, string material, Vector3 size, float energy)
    {
        float h = dim == 2 ? 0.05f : 0.09f;
        var w = new MatterWorld(new MatterWorldSettings { Dimensions = dim, Spacing = h, SoundSpeedLimit = dim == 2 ? 250 : 200, Capacity = 20000, Threads = 1 });
        int body = w.AddBody(new BoxShape(size.X, size.Y, dim == 3 ? size.Z : 0), MatterMaterials.ById(material), new Vector3(0, 6, 0), Quaternion.Identity, Vector3.Zero);
        var uids = Enumerable.Range(0, w.Count).Where(i => w.Body[i] == body).Select(i => w.Uid[i]).ToHashSet();
        w.ApplyExplosion(new Vector3(-size.X / 2 - 0.15f, 6 - 0.2f * size.Y, 0), energy, 1.2f);
        Run(w, 0.25f);
        return (w, Pieces(w, uids, h));
    }

    /// <summary>What a blast leaves of a wall is crumbs, lumps and large blocks at once, not pieces all of a size.</summary>
    [Theory]
    [InlineData(2, "concrete")]
    [InlineData(2, "limestone")]
    [InlineData(2, "brick")]
    [InlineData(2, "pine")]
    [InlineData(3, "concrete")]
    public void ABlastedWall_LeavesPiecesOfEverySize(int dim, string material)
    {
        var (w, pieces) = Blast(dim, material, new Vector3(2.4f, 2.4f, 0.4f), dim == 2 ? 150_000 : 500_000);
        using var _ = w;
        int Between(int low, int high) => pieces.Count(p => p.Count >= low && p.Count <= high);
        string found = $"{Between(1, 1)} single, {Between(2, 4)} of 2-4, {Between(5, 14)} of 5-14, {Between(15, 49)} of 15-49, {Between(50, 1 << 30)} larger";
        Assert.True(Between(2, 4) >= 3 && Between(5, 14) >= 3 && Between(15, 49) >= 2 && Between(50, 1 << 30) >= 1, found);
        Assert.True(Between(1, 1) < 0.55f * pieces.Count, "mostly crumbs of one size: " + found);
    }

    /// <summary>Wood comes apart along the grain: its pieces are longer than they are wide.</summary>
    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void ABlastedPlank_Splinters(int dim)
    {
        var (w, pieces) = Blast(dim, "oak", new Vector3(2.4f, dim == 2 ? 0.4f : 0.5f, 0.4f), dim == 2 ? 150_000 : 300_000);
        using var _ = w;
        var some = pieces.Where(p => p.Count is >= 4 and < 60).ToList();
        float along = 0, across = 0;
        foreach (var p in some)
        {
            // The two main widths of the piece, however it has turned.
            var c = new Vector3(p.Average(i => w.X[i]), p.Average(i => w.Y[i]), p.Average(i => w.Z[i]));
            float xx = 0, yy = 0, xy = 0;
            foreach (int i in p)
            {
                float x = w.X[i] - c.X, y = w.Y[i] - c.Y;
                xx += x * x; yy += y * y; xy += x * y;
            }
            float mean = (xx + yy) / 2, apart = MathF.Sqrt((xx - yy) * (xx - yy) / 4 + xy * xy);
            along += MathF.Sqrt(mean + apart);
            across += MathF.Sqrt(MathF.Max(0, mean - apart));
        }
        Assert.True(some.Count >= 3 && along > 1.8f * across, $"{some.Count} splinters of {pieces.Count}, {along / MathF.Max(across, 1e-6f):F2} times as long as wide");
    }
}
