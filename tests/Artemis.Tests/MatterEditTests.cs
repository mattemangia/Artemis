using Artemis.Matter;
using Quaternion = System.Numerics.Quaternion;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Tests;

/// <summary>The calls an editor makes on a world.</summary>
public class MatterEditTests
{
    private static MatterWorld World(int dim = 2, float h = 0.05f, bool gravity = false) => new(new MatterWorldSettings
    {
        Dimensions = dim, Spacing = h, SoundSpeedLimit = 150, Capacity = 20000, AirDensity = 0,
        Gravity = gravity ? new Vector3(0, -9.81f, 0) : Vector3.Zero,
    });

    private static MatterMaterial M(string id) => MatterMaterials.ById(id);

    private static int Box(MatterWorld w, string material, Vector3 at, float width = 0.4f, float height = 0.4f) =>
        w.AddBody(new BoxShape(width, height, width), M(material), at, Quaternion.Identity, Vector3.Zero);

    private static void Run(MatterWorld w, float seconds)
    {
        float target = w.Time + seconds;
        while (w.Time < target - seconds * 1e-3f) w.Advance(target - w.Time, 2000);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void Weld_JoinsTouchingBodiesAndTheWeldHoldsAPull(int dim)
    {
        float Separation(bool weld)
        {
            using var w = World(dim);
            int left = Box(w, "steel_mild", new Vector3(0, 1, 0));
            int right = Box(w, "steel_mild", new Vector3(0.4f, 1, 0));
            if (weld) Assert.True(w.Weld(left, right) > 0);
            w.SetVelocity(right, new Vector3(1, 0, 0));
            Run(w, 0.3f);
            return w.GetBodyStats(right).CenterOfMass.X - w.GetBodyStats(left).CenterOfMass.X;
        }
        Assert.True(Separation(true) < 0.45f);
        Assert.True(Separation(false) > 0.6f);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void Raycast_ReturnsTheFirstParticle(int dim)
    {
        using var w = World(dim);
        int near = Box(w, "oak", new Vector3(1, 1, 0));
        Box(w, "oak", new Vector3(2, 1, 0));
        Assert.True(w.Raycast(new Vector3(-1, 1, 0), Vector3.UnitX, 10, out MatterHit hit));
        Assert.Equal(near, hit.Body);
        Assert.InRange(hit.Distance, 1.65f, 1.95f);
        Assert.False(w.Raycast(new Vector3(-1, 3, 0), Vector3.UnitX, 10, out _));
        Assert.False(w.Raycast(new Vector3(-1, 1, 0), Vector3.UnitX, 0.5f, out _));
    }

    [Fact]
    public void Paint_ChangesMaterialAndBooksTheMass()
    {
        using var w = World();
        Box(w, "pine", new Vector3(0, 1, 0));
        double before = w.TotalMass();
        w.Paint(new Vector3(0, 1, 0), 2, M("iron"));
        Assert.All(w.Material.ToArray(), m => Assert.Equal("iron", MatterMaterials.ByIndex(m).Id));
        Assert.True(w.TotalMass() > 10 * before);
        Assert.Equal(w.Ledger.MassPresent, w.TotalMass(), 4);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void RemoveInRadius_CutsABodyAndBooksTheMass(int dim)
    {
        using var w = World(dim);
        int bar = Box(w, "oak", new Vector3(0, 1, 0), 1f, 0.2f);
        int count = w.GetBodyStats(bar).Count;
        int removed = w.RemoveInRadius(new Vector3(0, 1, 0), dim == 2 ? 0.16f : 0.55f);
        Assert.True(removed > 0 && removed < count);
        Assert.Equal(count - removed, w.GetBodyStats(bar).Count);
        Assert.Equal(w.Ledger.MassPresent, w.TotalMass(), 4);
        Assert.True(w.Ledger.MassErased > 0);
        if (dim == 2) Assert.Equal(2, w.CountFragments(bar));
        // The freed slots are reused.
        int slots = w.Count;
        Assert.True(Box(w, "oak", new Vector3(3, 1, 0), 0.1f, 0.1f) >= 0);
        Assert.Equal(slots, w.Count);
    }

    [Fact]
    public void SetAnchored_HoldsAndReleases()
    {
        using var w = World(gravity: true);
        int id = Box(w, "steel_mild", new Vector3(0, 2, 0));
        w.SetAnchored(id, true);
        Run(w, 0.3f);
        Assert.Equal(2f, w.GetBodyStats(id).CenterOfMass.Y, 2);
        w.SetAnchored(id, false);
        Run(w, 0.3f);
        Assert.True(w.GetBodyStats(id).CenterOfMass.Y < 1.7f);
    }

    [Fact]
    public void DrainEvents_ReportsBreakageOnce()
    {
        using var w = World(gravity: true);
        Box(w, "glass", new Vector3(0, 2, 0), 0.8f, 0.2f);
        Run(w, 0.8f);
        var events = new MatterEvent[5000];
        int n = w.DrainEvents(events);
        Assert.Contains(events.Take(n), e => e.Kind == MatterEventKind.BondBroken);
        Assert.All(events.Take(n), e => Assert.True(float.IsFinite(e.Position.X)));
        Assert.Equal(0, w.DrainEvents(events));
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void PullTowards_DragsABodyToTheCursor(int dim)
    {
        using var w = World(dim);
        int id = Box(w, "rubber", new Vector3(0, 1, 0), 0.3f, 0.3f);
        var target = new Vector3(1, 1.5f, 0);
        for (int frame = 0; frame < 90; frame++)
        {
            w.PullTowards(w.GetBodyStats(id).CenterOfMass, 1f, target, 10f);
            Run(w, 1f / 60);
        }
        Assert.True(Vector3.Distance(w.GetBodyStats(id).CenterOfMass, target) < 0.15f, $"{w.GetBodyStats(id).CenterOfMass}");
    }

    [Fact]
    public void Heat_RaisesTemperatureLocally()
    {
        using var w = World();
        Box(w, "steel_mild", new Vector3(0, 1, 0), 1f, 0.2f);
        w.Heat(new Vector3(-0.4f, 1, 0), 0.2f, 200);
        float[] t = w.Temperature.ToArray(), x = w.X.ToArray();
        for (int i = 0; i < w.Count; i++)
        {
            if (x[i] < -0.4f) Assert.True(t[i] > 450, $"{t[i]}");
            if (x[i] > 0.1f) Assert.Equal(293f, t[i], 1);
        }
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void ApplyImpulse_GivesExactlyThatMomentum(int dim)
    {
        using var w = World(dim);
        Box(w, "brick", new Vector3(0, 1, 0));
        w.ApplyImpulse(new Vector3(0, 1, 0), 2, new Vector3(6, -2, 0));
        MatterVector p = w.TotalMomentum();
        Assert.Equal(6, p.X, 3);
        Assert.Equal(-2, p.Y, 3);
        Assert.Equal(6, w.Ledger.ImpulseUser.X, 3);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void ApplyExplosion_ScattersALooseStackOfBricks(int dim)
    {
        using var w = World(dim, gravity: true);
        var bricks = new List<int>();
        for (int row = 0; row < 5; row++)
            for (int column = 0; column < 4; column++)
                bricks.Add(w.AddBody(new BoxShape(0.3f, 0.15f, 0.2f), M("brick"), new Vector3((column - 1.5f) * 0.34f, 0.09f + row * 0.17f, 0), Quaternion.Identity, Vector3.Zero));
        Assert.DoesNotContain(-1, bricks);
        Run(w, 0.5f);
        float Spread() => bricks.Average(b => Math.Abs(w.GetBodyStats(b).CenterOfMass.X));
        float before = Spread();
        w.ApplyExplosion(new Vector3(0, 0.3f, 0), dim == 2 ? 300 : 1500, 2);
        Run(w, 1f);
        Assert.True(Spread() > 2 * before, $"{before} -> {Spread()}");
        Assert.All(w.X.ToArray(), v => Assert.True(float.IsFinite(v)));
    }
}
