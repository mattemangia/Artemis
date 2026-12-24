using Artemis.Matter;
using Quaternion = System.Numerics.Quaternion;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Tests;

/// <summary>Local air streams: intake, duct and jet.</summary>
public class MatterFlowTests
{
    private static MatterWorld World(int dim, bool simd = true)
    {
        var w = new MatterWorld(new MatterWorldSettings
        {
            Dimensions = dim, Spacing = 0.05f, SoundSpeedLimit = 150, Capacity = 20000, Threads = 2,
        });
        w.Settings.UseSimd = simd;
        return w;
    }

    private static MatterMaterial M(string id) => MatterMaterials.ById(id);

    private static MatterFlow Stream() => new()
    {
        Origin = new Vector3(0, 1, 0), Axis = Vector3.UnitX, Radius = 0.4f, Length = 1.5f, Reach = 1.6f, IntakeSpeed = 18, Speed = 30,
    };

    private static void Run(MatterWorld w, float seconds)
    {
        float target = w.Time + seconds;
        while (w.Time < target - seconds * 1e-3f) w.Advance(target - w.Time, 2000);
    }

    private static int Water(MatterWorld w, float x) =>
        w.AddBody(new BoxShape(0.3f, 0.3f, 0.2f), M("water"), new Vector3(x, 1, 0), Quaternion.Identity, Vector3.Zero);

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void LooseParticlesAreDrawnThroughAndAHeavyBlockIsNot(int dim)
    {
        using var w = World(dim);
        int water = Water(w, -0.35f);
        int block = w.AddBody(new BoxShape(0.3f, 0.3f, 0.3f), M("steel_mild"), new Vector3(-3, 0.15f, 0), Quaternion.Identity, Vector3.Zero);
        Vector3 before = w.GetBodyStats(block).CenterOfMass;
        w.AddFlow(Stream());
        Run(w, 0.25f);
        var stats = w.GetBodyStats(water);
        Assert.True(stats.CenterOfMass.X > 1.5f, $"water at {stats.CenterOfMass}");
        Assert.True(Vector3.Distance(before, w.GetBodyStats(block).CenterOfMass) < 0.01f);
    }

    [Fact]
    public void SleepingWaterIsWokenByAFlowAndTheExcludedBodyIsLeftAlone()
    {
        using var w = World(2);
        int water = w.AddBody(new BoxShape(0.3f, 0.1f, 0.2f), M("water"), new Vector3(-0.3f, 0.05f, 0), Quaternion.Identity, Vector3.Zero);
        int other = w.AddBody(new BoxShape(0.2f, 0.2f, 0.2f), M("water"), new Vector3(0.5f, 1, 0), Quaternion.Identity, Vector3.Zero);
        w.SetAnchored(water, true);
        Run(w, 0.05f);
        var flow = Stream();
        flow.Origin = new Vector3(0, 0.1f, 0);
        flow.Exclude = new[] { other };
        w.AddFlow(flow);
        w.SetAnchored(water, false);
        Run(w, 0.15f);
        Assert.True(w.GetBodyStats(water).CenterOfMass.X > 0.5f);
        Assert.InRange(w.GetBodyStats(other).CenterOfMass.X, 0.45f, 0.55f);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void VectorAndScalarPathsAgreeBitForBit(int dim)
    {
        float[] RunWith(bool simd)
        {
            using var w = World(dim, simd);
            Water(w, -0.35f);
            // Loose particles only: the two paths add up the bonds of a solid in another order.
            w.AddBody(new BoxShape(0.2f, 0.4f, 0.2f), M("sand"), new Vector3(2.2f, 1, 0), Quaternion.Identity, Vector3.Zero);
            var flow = Stream();
            flow.Temperature = 900;
            flow.BurnerTemperature = 900;
            flow.CoreRadius = 0.1f;
            w.AddFlow(flow);
            Run(w, 0.15f);
            return w.X.ToArray().Concat(w.Y.ToArray()).Concat(w.Z.ToArray()).Concat(w.VX.ToArray()).Concat(w.Temperature.ToArray()).ToArray();
        }

        Assert.Equal(RunWith(false), RunWith(true));
    }

    [Fact]
    public void AFlowThatReachesNothingChangesNoBit()
    {
        byte[] RunWith(bool flow)
        {
            using var w = World(2);
            Water(w, -0.35f);
            if (flow)
            {
                var far = Stream();
                far.Origin = new Vector3(30, 1, 0);
                int id = w.AddFlow(far);
                Run(w, 0.1f);
                w.RemoveFlow(id);
            }
            else Run(w, 0.1f);
            var stream = new MemoryStream();
            w.WriteState(stream);
            return stream.ToArray();
        }

        Assert.Equal(RunWith(false), RunWith(true));
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void FlowsAreSavedRestoredAndRead(int dim)
    {
        using var a = World(dim);
        Water(a, -0.35f);
        var flow = Stream();
        flow.Temperature = 800;
        int id = a.AddFlow(flow);
        Run(a, 0.05f);
        var snapshot = a.Save();
        var bytes = new MemoryStream();
        a.WriteState(bytes);
        using var b = World(dim);
        bytes.Position = 0;
        b.ReadState(bytes);
        Run(a, 0.08f);
        Run(b, 0.08f);
        float[] x = a.X.ToArray();
        Assert.Equal(x, b.X.ToArray());
        Assert.Equal(id, Assert.Single(b.Flows).Id);
        a.RemoveFlow(id);
        a.Restore(snapshot);
        Assert.Equal(id, Assert.Single(a.Flows).Id);
        Run(a, 0.08f);
        Assert.Equal(x, a.X.ToArray());
    }

    [Fact]
    public void APushMovesAFreeBodyAndNotAnAnchoredOne()
    {
        using var w = World(2);
        int a = w.AddBody(new BoxShape(0.3f, 0.3f, 0.2f), M("oak"), new Vector3(0, 1, 0), Quaternion.Identity, Vector3.Zero);
        float mass = w.GetBodyStats(a).Mass;
        Assert.True(w.PushBodies(new[] { a }, new Vector3(mass * 2, 0, 0)));
        Assert.InRange(w.GetBodyStats(a).MeanVelocity.X, 1.99f, 2.01f);
        w.SetAnchored(a, true);
        Assert.False(w.PushBodies(new[] { a }, new Vector3(mass, 0, 0)));
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void ACutSeparatesPiecesAndRemovesNothing(int dim)
    {
        using var w = World(dim);
        w.AddBody(new BoxShape(0.3f, 0.2f, 0.2f), M("gel"), new Vector3(0, 1, 0), Quaternion.Identity, Vector3.Zero);
        int count = w.Count;
        var all = new int[count];
        var piece = new int[count];
        for (int i = 0; i < count; i++) { all[i] = i; piece[i] = w.X[i] > 0 ? 1 : 0; }
        Assert.True(w.Cut(all, piece) > 0);
        var partners = new int[64];
        for (int i = 0; i < count; i++)
        {
            int n = w.BondPartners(i, partners);
            for (int k = 0; k < n; k++) Assert.Equal(piece[i], piece[partners[k]]);
        }
        Assert.Equal(count, w.Count);
        Assert.Equal(0, w.Cut(all, piece));
        Run(w, 0.02f);
    }
}
