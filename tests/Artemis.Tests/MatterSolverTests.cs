using Artemis.Matter;
using Quaternion = System.Numerics.Quaternion;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Tests;

public class MatterSolverTests
{
    private static MatterWorld World(int dim, float h, float c, bool gravity = false, int capacity = 20000, bool ground = true) =>
        new(new MatterWorldSettings
        {
            Dimensions = dim, Spacing = h, SoundSpeedLimit = c, Capacity = capacity, AirDensity = 0,
            Gravity = gravity ? new Vector3(0, -9.81f, 0) : Vector3.Zero,
            BoundsMin = new Vector3(-100, ground ? 0 : -100, -100), BoundsMax = new Vector3(100, 100, 100),
            SolidBounds = ground ? MatterBounds.MinY : MatterBounds.None,
        });

    private static MatterMaterial M(string id) => MatterMaterials.ById(id);

    private static void Run(MatterWorld w, float seconds)
    {
        float target = w.Time + seconds;
        for (int i = 0; i < 100000 && w.Time < target - seconds * 1e-4f; i++)
            w.Advance(target - w.Time, 2000);
    }

    private static void AssertFinite(MatterWorld w)
    {
        for (int i = 0; i < w.Count; i++)
            Assert.True(float.IsFinite(w.X[i] + w.Y[i] + w.Z[i] + w.VX[i] + w.VY[i] + w.VZ[i] + w.Temperature[i]), $"particle {i}");
    }

    [Fact]
    public void Presets_AreNumerousAndDistinct()
    {
        Assert.True(MatterMaterials.All.Count >= 80, $"{MatterMaterials.All.Count}");
        Assert.Equal(MatterMaterials.All.Count, MatterMaterials.All.Select(m => m.Id).Distinct().Count());
        Assert.All(MatterMaterials.All, m => Assert.True(m.Density > 0 && m.Name.Length > 0 && m.NameIt.Length > 0, m.Id));
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void FreeBlock_ConservesMomentumAndDoesNotGainEnergy(int dim)
    {
        using var w = World(dim, 0.05f, 200, ground: false);
        int id = w.AddBody(new BoxShape(0.5f, 0.4f, 0.4f), M("aluminium_6061"), Vector3.Zero, Quaternion.Identity, new Vector3(3, 1, 0));
        // An internal disturbance: the two halves move apart.
        w.ApplyImpulse(new Vector3(-0.2f, 0, 0), 0.15f, new Vector3(-2f, 0, 0));
        w.ApplyImpulse(new Vector3(0.2f, 0, 0), 0.15f, new Vector3(2f, 0, 0));
        MatterVector p0 = w.TotalMomentum();
        double e0 = w.GetEnergies().Total;
        Run(w, 0.05f);
        MatterVector p1 = w.TotalMomentum();
        double e1 = w.GetEnergies().Total;
        Assert.True(Math.Abs(p1.X - p0.X) < 1e-3 * Math.Abs(p0.X), $"{p0} -> {p1}");
        Assert.True(Math.Abs(p1.Y - p0.Y) < 1e-3 * Math.Abs(p0.X), $"{p0} -> {p1}");
        Assert.True(e1 < e0 * 1.03 && e1 > e0 * 0.6, $"energy {e0} -> {e1}");
        Assert.Equal(1, w.CountFragments(id));
        Assert.Equal(0f, w.GetBodyStats(id).Damage);
        AssertFinite(w);
    }

    [Fact]
    public void Wall_StaysIntactUnderGravityAndFallsAsleep()
    {
        using var w = World(2, 0.1f, 200, gravity: true);
        int id = w.AddBody(new BoxShape(2f, 1.5f), M("brick"), new Vector3(0, 0.75f, 0), Quaternion.Identity, Vector3.Zero);
        Run(w, 5f);
        MatterBodyStats s = w.GetBodyStats(id);
        Assert.Equal(0f, s.Damage);
        Assert.True(s.Max.Y > 1.35f, $"height {s.Max.Y}");
        Assert.Equal(0, w.AwakeCount);
        float time = w.Time;
        Assert.Equal(1f, w.Advance(1f, 1));
        Assert.Equal(time + 1f, w.Time, 3);
    }

    [Fact]
    public void Stack_FarFromTheOrigin_FallsAsleep()
    {
        using var w = World(2, 0.05f, 200, gravity: true);
        w.Settings.BoundsMax = new Vector3(2000, 100, 100);
        for (int level = 0; level < 6; level++)
            w.AddBody(new BoxShape(0.3f, 0.3f), M(level % 2 == 0 ? "rubber" : "uhmwpe"), new Vector3(400, 0.18f + level * 0.32f, 0), Quaternion.Identity, Vector3.Zero);
        Run(w, 4f);
        Assert.Equal(0, w.AwakeCount);
    }

    [Fact]
    public void HeavyDrop_SnapsAWoodenBeam_AndOnlyBendsASteelOne()
    {
        int Pieces(string material)
        {
            using var w = World(2, 0.04f, 300, gravity: true);
            foreach (float x in new[] { -1.4f, 1.4f })
                w.AddBody(new BoxShape(0.3f, 0.8f), M("concrete"), new Vector3(x, 0.4f, 0), Quaternion.Identity, Vector3.Zero, true);
            int beam = w.AddBody(new BoxShape(3.2f, 0.16f), M(material), new Vector3(0, 0.89f, 0), Quaternion.Identity, Vector3.Zero);
            w.AddBody(new BoxShape(0.9f, 0.9f), M("tungsten"), new Vector3(0, 3.25f, 0), Quaternion.Identity, Vector3.Zero);
            Run(w, 1f);
            var x_ = w.X.ToArray();
            var body = w.Body.ToArray();
            Assert.All(Enumerable.Range(0, w.Count).Where(i => body[i] == beam), i => Assert.True(float.IsFinite(x_[i])));
            return w.CountFragments(beam);
        }
        Assert.True(Pieces("pine") >= 2);
        Assert.Equal(1, Pieces("steel_mild"));
    }

    [Fact]
    public void GlassPlate_ShattersWhereSteelDentsInOnePiece()
    {
        (int fragments, float bulge) Strike(string plate)
        {
            using var w = World(2, 0.002f, 3000, ground: false);
            int id = w.AddBody(new BoxShape(0.008f, 0.12f), M(plate), Vector3.Zero, Quaternion.Identity, Vector3.Zero);
            w.SetAnchored(new Vector3(0, 0.06f, 0), 0.008f, true);
            w.SetAnchored(new Vector3(0, -0.06f, 0), 0.008f, true);
            w.AddBody(new SphereShape(0.012f), M("steel_tool"), new Vector3(-0.02f, 0, 0), Quaternion.Identity, new Vector3(120, 0, 0));
            Run(w, 6e-4f);
            AssertFinite(w);
            return (w.CountFragments(id), w.GetBodyStats(id).Max.X);
        }
        var glass = Strike("glass");
        var steel = Strike("steel_mild");
        Assert.True(glass.fragments >= 8, $"glass {glass}");
        Assert.True(steel.fragments <= 3, $"steel {steel}");
        Assert.True(steel.bulge > 0.0055f, $"steel should be permanently dented: {steel}");
    }

    [Fact]
    public void RubberBall_Bounces()
    {
        float Rebound(string material)
        {
            using var w = World(2, 0.02f, 150, gravity: true);
            int id = w.AddBody(new SphereShape(0.1f), M(material), new Vector3(0, 0.6f, 0), Quaternion.Identity, Vector3.Zero);
            float highest = 0;
            bool hit = false;
            for (int step = 0; step < 120; step++)
            {
                Run(w, 0.01f);
                var s = w.GetBodyStats(id);
                if (s.MeanVelocity.Y > 0) hit = true;
                if (hit) highest = Math.Max(highest, s.CenterOfMass.Y);
            }
            return highest;
        }
        float rubber = Rebound("rubber"), clay = Rebound("clay_fired");
        Assert.InRange(rubber, 0.25f, 0.62f);
        Assert.True(rubber > clay, $"rubber {rubber}, clay {clay}");
    }

    [Fact]
    public void SandPiles_WaterSpreads()
    {
        (float height, float width) Pour(string id)
        {
            using var w = World(2, 0.02f, 40, gravity: true);
            var points = new List<Vector3>();
            for (int i = 0; i < 16; i++)
                for (int j = 0; j < 30; j++)
                    points.Add(new Vector3((i - 8) * 0.021f + (j % 2) * 0.005f, 0.02f + j * 0.021f, 0));
            int body = w.AddLoose(points.ToArray(), M(id), Vector3.Zero);
            Run(w, 3f);
            AssertFinite(w);
            var s = w.GetBodyStats(body);
            return (s.CenterOfMass.Y, s.Max.X - s.Min.X);
        }
        var sand = Pour("sand");
        var water = Pour("water");
        Assert.True(water.width > 1.5f * sand.width, $"sand {sand}, water {water}");
        Assert.True(water.height < 0.6f * sand.height, $"sand {sand}, water {water}");
    }

    [Fact]
    public void Buoyancy_IronSinksBalsaFloats()
    {
        float Settle(string material)
        {
            using var w = World(2, 0.02f, 40, gravity: true);
            w.Settings.BoundsMin = new Vector3(-0.3f, 0, -1);
            w.Settings.BoundsMax = new Vector3(0.3f, 10, 1);
            w.Settings.SolidBounds = MatterBounds.MinY | MatterBounds.MinX | MatterBounds.MaxX;
            var water = Enumerable.Range(0, 420).Select(k => new Vector3((k % 28 - 13.5f) * 0.021f + (k % 5) * 0.0005f, 0.012f + (k / 28) * 0.019f, 0)).ToArray();
            w.AddLoose(water, M("water"), Vector3.Zero);
            Run(w, 1f);
            int body = w.AddBody(new BoxShape(0.1f, 0.1f), M(material), new Vector3(0, 0.45f, 0), Quaternion.Identity, Vector3.Zero);
            Assert.True(body >= 0);
            Run(w, 3f);
            AssertFinite(w);
            return w.GetBodyStats(body).CenterOfMass.Y;
        }
        float iron = Settle("iron"), balsa = Settle("balsa");
        Assert.True(balsa > iron + 0.1f, $"iron {iron}, balsa {balsa}");
    }

    [Fact]
    public void Liquids_DenserLayerOnTopOverturns()
    {
        using var w = World(2, 0.02f, 40, gravity: true);
        w.Settings.BoundsMin = new Vector3(-0.2f, 0, -1);
        w.Settings.BoundsMax = new Vector3(0.2f, 10, 1);
        w.Settings.SolidBounds = MatterBounds.MinY | MatterBounds.MinX | MatterBounds.MaxX;
        Vector3[] Layer(int firstRow) => Enumerable.Range(0, 180)
            .Select(k => new Vector3((k % 18 - 8.5f) * 0.021f, 0.012f + (firstRow + k / 18) * 0.019f, 0)).ToArray();
        int light = w.AddLoose(Layer(0), M("gasoline"), Vector3.Zero);
        int heavy = w.AddLoose(Layer(10), M("water"), Vector3.Zero);
        double mass = w.TotalMass();
        Run(w, 6f);
        float yHeavy = w.GetBodyStats(heavy).CenterOfMass.Y, yLight = w.GetBodyStats(light).CenterOfMass.Y;
        Assert.True(yHeavy < yLight - 0.04f, $"water {yHeavy}, gasoline {yLight}");
        Assert.Equal(mass, w.TotalMass(), 6);
    }

    [Fact]
    public void Heating_MeltsThenFreezesAndKeepsMass()
    {
        using var w = World(2, 0.02f, 100, gravity: true);
        int id = w.AddBody(new BoxShape(0.2f, 0.2f), M("tin"), new Vector3(0, 0.1f, 0), Quaternion.Identity, Vector3.Zero);
        double mass = w.TotalMass();
        w.Heat(new Vector3(0, 0.1f, 0), 1f, 400);
        Run(w, 0.3f);
        Assert.True(w.GetBodyStats(id).Damage > 0.99f);
        Assert.True(((MatterState)w.State[0] & MatterState.Liquid) != 0);
        w.Heat(new Vector3(0, 0.1f, 0), 2f, -500);
        Run(w, 0.1f);
        Assert.True(((MatterState)w.State[0] & MatterState.Liquid) == 0);
        Assert.True(w.GetBodyStats(id).Damage < 0.99f);
        Assert.Equal(mass, w.TotalMass(), 8);
    }

    [Fact]
    public void Burning_ConsumesMassAndLedgerBalances()
    {
        using var w = World(2, 0.02f, 100, gravity: true);
        w.Settings.ThermalRateScale = 10;
        w.AddBody(new BoxShape(0.2f, 0.1f), M("pine"), new Vector3(0, 0.05f, 0), Quaternion.Identity, Vector3.Zero);
        double initial = w.TotalMass();
        w.Heat(new Vector3(-0.1f, 0.05f, 0), 0.04f, 600);
        Run(w, 3f);
        Assert.True(w.Ledger.MassBurned > 0.5 * initial, $"burned {w.Ledger.MassBurned} of {initial}");
        Assert.Equal(w.Ledger.MassPresent, w.TotalMass(), 6);
        Assert.Contains((ushort)MatterMaterials.IndexOf(M("ash")), w.Material.ToArray());
        AssertFinite(w);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void Snapshot_RestoresBitIdentically(int dim)
    {
        using var w = World(dim, 0.05f, 150, gravity: true);
        w.AddBody(new BoxShape(0.4f, 0.4f, 0.3f), M("glass"), new Vector3(0, 0.2f, 0), Quaternion.Identity, Vector3.Zero);
        w.AddBody(new SphereShape(0.1f), M("lead"), new Vector3(-0.5f, 0.25f, 0), Quaternion.Identity, new Vector3(30, 0, 0));
        Run(w, 0.01f);
        MatterSnapshot snapshot = w.Save();
        Run(w, 0.02f);
        float[] x = w.X.ToArray(), vy = w.VY.ToArray(), t = w.Temperature.ToArray(), damage = w.Damage.ToArray();
        w.Restore(snapshot);
        Run(w, 0.02f);
        Assert.Equal(x, w.X.ToArray());
        Assert.Equal(vy, w.VY.ToArray());
        Assert.Equal(t, w.Temperature.ToArray());
        Assert.Equal(damage, w.Damage.ToArray());
    }

    [Fact]
    public void Simulation_IsIndependentOfThreadCount()
    {
        float[] Simulate(int threads)
        {
            using var w = new MatterWorld(new MatterWorldSettings { Dimensions = 2, Spacing = 0.02f, SoundSpeedLimit = 150, Threads = threads, Capacity = 60000 });
            w.AddBody(new BoxShape(3.2f, 3.2f), M("concrete"), new Vector3(0, 1.6f, 0), Quaternion.Identity, Vector3.Zero);
            w.AddBody(new SphereShape(0.1f), M("iron"), new Vector3(-1.75f, 0.5f, 0), Quaternion.Identity, new Vector3(40, 0, 0));
            Assert.True(w.AwakeCount > 24000);   // enough for more than one thread
            Run(w, 0.02f);
            return w.X.ToArray();
        }
        Assert.Equal(Simulate(1), Simulate(4));
    }

    [Fact]
    public void AbsurdInput_ProducesNoNaN()
    {
        using var w = World(3, 0.05f, 20, gravity: true);
        w.AddBody(new BoxShape(0.4f, 0.4f, 0.4f), M("granite"), new Vector3(0, 0.2f, 0), Quaternion.Identity, Vector3.Zero);
        w.AddBody(new SphereShape(0.1f), M("tungsten"), new Vector3(-0.6f, 0.2f, 0), Quaternion.Identity, new Vector3(10000, 0, 0));
        w.ApplyImpulse(new Vector3(0, 0.2f, 0), 0.1f, new Vector3(float.NaN, 0, 0));
        for (int i = 0; i < 40; i++) w.Advance(0.001f, 100);
        AssertFinite(w);
        Assert.Equal(w.Ledger.MassPresent, w.TotalMass(), 6);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void SpawnOverlapIsRejected_AndBondsStayPaired(int dim)
    {
        using var w = World(dim, 0.05f, 150, gravity: true);
        int block = w.AddBody(new BoxShape(0.4f, 0.4f, 0.4f), M("brick"), new Vector3(0, 0.2f, 0), Quaternion.Identity, Vector3.Zero);
        Assert.Equal(-1, w.AddBody(new BoxShape(0.2f, 0.2f, 0.2f), M("brick"), new Vector3(0, 0.3f, 0), Quaternion.Identity, Vector3.Zero));
        Assert.True(w.Overlaps(new SphereShape(0.1f), new Vector3(0, 0.2f, 0), Quaternion.Identity));
        w.AddBody(new SphereShape(0.1f), M("iron"), new Vector3(-0.5f, 0.2f, 0), Quaternion.Identity, new Vector3(40, 0, 0));
        Run(w, 0.05f);
        int ends = 0;
        for (int i = 0; i < w.Count; i++)
            if ((w.State[i] & (byte)MatterState.Alive) != 0) ends += w.Probe(i).Bonds;
        Assert.Equal(0, ends % 2);
        Assert.True(w.GetBodyStats(block).Damage > 0);
        Assert.True(double.IsFinite(w.GetEnergies().Total));
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void Joints_PinHoldsAndRopeCarriesAWeight(int dim)
    {
        using var w = World(dim, 0.05f, 150, gravity: true);
        // A bar pinned to the world at one end swings like a pendulum.
        int bar = w.AddBody(new BoxShape(0.6f, 0.1f, 0.1f), M("oak"), new Vector3(0.3f, 2f, 0), Quaternion.Identity, Vector3.Zero);
        w.AddPin(-1, bar, new Vector3(0, 2f, 0));
        int rope = w.AddRope(new Vector3(2, 2, 0), new Vector3(2, 1.5f, 0), M("nylon"));
        int weight = w.AddBody(new SphereShape(0.1f), M("iron"), new Vector3(2, 1.36f, 0), Quaternion.Identity, Vector3.Zero);
        w.AddPin(-1, rope, new Vector3(2, 2, 0));
        w.AddPin(rope, weight, new Vector3(2, 1.47f, 0));
        for (int k = 0; k < 8; k++) Run(w, 0.05f);
        var s = w.GetBodyStats(bar);
        Assert.True(s.CenterOfMass.Y < 1.93f && s.CenterOfMass.Y > 1.55f, $"bar {s.CenterOfMass}");
        Assert.False(w.Joints[0].Broken);
        Assert.True(Vector3.Distance(w.Joints[0].PointB, new Vector3(0, 2, 0)) < 0.08f, $"pin end {w.Joints[0].PointB}, load {w.Joints[0].Load}");
        var hung = w.GetBodyStats(weight);
        Assert.InRange(hung.CenterOfMass.Y, 1.0f, 1.45f);
        AssertFinite(w);
    }

    // Long fibres along its faces make a slender wooden member stiffer than the same oak without them.
    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void SlenderWood_HangsStraighterThanItsLattice(int dim)
    {
        float Droop(string material)
        {
            using var w = World(dim, 0.05f, 150, gravity: true);
            foreach (float x in new[] { -0.7f, 0.7f })
                w.AddBody(new BoxShape(0.2f, 0.2f, 0.3f), M("steel_mild"), new Vector3(x, 1, 0), Quaternion.Identity, Vector3.Zero, anchored: true);
            int arm = w.AddBody(new BoxShape(1.7f, 0.1f, 0.1f), M(material), new Vector3(0, 1.17f, 0), Quaternion.Identity, Vector3.Zero);
            int[] Near(float at) => Enumerable.Range(0, w.Count).Where(i => w.Body[i] == arm && MathF.Abs(MathF.Abs(w.X[i]) - at) < 0.06f).ToArray();
            int[] ends = Near(0.7f), middle = Near(0);
            float Height(int[] picked) => picked.Average(i => w.Y[i]);
            float level = Height(middle) - Height(ends);
            Run(w, 1.5f);
            Assert.Equal(0, w.GetBodyStats(arm).Damage);
            // The fibres are not neighbours: they neither count as such nor hide a particle from contacts.
            Assert.All(Enumerable.Range(0, w.Count), i => Assert.True(w.Probe(i).Bonds <= (dim == 2 ? 8 : 14)));
            return level + Height(ends) - Height(middle);
        }

        float bare = Droop("timber_fitted"), wood = Droop("oak");
        Assert.True(wood > 0 && wood < 0.5f * bare, $"{wood} against {bare}");
    }

    [Fact]
    public void Motor_SpinsAWheel()
    {
        using var w = World(2, 0.05f, 150, ground: false);
        int wheel = w.AddBody(new SphereShape(0.25f), M("steel_mild"), Vector3.Zero, Quaternion.Identity, Vector3.Zero);
        w.AddPin(-1, wheel, Vector3.Zero);
        w.AddMotor(-1, wheel, Vector3.Zero, Vector3.UnitZ, 10f, 500f);
        Run(w, 0.5f);
        float l = 0, i2 = 0;
        for (int i = 0; i < w.Count; i++)
        {
            l += w.X[i] * w.VY[i] - w.Y[i] * w.VX[i];
            i2 += w.X[i] * w.X[i] + w.Y[i] * w.Y[i];
        }
        Assert.InRange(l / i2, 7f, 11f);
        Assert.Equal(0f, w.GetBodyStats(wheel).Damage);
    }

    [Fact]
    public void SteadySteps_DoNotAllocate()
    {
        using var w = World(2, 0.02f, 150, gravity: true);
        w.Settings.AllowSleeping = false;
        w.AddBody(new BoxShape(1f, 0.8f), M("steel_mild"), new Vector3(0, 0.4f, 0), Quaternion.Identity, Vector3.Zero);
        for (int i = 0; i < 300; i++) w.Advance(1f, 1);
        long before = GC.GetAllocatedBytesForCurrentThread();
        for (int i = 0; i < 200; i++) w.Advance(1f, 1);
        long allocated = GC.GetAllocatedBytesForCurrentThread() - before;
        Assert.True(allocated < 1024, $"{allocated} bytes");
    }

    /// <summary>
    /// Jelly squeezed between two bones keeps its particles apart, also where every bond is
    /// still whole, and does not burst when one breaks.
    /// </summary>
    [Fact]
    public void JellySqueezedBetweenBonesDoesNotPassIntoItself()
    {
        const float h = 0.02f, speed = 3, dt = 0.0005f;
        using var w = World(2, h, 300, ground: false);
        w.AddBody(new BoxShape(0.4f, 0.4f, 0.1f), p => MathF.Abs(p.X) < 0.05f && MathF.Abs(p.Y) is > 0.03f and < 0.16f ? M("bone") : M("gel"),
            default, Quaternion.Identity, default);
        float nearest = float.MaxValue, fastest = 0;
        for (int step = 0; step < 400; step++)
        {
            if (step * dt * speed < 0.09f)
                foreach (int k in new[] { -1, 1 })
                {
                    var middle = new Vector3(0, k * (0.095f - step * dt * speed), 0);
                    w.PullTowards(middle, 0.05f, middle - new Vector3(0, k * speed / 60, 0), 60);
                }
            w.Advance(dt, 1000);
            for (int i = 0; i < w.Count; i++) fastest = MathF.Max(fastest, MathF.Sqrt(w.VX[i] * w.VX[i] + w.VY[i] * w.VY[i]));
            if (step % 20 != 0) continue;
            for (int i = 0; i < w.Count; i++)
                for (int j = i + 1; j < w.Count; j++)
                    if (!w.AreBonded(i, j)) nearest = MathF.Min(nearest, new Vector3(w.X[i] - w.X[j], w.Y[i] - w.Y[j], 0).Length());
        }
        Assert.True(nearest > 0.3f * h && fastest < 10, $"{nearest / h:0.00} spacings apart, fastest {fastest:0} m/s");
    }
}
