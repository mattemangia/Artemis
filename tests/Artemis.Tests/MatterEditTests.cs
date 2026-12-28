using System.Reflection;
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
    public void AnchoringAnAreaFindsTheSameParticlesAsACompleteSearch()
    {
        var w = new MatterWorld(new MatterWorldSettings { Dimensions = 3, Spacing = 0.05f, Capacity = 40000 });
        int body = w.AddBody(new BoxShape(1, 1, 1), MatterMaterials.ById("rubber"), new Vector3(0, 3, 0), Quaternion.Identity, new Vector3(3, 0, 0));
        Assert.True(body >= 0);
        for (int step = 0; step < 6; step++)
        {
            w.Advance(0.01f, 100000);
            var c = w.GetBodyStats(body).CenterOfMass + new Vector3(0.1f * step, 0.07f, -0.05f);
            foreach (float r in new[] { 0.01f, 0.06f, 0.2f, 0.6f })
            {
                w.SetAnchored(c, r, true);
                for (int i = 0; i < w.Count; i++)
                {
                    float d = Vector3.Distance(new Vector3(w.X[i], w.Y[i], w.Z[i]), c);
                    if (Math.Abs(d - r) < 1e-4f) continue;
                    Assert.Equal(d < r, (w.State[i] & (byte)MatterState.Fixed) != 0);
                }
                w.SetAnchored(c, r, false);
            }
            w.SetVelocity(body, new Vector3(3, 0, 0));
        }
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

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void HeldMatterNeitherFallsNorDetonatesUntilLetGo(int dim)
    {
        using var w = World(dim, gravity: true);
        int held = Box(w, "tnt", new Vector3(0, 1.5f, 0)), charge = Box(w, "tnt", new Vector3(0.6f, 1.5f, 0));
        var at = w.GetBodyStats(held).CenterOfMass;
        w.SetHeld(held, true);
        Assert.True(w.IsHeld(held));
        Assert.False(w.IsHeld(charge));
        w.Detonate(charge);
        w.Detonate(held);
        Run(w, 0.02f);
        Assert.True(Gas(w, charge) > 0);
        Assert.Equal(0, Gas(w, held));
        Assert.True(Vector3.Distance(at, w.GetBodyStats(held).CenterOfMass) < 1e-4f);
        w.SetHeld(held, false);
        Assert.False(w.IsHeld(held));
        Run(w, 0.1f);
        Assert.True(w.GetBodyStats(held).Count == 0 || w.GetBodyStats(held).CenterOfMass.Y < at.Y - 0.02f || Gas(w, held) > 0);
        w.Detonate(held);
        Run(w, 0.002f);
        Assert.True(Gas(w, held) > 0);
    }

    [Fact]
    public void LetGo_AnchoredMatterStaysAnchoredAndTheRestIsFree()
    {
        using var w = World(gravity: true);
        int beam = Box(w, "steel_mild", new Vector3(0, 2, 0)), free = Box(w, "steel_mild", new Vector3(2, 2, 0)), later = Box(w, "steel_mild", new Vector3(4, 2, 0));
        w.SetAnchored(beam, true);
        foreach (int b in new[] { beam, free, later }) w.SetHeld(b, true);
        // Anchored while it is held: nothing moves, and it stays put afterwards.
        w.SetAnchored(later, true);
        var stream = new MemoryStream();
        w.WriteState(stream);
        using var read = World(gravity: true);
        read.ReadState(new MemoryStream(stream.ToArray()));
        foreach (var world in new[] { w, read })
        {
            Run(world, 0.2f);
            foreach (int b in new[] { beam, free, later })
            {
                Assert.True(world.IsHeld(b));
                Assert.Equal(2, world.GetBodyStats(b).CenterOfMass.Y, 3);
                world.SetHeld(b, false);
            }
            Run(world, 0.3f);
            Assert.Equal(2, world.GetBodyStats(beam).CenterOfMass.Y, 3);
            Assert.Equal(2, world.GetBodyStats(later).CenterOfMass.Y, 3);
            Assert.True(world.GetBodyStats(free).CenterOfMass.Y < 1.8f);
        }
    }

    private static int Gas(MatterWorld w, int body)
    {
        int n = 0;
        for (int i = 0; i < w.Count; i++)
            if (w.Body[i] == body && (w.State[i] & (byte)MatterState.Gas) != 0) n++;
        return n;
    }
}

public class MatterTransformAndGlassTests
{
    private static MatterWorld World(int dim, float h = 0.04f, float c = 200) => new(new MatterWorldSettings
    {
        Dimensions = dim, Spacing = h, SoundSpeedLimit = c, Capacity = 30000, AirDensity = 0,
    });

    private static MatterMaterial M(string id) => MatterMaterials.ById(id);

    private static void Run(MatterWorld w, float seconds)
    {
        float target = w.Time + seconds;
        while (w.Time < target - seconds * 1e-3f) w.Advance(target - w.Time, 4000);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void TransformBody_KeepsStrainAndDamage(int dim)
    {
        using var w = World(dim);
        w.Settings.Gravity = Vector3.Zero;
        int bar = w.AddBody(new BoxShape(0.8f, 0.16f, 0.16f), M("copper"), new Vector3(0, 1, 0), Quaternion.Identity, Vector3.Zero);
        w.ApplyImpulse(new Vector3(0.4f, 1, 0), 0.15f, new Vector3(0, -1, 0) * (dim == 2 ? 30 : 100));
        Run(w, 0.02f);
        double elastic = w.GetEnergies().Elastic;
        float damage = w.Damage.ToArray().Sum();
        MatterVector momentum = w.TotalMomentum();
        Assert.True(elastic > 0);

        var turn = Quaternion.CreateFromAxisAngle(Vector3.UnitZ, 1.3f);
        Vector3 before = w.GetBodyStats(bar).CenterOfMass;
        var pivot = new Vector3(0.5f, 1, 0);
        var shift = new Vector3(2, 3, 0);
        w.TransformBody(bar, turn, pivot, shift);

        Assert.Equal(elastic, w.GetEnergies().Elastic, elastic * 1e-3);
        Assert.Equal(damage, w.Damage.ToArray().Sum(), 4);
        Vector3 expected = Vector3.Transform(before - pivot, turn) + pivot + shift;
        Assert.True(Vector3.Distance(expected, w.GetBodyStats(bar).CenterOfMass) < 1e-3f);
        Vector3 rotated = Vector3.Transform(new Vector3((float)momentum.X, (float)momentum.Y, (float)momentum.Z), turn);
        Assert.Equal(rotated.X, w.TotalMomentum().X, 2);
        Assert.Equal(rotated.Y, w.TotalMomentum().Y, 2);
        Run(w, 0.02f);
        Assert.Equal(1, w.CountFragments(bar));
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void TransformBody_PinToTheWorldMovesWithTheBody(int dim)
    {
        using var w = World(dim);
        int bar = w.AddBody(new BoxShape(0.6f, 0.12f, 0.12f), M("steel_mild"), new Vector3(0, 2, 0), Quaternion.Identity, Vector3.Zero);
        int pin = w.AddPin(-1, bar, new Vector3(-0.26f, 2, 0));
        Run(w, 0.1f);
        var turn = Quaternion.CreateFromAxisAngle(Vector3.UnitZ, -1.5708f);
        w.TransformBody(bar, turn, new Vector3(0, 2, 0), new Vector3(3, 0, 0));
        MatterJoint joint = w.Joints.Single(j => j.Id == pin);
        Assert.True(Vector3.Distance(joint.PointA, joint.PointB) < 0.03f);
        Vector3 anchor = joint.PointA;
        Run(w, 0.4f);
        Assert.False(joint.Broken);
        Assert.True(Vector3.Distance(anchor, joint.PointB) < 0.05f, $"{anchor} {joint.PointB}");
        Assert.InRange(Vector3.Distance(anchor, w.GetBodyStats(bar).CenterOfMass), 0.2f, 0.32f);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void Glass_StruckByAStone_ShattersAndConservesMass(int dim)
    {
        using var w = World(dim, 0.01f, 300);
        float tall = dim == 2 ? 0.6f : 0.4f;
        int pane = w.AddBody(new BoxShape(0.02f, tall, 0.3f), M("glass"), new Vector3(0, 0.6f, 0), Quaternion.Identity, Vector3.Zero);
        foreach (float y in new[] { 0.6f - tall / 2 - 0.02f, 0.6f + tall / 2 + 0.02f })
        {
            int frame = w.AddBody(new BoxShape(0.04f, 0.04f, 0.3f), M("steel_mild"), new Vector3(0, y, 0), Quaternion.Identity, Vector3.Zero, true);
            w.Weld(frame, pane);
        }
        w.AddBody(new SphereShape(0.05f), M("granite"), new Vector3(-0.1f, 0.6f, 0), Quaternion.Identity, new Vector3(20, 0, 0));
        double mass = w.TotalMass();
        Assert.Equal(1, w.CountFragments(pane));
        Run(w, 0.08f);
        Assert.True(w.CountFragments(pane) >= (dim == 2 ? 12 : 30), $"{w.CountFragments(pane)}");
        Assert.Equal(mass, w.TotalMass(), 6);
    }

    [Fact]
    public void ParticlePressedHardIntoTheFloor_RestsInsteadOfHopping()
    {
        // Gravity so strong that one substep of it alone exceeds the bounce speed.
        using var w = World(2);
        w.Settings.Gravity = new Vector3(0, -20000, 0);
        w.AddLoose(new[] { new Vector3(0, 0.02f, 0) }, M("rubber"), Vector3.Zero);
        for (int i = 0; i < 50; i++)
        {
            w.Advance(1f, 1);
            Assert.Equal(0f, w.VY[0]);
        }
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void Simd_MatchesTheScalarSolverInACompositeBody(int dim)
    {
        float[] Positions(bool simd)
        {
            using var w = World(dim);
            w.Settings.UseSimd = simd;
            w.AddBody(new BoxShape(0.5f, 0.3f, 0.3f), p => M((int)MathF.Floor(p.X / 0.08f) % 2 == 0 ? "steel_mild" : "oak"),
                new Vector3(0, 0.3f, 0), Quaternion.Identity, new Vector3(0, -3, 0));
            Run(w, 0.02f);
            return w.X.ToArray().Concat(w.Y.ToArray()).ToArray();
        }
        float[] a = Positions(true), b = Positions(false);
        for (int i = 0; i < a.Length; i++) Assert.InRange(a[i] - b[i], -2e-4f, 2e-4f);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void Simd_MatchesTheScalarSolver(int dim)
    {
        float[] Positions(bool simd)
        {
            using var w = World(dim);
            w.Settings.UseSimd = simd;
            w.AddBody(new BoxShape(0.5f, 0.3f, 0.3f), M("steel_mild"), new Vector3(0, 0.3f, 0), Quaternion.Identity, new Vector3(0, -3, 0));
            Run(w, 0.02f);
            return w.X.ToArray().Concat(w.Y.ToArray()).ToArray();
        }
        float[] a = Positions(true), b = Positions(false);
        for (int i = 0; i < a.Length; i++) Assert.InRange(a[i] - b[i], -2e-4f, 2e-4f);
    }
}

public class MatterStructureTests
{
    // Two free bodies joined by a torsion spring: their flight is not a turn about the hinge, so the spring's
    // damping must not take any of it.
    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void TorsionSpringBetweenFreeBodies_DoesNotBrakeThem(int dim)
    {
        using var w = new MatterWorld(new MatterWorldSettings
        {
            Dimensions = dim, Spacing = 0.04f, SoundSpeedLimit = 150, Capacity = 8000, Gravity = Vector3.Zero, AirDensity = 0,
        });
        MatterMaterial oak = MatterMaterials.ById("oak");
        var flight = new Vector3(10, 0, 0);
        // The hinge stands well off the line of flight through the centres.
        int a = w.AddBody(new BoxShape(0.12f, 0.4f, 0.12f), oak, new Vector3(0, 1.0f, 0), Quaternion.Identity, flight);
        int b = w.AddBody(new BoxShape(0.12f, 0.4f, 0.12f), oak, new Vector3(0, 1.48f, 0), Quaternion.Identity, flight);
        w.AddPin(a, b, new Vector3(0, 1.24f, 0));
        w.AddTorsionSpring(a, b, new Vector3(0, 1.24f, 0), Vector3.UnitZ, 40f, 5f, 0f);
        while (w.Time < 0.05f - 1e-4f) w.Advance(0.05f - w.Time, 4000);
        foreach (int body in new[] { a, b })
            Assert.InRange(w.GetBodyStats(body).MeanVelocity.X, 9.95f, 10.05f);
    }

    [Fact]
    public void LoadedTorsionSpring_LetsItsBodySleep()
    {
        using var w = new MatterWorld(new MatterWorldSettings { Dimensions = 2, Spacing = 0.04f, SoundSpeedLimit = 150, Capacity = 4000 });
        int post = w.AddBody(new BoxShape(0.2f, 1f), MatterMaterials.ById("steel_mild"), new Vector3(0, 0.52f, 0), Quaternion.Identity, Vector3.Zero, anchored: true);
        int arm = w.AddBody(new BoxShape(0.5f, 0.08f), MatterMaterials.ById("oak"), new Vector3(0.36f, 0.9f, 0), Quaternion.Identity, Vector3.Zero);
        w.AddPin(post, arm, new Vector3(0.13f, 0.9f, 0));
        w.AddTorsionSpring(post, arm, new Vector3(0.13f, 0.9f, 0), Vector3.UnitZ, 60f, 5f, 0f);
        while (w.Time < 0.3f - 1e-3f) w.Advance(0.3f - w.Time, 4000);
        MatterSnapshot snapshot = w.Save();
        float[] Later()
        {
            for (int i = 0; i < 400; i++) w.Advance(1f, 1);
            return w.Y.ToArray();
        }
        float[] first = Later();
        w.Restore(snapshot);
        Assert.Equal(first, Later());
        while (w.Time < 6f - 1e-3f) w.Advance(6f - w.Time, 4000);
        MatterJoint spring = w.Joints[1];
        Assert.True(Math.Abs(spring.Angle) > 0.01f, $"not loaded: {spring.Angle}");
        Assert.Equal(0, w.AwakeCount);
    }

    [Fact]
    public void SuggestedSoundSpeed_HoldsAHouseUp()
    {
        const float height = 2.9f, thinnest = 0.12f, span = 1.8f;
        float c = MatterWorldSettings.SuggestSoundSpeedLimit(height, thinnest, span);
        Assert.InRange(c, 700f, 1100f);
        using var w = new MatterWorld(new MatterWorldSettings { Dimensions = 2, Spacing = 0.04f, SoundSpeedLimit = c, Capacity = 10000 });
        int Box(string m, float x, float y, float width, float tall) =>
            w.AddBody(new BoxShape(width, tall), MatterMaterials.ById(m), new Vector3(x, y, 0), Quaternion.Identity, Vector3.Zero);
        var posts = new List<int>();
        for (int floor = 0; floor < 3; floor++)
        {
            float y0 = floor * 0.93f + 0.005f;
            posts.Add(Box("brick", -0.9f, y0 + 0.4f, 0.2f, 0.8f));
            posts.Add(Box("brick", 0.9f, y0 + 0.4f, 0.2f, 0.8f));
            Box("pine", 0, y0 + 0.865f, 2.2f, 0.12f);
        }
        int roof = Box("concrete", 0, 2.92f, 1.2f, 0.25f);
        float start = w.GetBodyStats(roof).CenterOfMass.Y;
        while (w.Time < 0.6f - 1e-4f) w.Advance(0.6f - w.Time, 4000);
        Assert.InRange(w.GetBodyStats(roof).CenterOfMass.Y, start - 0.12f, start + 0.01f);
        Assert.True(posts.Average(p => (float)w.CountFragments(p)) < 4f);
    }

    // Three dimensions, breaking bonds, a pin, a motor and a torsion spring: the result
    // may not depend on how many threads share the chunks.
    [Fact]
    public void Simulation3D_WithJointsAndFracture_IsIndependentOfThreadCount()
    {
        (float[], int) Simulate(int threads)
        {
            using var w = new MatterWorld(new MatterWorldSettings { Dimensions = 3, Spacing = 0.04f, SoundSpeedLimit = 150, Threads = threads, Capacity = 40000 });
            MatterMaterial steel = MatterMaterials.ById("steel_mild");
            w.AddBody(new BoxShape(1f, 1f, 0.2f), MatterMaterials.ById("brick"), new Vector3(0, 0.52f, 0), Quaternion.Identity, Vector3.Zero);
            int wheel = w.AddBody(new BoxShape(0.4f, 0.4f, 0.12f), steel, new Vector3(1.2f, 1f, 0), Quaternion.Identity, Vector3.Zero);
            int arm = w.AddBody(new BoxShape(0.6f, 0.12f, 0.12f), MatterMaterials.ById("oak"), new Vector3(-1.2f, 1f, 0), Quaternion.Identity, Vector3.Zero);
            w.AddMotor(-1, wheel, new Vector3(1.2f, 1f, 0), Vector3.UnitZ, 8f, 2000f);
            w.AddPin(-1, arm, new Vector3(-1.45f, 1f, 0));
            w.AddTorsionSpring(-1, arm, new Vector3(-1.45f, 1f, 0), Vector3.UnitZ, 200f, 20f, -1f);
            w.AddBody(new SphereShape(0.12f), MatterMaterials.ById("iron"), new Vector3(0, 0.5f, -0.45f), Quaternion.Identity, new Vector3(0, 0, 45));
            Assert.True(w.AwakeCount > 4000);   // enough for more than one thread
            int Ends() => Enumerable.Range(0, w.Count).Sum(i => w.Probe(i).Bonds);
            int bonds = Ends();
            while (w.Time < 0.02f - 1e-4f) w.Advance(0.02f - w.Time, 4000);
            return (w.X.ToArray().Concat(w.Y.ToArray()).Concat(w.Z.ToArray()).ToArray(), (bonds - Ends()) / 2);
        }
        (float[] one, int brokenOne) = Simulate(1);
        (float[] four, int brokenFour) = Simulate(4);
        Assert.True(brokenOne > 100, $"only {brokenOne} bonds broke");
        Assert.Equal(brokenOne, brokenFour);
        Assert.Equal(one, four);
    }

    // The joints turn whole bodies from their totals; the vectorised sums must be
    // bit for bit those of the plain loop.
    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void BodyTotals_AreTheSameVectorisedOrNot(int dim)
    {
        using var w = new MatterWorld(new MatterWorldSettings { Dimensions = dim, Spacing = 0.04f, SoundSpeedLimit = 150, Capacity = 20000 });
        int body = w.AddBody(new BoxShape(0.5f, 0.3f, 0.2f), MatterMaterials.ById("oak"), new Vector3(3, 2, dim == 3 ? 1 : 0), Quaternion.Identity, new Vector3(2, -1, 0));
        w.ApplyImpulse(new Vector3(3.2f, 2.1f, dim == 3 ? 1.05f : 0), 0.1f, new Vector3(1, 3, dim == 3 ? 2 : 0));
        for (int i = 0; i < 50; i++) w.Advance(1f, 1);

        const BindingFlags hidden = BindingFlags.NonPublic | BindingFlags.Instance;
        double[] Fields(object totals) =>
            totals.GetType().GetFields().Where(f => f.FieldType == typeof(double)).Select(f => (double)f.GetValue(totals)!).ToArray();
        object Gather(bool wide)
        {
            w.Settings.UseSimd = wide;
            typeof(MatterWorld).GetField("_driven", hidden)!.SetValue(w, 0);
            object totals = typeof(MatterWorld).GetMethod("Totals", hidden)!.Invoke(w, new object[] { body })!;
            typeof(MatterWorld).GetField("_driven", hidden)!.SetValue(w, 0);
            return totals;
        }
        double[] Totals(bool wide) => Fields(Gather(wide));
        // The two-doubles-a-register version is what Arm64 uses; call it on any machine.
        double[] Narrow()
        {
            object totals = Gather(false);
            foreach (FieldInfo f in totals.GetType().GetFields())
                if (f.FieldType == typeof(double)) f.SetValue(totals, 0.0);
            typeof(MatterWorld).GetMethod("SumBody128", hidden)!.Invoke(w, new[] { totals });
            return Fields(totals);
        }

        double[] plain = Totals(false), vectorised = Totals(true);
        Assert.Contains(plain, v => v != 0);
        Assert.Equal(plain, vectorised);
        Assert.Equal(plain, Narrow());
    }
}
