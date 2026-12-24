using System.IO.Compression;
using Artemis.Matter;
using Quaternion = System.Numerics.Quaternion;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Tests;

/// <summary>Saving the whole state of a world to bytes and reading it back.</summary>
public class MatterStateTests
{
    private static MatterWorld World(int dim, int capacity = 30000) => new(new MatterWorldSettings
    {
        Dimensions = dim, Spacing = 0.05f, SoundSpeedLimit = 150, Capacity = capacity, Threads = 2,
    });

    private static MatterMaterial M(string id) => MatterMaterials.ById(id);

    private static void Run(MatterWorld w, float seconds)
    {
        float target = w.Time + seconds;
        while (w.Time < target - seconds * 1e-3f) w.Advance(target - w.Time, 2000);
    }

    // A wall with a charge beside it, sand, water, burning wood, a pinned pendulum, a motor and a rope,
    // caught while things are still flying and detonating.
    private static MatterWorld Scene(int dim)
    {
        var w = World(dim);
        float depth = 0.1f;
        w.AddBody(new BoxShape(0.3f, 0.8f, depth), M("concrete"), new Vector3(0, 0.4f, 0), Quaternion.Identity, Vector3.Zero);
        w.AddBody(new BoxShape(0.2f, 0.2f, depth), M("tnt"), new Vector3(-0.3f, 0.1f, 0), Quaternion.Identity, Vector3.Zero);
        w.AddBody(new BoxShape(0.3f, 0.2f, depth), M("sand"), new Vector3(0.6f, 0.1f, 0), Quaternion.Identity, Vector3.Zero);
        w.AddBody(new BoxShape(0.2f, 0.2f, depth), M("water"), new Vector3(1.1f, 0.3f, 0), Quaternion.Identity, Vector3.Zero);
        int wood = w.AddBody(new BoxShape(0.2f, 0.2f, depth), M("pine"), new Vector3(1.6f, 0.1f, 0), Quaternion.Identity, Vector3.Zero);
        w.SetBodyTemperature(wood, 900);
        int bob = w.AddBody(new BoxShape(0.2f, 0.2f, depth), M("steel_mild"), new Vector3(-1.2f, 1.2f, 0), Quaternion.Identity, Vector3.Zero);
        Assert.True(w.AddPin(-1, bob, new Vector3(-1.2f, 1.7f, 0)) >= 0);
        int wheel = w.AddBody(new BoxShape(0.3f, 0.1f, depth), M("oak"), new Vector3(2.3f, 1, 0), Quaternion.Identity, Vector3.Zero);
        w.AddHinge(-1, wheel, new Vector3(2.3f, 1, 0), Vector3.UnitZ, 0.05f);
        w.AddMotor(-1, wheel, new Vector3(2.3f, 1, 0), Vector3.UnitZ, 3, 50);
        w.AddRope(new Vector3(-2, 1.5f, 0), new Vector3(-1.6f, 1.5f, 0), M("steel_mild"));
        w.SetCollision(bob, wheel, false);
        Run(w, 0.05f);
        w.Detonate(new Vector3(-0.3f, 0.1f, 0), 0.05f);
        Run(w, 0.004f);
        w.RemoveInRadius(new Vector3(0, 0.75f, 0), 0.08f);
        Run(w, 0.02f);
        return w;
    }

    private static byte[] Write(MatterWorld w)
    {
        var stream = new MemoryStream();
        w.WriteState(stream);
        return stream.ToArray();
    }

    private static void Read(MatterWorld w, byte[] data) => w.ReadState(new MemoryStream(data));

    private static void AssertSame(MatterWorld a, MatterWorld b)
    {
        Assert.Equal(a.Count, b.Count);
        Assert.Equal(a.AwakeCount, b.AwakeCount);
        Assert.Equal(a.Time, b.Time);
        Assert.Equal(a.X.ToArray(), b.X.ToArray());
        Assert.Equal(a.Y.ToArray(), b.Y.ToArray());
        Assert.Equal(a.Z.ToArray(), b.Z.ToArray());
        Assert.Equal(a.VX.ToArray(), b.VX.ToArray());
        Assert.Equal(a.VY.ToArray(), b.VY.ToArray());
        Assert.Equal(a.VZ.ToArray(), b.VZ.ToArray());
        Assert.Equal(a.Temperature.ToArray(), b.Temperature.ToArray());
        Assert.Equal(a.Damage.ToArray(), b.Damage.ToArray());
        Assert.Equal(a.State.ToArray(), b.State.ToArray());
        Assert.Equal(a.Material.ToArray(), b.Material.ToArray());
        Assert.Equal(a.Body.ToArray(), b.Body.ToArray());
        Assert.Equal(a.Uid.ToArray(), b.Uid.ToArray());
        Assert.Equal(a.TotalMass(), b.TotalMass());
        Assert.Equal(a.Joints.Select(j => (j.Id, j.Broken, j.Angle, j.Load, j.PointA, j.PointB)),
            b.Joints.Select(j => (j.Id, j.Broken, j.Angle, j.Load, j.PointA, j.PointB)));
    }

    // A frame turned about the vertical by one motor carries a wheel driven by another.
    private static (MatterWorld World, int Frame, int Wheel) Turntable()
    {
        var w = new MatterWorld(new MatterWorldSettings
        {
            Dimensions = 3, Spacing = 0.05f, SoundSpeedLimit = 150, Capacity = 5000, Threads = 1, Gravity = Vector3.Zero, SolidBounds = MatterBounds.None,
            BoundsMin = new Vector3(-5), BoundsMax = new Vector3(5),
        });
        int frame = w.AddBody(new BoxShape(0.8f, 0.2f, 0.2f), M("steel_mild"), Vector3.Zero, Quaternion.Identity, Vector3.Zero);
        int wheel = w.AddBody(new BoxShape(0.3f, 0.3f, 0.1f), M("oak"), new Vector3(0.3f, 0, 0.25f), Quaternion.Identity, Vector3.Zero);
        w.AddHinge(-1, frame, Vector3.Zero, Vector3.UnitY, 0.08f);
        w.AddMotor(-1, frame, Vector3.Zero, Vector3.UnitY, 4, 5000);
        w.AddHinge(frame, wheel, new Vector3(0.3f, 0, 0.18f), Vector3.UnitZ, 0.05f);
        w.AddMotor(frame, wheel, new Vector3(0.3f, 0, 0.18f), Vector3.UnitZ, 10, 200);
        return (w, frame, wheel);
    }

    [Fact]
    public void AMotorTurnsAboutAnAxisThatItsMountCarries()
    {
        var (w, frame, wheel) = Turntable();
        using var _ = w;
        MatterJoint drive = w.Joints[^1];
        Run(w, 0.4f);
        int[] mine = Enumerable.Range(0, w.Count).Where(i => w.Body[i] == frame).ToArray();
        // The frame has turned by more than a radian; its long side tells where the axle points.
        int far = mine.MaxBy(i => w.X[i] * w.X[i] + w.Z[i] * w.Z[i]);
        Assert.True(drive.Axis.Z < 0.4f && drive.Axis.X > 0.8f, $"axis {drive.Axis}");
        Assert.True(MathF.Abs(drive.Axis.Y) < 0.1f);
        // The wheel spins about that axis.
        Vector3 centre = w.GetBodyStats(wheel).CenterOfMass, v = w.GetBodyStats(wheel).MeanVelocity, spin = Vector3.Zero;
        for (int i = 0; i < w.Count; i++)
            if (w.Body[i] == wheel)
                spin += Vector3.Cross(new Vector3(w.X[i], w.Y[i], w.Z[i]) - centre, new Vector3(w.VX[i], w.VY[i], w.VZ[i]) - v);
        Assert.True(Vector3.Dot(spin, drive.Axis) > 0.8f * spin.Length(), $"spin {spin}, axis {drive.Axis}");

        // The carried axis is part of the saved state, and a new one can be set at any time.
        using var b = new MatterWorld(w.Settings);
        Read(b, Write(w));
        Run(w, 0.05f);
        Run(b, 0.05f);
        AssertSame(w, b);
        Assert.Equal(Write(w), Write(b));
        drive.Axis = Vector3.UnitY;
        w.Advance(1, 1);
        Assert.Equal(Vector3.UnitY, drive.Axis);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void AReadWorldIsTheSameAndStepsBitForBit(int dim)
    {
        using var a = Scene(dim);
        byte[] saved = Write(a);
        using var b = World(dim);
        // Something else was there before, with more slots in use.
        b.AddBody(new BoxShape(2, 2, dim == 3 ? 0.5f : 0.1f), M("oak"), new Vector3(0, 3, 0), Quaternion.Identity, Vector3.Zero);
        Read(b, saved);
        AssertSame(a, b);
        Assert.Equal(saved, Write(b));
        Assert.Contains(a.Damage.ToArray(), d => d > 0);
        for (int step = 0; step < 3; step++)
        {
            Run(a, 0.01f);
            Run(b, 0.01f);
            AssertSame(a, b);
        }
        // Internal state too: bonds, contacts, grid order.
        Assert.Equal(Write(a), Write(b));
        // New bodies go to the same slots and behave the same.
        foreach (var w in new[] { a, b })
        {
            w.AddBody(new BoxShape(0.2f, 0.2f, 0.2f), M("oak"), new Vector3(0, 1.4f, 0), Quaternion.Identity, new Vector3(0, -3, 0));
            Run(w, 0.02f);
        }
        Assert.Equal(Write(a), Write(b));
    }

    [Fact]
    public void RestoringAnEarlierSnapshotFreesTheLaterSlotsForGood()
    {
        using var w = World(2);
        var box = new BoxShape(0.3f, 0.3f, 0.1f);
        MatterSnapshot empty = w.Save();
        Assert.True(w.AddBody(box, M("oak"), new Vector3(0, 0.5f, 0), Quaternion.Identity, Vector3.Zero) >= 0);
        w.Restore(empty);
        // The same place again: the particles must be found there.
        Assert.True(w.AddBody(box, M("oak"), new Vector3(0, 0.5f, 0), Quaternion.Identity, Vector3.Zero) >= 0);
        Assert.Equal(-1, w.AddBody(box, M("oak"), new Vector3(0, 0.5f, 0), Quaternion.Identity, Vector3.Zero));
    }

    [Fact]
    public void DamagedAndForeignDataIsRefusedAndLeavesTheWorldAlone()
    {
        using var a = Scene(2);
        byte[] saved = Write(a);
        using var b = World(2);
        b.AddBody(new BoxShape(0.4f, 0.4f, 0.1f), M("oak"), new Vector3(0, 1, 0), Quaternion.Identity, Vector3.Zero);
        byte[] before = Write(b);

        foreach (int length in new[] { 0, 3, 40, saved.Length / 4, saved.Length / 2, saved.Length - 1 })
            Assert.Throws<InvalidDataException>(() => Read(b, saved[..length]));
        using (var other = World(3)) Assert.Throws<InvalidDataException>(() => Read(other, saved));
        using (var other = World(2, 20000)) Assert.Throws<InvalidDataException>(() => Read(other, saved));
        Assert.Equal(before, Write(b));

        // Arbitrary damage is either refused or gives a world that still steps.
        var random = new Random(5);
        for (int trial = 0; trial < 300; trial++)
        {
            var broken = (byte[])saved.Clone();
            int at = random.Next(8, broken.Length - 4);
            if (trial % 2 == 0) broken[at] ^= (byte)(1 << random.Next(8));
            else BitConverter.GetBytes(random.Next(2) == 0 ? int.MaxValue : -1).CopyTo(broken, at);
            try { Read(b, broken); }
            catch (InvalidDataException) { continue; }
            b.Advance(0.002f, 4);
        }
    }

    [Fact]
    public void TheStateIsSmall()
    {
        using var w = Scene(3);
        var packed = new MemoryStream();
        using (var z = new BrotliStream(packed, CompressionLevel.Optimal, true)) w.WriteState(z);
        Assert.InRange(packed.Length / (double)w.Count, 1, 100);
    }

    /// <summary>A spring on the whole of a slender rod throws it straight and in one piece, also after a reload half way.</summary>
    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void ASpringOnAWholeBodyDoesNotStrainIt(int dim)
    {
        MatterWorld Make() => new(new MatterWorldSettings
        {
            Dimensions = dim, Spacing = 0.02f, SoundSpeedLimit = 300, Capacity = 4000, AirDensity = 0, Gravity = System.Numerics.Vector3.Zero,
            BoundsMin = new System.Numerics.Vector3(-50), BoundsMax = new System.Numerics.Vector3(50), SolidBounds = MatterBounds.None,
        });
        var world = Make();
        int rod = world.AddBody(new BoxShape(0.8f, 0.04f, 0.04f), MatterMaterials.ById("oak"), default, System.Numerics.Quaternion.Identity, default);
        var stats = world.GetBodyStats(rod);
        const float speed = 60, stretch = 0.5f;
        int spring = world.AddSpring(-1, stats.CenterOfMass + new System.Numerics.Vector3(stretch, 0, 0), rod, stats.CenterOfMass,
            stats.Mass * speed * speed / (stretch * stretch), 0, 0, wholeB: true);
        // A quarter of a swing, with a save and a reload in the middle of it.
        float quarter = MathF.PI / 2 * stretch / speed;
        for (int half = 0; half < 2; half++)
        {
            float target = quarter * (half + 1) / 2;
            while (world.Time < target - 1e-6f) world.Advance(target - (float)world.Time, 1000);
            using var stream = new MemoryStream();
            world.WriteState(stream);
            var next = Make();
            next.ReadState(new MemoryStream(stream.ToArray()));
            world.Dispose();
            world = next;
        }
        world.RemoveJoint(spring);
        var after = world.GetBodyStats(rod);
        Assert.InRange(after.MeanVelocity.X, speed * 0.97f, speed * 1.03f);
        Assert.Equal(1, world.CountFragments(rod));
        Assert.InRange(after.Max.X - after.Min.X, (stats.Max.X - stats.Min.X) * 0.995f, (stats.Max.X - stats.Min.X) * 1.005f);
        world.Dispose();
    }
}
