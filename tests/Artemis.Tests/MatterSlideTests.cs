using Artemis.Matter;
using Quaternion = System.Numerics.Quaternion;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Tests;

/// <summary>Slides: a gun in its cradle goes back when it fires and is run out again.</summary>
public class MatterSlideTests
{
    private const float Stroke = 0.25f;

    // A steel bar in a cradle, tilted, held at two points across it in 3D and one in 2D (with a torsion spring).
    private static (MatterWorld World, int Cradle, int Gun, int Slide, Vector3 Forward) Gun(int dim, float degrees, bool free = false, float hold = 6000)
    {
        const float h = 0.06f;
        var w = new MatterWorld(new MatterWorldSettings
        {
            Dimensions = dim, Spacing = h, SoundSpeedLimit = 200, Capacity = 20000, AirDensity = 0, Gravity = free ? Vector3.Zero : new Vector3(0, -9.81f, 0),
            BoundsMin = new Vector3(-20, 0, -20), BoundsMax = new Vector3(20, 20, 20),
        });
        MatterMaterial steel = MatterMaterials.ById("steel_mild");
        Quaternion turn = Quaternion.CreateFromAxisAngle(Vector3.UnitZ, degrees * MathF.PI / 180);
        Vector3 forward = Vector3.Transform(Vector3.UnitX, turn), at = new(0, 5, 0);
        float depth = dim == 3 ? 3 * h : 0;
        int cradle = w.AddBody(new BoxShape(0.4f, 0.8f, dim == 3 ? 10 * h : 0), steel, at, Quaternion.Identity, Vector3.Zero, anchored: !free);
        int gun = w.AddBody(new BoxShape(2.4f, 0.24f, depth), steel, at + new Vector3(0, 4, 0), turn, Vector3.Zero);
        w.TransformBody(gun, Quaternion.Identity, Vector3.Zero, new Vector3(0, -4, 0));
        Assert.True(cradle >= 0 && gun >= 0);
        w.SetCollision(cradle, gun, false);
        int slide = -1;
        foreach (float z in dim == 3 ? new[] { -1.5f * h, 1.5f * h } : new[] { 0f })
            slide = w.AddSlide(cradle, gun, at + new Vector3(0, 0, z), forward, Stroke, dim == 3 ? hold / 2 : hold, 2e4f, 2000, 0.6f);
        w.AddTorsionSpring(cradle, gun, at, Vector3.UnitZ, 4e6f, 4e4f, 0);
        Assert.True(slide >= 0);
        return (w, cradle, gun, slide, forward);
    }

    private static void Run(MatterWorld w, float seconds)
    {
        double end = w.Time + seconds;
        while (w.Time < end - 1e-6) w.Advance((float)Math.Min(0.005, end - w.Time), 20000);
    }

    private static MatterJoint Joint(MatterWorld w, int id) => w.Joints.First(j => j.Id == id);

    [Theory]
    [InlineData(2, 0, 0.9f)]
    [InlineData(2, 25, 0.9f)]
    [InlineData(3, 0, 0.9f)]
    [InlineData(3, -15, 0.9f)]
    [InlineData(2, 0, 9)]
    [InlineData(3, 10, 9)]
    public void ItGoesBackWithinItsStrokeAndIsRunOutAgain(int dim, float degrees, float hard)
    {
        var (w, _, gun, slide, forward) = Gun(dim, degrees);
        using var _w = w;
        Run(w, 0.4f);
        // Its weight does not move it.
        Assert.InRange(Joint(w, slide).Travel, -0.004f, 0.004f);
        Vector3 rest = w.GetBodyStats(gun).CenterOfMass;

        // As hard as what holds it takes up over its stroke, or so hard that it runs into the stop.
        w.SetVelocity(gun, forward * -MathF.Sqrt(2 * 6000 * Stroke * hard / w.GetBodyStats(gun).Mass));
        float furthest = 0, side = 0, outAt = 0;
        for (int k = 0; k < 400; k++)
        {
            Run(w, 0.005f);
            furthest = MathF.Max(furthest, Joint(w, slide).Travel);
            Vector3 moved = w.GetBodyStats(gun).CenterOfMass - rest;
            side = MathF.Max(side, (moved - forward * Vector3.Dot(moved, forward)).Length());
            if (Joint(w, slide).Travel > 0.01f) outAt = k * 0.005f;
        }
        Assert.InRange(furthest, 0.08f, Stroke + (hard > 1 ? 0.1f : 0));
        Assert.True(side < 0.03f, $"moved {side} m sideways");
        // Slowly enough to be seen, but home again.
        Assert.InRange(outAt, 0.1f, 1.6f);
        Assert.InRange(Joint(w, slide).Travel, -0.004f, 0.004f);
        Assert.False(Joint(w, slide).Broken);
    }

    [Fact]
    public void WhatCarriesItTakesTheRecoil()
    {
        var (w, cradle, gun, slide, forward) = Gun(2, 0, free: true);
        using var _w = w;
        w.SetVelocity(gun, forward * -5);
        Vector3 before = w.GetBodyStats(gun).MeanVelocity * w.GetBodyStats(gun).Mass;
        Run(w, 1.5f);
        MatterBodyStats a = w.GetBodyStats(cradle), b = w.GetBodyStats(gun);
        Vector3 after = a.MeanVelocity * a.Mass + b.MeanVelocity * b.Mass;
        Assert.InRange((after - before).Length() / before.Length(), 0, 0.01f);
        Assert.InRange(Vector3.Dot(a.MeanVelocity - b.MeanVelocity, forward), -0.05f, 0.05f);
        Assert.InRange(Joint(w, slide).Travel, -0.005f, 0.005f);
    }

    [Fact]
    public void AStateSavedInTheMiddleGoesOnAlike()
    {
        var (w, _, gun, slide, forward) = Gun(2, 10);
        using var _w = w;
        w.SetVelocity(gun, forward * -6);
        Run(w, 0.03f);
        Assert.True(Joint(w, slide).Travel > 0.02f);
        using var stream = new MemoryStream();
        w.WriteState(stream);
        stream.Position = 0;
        using var copy = new MatterWorld(w.Settings);
        copy.ReadState(stream);
        Run(w, 0.2f);
        Run(copy, 0.2f);
        Assert.Equal(w.GetBodyStats(gun).CenterOfMass, copy.GetBodyStats(gun).CenterOfMass);
        Assert.Equal(Joint(w, slide).Travel, Joint(copy, slide).Travel);
    }

    private static MatterWorld Empty(int dim) => new(new MatterWorldSettings
    {
        Dimensions = dim, Spacing = 0.06f, SoundSpeedLimit = 200, Capacity = 20000, AirDensity = 0, Gravity = Vector3.Zero,
        BoundsMin = new Vector3(-20, -20, -20), BoundsMax = new Vector3(20, 20, 20),
    });

    private static BoxShape Block(int dim, float width, float height) => new(width, height, dim == 3 ? 0.3f : 0);

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void APushGoesToTheWholeBodyAndASpinLeavesItsMomentumAlone(int dim)
    {
        using var w = Empty(dim);
        int bar = w.AddBody(Block(dim, 1.2f, 0.3f), MatterMaterials.ById("steel_mild"), Vector3.Zero, Quaternion.Identity, Vector3.Zero);
        int other = w.AddBody(Block(dim, 0.6f, 0.6f), MatterMaterials.ById("steel_mild"), new Vector3(0, 3, 0), Quaternion.Identity, Vector3.Zero);
        float mass = w.GetBodyStats(bar).Mass;
        w.Push(bar, new Vector3(3 * mass, 0, 0));
        w.Spin(bar, new Vector3(0, 0, 2));
        var now = w.GetBodyStats(bar);
        Assert.InRange(now.MeanVelocity.X, 2.99f, 3.01f);
        Assert.InRange(now.MeanVelocity.Y, -0.01f, 0.01f);
        for (int i = 0; i < w.Count; i++)
        {
            if (w.Body[i] == other) { Assert.Equal(0, w.VX[i]); Assert.Equal(0, w.VY[i]); continue; }
            Vector3 arm = new Vector3(w.X[i], w.Y[i], w.Z[i]) - now.CenterOfMass;
            Assert.InRange(w.VX[i] - (3 - 2 * arm.Y), -0.02f, 0.02f);
            Assert.InRange(w.VY[i] - 2 * arm.X, -0.02f, 0.02f);
        }
        // It keeps turning as one piece.
        Run(w, 0.3f);
        Assert.InRange(w.GetBodyStats(bar).CenterOfMass.X, 0.85f, 0.95f);
        Assert.Equal(0, w.GetBodyStats(bar).Damage);
        // Nothing to change: no body, or a change that is no number.
        w.Spin(99, Vector3.UnitZ);
        w.Spin(bar, new Vector3(0, 0, float.NaN));
        Assert.InRange(w.GetBodyStats(bar).MeanVelocity.X, 2.95f, 3.05f);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void ABodyIsMadeWholeOverTheOnesItMayPassThrough(int dim)
    {
        MatterMaterial steel = MatterMaterials.ById("steel_mild"), oak = MatterMaterials.ById("oak");
        using var w = Empty(dim);
        int whole = w.AddBody(Block(dim, 1.2f, 0.3f), oak, new Vector3(0, 5, 0), Quaternion.Identity, Vector3.Zero);
        int plate = w.AddBody(Block(dim, 0.6f, 0.6f), steel, Vector3.Zero, Quaternion.Identity, Vector3.Zero);
        int cut = w.AddBody(Block(dim, 1.2f, 0.3f), oak, Vector3.Zero, Quaternion.Identity, Vector3.Zero);
        Assert.True(cut < 0 || w.GetBodyStats(cut).Count < w.GetBodyStats(whole).Count);
        if (cut >= 0) w.RemoveBody(cut);
        w.SpawnThrough = new HashSet<int> { plate };
        int behind = w.AddBody(Block(dim, 1.2f, 0.3f), oak, Vector3.Zero, Quaternion.Identity, Vector3.Zero);
        w.SpawnThrough = null;
        w.SetCollision(plate, behind, false);
        Assert.Equal(w.GetBodyStats(whole).Count, w.GetBodyStats(behind).Count);
        // They lie in each other without a push between them.
        Run(w, 0.2f);
        Assert.InRange(w.GetBodyStats(behind).CenterOfMass.Length(), 0, 0.01f);
        Assert.InRange(w.GetBodyStats(plate).CenterOfMass.Length(), 0, 0.01f);
        Assert.Equal(0, w.GetBodyStats(behind).Damage);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void TheMotionOfABodyIsReadBack(int dim)
    {
        using var w = Empty(dim);
        Quaternion turn = Quaternion.CreateFromAxisAngle(Vector3.UnitZ, 0.6f);
        int bar = w.AddBody(Block(dim, 1.8f, 0.3f), MatterMaterials.ById("steel_mild"), new Vector3(1, 2, 0), turn, new Vector3(4, -1, 0));
        Vector3 spin = dim == 3 ? new Vector3(0.5f, -1.2f, 2) : new Vector3(0, 0, 2);
        w.Spin(bar, spin);
        Assert.True(w.TryMotion(bar, out MatterMotion m));
        Assert.InRange(Vector3.Distance(m.Centre, new Vector3(1, 2, 0)), 0, 0.03f);
        Assert.InRange(Vector3.Distance(m.Velocity, new Vector3(4, -1, 0)), 0, 0.01f);
        Assert.InRange(Vector3.Distance(m.Spin, spin), 0, 0.02f);
        Assert.InRange(Math.Abs(Vector3.Dot(m.Axis, Vector3.Transform(Vector3.UnitX, turn))), 0.999f, 1.001f);
        Assert.InRange(m.Length, 1.65f, 1.95f);
        Assert.False(w.TryMotion(77, out _));
    }
}
