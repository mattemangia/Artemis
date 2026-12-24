using Artemis.Matter;
using Xunit.Abstractions;
using Quaternion = System.Numerics.Quaternion;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Tests;

/// <summary>Medieval siege engines as a validation of hinges, slings, latches and torsion springs.</summary>
public class MatterSiegeTests
{
    private readonly ITestOutputHelper _output;
    public MatterSiegeTests(ITestOutputHelper output) => _output = output;

    private record Shot(bool Released, float Speed, float Distance, double StoneEnergy, double WeightDrop, float ArmDamage);

    private static MatterMaterial M(string id) => MatterMaterials.ById(id);

    private static Shot Trebuchet(int dim, float h, float weightRadius, MatterMaterial weightMaterial)
    {
        using var w = new MatterWorld(new MatterWorldSettings
        {
            Dimensions = dim, Spacing = h, SoundSpeedLimit = 200, Capacity = 20000, AirDensity = 0,
            BoundsMin = new Vector3(-200, 0, -200), BoundsMax = new Vector3(200, 200, 200),
        });
        float depth = dim == 3 ? 2 * h : 0;
        var pivot = new Vector3(0, 2.2f, 0);
        var along = new Vector3(0.7071f, 0.7071f, 0);                 // towards the short end
        var turn = Quaternion.CreateFromAxisAngle(Vector3.UnitZ, MathF.PI / 4);
        Vector3 longTip = pivot - along * 1.5f, shortTip = pivot + along * 0.5f;

        int frame = w.AddBody(new BoxShape(0.15f, 1.5f, depth), M("timber_fitted"), new Vector3(0, 0.75f, 0), Quaternion.Identity, Vector3.Zero, anchored: true);
        int arm = w.AddBody(new BoxShape(2.0f, 0.15f, depth), M("timber_fitted"), pivot - along * 0.5f, turn, Vector3.Zero);
        Vector3 weightCentre = shortTip - new Vector3(0, weightRadius + 0.3f, 0);
        int weight = w.AddBody(new SphereShape(weightRadius), weightMaterial, weightCentre, Quaternion.Identity, Vector3.Zero);
        var stonePosition = new Vector3(longTip.X + 0.6f, 0.12f, 0);
        int stone = w.AddBody(new SphereShape(0.1f), M("granite"), stonePosition, Quaternion.Identity, Vector3.Zero);
        Vector3 cradle = stonePosition + new Vector3(0, 0.12f, 0);
        int sling = w.AddRope(longTip, cradle, M("rope_hemp"));
        Assert.True(frame >= 0 && arm >= 0 && weight >= 0 && stone >= 0 && sling >= 0, $"{frame} {arm} {weight} {stone} {sling}");

        foreach (int other in new[] { weight, stone, sling }) w.SetCollision(frame, other, false);
        w.SetCollision(arm, frame, false);
        w.SetCollision(arm, weight, false);
        w.SetCollision(arm, sling, false);
        w.SetCollision(weight, sling, false);
        w.SetCollision(weight, stone, false);
        w.SetCollision(stone, sling, false);

        Assert.True(w.AddHinge(frame, arm, pivot, Vector3.UnitZ, h) >= 0);
        w.AddPin(arm, weight, shortTip);
        w.AddPin(arm, sling, longTip);
        int cradlePin = w.AddPin(sling, stone, cradle);
        int latch = w.AddPin(-1, arm, longTip);

        // Cocked and latched: nothing is thrown.
        for (int k = 0; k < 20; k++) w.Advance(0.01f, 10000);
        Assert.True(w.GetBodyStats(stone).CenterOfMass.Y < 0.3f);

        float startHeight = w.GetBodyStats(weight).CenterOfMass.Y;
        w.RemoveJoint(latch);
        bool released = false;
        float speed = 0;
        double energy = 0, drop = 0;
        for (int step = 0; step < 1500; step++)
        {
            w.Advance(0.002f, 10000);
            MatterBodyStats s = w.GetBodyStats(stone);
            Vector3 v = s.MeanVelocity;
            // The sling lets go once the stone climbs forwards at 45 degrees or flatter.
            if (!released && v.X > 1f && v.Y > 0 && v.Y <= v.X && s.CenterOfMass.Y > 1f)
            {
                w.RemoveJoint(cradlePin);
                released = true;
                speed = v.Length();
                energy = 0.5 * s.Mass * v.LengthSquared() + s.Mass * 9.81 * (s.CenterOfMass.Y - stonePosition.Y);
                MatterBodyStats cw = w.GetBodyStats(weight);
                drop = cw.Mass * 9.81 * (startHeight - cw.CenterOfMass.Y);
            }
            if (released && s.CenterOfMass.Y < 0.25f && v.Y <= 0) break;
        }
        return new Shot(released, speed, w.GetBodyStats(stone).CenterOfMass.X - stonePosition.X, energy, drop, w.GetBodyStats(arm).Damage);
    }

    [Fact]
    public void Trebuchet2D_ThrowsForwardAndAHeavierWeightThrowsFarther()
    {
        Shot light = Trebuchet(2, 0.05f, 0.24f, M("iron"));
        Shot heavy = Trebuchet(2, 0.05f, 0.3f, M("iron"));
        _output.WriteLine($"light {light}");
        _output.WriteLine($"heavy {heavy}");
        foreach (Shot s in new[] { light, heavy })
        {
            Assert.True(s.Released, s.ToString());
            Assert.True(s.Distance > 1f, s.ToString());
            Assert.True(s.StoneEnergy < s.WeightDrop, s.ToString());
            Assert.True(s.ArmDamage < 0.02f, s.ToString());
        }
        Assert.True(heavy.Distance > light.Distance, $"{light} {heavy}");
    }

    [Fact]
    public void Trebuchet3D_Throws()
    {
        Shot s = Trebuchet(3, 0.1f, 0.25f, M("iron"));
        _output.WriteLine(s.ToString());
        Assert.True(s.Released && s.Distance > 0.5f, s.ToString());
        Assert.True(s.StoneEnergy < s.WeightDrop, s.ToString());
        Assert.True(s.ArmDamage < 0.05f, s.ToString());
    }

    [Fact]
    public void WoodenArm_SnapsWhenGrosslyOverloaded()
    {
        using var w = new MatterWorld(new MatterWorldSettings { Dimensions = 2, Spacing = 0.05f, SoundSpeedLimit = 200, AirDensity = 0 });
        int arm = w.AddBody(new BoxShape(2.0f, 0.15f), M("oak"), new Vector3(-0.5f, 2.2f, 0), Quaternion.Identity, Vector3.Zero);
        MatterMaterial dead = M("iron").Clone();
        dead.Id = "test_overload";
        dead.Density = 400000;
        int weight = w.AddBody(new SphereShape(0.3f), dead, new Vector3(0.5f, 1.7f, 0), Quaternion.Identity, Vector3.Zero);
        w.SetCollision(arm, weight, false);
        w.AddPin(-1, arm, new Vector3(0, 2.2f, 0));
        w.AddPin(-1, arm, new Vector3(-1.5f, 2.2f, 0));
        w.AddPin(arm, weight, new Vector3(0.5f, 2.2f, 0));
        for (int k = 0; k < 100; k++) w.Advance(0.005f, 10000);
        Assert.True(w.CountFragments(arm, 3) >= 2, $"fragments {w.CountFragments(arm, 3)}, damage {w.GetBodyStats(arm).Damage}");
    }

    [Fact]
    public void TorsionSpring_SwingsACatapultArm()
    {
        using var w = new MatterWorld(new MatterWorldSettings { Dimensions = 2, Spacing = 0.05f, SoundSpeedLimit = 200, AirDensity = 0 });
        int arm = w.AddBody(new BoxShape(1.2f, 0.1f), M("oak"), new Vector3(-0.6f, 1f, 0), Quaternion.Identity, Vector3.Zero);
        w.AddPin(-1, arm, new Vector3(0, 1f, 0));
        int spring = w.AddTorsionSpring(-1, arm, new Vector3(0, 1f, 0), Vector3.UnitZ, 400f, 60f, -MathF.PI / 2);
        for (int k = 0; k < 40; k++) w.Advance(0.005f, 10000);
        MatterJoint joint = w.Joints.Single(j => j.Id == spring);
        Assert.InRange(joint.Angle, -2.4f, -0.8f);
        Assert.True(w.GetBodyStats(arm).CenterOfMass.Y > 1.2f, $"{w.GetBodyStats(arm).CenterOfMass}");
        Assert.True(w.GetBodyStats(arm).Damage < 0.02f);
    }
}
