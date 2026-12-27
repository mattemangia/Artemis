using Artemis.Matter;
using Quaternion = System.Numerics.Quaternion;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Tests;

/// <summary>A charge of a few particles still blows in every direction, and what it blows with is only its own.</summary>
public class MatterBlastTests
{
    private static MatterWorld World(int dim, bool vents = true) => new(new MatterWorldSettings
    {
        Dimensions = dim, Spacing = dim == 2 ? 0.05f : 0.09f, SoundSpeedLimit = dim == 2 ? 250 : 200, Capacity = 40_000, Threads = 2, AirDensity = 0,
        Gravity = Vector3.Zero, BoundsMin = new Vector3(-90), BoundsMax = new Vector3(90), SolidBounds = MatterBounds.None, VentSpentGas = vents,
    });

    private static int Charge(MatterWorld w)
    {
        float side = w.Settings.Dimensions == 2 ? 0.14f : 0.18f;
        return w.AddBody(new BoxShape(side, side, side), MatterMaterials.ById("c4"), Vector3.Zero, Quaternion.Identity, Vector3.Zero);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void ASmallCharge_ReachesWhateverStandsAroundIt(int dim)
    {
        using var w = World(dim);
        int charge = Charge(w), grains = w.Count, n = dim == 2 ? 14 : 26;
        var blocks = new int[n];
        for (int k = 0; k < n; k++)
        {
            Vector3 way;
            if (dim == 2) way = new Vector3(MathF.Cos(k * MathF.Tau / n), MathF.Sin(k * MathF.Tau / n), 0);
            else
            {
                float y = 1 - 2 * (k + 0.5f) / n, r = MathF.Sqrt(1 - y * y), a = k * 2.399963f;
                way = new Vector3(r * MathF.Cos(a), y, r * MathF.Sin(a));
            }
            float size = dim == 2 ? 0.3f : 0.36f;
            blocks[k] = w.AddBody(new BoxShape(size, size, size), MatterMaterials.ById("oak"), 1.5f * way, Quaternion.Identity, Vector3.Zero);
        }
        w.Detonate(charge);
        while (w.Time < 0.01) w.Advance(0.001f, 2000);
        var pushes = blocks.Select(b => Enumerable.Range(0, w.Count).Where(i => w.Body[i] == b).Aggregate(Vector3.Zero, (sum, i) => sum + w.Probe(i).Mass * new Vector3(w.VX[i], w.VY[i], w.VZ[i])).Length()).ToArray();
        float mean = pushes.Average();
        int reached = pushes.Count(p => p > 0.25f * mean);
        Assert.True(mean > 10 && reached >= 0.8f * n, $"{grains} particles of explosive reached {reached} of {n}, {mean:F0} N s each: {string.Join(' ', pushes.Select(p => p.ToString("F0")))}");
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void GasThatSpreads_KeepsItsMassMomentumAndEnergy(int dim)
    {
        using var w = World(dim, vents: false);
        int charge = Charge(w), grains = w.Count;
        double mass = w.TotalMass(), energy = w.GetEnergies().Chemical;
        w.Detonate(charge);
        double most = 0;
        while (w.Time < 0.004)
        {
            w.Advance(0.0002f, 2000);
            var e = w.GetEnergies();
            most = Math.Max(most, e.Kinetic + e.Gas);
        }
        double x = 0, y = 0, z = 0, all = 0, now = 0;
        for (int i = 0; i < w.Count; i++)
        {
            var p = w.Probe(i);
            now += p.Mass;
            (x, y, z) = (x + (double)p.Mass * w.VX[i], y + (double)p.Mass * w.VY[i], z + (double)p.Mass * w.VZ[i]);
            all += p.Mass * new Vector3(w.VX[i], w.VY[i], w.VZ[i]).Length();
        }
        Assert.True(w.Count >= 3 * grains, $"{grains} grains became {w.Count}");
        Assert.Equal(mass, now, 3);
        Assert.Equal(w.Ledger.MassPresent, w.TotalMass(), 3);
        // The air and the damping at rest are the only ones that take any.
        var drag = w.Ledger.ImpulseDrag;
        (x, y, z) = (x - drag.X, y - drag.Y, z - drag.Z);
        Assert.True(Math.Sqrt(x * x + y * y + z * z) < 2e-3 * all, $"net {Math.Sqrt(x * x + y * y + z * z):F1} of {all:F0} kg m/s");
        Assert.True(most <= 1.02 * energy, $"{most / 1e6:F1} MJ from {energy / 1e6:F1}");
    }
}
