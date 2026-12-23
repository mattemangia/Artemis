using System.Numerics;
using Artemis.Planetary.Surface;
using Xunit.Abstractions;
using static Artemis.Tests.PlanetSurfaceTestWorlds;

namespace Artemis.Tests;

public class PlanetSurfaceTests
{
    private readonly ITestOutputHelper _out;
    public PlanetSurfaceTests(ITestOutputHelper output) => _out = output;

    private void Log(string label, PlanetSurface s)
    {
        var g = s.Globals;
        _out.WriteLine($"{label}: T={g.MeanTemperature:F1} [{g.MinTemperature:F0},{g.MaxTemperature:F0}] ice={g.IceFraction:F3} ocean={g.OceanFraction:F3} p={g.SurfacePressure:G3} {g.Classification}");
    }

    private static void Seasons(PlanetSurface s, int years)
    {
        for (int m = 0; m < years * 12; m++)
        {
            SetDistance(s, 1, 0.4091, m * Math.PI / 6);
            s.Step(Year / 12);
        }
    }

    [Fact]
    public void CellAreasAddUpToTheSphere()
    {
        using var s = new PlanetSurface(6.371e6, null, 64, 32);
        double sum = 0;
        for (int j = 0; j < s.Height; j++) sum += s.CellArea(j) * s.Width;
        Assert.Equal(s.SurfaceArea, sum, s.SurfaceArea * 1e-12);
        var d = PlanetSurface.DirectionFromLatLon(0.6, -2.0);
        int k = s.CellIndex(d);
        Assert.Equal((int)((Math.PI / 2 - 0.6) / Math.PI * 32), k / 64);
        Assert.Equal((int)((Math.PI - 2.0) / (2 * Math.PI) * 64), k % 64);
    }

    [Fact]
    public void EarthSettlesTemperateWithPolarIceAndOceans()
    {
        using var s = Earth();
        double water = s.Ledger().TotalWater;
        Seasons(s, 20);
        Log("Earth", s);
        Assert.InRange(s.Globals.MeanTemperature, 285, 291);
        Assert.InRange(s.Globals.IceFraction, 0.02, 0.2);
        Assert.InRange(s.Globals.OceanFraction, 0.55, 0.75);
        Assert.InRange(s.Globals.SurfacePressure, 9e4, 1.1e5);
        Assert.True(s.SurfaceTemperature(s.CellIndex(Vector3.UnitY)) < 273, "north pole frozen (annual phase)");
        Assert.Equal(water, s.Ledger().TotalWater - s.Ledger().WaterOutgassed, water * 1e-6);
        // Millennia-long steps use the annual mean insolation and stay close.
        Run(s, 100 * Year, 100);
        Log("Earth +10 kyr", s);
        Assert.InRange(s.Globals.MeanTemperature, 283, 293);
    }

    [Fact]
    public void MoonHasHarshDayAndNight()
    {
        using var s = Moon();
        Run(s, 6 * 3600, 600);
        Log("Moon", s);
        int eq = s.Height / 2;
        double min = double.MaxValue, max = 0;
        for (int i = 0; i < s.Width; i++)
        {
            double t = s.SurfaceTemperature(eq * s.Width + i);
            min = Math.Min(min, t);
            max = Math.Max(max, t);
        }
        Assert.InRange(max, 370, 400);
        Assert.InRange(min, 80, 120);
    }

    [Fact]
    public void MarsIsColdAndKeepsItsThinAir()
    {
        using var s = Mars();
        Run(s, Year / 12, 100);
        Log("Mars", s);
        Assert.InRange(s.Globals.MeanTemperature, 195, 225);
        Assert.InRange(s.Globals.SurfacePressure, 300, 900);
    }

    [Fact]
    public void VenusLikeAirRunsHot()
    {
        using var s = Earth(0.723);
        s.SetSeaLevel(-20000);
        s.SetGas(PlanetGas.H2O, 0);
        s.SetGas(PlanetGas.O2, 0);
        s.SetGas(PlanetGas.CO2, 4.8e20);
        s.Environment.RotationPeriod = 243 * Day;
        s.Environment.Gravity = 8.87;
        Run(s, Year, 200);
        Log("Venus", s);
        Assert.InRange(s.Globals.MeanTemperature, 650, 800);
    }

    [Fact]
    public void FarEarthFreezes()
    {
        using var s = Earth(3);
        double water = s.Ledger().TotalWater;
        Run(s, Year / 12, 240);
        Log("3 AU", s);
        Assert.True(s.Globals.MeanTemperature < 255);
        Assert.True(s.Globals.IceFraction > 0.65);
        Assert.True(s.Globals.OceanFraction < 0.05);
        Assert.Equal(water, s.Ledger().TotalWater - s.Ledger().WaterOutgassed, water * 1e-6);
    }

    [Fact]
    public void CloseEarthBoilsItsOceansConservingWater()
    {
        using var s = Earth(0.5);
        double water = s.Ledger().TotalWater;
        Run(s, Year, 600);
        Log("0.5 AU", s);
        var l = s.Ledger();
        Assert.True(s.Globals.MeanTemperature > 647);
        Assert.True(l.Vapour > 0.95 * water, $"vapour {l.Vapour:G3} of {water:G3}");
        Assert.True(s.Globals.SurfacePressure > 1e7);
        Assert.Equal(water, l.TotalWater - l.WaterOutgassed, water * 1e-5);
    }

    [Fact]
    public void IceAlbedoFeedbackMakesSnowballBistable()
    {
        using var warm = Earth();
        using var cold = Earth();
        for (int k = 0; k < cold.Width * cold.Height; k++)
        {
            cold.Ice[k] = Math.Min(cold.Water[k], 300);
            cold.Water[k] -= cold.Ice[k];
            if (cold.Ice[k] <= 0) cold.Ice[k] = 5;
        }
        cold.SetTemperature(225);
        foreach (var s in new[] { warm, cold })
        {
            SetDistance(s, 1.02);
            Run(s, Year / 6, 300);
        }
        Log("warm start", warm);
        Log("cold start", cold);
        Assert.True(warm.Globals.MeanTemperature > 278);
        Assert.True(cold.Globals.MeanTemperature < 260 && cold.Globals.IceFraction > 0.6);
    }

    [Fact]
    public void LargeImpactCratersAndCools()
    {
        using var hit = Earth();
        using var control = Earth();
        Run(hit, Year / 12, 36);
        Run(control, Year / 12, 36);
        var yucatan = PlanetSurface.DirectionFromLatLon(21.3 * Math.PI / 180, -89.5 * Math.PI / 180);
        int k = hit.CellIndex(yucatan);
        float before = hit.Elevation[k];
        var crater = hit.ApplyImpact(yucatan, 1e24, 7000, 2700);
        _out.WriteLine($"crater {crater.Diameter / 1000:F0} km, depth {crater.Depth:F0} m, melt {crater.MeltVolume:G3} m3");
        Assert.InRange(crater.Diameter, 140e3, 210e3);
        Assert.True(hit.Elevation[k] < before - 30, "a crater narrower than a cell keeps its volume");
        Assert.True(hit.Lava[k] > 0);
        Assert.True(hit.Globals.DustOpticalDepth > 2);
        Run(hit, Day, 300);
        Run(control, Day, 300);
        double land = LandTemperature(hit), landControl = LandTemperature(control);
        _out.WriteLine($"land after 300 d: {land:F1} vs control {landControl:F1}");
        Assert.True(land < landControl - 3);
        Run(hit, Year / 12, 240);
        Run(control, Year / 12, 240);
        Assert.InRange(hit.Globals.MeanTemperature, control.Globals.MeanTemperature - 6, control.Globals.MeanTemperature + 6);
        Assert.True(hit.Globals.DustOpticalDepth < 0.01);
    }

    private static double LandTemperature(PlanetSurface s)
    {
        double sum = 0, area = 0;
        for (int k = 0; k < s.Width * s.Height; k++)
        {
            if (s.Water[k] > 1) continue;
            double a = s.CellArea(k / s.Width);
            sum += s.SurfaceTemperature(k) * a;
            area += a;
        }
        return sum / area;
    }

    [Fact]
    public void ImpactConservesRockVolumeAndMakesATsunami()
    {
        using var s = new PlanetSurface(6.371e6, null, 128, 64);
        s.SetEarthLike();
        s.SetSeaLevel(3000);
        double water = s.Ledger().LiquidWater;
        var crater = s.ApplyImpact(Vector3.UnitX, 5e23, 6000, 3000, Math.PI / 2);
        Assert.True(crater.InOcean);
        double rock = 0, scale = 0;
        for (int k = 0; k < s.Width * s.Height; k++)
        {
            rock += s.Elevation[k] * s.CellArea(k / s.Width);
            scale += Math.Abs(s.Elevation[k]) * s.CellArea(k / s.Width);
        }
        Assert.True(scale > 0);
        Assert.True(Math.Abs(rock) < 0.02 * scale, $"net {rock:G3} of {scale:G3}");
        Assert.True(s.WavesActive);
        int far = s.CellIndex(PlanetSurface.DirectionFromLatLon(0, 0.35));
        var surface = new float[s.Width * s.Height];
        double lo = double.MaxValue, hi = double.MinValue;
        for (int i = 0; i < 100; i++)
        {
            s.Step(300);
            s.FillWaterSurface(surface);
            lo = Math.Min(lo, surface[far]);
            hi = Math.Max(hi, surface[far]);
        }
        _out.WriteLine($"surface 2200 km away swung {hi - lo:F2} m");
        Assert.True(hi - lo > 0.5);
        Assert.Equal(water, s.Ledger().LiquidWater, water * 0.01);
        Assert.True(AllFinite(s));
    }

    [Fact]
    public void LargeImpactBoilsTheOceanInsteadOfMeltingIt()
    {
        using var s = Earth();
        var before = s.Ledger();
        // 100 km rock at 20 km/s.
        s.ApplyImpact(Vector3.UnitX, 2.9e26, 5e4, 2800);
        Log("after impact", s);
        var after = s.Ledger();
        Assert.Equal(before.TotalWater, after.TotalWater, before.TotalWater * 1e-6);
        // 10 % of the energy as heat can boil off no more than a few tens of metres.
        Assert.InRange((after.Vapour - before.Vapour) / s.SurfaceArea, 5e3, 5e4);
        for (int k = 0; k < s.Width * s.Height; k++)
            if (s.Water[k] > 100) Assert.InRange(s.SurfaceTemperature(k), 200, 650);
        Run(s, 86400, 30);
        Assert.True(AllFinite(s));
        Assert.Equal(before.TotalWater, s.Ledger().TotalWater - s.Ledger().WaterOutgassed, before.TotalWater * 1e-5);
    }

    [Fact]
    public void GiantImpactMeltsTheSurfaceWhichThenCools()
    {
        using var s = Earth();
        s.ApplyImpact(Vector3.UnitX, 1e31, 1.5e6, 3300);
        Log("after impact", s);
        Assert.True(s.Globals.MoltenFraction > 0.95);
        Assert.Equal(PlanetClass.Molten, s.Globals.Classification);
        Run(s, Year, 100);
        Run(s, 100 * Year, 100);
        Log("10 kyr later", s);
        Assert.True(s.Globals.MoltenFraction < 0.05);
        Assert.True(s.Globals.MeanTemperature < 800);
        Assert.True(AllFinite(s));
    }

    [Fact]
    public void MagneticFieldSlowsAtmosphereLoss()
    {
        Assert.InRange(PlanetPhysics.DynamoField(5200, 86164, 6.371e6), 0.8, 1.2);
        Assert.True(PlanetPhysics.DynamoField(2000, 88642, 3.39e6) < 0.01);
        double Loss(double field)
        {
            using var s = Mars(64, 32);
            s.Environment.MagneticFieldOverride = field;
            Run(s, 1e5 * Year / 100, 100);
            return s.Ledger().EscapedGas;
        }
        double on = Loss(1), off = Loss(0);
        _out.WriteLine($"lost in 100 kyr: field on {on:G3} kg, off {off:G3} kg");
        Assert.True(off > 3 * on && on > 0);
    }

    [Fact]
    public void GasesFreezeOutInDeepColdAndReturn()
    {
        using var s = Mars(64, 32);
        double co2 = s.GasMass(PlanetGas.CO2);
        SetDistance(s, 30);
        Run(s, Year, 60);
        Assert.True(s.GasMass(PlanetGas.CO2) < 0.05 * co2);
        Assert.True(s.Ledger().CondensedGas > 0.9 * co2);
        SetDistance(s, 1.524);
        Run(s, Year, 60);
        Assert.True(s.GasMass(PlanetGas.CO2) > 0.9 * co2);
    }

    [Fact]
    public void VegetationSpreadsBurnsAndClosesTheCarbonBudget()
    {
        using var s = Earth();
        var amazon = PlanetSurface.DirectionFromLatLon(-5 * Math.PI / 180, -60 * Math.PI / 180);
        s.AddBiomass(amazon, 0.15, 6);
        double seeded = s.Ledger().Biomass;
        Run(s, Year / 4, 120);
        double grown = s.Ledger().Biomass;
        _out.WriteLine($"biomass {seeded:G3} -> {grown:G3}");
        Assert.True(grown > 3 * seeded);
        s.Ignite(amazon, 0.2);
        double co2 = s.GasMass(PlanetGas.CO2);
        Run(s, 43200, 20);
        Assert.True(s.Ledger().Biomass < grown);
        Assert.True(s.GasMass(PlanetGas.CO2) > co2);
    }

    [Fact]
    public void HighCoreHeatFluxMakesALavaWorld()
    {
        using var s = Moon(64, 32);
        s.Environment.CoreHeatFlux = 5e5;
        Run(s, 3600, 200);
        Assert.True(s.Globals.MoltenFraction > 0.9);
    }

    [Fact]
    public void SnapshotRestoresExactly()
    {
        using var s = Earth(1, 64, 32);
        Run(s, 3600, 5);
        var snapshot = s.Save();
        Run(s, Year / 12, 5);
        var a = s.Temperature.ToArray();
        double water = s.Ledger().TotalWater;
        s.ApplyImpact(Vector3.UnitZ, 1e24, 8000, 3000);
        s.AddWater(1e18);
        s.Restore(snapshot);
        Assert.Empty(s.Craters);
        Run(s, Year / 12, 5);
        Assert.Equal(a, s.Temperature.ToArray());
        Assert.Equal(water, s.Ledger().TotalWater);
    }

    [Fact]
    public void ResultsDoNotDependOnThreadCount()
    {
        float[] RunWith(int threads)
        {
            using var s = new PlanetSurface(6.371e6, null, 64, 32, threads);
            s.GenerateTerrain(4);
            s.SetEarthLike();
            s.ApplyImpact(Vector3.UnitX, 1e24, 8000, 3000);
            Run(s, 600, 50);
            return s.Temperature.ToArray();
        }
        Assert.Equal(RunWith(1), RunWith(4));
    }

    [Fact]
    public void RenderMapsAndBrushesReflectEdits()
    {
        using var s = Earth(1, 64, 32);
        int n = s.Width * s.Height;
        var rgba = new byte[n * 4];
        var height = new float[n];
        var p = PlanetSurface.DirectionFromLatLon(0.2, 1.0);
        int k = s.CellIndex(p);
        s.RaiseTerrain(p, 0.2, 1000);
        s.AddIce(p, 0.2, 10);
        s.AddLava(p, 0.2, 10);
        s.FillRenderMaps(rgba, height);
        Assert.InRange(height[k], 500, 1000);
        Assert.Equal(255, rgba[4 * k]);
        Assert.Equal(255, rgba[4 * k + 1]);
        double before = s.SurfaceTemperature(k);
        s.PaintTemperature(p, 0.2, 100);
        Assert.True(s.SurfaceTemperature(k) > before + 50);
        double water = s.Ledger().TotalWater, added = s.Ledger().WaterAdded;
        s.AddWater(p, 0.1, 1e17);
        Assert.Equal(water + 1e17, s.Ledger().TotalWater, 1e14);
        Assert.Equal(added + 1e17, s.Ledger().WaterAdded, 1e14);
    }

    [Fact]
    public void AbsurdInputsNeverProduceNaN()
    {
        using var s = Earth(1, 64, 32);
        var e = s.Environment;
        foreach (var dt in new[] { 1e-6, 1.0, 1e5, 1e9, 1e30, double.PositiveInfinity, -1, double.NaN }) s.Step(dt);
        Assert.True(AllFinite(s), "extreme steps");
        e.Stars.Clear();
        e.Stars.Add(new StarLight(Vector3.Zero, 1e12));
        Run(s, 1e6, 10);
        Assert.True(AllFinite(s), "huge star");
        e.Stars.Clear();
        s.Environment.CoreHeatFlux = 0;
        Run(s, 1e10, 20);
        Assert.True(AllFinite(s), "no star");
        Assert.True(s.Globals.MeanTemperature >= 2.7);
        e.Gravity = 0; e.RotationPeriod = 0; e.EscapeVelocity = 0; e.CoreTemperature = double.NaN; e.RockAlbedo = 7;
        Run(s, 3600, 5);
        e.Gravity = double.PositiveInfinity; e.RotationPeriod = 1e-9;
        Run(s, 3600, 5);
        e.Gravity = 9.8; e.RotationPeriod = double.PositiveInfinity; e.EscapeVelocity = 1e4;
        s.SetGas(PlanetGas.H2He, 1e27);
        s.SetGas(PlanetGas.CO2, double.NaN);
        s.ApplyImpact(Vector3.Zero, double.PositiveInfinity, 1e30, -5);
        s.ApplyImpact(new Vector3(float.NaN, 0, 0), 1e40, double.NaN, double.NaN, double.NaN);
        s.AddWater(Vector3.UnitY, 1e9, 1e30);
        s.RaiseTerrain(Vector3.UnitY, double.NaN, double.NegativeInfinity);
        s.PaintTemperature(Vector3.UnitY, 3, 1e30);
        Run(s, 1e8, 20);
        Run(s, 10, 20);
        Assert.True(AllFinite(s), "abuse");
    }

    [Fact]
    public void GradualImpactHeatTravelsOutwardsAndConservesWater()
    {
        using var s = PlanetSurfaceTestWorlds.Earth();
        var centre = Vector3.UnitX;
        int far = s.CellIndex(-centre);
        double before = s.SurfaceTemperature(far);
        double water = s.Ledger().TotalWater;
        s.ApplyImpact(centre, 6e26, 1e5, 3000, gradual: true);
        Assert.True(s.ImpactHeatSpreading);
        s.Step(300);
        Assert.InRange(s.SurfaceTemperature(far), before - 15, before + 15);

        // An interrupted pulse goes on from a snapshot exactly as it would have.
        var saved = s.Save();
        for (int i = 0; i < 60; i++) s.Step(120);
        double hot = s.SurfaceTemperature(far);
        Assert.False(s.ImpactHeatSpreading);
        Assert.True(hot > before + 50, $"{before} -> {hot}");
        Assert.InRange(s.Ledger().TotalWater / water, 0.99, 1.01);
        s.Restore(saved);
        Assert.True(s.ImpactHeatSpreading);
        for (int i = 0; i < 60; i++) s.Step(120);
        Assert.InRange(s.SurfaceTemperature(far), hot - 1, hot + 1);
    }

    [Fact]
    public void AirlessBodyOnlyMeltsNearTheImpact()
    {
        using var s = PlanetSurfaceTestWorlds.Moon();
        // 100 km across at 10 km/s: a basin like Orientale.
        s.ApplyImpact(Vector3.UnitX, 7e25, 5e4, 2700, gradual: true);
        for (int i = 0; i < 80; i++) s.Step(120);
        int molten = 0, n = s.Width * s.Height;
        for (int k = 0; k < n; k++) if (s.Lava[k] > 0.1) molten++;
        Assert.InRange(molten, 1, n / 4);
    }
}
