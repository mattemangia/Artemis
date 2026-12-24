using System.Diagnostics;
using System.Numerics;
using Artemis.Planetary;
using Artemis.Planetary.Surface;
using Xunit.Abstractions;

namespace Artemis.Tests;

/// <summary>The fine grid waves of impacts into the sea.</summary>
public class SeaWaveTests(ITestOutputHelper output)
{
    private const double R = 6371e3, G = 9.81, Deg = Math.PI / 180;

    private static Vector3 At(double latDegrees, double lonDegrees) =>
        PlanetSurface.DirectionFromLatLon(latDegrees * Deg, lonDegrees * Deg);

    private static double Angle(double lat, double lon, double latDegrees, double lonDegrees) =>
        Math.Acos(Math.Clamp(Vector3.Dot(PlanetSurface.DirectionFromLatLon(lat, lon), At(latDegrees, lonDegrees)), -1, 1)) / Deg;

    private static SeaWaveField Field(Func<double, double, float>? depth = null, int width = 512, int threads = 2) =>
        new(R, G, width, (lat, lon, _, _) => depth?.Invoke(lat, lon) ?? 4000f, threads);

    // Longitude (degrees) of the highest crest along the equator east of the origin.
    private static double Crest(SeaWaveField f)
    {
        double best = 0, at = 0;
        for (double lon = 1; lon < 170; lon += 0.1)
        {
            double h = f.HeightAt(At(0, lon));
            if (h > best) (best, at) = (h, lon);
        }
        return at;
    }

    private static void Run(SeaWaveField f, double seconds, double step = 600)
    {
        for (double t = 0; t < seconds - 1e-6; t += step) f.Advance(Math.Min(step, seconds - t));
    }

    [Theory]
    [InlineData(4000)]
    [InlineData(1000)]
    public void TheFrontTravelsAtTheSpeedOfLongWaves(double depth)
    {
        using var f = Field((_, _) => (float)depth, 1024);
        Assert.True(f.AddImpact(At(0, 0), 100e3));
        Run(f, 3 * 3600);
        double first = Crest(f);
        Run(f, 5 * 3600);
        double speed = (Crest(f) - first) * Deg * R / (5 * 3600), expected = Math.Sqrt(G * depth);
        output.WriteLine($"{depth} m: {speed:F1} m/s, sqrt(gh) {expected:F1}; crest {f.HeightAt(At(0, Crest(f))):F1} m");
        Assert.InRange(speed, 0.95 * expected, 1.03 * expected);
    }

    [Fact]
    public void TheRingIsRoundOnEveryBearing()
    {
        using var f = Field(width: 1024);
        f.AddImpact(At(30, 0), 100e3);
        Run(f, 5 * 3600);
        var centre = At(30, 0);
        var north = Vector3.Normalize(Vector3.UnitY - centre * centre.Y);
        var east = Vector3.Cross(north, centre);
        var radii = new List<double>();
        for (int bearing = 0; bearing < 360; bearing += 15)
        {
            var side = north * (float)Math.Cos(bearing * Deg) + east * (float)Math.Sin(bearing * Deg);
            double best = 0, at = 0;
            for (double a = 10; a < 60; a += 0.1)
            {
                double h = f.HeightAt(centre * (float)Math.Cos(a * Deg) + side * (float)Math.Sin(a * Deg));
                if (h > best) (best, at) = (h, a);
            }
            radii.Add(at);
        }
        output.WriteLine($"crest between {radii.Min():F2}° and {radii.Max():F2}° over 24 bearings");
        Assert.True(radii.Max() - radii.Min() < 0.04 * radii.Average());
    }

    [Fact]
    public void TheRimWaveLawSetsTheDecay()
    {
        using var f = Field(width: 1024);
        double cavity = 106e3;
        f.AddImpact(At(0, 0), cavity);
        var ratios = new List<double>();
        for (int hour = 2; hour <= 8; hour += 3)
        {
            Run(f, hour == 2 ? 2 * 3600 : 3 * 3600);
            double lon = Crest(f), h = f.HeightAt(At(0, lon));
            double law = PlanetSurface.RimWaveHeight(cavity, 4000, lon * Deg * R);
            output.WriteLine($"{hour} h: {h:F0} m at {lon * Deg * R / 1000:F0} km, rim wave law {law:F0} m");
            ratios.Add(h / law);
        }
        Assert.All(ratios, r => Assert.InRange(r, 0.5, 2));
    }

    [Fact]
    public void NoVolumeIsMadeOrLost()
    {
        // Sea of uneven depth with an island and a continent.
        using var f = Field((lat, lon) =>
            Angle(lat, lon, 10, 30) < 12 || (lon > 100 * Deg && lat > 0) ? 0 : (float)(2500 + 2000 * Math.Sin(3 * lon) * Math.Cos(2 * lat)));
        Assert.True(f.AddImpact(At(0, 0), 150e3));
        double v0 = f.Volume(out double moved0);
        Run(f, 24 * 3600);
        double v = f.Volume(out double moved);
        output.WriteLine($"net {v0:E2} -> {v:E2} m3 of {moved0:E2} -> {moved:E2} moved");
        Assert.True(Math.Abs(v0) < 1e-5 * moved0);
        Assert.True(Math.Abs(v) < 1e-4 * moved0);
    }

    [Fact]
    public void ACoastReflectsTheWave()
    {
        using var open = Field();
        using var walled = Field((_, lon) => lon > 30 * Deg && lon < 90 * Deg ? 0 : 4000f);
        open.AddImpact(At(0, 0), 150e3);
        walled.AddImpact(At(0, 0), 150e3);
        var probe = At(0, 15);
        double direct = 0, early = 0, back = 0;
        for (int t = 120; t <= 30000; t += 120)
        {
            open.Advance(120);
            walled.Advance(120);
            double difference = Math.Abs(walled.HeightAt(probe) - open.HeightAt(probe));
            if (t < 14000) { direct = Math.Max(direct, open.HeightAt(probe)); early = Math.Max(early, difference); }
            // The way to the wall and back to the probe takes 25 000 s.
            else if (t > 21000) back = Math.Max(back, difference);
        }
        output.WriteLine($"direct crest {direct:F1} m, wall felt before 14000 s {early:F2} m, echo {back:F1} m");
        Assert.True(early < 0.05 * direct);
        Assert.True(back > 0.25 * direct);
    }

    [Fact]
    public void TheWaveBendsBehindAnIsland()
    {
        float Depth(double lat, double lon) => Angle(lat, lon, 0, 25) < 7 ? 0 : 4000f;
        using var open = Field();
        using var island = Field(Depth);
        open.AddImpact(At(0, 0), 150e3);
        island.AddImpact(At(0, 0), 150e3);
        var shadow = At(0, 36);
        double free = 0, behind = 0;
        for (int t = 120; t <= 26000; t += 120)
        {
            open.Advance(120);
            island.Advance(120);
            free = Math.Max(free, open.HeightAt(shadow));
            behind = Math.Max(behind, island.HeightAt(shadow));
        }
        output.WriteLine($"behind the island {behind:F1} m, open sea {free:F1} m");
        Assert.InRange(behind, 0.1 * free, 0.95 * free);
    }

    [Fact]
    public void TheWaveSlowsOnAShelf()
    {
        using var f = Field((_, lon) => lon > 20 * Deg && lon < 90 * Deg ? 500 : 4000, 1024);
        f.SpreadingLoss = false;
        f.AddImpact(At(0, 0), 150e3);
        // The leading crest: the first peak met coming from far ahead that is a third of the highest on the shelf.
        double Front()
        {
            double highest = 0;
            for (double lon = 20; lon < 89; lon += 0.1) highest = Math.Max(highest, f.HeightAt(At(0, lon)));
            double best = 0;
            for (double lon = 89; lon > 20; lon -= 0.1)
            {
                double h = f.HeightAt(At(0, lon));
                if (h < best && best > highest / 3) return lon + 0.1;
                best = Math.Max(best, h);
            }
            return 20;
        }
        // Twice the way at sea would be 40° in this time.
        Run(f, 18000);
        double first = Front();
        Run(f, 4 * 3600);
        double speed = (Front() - first) * Deg * R / (4 * 3600), expected = Math.Sqrt(G * 500);
        output.WriteLine($"on the shelf {speed:F1} m/s, sqrt(gh) {expected:F1}");
        Assert.InRange(speed, 0.85 * expected, 1.15 * expected);
    }

    [Theory]
    [InlineData(89)]
    [InlineData(70)]
    public void TwoDaysAtThePolesStayQuiet(double latitude)
    {
        using var f = Field((lat, lon) => Angle(lat, lon, 86, 100) < 2 || Angle(lat, lon, -80, -30) < 6 ? 0 : 8000f, 1024);
        f.SpreadingLoss = false;
        Assert.True(f.AddImpact(At(latitude, 20), 200e3));
        double energy = f.Energy(), peak = f.Peak, most = 0, least = double.MaxValue;
        var watch = Stopwatch.StartNew();
        for (int hour = 1; hour <= 48; hour++)
        {
            f.Advance(3600);
            double e = f.Energy();
            Assert.True(double.IsFinite(e) && float.IsFinite(f.Peak));
            most = Math.Max(most, e);
            least = Math.Min(least, e);
        }
        output.WriteLine($"step {f.StableStep:F1} s, energy {least / energy:F2}..{most / energy:F2} of the start, peak {peak:F0} -> {f.Peak:F0} m, {watch.Elapsed.TotalSeconds:F1} s");
        Assert.True(most < 1.1 * energy);
        Assert.True(f.Peak < 2 * peak);
    }

    // A wall along a meridian with one gap: what gets through, on a grid too coarse to draw the gap, against one four
    // times finer that draws it.
    [Theory]
    [InlineData(0.5)]
    [InlineData(1.5)]
    public void AStraitNarrowerThanACellLetsItsShareThrough(double cells)
    {
        double cell = 360.0 / 512, gap = cells * cell;
        float Depth(double lat, double lon) =>
            lon / Deg > 12 && lon / Deg < 12 + 2 * cell && Math.Abs(lat / Deg - cell / 2) > gap / 2 ? 0 : 4000f;
        double Through(int width)
        {
            using var f = Field(Depth, width, 4);
            f.AddImpact(At(0, 0), 1100e3);
            // The highest wave of a row of points behind the wall, averaged: one point alone would read its own fringes.
            var most = new double[9];
            for (int t = 0; t < 150; t++)
            {
                f.Advance(120);
                for (int p = 0; p < most.Length; p++) most[p] = Math.Max(most[p], Math.Abs(f.HeightAt(At(2 * (p - 4), 20))));
            }
            return most.Average();
        }
        double coarse = Through(512), fine = Through(2048);
        output.WriteLine($"gap of {cells} cells: {coarse:F2} m behind it on the coarse grid, {fine:F2} m on the fine one");
        Assert.InRange(coarse, 0.8 * fine, 1.2 * fine);
    }

    // A cell with water on half of it stores half as much: the waves still keep their volume and their energy.
    [Fact]
    public void ScatteredIsletsKeepVolumeAndDoNotBlowUp()
    {
        float Depth(double lat, double lon) => Math.Sin(lat / Deg * 17) * Math.Sin(lon / Deg * 13) > 0.35 ? 0 : 4000f;
        using var f = Field(Depth, 512);
        f.SpreadingLoss = false;
        Assert.True(f.AddImpact(At(0, 0), 300e3));
        f.Volume(out double moved);
        double energy = f.Energy(), most = 0;
        for (int hour = 0; hour < 24; hour++)
        {
            f.Advance(3600);
            most = Math.Max(most, f.Energy());
        }
        output.WriteLine($"net {f.Volume(out _):E2} m3 of {moved:E2} moved, energy up to {most / energy:F2} of the start");
        Assert.True(Math.Abs(f.Volume(out _)) < 1e-4 * moved);
        Assert.True(most < 1.1 * energy);
    }

    private static string Hash(SeaWaveField f)
    {
        var image = new float[f.Width * f.Height];
        f.FillImage(image);
        ulong h = 14695981039346656037;
        foreach (float v in image) h = unchecked((h ^ (uint)BitConverter.SingleToInt32Bits(v)) * 1099511628211);
        return h.ToString("x16");
    }

    [Fact]
    public void ThreadsDoNotChangeABit()
    {
        var hashes = new List<string>();
        foreach (int threads in new[] { 1, 3, 4 })
        {
            using var f = Field((lat, lon) => Angle(lat, lon, 10, 30) < 12 ? 0 : (float)(3000 + 1500 * Math.Sin(5 * lon)), 512, threads);
            f.AddImpact(At(40, 0), 150e3);
            f.Advance(3600);
            f.AddImpact(At(-20, 60), 90e3);
            for (int i = 0; i < 20; i++) f.Advance(317);
            hashes.Add(Hash(f));
        }
        // The same on another vector width: run with DOTNET_EnableAVX2=0 or DOTNET_EnableHWIntrinsic=0 and compare.
        output.WriteLine($"vectors of {Vector<float>.Count}: {string.Join(' ', hashes)}");
        Assert.Single(hashes.Distinct());
    }

    [Fact]
    public void TheRateOfChangeFollowsTheHeights()
    {
        using var f = Field(width: 1024);
        f.AddImpact(At(0, 0), 150e3);
        f.Advance(3600);
        int n = f.Width * f.Height;
        float[] before = new float[n], after = new float[n], now = new float[n], rate = new float[n];
        f.FillImage(before);
        f.Advance(60);
        f.FillImage(now, rate);
        f.Advance(60);
        f.FillImage(after);
        double wrong = 0, all = 0;
        for (int k = 0; k < n; k++)
        {
            double centred = (after[k] - before[k]) / 120.0;
            wrong += (rate[k] - centred) * (rate[k] - centred);
            all += centred * centred;
        }
        output.WriteLine($"rate off by {Math.Sqrt(wrong / all):P0} of its size (it is half a step behind)");
        Assert.True(wrong < 0.04 * all);
    }

    [Fact]
    public void AStepDoesNotAllocate()
    {
        using var f = Field(threads: 1);
        f.AddImpact(At(40, 0), 150e3);
        f.Advance(600);
        long before = GC.GetAllocatedBytesForCurrentThread();
        for (int i = 0; i < 50; i++) f.Advance(100);
        Assert.Equal(0, GC.GetAllocatedBytesForCurrentThread() - before);
    }

    // ---------------------------------------------------------------- on a planet

    private static PlanetSurface Ocean(bool fine, Action<float[]>? relief = null)
    {
        var s = new PlanetSurface(R, null, 192, 96, 2) { FineSeaWaves = fine };
        s.Environment.Gravity = G;
        var bed = new float[192 * 96];
        Array.Fill(bed, -4000f);
        relief?.Invoke(bed);
        s.SetHeightMap(bed, 192, 96);
        s.SetSeaLevel(0);
        return s;
    }

    private static double Water(PlanetSurface s)
    {
        var l = s.Ledger();
        return l.LiquidWater + l.Ice + l.Vapour;
    }

    private static double Energy(double radius) => 0.5 * 4.0 / 3 * Math.PI * radius * radius * radius * 2800 * 4e8;

    [Fact]
    public void AnImpactRunsOnTheFineGridAlone()
    {
        using var s = Ocean(true);
        double before = Water(s);
        s.ApplyImpact(At(0, 0), Energy(5000), 5000, 2800, gradual: true);
        Assert.NotNull(s.SeaWaves);
        Assert.True(s.WavesActive);
        Assert.Equal(before, Water(s), before * 1e-9);
        // The climate grid gets a flat sea (what stirs there later is the heat and lava of the crater, not this wave):
        // far from the crater nothing moves, where the same impact on that grid alone sends metres.
        var surface = new float[192 * 96];
        s.FillWaterSurface(surface);
        Assert.True(surface.Max() - surface.Min() < 0.5, $"{surface.Min():F2}..{surface.Max():F2}");
        using var old = Ocean(false);
        old.ApplyImpact(At(0, 0), Energy(5000), 5000, 2800, gradual: true);
        double fine = FarSwing(s), coarse = FarSwing(old);
        output.WriteLine($"climate grid beyond 25°: {fine:F2} m with the fine grid, {coarse:F1} m without; fine peak {s.SeaWaves!.Peak:F0} m");
        Assert.True(fine < 0.1 * coarse);
        Assert.Equal(before, Water(s), before * 1e-9);
    }

    // How far the sea of the climate grid swings, over eight hours, well away from the impact.
    private static double FarSwing(PlanetSurface s)
    {
        var surface = new float[192 * 96];
        int[] far = [s.CellIndex(At(0, 30)), s.CellIndex(At(40, 0)), s.CellIndex(At(0, -60))];
        var lo = new double[3];
        var hi = new double[3];
        Array.Fill(lo, double.MaxValue);
        Array.Fill(hi, double.MinValue);
        for (int i = 0; i < 32; i++)
        {
            s.Step(900);
            s.FillWaterSurface(surface);
            for (int p = 0; p < 3; p++) (lo[p], hi[p]) = (Math.Min(lo[p], surface[far[p]]), Math.Max(hi[p], surface[far[p]]));
        }
        return Enumerable.Range(0, 3).Max(p => hi[p] - lo[p]);
    }

    [Fact]
    public void TheFineWaveFloodsTheCoast()
    {
        // Low land east of 20°, 10 m above the sea.
        static void Coast(float[] bed)
        {
            for (int j = 0; j < 96; j++)
                for (int i = 0; i < 192; i++)
                {
                    double lon = -180 + (i + 0.5) * 360.0 / 192;
                    if (lon > 20 && lon < 80) bed[j * 192 + i] = 10;
                }
        }
        using var s = Ocean(true, Coast);
        double before = Water(s);
        s.ApplyImpact(At(0, 0), Energy(5000), 5000, 2800, gradual: true);
        int inland = s.CellIndex(At(0, 21));
        double flood = 0;
        for (int i = 0; i < 100; i++)
        {
            s.Step(300);
            flood = Math.Max(flood, s.Water[inland]);
        }
        output.WriteLine($"water 1° inland up to {flood:F1} m");
        Assert.InRange(flood, 2, 100);
        Assert.Equal(before, Water(s), before * 1e-6);
        Assert.True(PlanetSurfaceTestWorlds.AllFinite(s));
    }

    [Fact]
    public void TwoImpactsShareOneSea()
    {
        using var one = Ocean(true);
        using var two = Ocean(true);
        double before = Water(two);
        one.ApplyImpact(At(0, 0), Energy(5000), 5000, 2800, gradual: true);
        two.ApplyImpact(At(0, 0), Energy(5000), 5000, 2800, gradual: true);
        var sea = two.SeaWaves;
        one.Step(1800);
        two.Step(1800);
        two.ApplyImpact(At(0, 90), Energy(5000), 5000, 2800, gradual: true);
        Assert.Same(sea, two.SeaWaves);
        one.Step(900);
        two.Step(900);
        // Its crest has had 900 s to get some 370 km from the second point.
        static float Highest(SeaWaveField f) => Enumerable.Range(0, 40).Max(i => Math.Abs(f.HeightAt(At(0, 91 + 0.1 * i))));
        output.WriteLine($"round the second impact {Highest(two.SeaWaves!):F0} m, without it {Highest(one.SeaWaves!):F0} m");
        Assert.True(Highest(two.SeaWaves!) > 100);
        Assert.True(Highest(one.SeaWaves!) < 1);
        Assert.Equal(before, Water(two), before * 1e-6);
    }

    [Fact]
    public void ADryWorldWithOneSmallSeaKeepsItsWaveInIt()
    {
        // Dry ground but for a basin 2 km deep, some 1500 km across.
        static void Basin(float[] bed)
        {
            for (int j = 0; j < 96; j++)
                for (int i = 0; i < 192; i++)
                {
                    var d = PlanetSurface.DirectionFromLatLon(Math.PI / 2 - (j + 0.5) * Math.PI / 96, -Math.PI + (i + 0.5) * Math.PI / 96);
                    bed[j * 192 + i] = Vector3.Dot(d, At(20, 40)) > Math.Cos(7 * Deg) ? -2000 : 1000;
                }
        }
        using var s = Ocean(true, Basin);
        double before = Water(s);
        s.ApplyImpact(At(-30, -100), Energy(3000), 3000, 2800, gradual: true);
        Assert.Null(s.SeaWaves); // dry ground
        s.ApplyImpact(At(20, 40), Energy(3000), 3000, 2800, gradual: true);
        Assert.NotNull(s.SeaWaves);
        for (int i = 0; i < 24; i++) s.Step(600);
        var sea = s.SeaWaves;
        if (sea != null)
        {
            Assert.Equal(0, sea.HeightAt(At(20, 60)));
            sea.Volume(out double moved);
            Assert.True(Math.Abs(sea.Volume(out _)) < 1e-3 * moved);
        }
        Assert.Equal(before, Water(s), before * 1e-6);
        Assert.True(PlanetSurfaceTestWorlds.AllFinite(s));
    }

    [Fact]
    public void TheCalmSeaIsGivenBack()
    {
        using var s = Ocean(true);
        s.ApplyImpact(At(0, 0), Energy(500), 500, 2800, gradual: true);
        for (int i = 0; i < 60 && s.SeaWaves != null; i++) s.Step(3600);
        Assert.Null(s.SeaWaves);
    }

    [Fact]
    public void SnapshotsAndFilesKeepTheWave()
    {
        using var s = Ocean(true);
        s.ApplyImpact(At(0, 0), Energy(5000), 5000, 2800, gradual: true);
        s.Step(3600);
        var kept = s.Save();
        s.Step(3600);
        float then = s.SeaWaves!.HeightAt(At(0, 12));
        s.Restore(kept);
        s.Step(3600);
        Assert.Equal(then, s.SeaWaves!.HeightAt(At(0, 12)));

        var file = new MemoryStream();
        PlanetSurface.WriteSnapshot(new StateWriter(file), kept);
        using var loaded = new PlanetSurface(R, null, 192, 96, 2) { FineSeaWaves = true };
        loaded.Restore(PlanetSurface.ReadSnapshot(new StateReader(file.ToArray()), 192 * 96));
        Assert.Null(loaded.SeaWaves); // a state written without its sea loads calm
        var sea = new MemoryStream();
        PlanetSurface.WriteSeaWaves(new StateWriter(sea), kept);
        var read = PlanetSurface.ReadSnapshot(new StateReader(file.ToArray()), 192 * 96);
        PlanetSurface.ReadSeaWaves(new StateReader(sea.ToArray()), read);
        using var whole = new PlanetSurface(R, null, 192, 96, 2) { FineSeaWaves = true };
        whole.Restore(read);
        whole.Step(3600);
        Assert.Equal(then, whole.SeaWaves!.HeightAt(At(0, 12)));
        double before = Water(loaded);
        for (int i = 0; i < 10; i++) loaded.Step(1800);
        Assert.Equal(before, Water(loaded), before * 1e-6);
        Assert.True(PlanetSurfaceTestWorlds.AllFinite(loaded));
    }
}
