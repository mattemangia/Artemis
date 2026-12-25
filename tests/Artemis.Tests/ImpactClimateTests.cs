using System.Numerics;
using Artemis.Planetary;
using Artemis.Planetary.Surface;
using Xunit.Abstractions;
using static Artemis.Tests.PlanetSurfaceTestWorlds;

namespace Artemis.Tests;

public class ImpactClimateTests
{
    private const double Month = 30 * Day;
    private readonly ITestOutputHelper _out;
    public ImpactClimateTests(ITestOutputHelper output) => _out = output;

    // A settled world and its untouched twin.
    private static (PlanetSurface Hit, PlanetSurface Twin) Pair(Func<PlanetSurface> make)
    {
        var hit = make();
        Run(hit, Month, 120);
        var twin = make();
        twin.Restore(hit.Save());
        return (hit, twin);
    }

    private static PlanetSurface SmallEarth() => Earth(width: 96, height: 48);

    private double Change(string label, PlanetSurface hit, PlanetSurface twin)
    {
        double dt = hit.Globals.MeanTemperature - twin.Globals.MeanTemperature;
        _out.WriteLine($"{label}: {dt:F2} K, veil {hit.Globals.DustOpticalDepth:F3}");
        return dt;
    }

    private static void Together(PlanetSurface a, PlanetSurface b, int months)
    {
        for (int i = 0; i < months; i++)
        {
            a.Step(Month);
            b.Step(Month);
        }
    }

    [Fact]
    public void ChicxulubWinterLastsYearsAndEnds()
    {
        var (hit, twin) = Pair(SmallEarth);
        using var a = hit;
        using var b = twin;
        var chicxulub = PlanetSurface.DirectionFromLatLon(21.3 * Math.PI / 180, -89.5 * Math.PI / 180);
        hit.ApplyImpact(chicxulub, 4e23, 5000, 2700);
        Together(hit, twin, 36);
        double winter = Change("3 years", hit, twin);
        // Brugger et al. 2017: 26 K; Senel et al. 2023: up to 15 K.
        Assert.InRange(winter, -30, -8);
        Together(hit, twin, 21 * 12);
        double later = Change("24 years", hit, twin);
        Assert.True(later > 0.6 * winter, "the world warms again");
        Assert.True(hit.Globals.DustOpticalDepth < 0.01);
    }

    [Fact]
    public void ALongStepInAWinterKeepsTheSeasonsAveraged()
    {
        var (jump, walk) = Pair(SmallEarth);
        using var a = jump;
        using var b = walk;
        // Northern winter where the sun stands: a step of years must not keep it there.
        foreach (var s in new[] { jump, walk })
        {
            SetDistance(s, 1, 0.4091, 1.5 * Math.PI);
            s.Environment.OrbitalPeriod = Year;
            s.ApplyImpact(Vector3.UnitX, 4e23, 5000, 2700);
        }
        jump.Step(9 * Year);
        for (int i = 0; i < 18; i++) walk.Step(Year / 2);
        _out.WriteLine($"one step {jump.Globals.MeanTemperature:F1} K, half years {walk.Globals.MeanTemperature:F1} K");
        Assert.InRange(jump.Globals.MeanTemperature - walk.Globals.MeanTemperature, -5, 5);
    }

    [Fact]
    public void TheSpeedOfTimeDoesNotDecideTheWinter()
    {
        var (jump, walk) = Pair(SmallEarth);
        using var a = jump;
        using var b = walk;
        using var crawl = SmallEarth();
        crawl.Restore(jump.Save());
        // Each world's year goes by under its own sun, told its season as the game does.
        void Go(PlanetSurface s, double step, double until)
        {
            double start = s.Time, done = 0;
            while (done < until - 1)
            {
                double dt = Math.Min(step, until - done);
                done += dt;
                double phase = 2 * Math.PI * (done / Year % 1);
                SetDistance(s, 1, 0.4091, phase);
                s.Environment.OrbitalPeriod = Year;
                s.Environment.SeasonPhase = phase;
                s.Step(dt);
            }
        }
        foreach (var s in new[] { jump, walk, crawl }) s.ApplyImpact(Vector3.UnitX, 4e23, 5000, 2700);
        Go(jump, 2 * Year, 2 * Year);
        Go(walk, 30 * Day, 2 * Year);
        Go(crawl, 0.6 * Day, 2 * Year);
        _out.WriteLine($"{jump.Globals.MeanTemperature:F4} {walk.Globals.MeanTemperature:F4} {crawl.Globals.MeanTemperature:F4} K, ice {jump.Globals.IceFraction:F3} {walk.Globals.IceFraction:F3} {crawl.Globals.IceFraction:F3}");
        Assert.Equal(jump.Globals.MeanTemperature, walk.Globals.MeanTemperature, 0.5);
        // Steps shorter than a day follow the first weeks more closely.
        Assert.Equal(jump.Globals.MeanTemperature, crawl.Globals.MeanTemperature, 1.5);
        Assert.Equal(jump.Globals.IceFraction, walk.Globals.IceFraction, 0.02);
    }

    [Fact]
    public void NuclearWinterFollowsTheSoot()
    {
        double Coldest(double soot)
        {
            var (hit, twin) = Pair(SmallEarth);
            using var a = hit;
            using var b = twin;
            hit.AddSoot(soot);
            double coldest = 0;
            for (int year = 1; year <= 4; year++)
            {
                Together(hit, twin, 12);
                coldest = Math.Min(coldest, Change($"{soot:G2} kg, year {year}", hit, twin));
            }
            return coldest;
        }
        // Robock et al. 2007: 1.25 K for 5 Tg, 7 to 8 K for 150 Tg; Coupe et al. 2019 about 9 K.
        Assert.InRange(Coldest(5e9), -2, -0.7);
        Assert.InRange(Coldest(1.5e11), -11, -5);
    }

    [Fact]
    public void ASingleBombChangesNoClimate()
    {
        var (hit, twin) = Pair(SmallEarth);
        using var a = hit;
        using var b = twin;
        // 100 kt at the ground: thermal, fire and crater radii of a few kilometres at most.
        var blast = new SurfaceBlast(100 * 4.184e12, SurfaceBlastHeight.Ground, 4000, 300, 70, 0);
        hit.ApplyBlast(PlanetSurface.DirectionFromLatLon(0.7, 0.2), blast);
        Together(hit, twin, 1);
        Assert.InRange(Change("1 month", hit, twin), -0.05, 0.05);
    }

    [Fact]
    public void ASingleBombOnAThinAirChangesNothingItsTwinCanTell()
    {
        var (hit, twin) = Pair(() => Mars(96, 48));
        using var a = hit;
        using var b = twin;
        var blast = new SurfaceBlast(100 * 4.184e12, SurfaceBlastHeight.Ground, 4000, 300, 70, 0);
        hit.ApplyBlast(PlanetSurface.DirectionFromLatLon(0.7, 0.2), blast);
        for (int month = 0; month < 24; month++)
        {
            twin.Shadow(hit);
            Together(hit, twin, 1);
        }
        Assert.InRange(Change("2 years", hit, twin), -0.05, 0.05);
    }

    [Fact]
    public void AnAirlessWorldOnlyWarmsWhereItWasHit()
    {
        var (hit, twin) = Pair(() => Moon(96, 48));
        using var a = hit;
        using var b = twin;
        hit.ApplyImpact(Vector3.UnitX, 4e23, 5000, 2700);
        hit.DeliverWater(Vector3.UnitX, 0.05, 2e14);
        Assert.Equal(0, hit.Globals.DustOpticalDepth);
        Together(hit, twin, 12);
        Assert.InRange(Change("1 year", hit, twin), -0.3, 0.3);
        Assert.True(hit.Globals.SurfacePressure < 1, "the comet's cloud is gone");
    }

    [Fact]
    public void MarsChangesLittleAndRecovers()
    {
        var (hit, twin) = Pair(() => Mars(96, 48));
        using var a = hit;
        using var b = twin;
        hit.ApplyImpact(Vector3.UnitX, 4e23, 5000, 2700);
        Assert.True(hit.BuriedCarbonDioxide > 0);
        twin.Shadow(hit);
        Together(hit, twin, 1);
        Assert.InRange(Change("1 month", hit, twin), -15, 3);
        Together(hit, twin, 119);
        Assert.InRange(Change("10 years", hit, twin), -1, 1);
        Assert.InRange(hit.Globals.SurfacePressure / twin.Globals.SurfacePressure, 1, 1.3);
    }

    [Fact]
    public void VenusHardlyNotices()
    {
        PlanetSurface Venus()
        {
            var env = new PlanetEnvironment
            {
                Gravity = 8.87, RotationPeriod = 243 * Day, CoreHeatFlux = 0.03, EscapeVelocity = 10360,
                CoreTemperature = 4000, RockAlbedo = 0.15
            };
            var s = new PlanetSurface(6.0518e6, env, 96, 48);
            s.GenerateTerrain(11, 3000, 0);
            env.Stars.Add(Artemis.Planetary.Surface.StarLight.FromSeason(0.05, 0, 1361 / (0.723 * 0.723)));
            s.SetGas(PlanetGas.CO2, 4.6e20);
            s.SetGas(PlanetGas.N2, 1.6e19);
            s.SetTemperature(735);
            return s;
        }
        var (hit, twin) = Pair(Venus);
        using var a = hit;
        using var b = twin;
        hit.ApplyImpact(Vector3.UnitX, 4e23, 5000, 2700);
        Together(hit, twin, 120);
        Assert.InRange(Change("10 years", hit, twin), -2, 2);
    }

    [Fact]
    public void WinterSurvivesSaving()
    {
        var (hit, spare) = Pair(SmallEarth);
        using var a = hit;
        using var b = spare;
        hit.ApplyImpact(Vector3.UnitX, 4e23, 5000, 2700);
        Run(hit, Month, 18);
        var stream = new MemoryStream();
        var saved = hit.Save();
        var w = new StateWriter(stream);
        PlanetSurface.WriteClimate(w, saved);
        var copy = hit.Save();
        PlanetSurface.ReadClimate(new StateReader(stream.ToArray()), copy);
        using var restored = SmallEarth();
        restored.Restore(copy);
        Assert.Equal(hit.Veil.Total, restored.Veil.Total, 12);
        Assert.Equal(hit.Globals.SunlightThroughVeil, restored.Globals.SunlightThroughVeil, 0.01);
        Run(hit, Month, 12);
        Run(restored, Month, 12);
        // A restored surface is not bit for bit the same (some maps are kept as floats): the weather drifts by 0.01 K.
        Assert.Equal(hit.Globals.MeanTemperature, restored.Globals.MeanTemperature, 0.05);
    }

    private static CelestialBody World(PlanetarySystem sys, CelestialBody sun, string name, double phase)
    {
        var b = new CelestialBody
        {
            Name = name, Kind = BodyKind.Rocky, Mass = 5.97e24, Radius = 6.371e6,
            Albedo = 0.3, Greenhouse = 0.62, SurfaceTemperature = 288
        };
        b.SetWaterMass(1.4e21);
        b.SetAtmosphereMass(5.15e18);
        PlanetaryPresets.SetOrbit(b, sun, Kepler.AU, 0, 0, 0, 0, phase);
        return sys.Add(b, false);
    }

    [Fact]
    public void WithoutASurfaceTheOutcomeIsAboutTheSame()
    {
        var sys = new PlanetarySystem();
        var sun = sys.Add(PlanetaryPresets.Sun(), false);
        var sooty = World(sys, sun, "one", 0);
        var same = World(sys, sun, "another name", Math.PI);
        sys.Advance(5 * Kepler.Year);
        double start = sooty.SurfaceTemperature;
        var soot = new AerosolVeil { Soot = 1.5e11 * ImpactClimate.SootExtinction / (4 * Math.PI * 6.371e6 * 6.371e6) };
        PlanetarySystem.StrikeClimate(sooty, 1e19, soot);
        PlanetarySystem.StrikeClimate(same, 1e19, soot);
        sys.Advance(3 * Kepler.Year);
        _out.WriteLine($"lumped, 3 years after 150 Tg: {sooty.SurfaceTemperature - start:F2} K");
        // The surface model: about 9 K (see NuclearWinterFollowsTheSoot).
        Assert.InRange(sooty.SurfaceTemperature - start, -11, -6);
        Assert.Equal(sooty.ClimateAnomaly, same.ClimateAnomaly, 0.1);

        var stream = new MemoryStream();
        sys.WriteState(new StateWriter(stream));
        var read = PlanetarySystem.ReadState(new StateReader(stream.ToArray()));
        var copy = read.Bodies.First(x => x.Name == "one");
        Assert.Equal(sooty.Veil.Soot, copy.Veil.Soot, 12);
        Assert.Equal(sooty.ClimateAnomaly, copy.ClimateAnomaly, 12);
        for (int year = 0; year < 30; year++) read.Advance(Kepler.Year);
        _out.WriteLine($"after 33 years: {copy.SurfaceTemperature - start:F2} K");
        Assert.InRange(copy.SurfaceTemperature - start, -0.5, 0.5);
    }
}
