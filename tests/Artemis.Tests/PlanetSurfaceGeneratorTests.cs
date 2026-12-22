using Artemis.Planetary.Surface;
using Xunit.Abstractions;

namespace Artemis.Tests;

public class PlanetSurfaceGeneratorTests
{
    private readonly ITestOutputHelper _out;
    public PlanetSurfaceGeneratorTests(ITestOutputHelper output) => _out = output;

    public static IEnumerable<object[]> Archetypes() =>
        Enum.GetValues<PlanetArchetype>().Where(a => a != PlanetArchetype.Random).Select(a => new object[] { a });

    private static PlanetGenerationOptions Options(PlanetArchetype a, int seed = 5, int width = 256) => new()
    {
        Seed = seed, Archetype = a, Width = width, Height = width / 2, GenerateEmission = true, GenerateRoughness = true
    };

    [Theory]
    [MemberData(nameof(Archetypes))]
    public void EveryArchetypeIsDeterministicFiniteAndSeamless(PlanetArchetype archetype)
    {
        var one = Options(archetype);
        one.MaxThreads = 1;
        var four = Options(archetype);
        four.MaxThreads = 4;
        var a = PlanetGenerator.Generate(one);
        var b = PlanetGenerator.Generate(four);
        Assert.Equal(a.Name, b.Name);
        Assert.Equal(a.Mass, b.Mass);
        Assert.Equal(a.Heights, b.Heights);
        Assert.Equal(a.Albedo, b.Albedo);
        Assert.Equal(a.Emission, b.Emission);
        Assert.Equal(a.Roughness, b.Roughness);
        Assert.All(a.Heights, h => Assert.True(float.IsFinite(h)));
        Assert.True(a.Radius > 0 && a.Gravity > 0 && a.Name.Length >= 3);
        var other = PlanetGenerator.Generate(Options(archetype, 6));
        Assert.NotEqual(a.Albedo, other.Albedo);

        // Seam: the step from the last to the first column is like any other step between neighbours.
        double seam = 0, inner = 0;
        for (int j = 0; j < a.Height; j++)
            for (int c = 0; c < 3; c++)
            {
                int row = j * a.Width * 4 + c;
                seam += Math.Abs(a.Albedo[row] - a.Albedo[row + (a.Width - 1) * 4]);
                for (int i = 1; i < a.Width; i++) inner += Math.Abs(a.Albedo[row + i * 4] - a.Albedo[row + (i - 1) * 4]);
            }
        inner /= a.Width - 1;
        Assert.True(seam <= inner * 1.6 + a.Height, $"seam {seam:F0} vs typical {inner:F0}");
        // No pole pinching: the polar row is nearly uniform rather than a fan of streaks.
        double polar = 0;
        for (int i = 1; i < a.Width; i++) polar += Math.Abs(a.Albedo[i * 4] - a.Albedo[(i - 1) * 4]);
        Assert.True(polar / a.Width < 25, $"polar roughness {polar / a.Width:F1}");
    }

    private static double OceanArea(GeneratedPlanet p)
    {
        double wet = 0, total = 0;
        for (int j = 0; j < p.Height; j++)
        {
            double area = Math.Cos(Math.PI / 2 - (j + 0.5) * Math.PI / p.Height);
            for (int i = 0; i < p.Width; i++)
            {
                if (p.Heights[j * p.Width + i] <= 0) wet += area;
                total += area;
            }
        }
        return wet / total;
    }

    [Theory]
    [InlineData(0.15, 1)]
    [InlineData(0.5, 2)]
    [InlineData(0.71, 3)]
    [InlineData(0.93, 4)]
    public void RequestedOceanFractionIsRespected(double fraction, int seed)
    {
        var o = Options(PlanetArchetype.EarthLike, seed, 512);
        o.OceanFraction = fraction;
        var p = PlanetGenerator.Generate(o);
        Assert.Equal(fraction, OceanArea(p), 0.03);
        using var s = p.CreateSurface(128, 64);
        Assert.Equal(fraction, s.Globals.OceanFraction + s.Globals.IceFraction * fraction, 0.12);
    }

    [Fact]
    public void ReliefAndRadiusFollowPhysics()
    {
        GeneratedPlanet Make(double earthMasses, PlanetArchetype a = PlanetArchetype.Barren)
        {
            var o = Options(a, 11);
            o.Mass = earthMasses * 5.972e24;
            o.CraterDensity = 0;
            o.PlateCount = 0;
            o.HotspotCount = 0;
            o.Roughness = 0.5;
            o.IronFraction = 0.32;
            return PlanetGenerator.Generate(o);
        }
        var small = Make(0.01);
        var large = Make(3);
        double Range(GeneratedPlanet p) => p.Heights.Max() - p.Heights.Min();
        _out.WriteLine($"relief {Range(small):F0} m at g={small.Gravity:F2}, {Range(large):F0} m at g={large.Gravity:F2}");
        Assert.True(large.Radius > small.Radius * 3);
        Assert.True(Range(small) > 1.5 * Range(large));
        Assert.InRange(Range(Make(1)), 3000, 30000);
        var asteroid = Make(1e-9, PlanetArchetype.Asteroid);
        Assert.True(Range(asteroid) > 0.15 * asteroid.Radius, "irregular shape");
        Assert.True(Range(asteroid) < asteroid.Radius);
        Assert.Equal(0, asteroid.SurfacePressure);
        Assert.InRange(Make(1, PlanetArchetype.EarthLike).Radius, 0.97 * 6.371e6, 1.03 * 6.371e6);
    }

    [Fact]
    public void AtmosphereAndWaterDependOnGravityAndSunlight()
    {
        var moon = Options(PlanetArchetype.EarthLike);
        moon.Mass = 7.3e22;
        moon.Irradiance = 1361;
        var p = PlanetGenerator.Generate(moon);
        Assert.Equal(0, p.SurfacePressure);
        Assert.Equal(0, p.OceanFraction);
        var far = PlanetGenerator.Generate(new PlanetGenerationOptions { Seed = 1, Archetype = PlanetArchetype.EarthLike, Irradiance = 100, Width = 64, Height = 32 });
        Assert.True(far.OceanFrozen);
    }

    [Theory]
    [InlineData(PlanetArchetype.EarthLike)]
    [InlineData(PlanetArchetype.Toxic)]
    [InlineData(PlanetArchetype.Lava)]
    [InlineData(PlanetArchetype.GasGiant)]
    public void GeneratedPlanetRunsAsASurface(PlanetArchetype archetype)
    {
        var o = Options(archetype);
        o.Irradiance = archetype == PlanetArchetype.Toxic ? 2600 : archetype == PlanetArchetype.Lava ? 60000 : 1361;
        var p = PlanetGenerator.Generate(o);
        using var s = p.CreateSurface(96, 48);
        double water = s.Ledger().TotalWater;
        PlanetSurfaceTestWorlds.Run(s, 3.156e7 / 12, 60);
        _out.WriteLine($"{archetype}: estimate {p.SurfaceTemperature:F0} K, simulated {s.Globals.MeanTemperature:F0} K {s.Globals.Classification}");
        Assert.True(PlanetSurfaceTestWorlds.AllFinite(s));
        Assert.Equal(water, s.Ledger().TotalWater - s.Ledger().WaterOutgassed, Math.Max(1e9, water * 1e-5));
        if (archetype == PlanetArchetype.EarthLike) Assert.InRange(s.Globals.MeanTemperature, 270, 305);
        if (archetype == PlanetArchetype.Toxic) Assert.True(s.Globals.MeanTemperature > 600);
        if (archetype == PlanetArchetype.Lava) Assert.True(s.Globals.MeanTemperature > 800);
    }

    [Fact]
    public void GeneratedSystemsAreHillStable()
    {
        const double G = 6.6743e-11;
        int planets = 0, moons = 0;
        for (int seed = 0; seed < 200; seed++)
        {
            var sys = PlanetGenerator.GenerateSystem(seed);
            Assert.NotEmpty(sys.Planets);
            for (int i = 0; i < sys.Planets.Count; i++)
            {
                var p = sys.Planets[i];
                planets++;
                Assert.True(p.SemiMajorAxis * (1 - p.Eccentricity) > 2 * sys.StarRadius);
                if (i > 0) CheckPair(sys.Planets[i - 1], p, sys.StarMass);
                double hill = p.SemiMajorAxis * (1 - p.Eccentricity) * Math.Cbrt(p.Mass / (3 * sys.StarMass));
                for (int m = 0; m < p.Moons.Count; m++)
                {
                    var moon = p.Moons[m];
                    moons++;
                    Assert.True(moon.SemiMajorAxis * (1 - moon.Eccentricity) > 2.4 * p.Radius, "outside the Roche limit");
                    Assert.True(moon.SemiMajorAxis * (1 + moon.Eccentricity) < 0.4 * hill, "inside the Hill sphere");
                    Assert.True(moon.RotationPeriod * moon.RotationPeriod * G * (p.Mass + moon.Mass) > 0);
                    if (m > 0) CheckPair(p.Moons[m - 1], moon, p.Mass);
                }
            }
        }
        _out.WriteLine($"{planets} planets and {moons} moons");
        Assert.True(planets > 600 && moons > 100);
        var again = PlanetGenerator.GenerateSystem(42);
        Assert.Equal(again.Planets.Select(p => p.SemiMajorAxis), PlanetGenerator.GenerateSystem(42).Planets.Select(p => p.SemiMajorAxis));

        static void CheckPair(OrbitingBody inner, OrbitingBody outer, double centralMass)
        {
            double mutual = (inner.SemiMajorAxis + outer.SemiMajorAxis) / 2 * Math.Cbrt((inner.Mass + outer.Mass) / (3 * centralMass));
            double gap = outer.SemiMajorAxis * (1 - outer.Eccentricity) - inner.SemiMajorAxis * (1 + inner.Eccentricity);
            Assert.True(gap > 3.5 * mutual, $"gap {gap / mutual:F1} mutual Hill radii");
        }
    }

    [Fact]
    public void DistanceSelectsPlausibleTypes()
    {
        for (int seed = 0; seed < 60; seed++)
        {
            var hot = PlanetGenerator.RandomFor(1, 0.08, seed).Archetype;
            var cold = PlanetGenerator.RandomFor(1, 12, seed).Archetype;
            Assert.NotEqual(PlanetArchetype.EarthLike, hot);
            Assert.NotEqual(PlanetArchetype.Ice, hot);
            Assert.NotEqual(PlanetArchetype.Lava, cold);
            Assert.NotEqual(PlanetArchetype.EarthLike, cold);
        }
    }

    [Fact]
    public async Task AsyncGenerationCanBeCancelled()
    {
        using var source = new CancellationTokenSource();
        source.Cancel();
        await Assert.ThrowsAnyAsync<OperationCanceledException>(() => PlanetGenerator.GenerateAsync(Options(PlanetArchetype.EarthLike), source.Token));
        var p = await PlanetGenerator.GenerateAsync(Options(PlanetArchetype.Desert));
        Assert.Equal(256 * 128 * 4, p.Albedo.Length);
    }
}
