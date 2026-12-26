using Artemis.Core;
using Artemis.Planetary;
using Artemis.Planetary.Surface;
using Xunit;

namespace Artemis.Tests;

public class HabitableZoneTests
{
    private const double AU = HabitableZone.AstronomicalUnit;

    // Conservative edges (runaway and maximum greenhouse) in AU against values published from the same fits:
    // the Sun (Kopparapu et al. 2013/2014), Proxima Centauri (Anglada-Escudé et al. 2016) and Kepler-186
    // (Quintana et al. 2014), both M dwarfs.
    [Theory]
    [InlineData(1.0, 5780, 0.950, 1.676, 0.01)]
    [InlineData(0.00155, 3050, 0.042, 0.082, 0.05)]
    [InlineData(0.0412, 3788, 0.22, 0.40, 0.05)]
    public void ConservativeEdgesMatchPublishedValues(double luminosity, double temperature, double inner, double outer,
        double within)
    {
        var z = HabitableZone.Of(luminosity * Stars.SolarLuminosity, temperature);
        Assert.Equal(inner, z.Inner / AU, inner * within);
        Assert.Equal(outer, z.Outer / AU, outer * within);
    }

    [Fact]
    public void OptimisticEdgesOfTheSun()
    {
        var z = HabitableZone.Of(Stars.SolarLuminosity, 5780);
        Assert.Equal(0.750, z.OptimisticInner / AU, 0.005);
        Assert.Equal(1.768, z.OptimisticOuter / AU, 0.005);
    }

    // A K star against its planets: Kepler-62e and 62f are published as habitable zone planets receiving 1.2 and
    // 0.41 times the light of the Earth (Borucki et al. 2013), at 4925 K.
    [Fact]
    public void KeplerSixtyTwoPlanetsAreInTheZone()
    {
        const double teff = 4925;
        Assert.InRange(1.2, HabitableZone.EffectiveFlux(1, teff), HabitableZone.EffectiveFlux(0, teff));
        Assert.InRange(0.41, HabitableZone.EffectiveFlux(2, teff), HabitableZone.EffectiveFlux(1, teff));
    }

    // Redder light is taken up better by water and ice: each limit needs more flux from a hotter star.
    [Fact]
    public void HotterStarsAllowMoreFlux()
    {
        for (int limit = 0; limit < 4; limit++)
        {
            double m = HabitableZone.EffectiveFlux(limit, 3000), k = HabitableZone.EffectiveFlux(limit, 4600),
                g = HabitableZone.EffectiveFlux(limit, 5780), f = HabitableZone.EffectiveFlux(limit, 6500);
            Assert.True(m < k && k < g && g < f);
            Assert.Equal(f < 2.2 ? HabitableZone.EffectiveFlux(limit, 7200) : 0, HabitableZone.EffectiveFlux(limit, 30000));
        }
    }

    [Fact]
    public void TwoStarsAddTheirLightAndCompactOnesGiveNone()
    {
        var a = Stars.Create(Stars.SolarMass);
        var b = Stars.Create(Stars.SolarMass);
        var one = HabitableZone.Of(new[] { a });
        var two = HabitableZone.Of(new[] { a, b });
        Assert.Equal(one.Inner * System.Math.Sqrt(2), two.Inner, 1.0);
        Stars.Apply(b, StellarStage.NeutronStar);
        Assert.Equal(one.Inner, HabitableZone.Of(new[] { a, b }).Inner, 1.0);
        Stars.Apply(b, StellarStage.BlackHole);
        Assert.Equal(one.Outer, HabitableZone.Of(new[] { a, b }).Outer, 1.0);
    }

    [Fact]
    public void PlacesAroundTheSun()
    {
        var sun = Stars.Create(Stars.SolarMass);
        HabitablePlace At(double au) => HabitableZone.At(new Vector3D(au * AU, 0, 0), new[] { sun });
        Assert.Equal(HabitableRange.TooHot, At(0.5).Range);
        Assert.Equal(HabitableRange.InnerEdge, At(0.85).Range);
        Assert.Equal(HabitableRange.Inside, At(1.0).Range);
        Assert.Equal(HabitableRange.OuterEdge, At(1.72).Range);
        Assert.Equal(HabitableRange.TooCold, At(2.5).Range);
        Assert.InRange(At(0.96).Depth, 0, 0.05);
        Assert.InRange(At(1.66).Depth, 0.95, 1);
    }
}

public class OrbitAirTests
{
    [Fact]
    public void AWetWorldGetsMoreCarbonTheFartherItIs()
    {
        var earth = new PlanetGenerationOptions { Seed = 3, Archetype = PlanetArchetype.EarthLike };
        var near = PlanetGenerator.ForOrbit(earth, 1400, true);
        var far = PlanetGenerator.ForOrbit(earth, 350, true);
        Assert.True(far.SurfacePressure > near.SurfacePressure);
        Assert.True(far.Atmosphere!.Value.CO2 > 10 * near.Atmosphere!.Value.CO2);
        Assert.InRange(far.SurfacePressure!.Value, 1e5, 5e5);
        Assert.Equal(288, PlanetGenerator.Generate(Small(far)).SurfaceTemperature);
        // The options given are not touched.
        Assert.Null(earth.SurfacePressure);
    }

    [Fact]
    public void WithoutAdaptingOnlyTheLightChangesAndADryTypeStaysDry()
    {
        var earth = new PlanetGenerationOptions { Seed = 3, Archetype = PlanetArchetype.EarthLike, SurfacePressure = 2e5 };
        var moved = PlanetGenerator.ForOrbit(earth, 600, false);
        Assert.Equal((600.0, 2e5, null), (moved.Irradiance, moved.SurfacePressure!.Value, moved.Atmosphere));
        var desert = PlanetGenerator.ForOrbit(new PlanetGenerationOptions { Archetype = PlanetArchetype.Desert }, 600, true);
        Assert.Null(desert.Atmosphere);
        var random = PlanetGenerator.ForOrbit(new PlanetGenerationOptions { Seed = 11, Archetype = PlanetArchetype.Random }, 900, true);
        Assert.True(PlanetGenerator.CanHoldSeas(random.Archetype));
    }

    private static PlanetGenerationOptions Small(PlanetGenerationOptions o)
    {
        o.Width = 64;
        o.Height = 32;
        return o;
    }
}
