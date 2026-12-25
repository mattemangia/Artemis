using Artemis.Core;
using Artemis.Planetary;

namespace Artemis.Tests;

/// <summary>Two moons of one planet under long steps: their paths are curves.</summary>
public class SiblingMoonTests
{
    private static (PlanetarySystem System, CelestialBody Planet) Giant()
    {
        var sys = new PlanetarySystem { MaxStep = Kepler.Day, BlockingPreparation = true };
        var planet = sys.Add(new CelestialBody { Name = "giant", Kind = BodyKind.GasGiant, Mass = 1.898e27, Radius = 6.99e7 }, false);
        return (sys, planet);
    }

    private static CelestialBody Moon(PlanetarySystem sys, CelestialBody planet, string name, double a, double phase)
    {
        var m = new CelestialBody { Name = name, Kind = BodyKind.Moon, Mass = 8.9e22, Radius = 1.8e6 };
        PlanetaryPresets.SetOrbit(m, planet, a, 0, 0, 0, 0, phase);
        m.Primary = planet;
        return sys.Add(m, false);
    }

    [Fact]
    public void MoonsOnSeparateOrbitsNeverMeet()
    {
        var (sys, planet) = Giant();
        Moon(sys, planet, "inner", 4.217e8, 0);
        Moon(sys, planet, "outer", 6.711e8, 2);
        Moon(sys, planet, "far", 1.07e9, 4);
        for (int month = 0; month < 36; month++) sys.Advance(30 * Kepler.Day, 100000);
        Assert.Equal(4, sys.Bodies.Count);
        Assert.Empty(sys.Clusters);
    }

    [Fact]
    public void MoonsThatShareAnOrbitStillCollide()
    {
        var (sys, planet) = Giant();
        Moon(sys, planet, "one", 5e8, 0);
        var other = Moon(sys, planet, "two", 5e8, 0.3);
        // The same circle, the other way round.
        other.Velocity = planet.Velocity - (other.Velocity - planet.Velocity);
        for (int day = 0; day < 30 && sys.Clusters.Count == 0 && sys.Bodies.Count == 3; day++) sys.Advance(Kepler.Day);
        Assert.True(sys.Clusters.Count > 0 || sys.Bodies.Count != 3);
    }
}
