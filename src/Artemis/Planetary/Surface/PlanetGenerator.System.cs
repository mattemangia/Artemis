using System;

namespace Artemis.Planetary.Surface
{
    public static partial class PlanetGenerator
    {
        private const double AstronomicalUnit = 1.495978707e11, SunMass = 1.989e30, SunRadius = 6.957e8;

        /// <summary>A random star with planets and moons on spaced, Hill-stable orbits.</summary>
        public static StarSystemDescription GenerateSystem(int seed)
        {
            var r = new DeterministicRandom(seed * 40503L + 9);
            // Bottom-heavy stellar masses.
            double star = 0.12 * Math.Pow(2.2 / 0.12, Math.Pow(r.NextDouble(), 1.4));
            double luminosity = star < 0.43 ? 0.23 * Math.Pow(star, 2.3) : star < 2 ? Math.Pow(star, 4) : 1.4 * Math.Pow(star, 3.5);
            double radius = Math.Pow(star, star < 1 ? 0.8 : 0.57);
            var system = new StarSystemDescription
            {
                Name = MakeName(seed * 3 + 1), Seed = seed, StarMass = star * SunMass, StarRadius = radius * SunRadius,
                Luminosity = luminosity, StarTemperature = 5772 * Math.Pow(luminosity / (radius * radius), 0.25)
            };

            int wanted = 3 + r.Next(7);
            double distance = Math.Max(0.05 * Math.Sqrt(luminosity), 6 * radius * SunRadius / AstronomicalUnit) * r.Range(1, 2.5);
            double previousMass = 0, previousAxis = 0, previousE = 0;
            for (int i = 0; i < wanted; i++)
            {
                int bodySeed = unchecked((int)(r.NextULong() & 0x7FFFFFFF));
                var options = RandomFor(luminosity, distance, bodySeed);
                // Red dwarfs do not form giants.
                if (star < 0.45 && options.Archetype == PlanetArchetype.GasGiant) options.Archetype = PlanetArchetype.Ice;
                if (options.Archetype == PlanetArchetype.Asteroid) options.Archetype = PlanetArchetype.Barren;
                var body = Describe(options, ref r);
                body.Eccentricity = Math.Min(0.12, Math.Abs(r.Gaussian()) * 0.03);
                double axis = distance * AstronomicalUnit;
                if (previousAxis > 0)
                {
                    // At least K mutual Hill radii between the apses.
                    double hill = Math.Pow((previousMass + body.Mass) / (3 * system.StarMass), 1.0 / 3) / 2;
                    double k = r.Range(9, 16);
                    double needed = previousAxis * (1 + previousE + k * hill) / Math.Max(0.2, 1 - body.Eccentricity - k * hill);
                    axis = Math.Max(axis, needed);
                    distance = axis / AstronomicalUnit;
                    // The type follows the final orbit.
                    options.Irradiance = 1361 * luminosity / (distance * distance);
                }
                body.SemiMajorAxis = axis;
                body.Inclination = Math.Abs(r.Gaussian()) * 0.025;
                SetAngles(body, ref r);
                AddMoons(system, body, ref r);
                system.Planets.Add(body);
                previousMass = body.Mass;
                previousAxis = axis;
                previousE = body.Eccentricity;
                distance *= r.Range(1.45, 2.2);
            }
            return system;
        }

        private static void SetAngles(OrbitingBody b, ref DeterministicRandom r)
        {
            b.AscendingNode = r.Range(0, 2 * Math.PI);
            b.ArgumentOfPeriapsis = r.Range(0, 2 * Math.PI);
            b.MeanAnomaly = r.Range(0, 2 * Math.PI);
        }

        // Physical values come from the same rules the map generator uses.
        private static OrbitingBody Describe(PlanetGenerationOptions options, ref DeterministicRandom r)
        {
            var p = Resolve(options, 16, 8, out _);
            options.Mass = p.Mass;
            options.RotationPeriod = p.RotationPeriod;
            options.Obliquity = p.Obliquity;
            return new OrbitingBody
            {
                Name = p.Name, Archetype = p.Archetype, Mass = p.Mass, Radius = p.Radius,
                RotationPeriod = p.RotationPeriod, Obliquity = p.Obliquity, Options = options
            };
        }

        private static void AddMoons(StarSystemDescription system, OrbitingBody planet, ref DeterministicRandom r)
        {
            double hill = planet.SemiMajorAxis * (1 - planet.Eccentricity) * Math.Pow(planet.Mass / (3 * system.StarMass), 1.0 / 3);
            bool giant = planet.Mass > 10 * EarthMass;
            int wanted = giant ? 1 + r.Next(5) : r.NextDouble() < 0.35 ? 1 : 0;
            double axis = planet.Radius * r.Range(3.5, 9);
            double previous = 0, previousMass = 0;
            for (int m = 0; m < wanted; m++)
            {
                int seed = unchecked((int)(r.NextULong() & 0x7FFFFFFF));
                double mass = planet.Mass * r.LogRange(1e-6, giant ? 1.5e-4 : 0.012);
                double irradiance = planet.Options.Irradiance;
                var type = irradiance < 250 && r.NextDouble() < 0.6 ? PlanetArchetype.Ice
                    : mass < 1e19 ? PlanetArchetype.Asteroid : PlanetArchetype.Barren;
                var body = Describe(new PlanetGenerationOptions { Seed = seed, Irradiance = irradiance, Archetype = type, Mass = mass }, ref r);
                body.Eccentricity = Math.Abs(r.Gaussian()) * 0.008;
                if (previous > 0)
                {
                    double h = Math.Pow((previousMass + body.Mass) / (3 * planet.Mass), 1.0 / 3) / 2;
                    axis = Math.Max(previous * r.Range(1.4, 1.9), previous * (1 + 12 * h) / Math.Max(0.3, 1 - 12 * h));
                }
                // Outer moons beyond a third of the Hill sphere are not stable.
                if (axis * (1 + body.Eccentricity) > 0.33 * hill) break;
                body.SemiMajorAxis = axis;
                body.Inclination = Math.Abs(r.Gaussian()) * 0.02;
                // Tidally locked.
                body.RotationPeriod = 2 * Math.PI * Math.Sqrt(axis * axis * axis / (PlanetPhysics.Gravitational * (planet.Mass + body.Mass)));
                body.Options.RotationPeriod = body.RotationPeriod;
                SetAngles(body, ref r);
                planet.Moons.Add(body);
                previous = axis;
                previousMass = body.Mass;
                axis *= r.Range(1.4, 1.9);
            }
        }
    }
}
