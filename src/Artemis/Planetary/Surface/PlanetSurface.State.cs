using System;
using System.Numerics;

namespace Artemis.Planetary.Surface
{
    public sealed partial class PlanetSurface
    {
        private const int ScalarCount = 30, MaxCraters = 4096, MaxStars = 64, MaxFronts = 1024;

        /// <summary>Writes a snapshot, including travelling heat fronts and waves.</summary>
        public static void WriteSnapshot(StateWriter w, Snapshot s)
        {
            w.Int(s.Theta.Length);
            foreach (var a in new[] { s.Elevation, s.Initial, s.Theta, s.Biomass, s.Fire, s.Cloud, s.Steam, s.FluxX, s.FluxY })
                w.Array(a, a.Length);
            foreach (var a in new[] { s.Water, s.Ice, s.Lava, s.Gas, s.Condensed, s.Escaped, s.Scalars }) w.Array(a, a.Length);
            w.Int(s.Seed);
            w.Double(s.VolcanicDrift);

            w.Int(s.Craters.Length);
            foreach (var c in s.Craters)
            {
                Write(w, c.Direction);
                w.Double(c.Diameter); w.Double(c.Depth); w.Double(c.MeltVolume); w.Double(c.Energy); w.Double(c.Time); w.Bool(c.InOcean);
            }
            w.Int(s.Stars.Length);
            foreach (var star in s.Stars) { Write(w, star.Direction); w.Double(star.Irradiance); }
            w.Int(s.Fronts.Length);
            foreach (HeatFront f in s.Fronts)
            {
                Write(w, f.Centre);
                w.Double(f.Near); w.Double(f.Local); w.Double(f.Global); w.Double(f.Reach); w.Double(f.Falloff); w.Double(f.Speed); w.Double(f.Age);
            }

            var g = s.Globals;
            foreach (double v in new[]
            {
                g.MeanTemperature, g.MinTemperature, g.MaxTemperature, g.IceFraction, g.OceanFraction, g.MoltenFraction, g.WaterLevel,
                g.SurfacePressure, g.OpticalDepth, g.CloudCover, g.Albedo, g.MagneticField, g.DustOpticalDepth, g.AbsorbedFlux, g.EmittedFlux,
            })
                w.Double(v);
            w.Int((int)g.Classification);
        }

        /// <summary>Reads a snapshot of a grid of <paramref name="cells"/> cells, checking every value.</summary>
        public static Snapshot ReadSnapshot(StateReader r, int cells)
        {
            r.Int(cells, cells);
            var s = new Snapshot
            {
                Elevation = r.Floats(cells), Initial = r.Floats(cells), Theta = r.Floats(cells, 0), Biomass = r.Floats(cells, 0),
                Fire = r.Floats(cells, 0), Cloud = r.Floats(cells), Steam = r.Floats(cells), FluxX = r.Floats(cells), FluxY = r.Floats(cells),
                Water = r.Doubles(cells, 0), Ice = r.Doubles(cells, 0), Lava = r.Doubles(cells, 0), Gas = r.Doubles(6, 0),
                Condensed = r.Doubles(6), Escaped = r.Doubles(6), Scalars = r.Array<double>(ScalarCount),
                Seed = r.Int(int.MinValue, int.MaxValue), VolcanicDrift = r.Double(),
            };
            // The scalar list holds one value that may be infinite: the rotation period of a body that does not spin.
            foreach (double v in s.Scalars)
                if (double.IsNaN(v)) throw StateReader.Bad("number not finite");

            var craters = new SurfaceCrater[r.Count(MaxCraters, 53)];
            for (int i = 0; i < craters.Length; i++)
                craters[i] = new SurfaceCrater
                {
                    Direction = ReadDirection(r), Diameter = r.Double(), Depth = r.Double(), MeltVolume = r.Double(),
                    Energy = r.Double(), Time = r.Double(), InOcean = r.Bool(),
                };
            var stars = new StarLight[r.Count(MaxStars, 20)];
            for (int i = 0; i < stars.Length; i++)
            {
                var direction = ReadDirection(r);
                stars[i] = new StarLight { Direction = direction, Irradiance = r.Range(0, 1e30) };
            }
            var fronts = new object[r.Count(MaxFronts, 68)];
            for (int i = 0; i < fronts.Length; i++)
                fronts[i] = new HeatFront
                {
                    Centre = ReadDirection(r), Near = r.Range(0, 10), Local = r.Double(), Global = r.Double(), Reach = r.Range(1e-9, 10),
                    Falloff = r.Range(0, 100), Speed = r.Range(1e-12, 1e12), Age = r.Range(0, 1e18),
                };
            s.Craters = craters;
            s.Stars = stars;
            s.Fronts = fronts;
            s.Globals = new PlanetGlobals
            {
                MeanTemperature = r.Double(), MinTemperature = r.Double(), MaxTemperature = r.Double(), IceFraction = r.Double(),
                OceanFraction = r.Double(), MoltenFraction = r.Double(), WaterLevel = r.Double(), SurfacePressure = r.Double(),
                OpticalDepth = r.Double(), CloudCover = r.Double(), Albedo = r.Double(), MagneticField = r.Double(),
                DustOpticalDepth = r.Double(), AbsorbedFlux = r.Double(), EmittedFlux = r.Double(),
                Classification = (PlanetClass)r.Int(0, 255),
                // Older saves held the dust alone; the next step works these out.
                SunlightThroughVeil = 1,
            };
            return s;
        }

        private static void Write(StateWriter w, Vector3 v) { w.Float(v.X); w.Float(v.Y); w.Float(v.Z); }

        private static Vector3 ReadDirection(StateReader r) => new Vector3(r.Float(), r.Float(), r.Float());
    }
}
