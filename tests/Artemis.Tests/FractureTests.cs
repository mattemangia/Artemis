using Artemis.Bodies;
using Artemis.Core;
using Artemis.Destruction;

namespace Artemis.Tests;

public class FractureTests
{
    static ConvexPolyhedron UnitBox() => ConvexPolyhedron.Box(new Vector3D(-0.5, -0.5, -0.5), new Vector3D(0.5, 0.5, 0.5));

    static Func<double> Rng(int seed) => new Random(seed).NextDouble;

    static double Area(ConvexPolyhedron p, Func<ConvexFace, bool> which)
    {
        double sum = 0;
        foreach (var f in p.Faces)
        {
            if (!which(f)) continue;
            var o = p.Vertices[f.Indices[0]];
            for (int i = 2; i < f.Indices.Length; i++)
                sum += Vector3D.Dot(f.Normal, Vector3D.Cross(p.Vertices[f.Indices[i - 1]] - o, p.Vertices[f.Indices[i]] - o)) / 2;
        }
        return sum;
    }

    [Fact]
    public void Box_has_the_right_volume_centre_and_outward_faces()
    {
        var box = ConvexPolyhedron.Box(new Vector3D(1, 2, 3), new Vector3D(3, 5, 7));
        Assert.Equal(24, box.Volume, 9);
        Assert.Equal(2, box.Centroid.X, 9);
        Assert.Equal(3.5, box.Centroid.Y, 9);
        Assert.Equal(5, box.Centroid.Z, 9);
        Assert.All(box.Faces, f => Assert.True(Vector3D.Dot(f.Normal, box.Vertices[f.Indices[0]] - box.Centroid) > 0));
        Assert.True(box.Contains(new Vector3D(2, 3, 4)));
        Assert.False(box.Contains(new Vector3D(0.9, 3, 4)));
    }

    [Fact]
    public void Clip_keeps_the_inner_half_and_tags_the_cut()
    {
        var half = UnitBox().Clip(new Vector3D(2, 0, 0), 0, -7)!;
        Assert.Equal(0.5, half.Volume, 12);
        Assert.Equal(-0.25, half.Centroid.X, 12);
        var cut = Assert.Single(half.Faces, f => f.Tag == -7);
        Assert.Equal(4, cut.Indices.Length);
        Assert.Equal(1, cut.Normal.X, 12);
    }

    [Fact]
    public void Clip_away_from_the_solid_changes_nothing_or_removes_everything()
    {
        var box = UnitBox();
        Assert.Same(box, box.Clip(new Vector3D(0, 1, 0), 0.5));
        Assert.Null(box.Clip(new Vector3D(0, 1, 0), -0.5));
    }

    [Fact]
    public void Corner_cut_gives_a_triangle_and_the_exact_volume()
    {
        var cut = UnitBox().Clip(new Vector3D(1, 1, 1), 0.5, -1)!; // removes the tetrahedron with unit legs
        Assert.Equal(1 - 1.0 / 6, cut.Volume, 12);
        Assert.Equal(3, cut.Faces.Single(f => f.Tag == -1).Indices.Length);
    }

    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    public void Cells_fill_the_solid_exactly_and_do_not_overlap(int seed)
    {
        var solid = ConvexPolyhedron.Box(new Vector3D(-2, -1, -0.3), new Vector3D(2, 1, 0.3));
        var cells = VoronoiFracturer.Fracture(solid, VoronoiFracturer.SpreadSeeds(solid, 30, Rng(seed)));
        Assert.Equal(30, cells.Count);
        Assert.Equal(solid.Volume, cells.Sum(c => c.Shape.Volume), 8);

        // Outer faces add up to the original surface; cracks match in pairs.
        Assert.Equal(Area(solid, _ => true), cells.Sum(c => Area(c.Shape, f => f.Tag >= 0)), 8);
        foreach (var c in cells)
            foreach (var f in c.Shape.Faces.Where(f => f.Tag < 0))
            {
                int other = VoronoiFracturer.NeighbourOf(f);
                var twin = cells.Single(o => o.Seed == other);
                Assert.Contains(c.Seed, twin.Neighbours);
                Assert.Equal(Area(c.Shape, g => g.Tag == f.Tag), Area(twin.Shape, g => VoronoiFracturer.NeighbourOf(g) == c.Seed), 8);
            }

        var rng = Rng(seed + 100);
        for (int i = 0; i < 500; i++)
        {
            var p = new Vector3D(rng() * 4 - 2, rng() * 2 - 1, rng() * 0.6 - 0.3);
            Assert.InRange(cells.Count(c => c.Shape.Contains(p, -1e-7)), 0, 1);
            Assert.True(cells.Any(c => c.Shape.Contains(p, 1e-7)));
        }
    }

    [Fact]
    public void Each_point_belongs_to_the_cell_of_its_nearest_seed()
    {
        var solid = UnitBox();
        var seeds = VoronoiFracturer.SpreadSeeds(solid, 12, Rng(5));
        var cells = VoronoiFracturer.Fracture(solid, seeds);
        var rng = Rng(6);
        for (int i = 0; i < 300; i++)
        {
            var p = new Vector3D(rng() - 0.5, rng() - 0.5, rng() - 0.5);
            int nearest = Enumerable.Range(0, seeds.Count).MinBy(k => (seeds[k] - p).MagnitudeSquared);
            Assert.True(cells.Single(c => c.Seed == nearest).Shape.Contains(p, 1e-7));
        }
    }

    [Fact]
    public void Stretch_makes_splinters_along_the_grain()
    {
        var beam = ConvexPolyhedron.Box(new Vector3D(-2, -0.2, -0.2), new Vector3D(2, 0.2, 0.2));
        double Slenderness(Vector3D? stretch) => VoronoiFracturer.Fracture(beam, VoronoiFracturer.SpreadSeeds(beam, 12, Rng(9), stretch), stretch)
            .Average(c => { var s = c.Shape.Max - c.Shape.Min; return s.X / Math.Max(s.Y, s.Z); });
        Assert.True(Slenderness(new Vector3D(0.1, 1, 1)) > 2 * Slenderness(null));
    }

    [Fact]
    public void Duplicate_and_outside_seeds_are_harmless()
    {
        var solid = UnitBox();
        var seeds = new List<Vector3D> { new(0.1, 0, 0), new(0.1, 0, 0), new(-0.2, 0.1, 0), new(9, 9, 9) };
        var cells = VoronoiFracturer.Fracture(solid, seeds);
        Assert.Equal(2, cells.Count);
        Assert.Equal(1, cells.Sum(c => c.Shape.Volume), 10);
        Assert.Single(VoronoiFracturer.Fracture(solid, new[] { new Vector3D(0, 0, 0) }));
    }

    [Fact]
    public void Impact_makes_small_pieces_near_the_blow()
    {
        var solid = ConvexPolyhedron.Box(new Vector3D(-2, -2, -0.1), new Vector3D(2, 2, 0.1));
        var hit = new Vector3D(-1.5, 1.5, 0.1);
        var cells = VoronoiFracturer.Fracture(solid, VoronoiFracturer.ImpactSeeds(solid, hit, 60, Rng(3), 0.8)).OrderBy(c => (c.Shape.Centroid - hit).Magnitude).ToList();
        Assert.True(cells.Take(20).Average(c => c.Shape.Volume) * 3 < cells.TakeLast(20).Average(c => c.Shape.Volume));
    }

    [Theory]
    [InlineData(FracturePattern.Voronoi)]
    [InlineData(FracturePattern.Shatter)]
    [InlineData(FracturePattern.Splinter)]
    public void Fragments_keep_mass_place_and_come_with_their_shape(FracturePattern pattern)
    {
        var body = RigidBody.CreateBox(new Vector3D(10, 5, -3), new Vector3D(1, 2, 0.5), 80);
        body.Rotation = Quaternion.FromAxisAngle(Vector3D.Up, 0.7);
        var system = new FractureSystem(seed: 4);
        var result = system.Fracture(body, new Vector3D(10, 6, -3), Vector3D.Right, 10);
        Assert.Equal(80, new FractureSystem(4).Fracture(body, new Vector3D(10, 6, -3), Vector3D.Right, 10).TotalMass, 6);

        body = RigidBody.CreateBox(new Vector3D(10, 5, -3), new Vector3D(1, 2, 0.5), 80);
        system.MakeFracturable(body, new FractureConfig { Pattern = pattern, GenerateDebris = false, MinFragmentSize = 0.001 });
        result = system.Fracture(body, new Vector3D(10, 6, -3), Vector3D.Right, 10);
        Assert.Equal(result.Fragments.Count, result.Shapes.Count);
        Assert.Equal(80, result.TotalMass, 6);
        Assert.Equal(1.0 * 2 * 4 * 1, result.Shapes.Sum(s => s.Volume), 6);
        // The centre of mass of the whole does not move.
        var centre = Vector3D.Zero;
        for (int i = 0; i < result.Fragments.Count; i++)
            centre += (result.Fragments[i].Transform.TransformPoint(result.Shapes[i].Centroid)) * result.Fragments[i].Mass;
        Assert.True((centre / 80 - body.Position).Magnitude < 1e-6);
    }

    [Fact]
    public void Sphere_breaks_into_pieces_of_a_ball()
    {
        var ball = RigidBody.CreateSphere(new Vector3D(0, 0, 0), 1, 50);
        var result = new FractureSystem(2).Fracture(ball, new Vector3D(1, 0, 0), Vector3D.Left, 5);
        double volume = result.Shapes.Sum(s => s.Volume);
        Assert.InRange(volume, 4.19, 5.2); // ball 4.19, cube 8
        Assert.Equal(50, result.TotalMass, 6);
    }

    [Fact]
    public void Same_seed_gives_the_same_bits()
    {
        var solid = ConvexPolyhedron.Box(new Vector3D(-1, -1, -1), new Vector3D(1, 2, 1));
        string Run() => string.Join(";", VoronoiFracturer.Fracture(solid, VoronoiFracturer.SpreadSeeds(solid, 16, Rng(8)))
            .SelectMany(c => c.Shape.Vertices).Select(v => $"{BitConverter.DoubleToInt64Bits(v.X):x}{BitConverter.DoubleToInt64Bits(v.Y):x}{BitConverter.DoubleToInt64Bits(v.Z):x}"));
        Assert.Equal(Run(), Run());
    }

    /// <summary>The endless field and the exact cutter agree on where the cells are.</summary>
    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void The_voronoi_field_has_the_cells_the_fracturer_cuts(bool flat)
    {
        var field = new VoronoiField(0.5, 7, flat);
        var seeds = new List<Vector3D>();
        var names = new List<(int, int, int)>();
        for (int z = flat ? 0 : -3; z <= (flat ? 0 : 4); z++)
            for (int y = -3; y <= 4; y++)
                for (int x = -3; x <= 4; x++)
                {
                    seeds.Add(field.Seed(x, y, z));
                    names.Add((x, y, z));
                }
        var box = ConvexPolyhedron.Box(new Vector3D(-0.5, -0.5, flat ? -0.1 : -0.5), new Vector3D(1, 1, flat ? 0.1 : 1));
        var cells = VoronoiFracturer.Fracture(box, seeds);
        Assert.True(cells.Count > 8);
        var random = new Random(3);
        for (int k = 0; k < 300; k++)
        {
            var p = new Vector3D(-0.5 + 1.5 * random.NextDouble(), -0.5 + 1.5 * random.NextDouble(), flat ? 0 : -0.5 + 1.5 * random.NextDouble());
            Assert.True(cells.Single(c => names[c.Seed] == field.CellOf(p)).Shape.Contains(p, 1e-6));
        }
    }
}
