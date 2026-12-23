using Artemis.Core;
using Artemis.Forces;
using Artemis.Planetary;
using CelestialBody = Artemis.Forces.CelestialBody;

namespace Artemis.Tests;

public class UnboundOrbitTests
{
    private const double R = 7.0e6;

    private static (OrbitalMechanics System, CelestialBody Earth, CelestialBody Satellite) Setup()
    {
        var system = new OrbitalMechanics { UseNBody = false };
        var earth = OrbitalMechanics.CreateEarth();
        earth.IsFixed = true;
        var satellite = new CelestialBody { Mass = 1000, Radius = 1, Parent = null };
        system.AddBody(earth);
        system.AddBody(satellite);
        satellite.Parent = earth;
        return (system, earth, satellite);
    }

    // A tilted conic of eccentricity e, taken at the given true anomaly.
    private static void Place(CelestialBody satellite, double mu, double e, double nu)
    {
        double p = R * (1 + e);
        double radius = p / (1 + e * Math.Cos(nu));
        double speed = Math.Sqrt(mu / p);
        Vector3D Tilt(double x, double y) => new(x, y * Math.Cos(0.6), y * Math.Sin(0.6));
        satellite.Position = Tilt(radius * Math.Cos(nu), radius * Math.Sin(nu));
        satellite.Velocity = Tilt(-speed * Math.Sin(nu), speed * (e + Math.Cos(nu)));
    }

    private static double Energy(double mu, Vector3D r, Vector3D v) => v.MagnitudeSquared / 2 - mu / r.Magnitude;

    // RK4 with a step that follows the local time scale.
    private static (Vector3D R, Vector3D V) Integrate(double mu, Vector3D r, Vector3D v, double time)
    {
        double t = 0;
        Vector3D Pull(Vector3D x) => x * (-mu / (x.MagnitudeSquared * x.Magnitude));
        while (t < time)
        {
            double h = Math.Min(time - t, 0.002 * Math.Sqrt(Math.Pow(r.Magnitude, 3) / mu));
            var k1v = Pull(r); var k1r = v;
            var k2v = Pull(r + k1r * (h / 2)); var k2r = v + k1v * (h / 2);
            var k3v = Pull(r + k2r * (h / 2)); var k3r = v + k2v * (h / 2);
            var k4v = Pull(r + k3r * h); var k4r = v + k3v * h;
            r += (k1r + k2r * 2 + k3r * 2 + k4r) * (h / 6);
            v += (k1v + k2v * 2 + k3v * 2 + k4v) * (h / 6);
            t += h;
        }
        return (r, v);
    }

    public static TheoryData<double> Eccentricities => new()
    {
        0, 0.5, 0.9, 0.999999, 1 - 1e-11, 1, 1 + 1e-11, 1.000001, 1.5, 3, 10
    };

    [Theory]
    [MemberData(nameof(Eccentricities))]
    public void Any_conic_has_finite_elements_that_match_its_shape(double e)
    {
        var (system, earth, satellite) = Setup();
        Place(satellite, earth.Mu, e, 0.8);
        var el = system.CalculateOrbitalElements(satellite, earth);

        Assert.InRange(el.Eccentricity, e - 1e-9, e + 1e-9);
        Assert.InRange(el.Periapsis / R, 1 - 1e-6, 1 + 1e-6);
        Assert.InRange(el.Inclination, 0.6 - 1e-9, 0.6 + 1e-9);
        Assert.True(double.IsFinite(el.MeanAnomalyAtEpoch));
        Assert.False(double.IsNaN(el.SemiMajorAxis));
        if (e < 1)
        {
            Assert.True(el.IsBound);
            Assert.True(double.IsFinite(el.Period) && el.Period > 0);
            Assert.InRange(el.Apoapsis / (R * (1 + e) / (1 - e)), 0.999, 1.001);
        }
        else
        {
            Assert.False(el.IsBound);
            Assert.Equal(double.PositiveInfinity, el.Period);
            Assert.Equal(double.PositiveInfinity, el.Apoapsis);
        }
    }

    [Theory]
    [MemberData(nameof(Eccentricities))]
    public void Propagation_conserves_energy_and_momentum_and_agrees_with_integration(double e)
    {
        var (system, earth, satellite) = Setup();
        double mu = earth.Mu;
        Place(satellite, mu, e, -1.2); // inbound, so the arc goes through periapsis
        var r0 = satellite.Position;
        var v0 = satellite.Velocity;
        double energy = Energy(mu, r0, v0);
        var h = Vector3D.Cross(r0, v0);

        const double span = 6000;
        for (int i = 0; i < 60; i++)
        {
            system.Update(span / 60);
            Assert.InRange((Energy(mu, satellite.Position, satellite.Velocity) - energy) / (mu / R), -1e-9, 1e-9);
            Assert.InRange((Vector3D.Cross(satellite.Position, satellite.Velocity) - h).Magnitude / h.Magnitude, 0, 1e-9);
        }

        var (r, v) = Integrate(mu, r0, v0, span);
        Assert.InRange((satellite.Position - r).Magnitude / r.Magnitude, 0, 1e-6);
        Assert.InRange((satellite.Velocity - v).Magnitude / v.Magnitude, 0, 1e-6);
    }

    [Theory]
    [InlineData(0.99, 1e9)]
    [InlineData(0.999999, 1e11)]
    [InlineData(1.0, 1e9)]
    [InlineData(1.000001, 1e11)]
    [InlineData(10.0, 1e12)]
    [InlineData(10.0, -1e12)]
    [InlineData(1.2, 1e7)]
    public void Long_arcs_converge_and_can_be_undone(double e, double dt)
    {
        double mu = OrbitalMechanics.CreateEarth().Mu;
        var satellite = new CelestialBody();
        Place(satellite, mu, e, 0);
        var r = satellite.Position;
        var v = satellite.Velocity;
        double energy = Energy(mu, r, v);
        var h = Vector3D.Cross(r, v);

        Kepler.Propagate(mu, ref r, ref v, dt);
        Assert.InRange((Energy(mu, r, v) - energy) / (mu / R), -1e-6, 1e-6);
        Assert.InRange((Vector3D.Cross(r, v) - h).Magnitude / h.Magnitude, 0, 1e-6);
        if (e >= 1) Assert.True(r.Magnitude > 100 * R);
    }

    [Theory]
    [InlineData(0.5)]   // falls back
    [InlineData(1.0)]   // exactly escape speed
    [InlineData(2.0)]
    [InlineData(0.0)]   // dropped from rest
    public void Radial_trajectories_stay_finite(double fractionOfEscape)
    {
        foreach (double direction in new[] { -1.0, 1.0 })
        {
            var (system, earth, satellite) = Setup();
            var axis = new Vector3D(1, 2, -1).Normalized;
            satellite.Position = axis * R;
            satellite.Velocity = axis * (direction * fractionOfEscape * Math.Sqrt(2 * earth.Mu / R));

            var el = system.CalculateOrbitalElements(satellite, earth);
            Assert.Equal(1, el.Eccentricity);
            Assert.Equal(0, el.Periapsis);
            Assert.Equal(fractionOfEscape < 1, el.IsBound);
            Assert.True(double.IsFinite(el.Inclination) && double.IsFinite(el.ArgumentOfPeriapsis));
            Assert.True(double.IsFinite(el.MeanAnomalyAtEpoch) && !double.IsNaN(el.Apoapsis));

            for (int i = 0; i < 2000; i++)
            {
                system.Update(7);
                Assert.True(double.IsFinite(satellite.Position.MagnitudeSquared), "position");
                Assert.True(double.IsFinite(satellite.Velocity.MagnitudeSquared), "velocity");
                // The motion never leaves its line.
                Assert.InRange(Vector3D.Cross(satellite.Position, axis).Magnitude, 0, 1);
            }
        }
    }
}
