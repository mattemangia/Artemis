using System;
using Artemis.Core;

namespace Artemis.Planetary
{
    /// <summary>
    /// Shape of a body: the surface distance in an inertial direction (unit vector) relative to its mean
    /// radius, for the body as it is given (position in time, spin angle). Null or 1 means a sphere.
    /// </summary>
    public delegate Func<Vector3D, double>? BodyShape(CelestialBody body);

    public sealed partial class PlanetaryImpactSimulation
    {
        private const int ShapeSamples = 1024;

        /// <summary>
        /// Shapes of the bodies inserted from now on. A shape stretches the relaxed sphere along every
        /// ray from its centre, keeping volume, mass and density: nothing is added or lost.
        /// </summary>
        public BodyShape? ShapeOf { get; set; }

        private static double Factor(Func<Vector3D, double> shape, Vector3D direction)
        {
            double f = shape(direction);
            return f >= 0.2 && f <= 3 ? f : f > 3 ? 3 : f < 0.2 ? 0.2 : 1;
        }

        // The factor by which a shape must be divided to enclose the volume (area in 2D) of the sphere.
        private static double MeanFactor(Func<Vector3D, double> shape, int dimensions)
        {
            double sum = 0, golden = Math.PI * (3 - Math.Sqrt(5));
            for (int i = 0; i < ShapeSamples; i++)
            {
                double a = i * golden, z = dimensions == 2 ? 0 : 1 - (2 * i + 1.0) / ShapeSamples;
                if (dimensions == 2) a = 2 * Math.PI * i / ShapeSamples;
                double r = Math.Sqrt(1 - z * z);
                sum += Math.Pow(Factor(shape, new Vector3D(r * Math.Cos(a), r * Math.Sin(a), z)), dimensions);
            }
            return Math.Pow(sum / ShapeSamples, 1.0 / dimensions);
        }
    }
}
