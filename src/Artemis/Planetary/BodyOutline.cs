using System;
using System.Threading.Tasks;
using Artemis.Core;

namespace Artemis.Planetary
{
    /// <summary>
    /// The shape a small solid body was left with: the distance of its surface from its centre in every
    /// direction, in mean radii. Fixed to the body: Z is the spin axis and the shape turns with
    /// <see cref="CelestialBody.SpinAngle"/>. Immutable, so copies of a body share it.
    /// </summary>
    public sealed class BodyOutline : IEquatable<BodyOutline>
    {
        /// <summary>Samples from pole to pole and around the axis.</summary>
        public const int Rows = 20, Columns = 40;
        /// <summary>Above this mean radius (m) self-gravity makes a body round whatever happened to it.</summary>
        public const double LargestRadius = 3.8e5;
        /// <summary>Least and greatest surface distance, in mean radii.</summary>
        public const float Least = 0.2f, Greatest = 4f;

        private readonly float[] _radii;
        private readonly int _hash;

        /// <summary>Surface distances at the samples, row by row from the pole of the spin axis.</summary>
        public ReadOnlySpan<float> Radii => _radii;

        /// <summary>An outline from its samples (<see cref="Rows"/> x <see cref="Columns"/>, each between <see cref="Least"/> and <see cref="Greatest"/>).</summary>
        public BodyOutline(float[] radii)
        {
            if (radii.Length != Rows * Columns) throw new ArgumentException("wrong number of samples", nameof(radii));
            foreach (float r in radii)
                if (!(r >= Least && r <= Greatest)) throw new ArgumentException("sample out of range", nameof(radii));
            _radii = (float[])radii.Clone();
            int hash = 17;
            foreach (float r in _radii) hash = unchecked(hash * 31 + r.GetHashCode());
            _hash = hash;
        }

        /// <summary>Same samples, same shape.</summary>
        public bool Equals(BodyOutline? other) =>
            ReferenceEquals(this, other) || other is not null && _hash == other._hash && _radii.AsSpan().SequenceEqual(other._radii);

        /// <inheritdoc/>
        public override bool Equals(object? obj) => Equals(obj as BodyOutline);

        /// <inheritdoc/>
        public override int GetHashCode() => _hash;

        /// <summary>
        /// The outline of matter given as points (relative to the centre, body frame) with volumes. In every direction
        /// the surface lies as far as the matter there reaches; the whole has the volume of the matter.
        /// </summary>
        internal static BodyOutline FromMatter(Vector3D[] points, double[] volumes, int dimensions)
        {
            int n = points.Length;
            // As fine as the number of particles can support: a few dozen of them in every direction looked at.
            double width = Math.Max(0.18, Math.Min(0.8, 1.9 * Math.Pow(n, dimensions == 3 ? -0.26 : -0.45)));
            float[] far = new float[n], x = new float[n], y = new float[n], z = new float[n], sharp = new float[n], weight = new float[n];
            double total = 0;
            for (int i = 0; i < n; i++)
            {
                double d = points[i].Magnitude, size = dimensions == 3 ? Math.Pow(volumes[i] * 0.239, 1.0 / 3) : Math.Sqrt(volumes[i] / Math.PI);
                // Matter near the centre belongs to all directions alike.
                double spread = width * width + 0.4 * size * size / Math.Max(d * d, 1e-6 * size * size), k = 1 / spread;
                if (d > 0) { x[i] = (float)(points[i].X / d); y[i] = (float)(points[i].Y / d); z[i] = (float)(points[i].Z / d); }
                sharp[i] = (float)k;
                // A full cone has its matter at three quarters of its length on average, however loosely it is packed.
                far[i] = (float)(d * 4 / 3);
                // Normalised over the sphere (3D) or around the circle (2D, a wrapped bell curve near enough).
                weight[i] = (float)(volumes[i] * (dimensions == 3 ? 2 * k / (1 - Math.Exp(-2 * k)) : 1));
                total += volumes[i];
            }
            var radii = new float[Rows * Columns];
            // Seen in a cone around every direction: how much matter, and that times how far it reaches.
            double[] amount = new double[radii.Length], reach = new double[radii.Length];
            var around = new double[Columns];
            if (dimensions == 2)
            {
                // The same weight for every particle whatever its spread.
                for (int i = 0; i < n; i++)
                {
                    double sum = 0;
                    for (int c = 0; c < Columns; c++) sum += Math.Exp(sharp[i] * (Math.Cos(2 * Math.PI * (c + 0.5) / Columns - Math.Atan2(y[i], x[i])) - 1));
                    for (int c = 0; c < Columns; c++)
                        around[c] += weight[i] * Columns * Math.Exp(sharp[i] * (Math.Cos(2 * Math.PI * (c + 0.5) / Columns - Math.Atan2(y[i], x[i])) - 1)) / sum;
                }
            }
            Parallel.For(0, Rows, row =>
            {
                double polar = Math.PI * (row + 0.5) / Rows, sin = Math.Sin(polar), cos = Math.Cos(polar);
                for (int c = 0; c < Columns; c++)
                {
                    double a = 2 * Math.PI * (c + 0.5) / Columns;
                    if (dimensions == 2)
                    {
                        // Seen from above: round in the direction nobody simulated.
                        double flat = Math.Max(around[c] / total, 0.04);
                        radii[row * Columns + c] = (float)Math.Max(0.3, Math.Min(3.2, 1 / Math.Sqrt(sin * sin / flat + cos * cos)));
                    }
                    else
                    {
                        float dx = (float)(sin * Math.Cos(a)), dy = (float)(sin * Math.Sin(a)), dz = (float)cos;
                        double sum = 0, lengths = 0;
                        for (int i = 0; i < n; i++)
                        {
                            float e = sharp[i] * (dx * x[i] + dy * y[i] + dz * z[i] - 1);
                            if (!(e > -16)) continue;
                            float w = weight[i] * MathF.Exp(e);
                            sum += w;
                            lengths += w * far[i];
                        }
                        amount[row * Columns + c] = sum / total;
                        reach[row * Columns + c] = lengths / total;
                    }
                }
            });
            if (dimensions == 3)
            {
                double mean = Math.Pow(total * 3 / (4 * Math.PI), 1.0 / 3);
                Sharpen(amount, width);
                Sharpen(reach, width);
                for (int i = 0; i < radii.Length; i++)
                {
                    // Where next to nothing is found, a far crumb is not the surface.
                    double full = Math.Pow(Math.Max(amount[i], 0), 1.0 / 3);
                    double r = full > 0.05 ? Math.Min(reach[i] / amount[i] / mean, 1.4 * full) : full;
                    radii[i] = (float)Math.Max(0.3, Math.Min(3.2, r));
                }
            }
            double scale = 1 / new BodyOutline(radii).MeanRadius();
            for (int i = 0; i < radii.Length; i++) radii[i] = (float)Math.Max(Least, Math.Min(Greatest, radii[i] * scale));
            return new BodyOutline(radii);
        }

        // Looking at a cone rather than a line blunts the ends and fills the hollows. The same look at the outline found
        // tells by how much: two corrections give nearly all of it back without following single particles.
        private static void Sharpen(double[] field, double width)
        {
            var directions = new Vector3D[field.Length];
            var areas = new double[field.Length];
            var seen = (double[])field.Clone();
            var found = seen;
            for (int i = 0; i < field.Length; i++)
            {
                double polar = Math.PI * (i / Columns + 0.5) / Rows, a = 2 * Math.PI * (i % Columns + 0.5) / Columns;
                areas[i] = Math.Sin(polar);
                directions[i] = new Vector3D(areas[i] * Math.Cos(a), areas[i] * Math.Sin(a), Math.Cos(polar));
            }
            double sharp = 1 / (width * width);
            for (int pass = 0; pass < 2; pass++)
            {
                var next = new double[field.Length];
                var now = found;
                Parallel.For(0, field.Length, i =>
                {
                    double sum = 0, weights = 0;
                    for (int j = 0; j < now.Length; j++)
                    {
                        double e = sharp * (Vector3D.Dot(directions[i], directions[j]) - 1);
                        if (e < -16) continue;
                        double w = areas[j] * Math.Exp(e);
                        weights += w;
                        sum += w * now[j];
                    }
                    next[i] = sum > 0 ? now[i] * seen[i] * weights / sum : 0;
                });
                found = next;
            }
            found.CopyTo(field, 0);
        }

        // Radius of the sphere of the same volume.
        private double MeanRadius()
        {
            const int samples = 4000;
            double sum = 0;
            for (int i = 0; i < samples; i++)
            {
                double z = 1 - 2 * (i + 0.5) / samples, s = Math.Sqrt(1 - z * z), a = i * 2.399963229728653, r = Radius(s * Math.Cos(a), s * Math.Sin(a), z);
                sum += r * r * r;
            }
            return Math.Pow(sum / samples, 1.0 / 3);
        }

        /// <summary>Surface distance (mean radii) in a direction of the body frame, a unit vector.</summary>
        public float Radius(double x, double y, double z)
        {
            double v = Math.Acos(Math.Max(-1, Math.Min(1, z))) / Math.PI * Rows - 0.5;
            double u = Math.Atan2(y, x) / (2 * Math.PI) * Columns - 0.5;
            int row = (int)Math.Floor(v), column = (int)Math.Floor(u);
            float fv = (float)(v - row), fu = (float)(u - column), sum = 0;
            // Cubic B-spline: smooth to the second derivative, so no creases show in the light.
            for (int i = -1; i <= 2; i++)
            {
                int at = row + i, turn = Columns * 2;
                // Beyond a pole lies the other side.
                if (at < 0) { at = -1 - at; turn += Columns / 2; }
                else if (at >= Rows) { at = 2 * Rows - 1 - at; turn += Columns / 2; }
                float line = 0;
                for (int j = -1; j <= 2; j++) line += Spline(j - fu) * _radii[at * Columns + (column + j + turn) % Columns];
                sum += Spline(i - fv) * line;
            }
            return sum;
        }

        private static float Spline(float t)
        {
            t = Math.Abs(t);
            if (t < 1) return 2 / 3f - t * t + t * t * t / 2;
            t = 2 - t;
            return t > 0 ? t * t * t / 6 : 0;
        }

        /// <summary>The direction in the frame of a body (Z = spin axis, turning with it) of an inertial direction.</summary>
        public static Vector3D ToBodyFrame(CelestialBody body, Vector3D direction)
        {
            var a = body.SpinAxis.MagnitudeSquared > 0 ? body.SpinAxis.Normalized : new Vector3D(0, 0, 1);
            double sin = Math.Sqrt(a.X * a.X + a.Y * a.Y);
            var d = direction;
            // The shortest turn from Z to the axis, undone.
            if (sin > 1e-5)
            {
                var k = new Vector3D(-a.Y / sin, a.X / sin, 0);
                d = d * a.Z - Vector3D.Cross(k, d) * sin + k * (Vector3D.Dot(k, d) * (1 - a.Z));
            }
            else if (a.Z < 0) d = new Vector3D(d.X, -d.Y, -d.Z);
            double c = Math.Cos(body.SpinAngle), s = Math.Sin(body.SpinAngle);
            return new Vector3D(d.X * c + d.Y * s, d.Y * c - d.X * s, d.Z);
        }

        /// <summary>The outline of a body as a function of the inertial direction, as it is oriented now.</summary>
        internal static Func<Vector3D, double>? Of(CelestialBody body)
        {
            if (!(body.Outline is { } outline) || body.Radius >= LargestRadius) return null;
            var copy = new CelestialBody { SpinAxis = body.SpinAxis, SpinAngle = body.SpinAngle };
            return d => { var local = ToBodyFrame(copy, d); return outline.Radius(local.X, local.Y, local.Z); };
        }
    }
}
