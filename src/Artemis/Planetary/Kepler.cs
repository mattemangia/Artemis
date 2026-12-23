using System;
using Artemis.Core;

namespace Artemis.Planetary
{
    /// <summary>Two body helpers. The reference plane is XY (the ecliptic), +Z is north.</summary>
    public static class Kepler
    {
        /// <summary>Gravitational constant (m^3 kg^-1 s^-2).</summary>
        public const double G = 6.67430e-11;
        /// <summary>Astronomical unit in metres.</summary>
        public const double AU = 1.495978707e11;
        /// <summary>Seconds per day.</summary>
        public const double Day = 86400.0;
        /// <summary>Seconds per Julian year.</summary>
        public const double Year = 365.25 * Day;

        /// <summary>
        /// Advances a relative two body state by <paramref name="dt"/> seconds (any sign, any
        /// eccentricity) using universal variables. <paramref name="mu"/> is G(M+m).
        /// </summary>
        public static void Propagate(double mu, ref Vector3D r, ref Vector3D v, double dt)
        {
            double r0 = r.Magnitude;
            if (dt == 0 || r0 <= 0 || mu <= 0) { r += v * dt; return; }
            double sqrtMu = Math.Sqrt(mu);
            double rv = Vector3D.Dot(r, v) / sqrtMu;
            double alpha = 2 / r0 - v.MagnitudeSquared / mu;   // 1/a

            if (alpha > 0)
            {
                double period = 2 * Math.PI / (sqrtMu * alpha * Math.Sqrt(alpha));
                if (Math.Abs(dt) > period) dt -= period * Math.Floor(dt / period);
            }

            double chi = alpha > 1e-3 / r0 ? sqrtMu * alpha * dt : sqrtMu * dt / r0;

            // Laguerre-Conway iteration: converges from poor starting values.
            double c, s;
            bool converged = false;
            for (int i = 0; i < 60; i++)
            {
                double psi = chi * chi * alpha;
                Stumpff(psi, out c, out s);
                double chi2 = chi * chi;
                double f = rv * chi2 * c + (1 - alpha * r0) * chi2 * chi * s + r0 * chi - sqrtMu * dt;
                double fp = rv * chi * (1 - psi * s) + (1 - alpha * r0) * chi2 * c + r0;
                double fpp = rv * (1 - psi * c) + (1 - alpha * r0) * chi * (1 - psi * s);
                const double n = 5;
                double root = Math.Sqrt(Math.Abs((n - 1) * (n - 1) * fp * fp - n * (n - 1) * f * fpp));
                double delta = n * f / (fp + (fp >= 0 ? root : -root));
                if (double.IsNaN(delta) || double.IsInfinity(delta)) { chi *= 0.5; continue; }
                chi -= delta;
                if (Math.Abs(delta) <= 1e-12 * Math.Max(1, Math.Abs(chi))) { converged = true; break; }
            }

            // Long hyperbolic or very eccentric arcs can overflow or stall the iteration above.
            if (!converged || !Solves(chi, rv, alpha, r0, sqrtMu * dt))
                chi = Bracket(rv, alpha, r0, sqrtMu * dt);

            {
                double psi = chi * chi * alpha;
                Stumpff(psi, out c, out s);
                double chi2 = chi * chi;
                double f = 1 - chi2 / r0 * c;
                double g = dt - chi2 * chi * s / sqrtMu;
                var rn = r * f + v * g;
                // A radial orbit passes through the focus: keep the speed there finite.
                double rm = Math.Max(rn.Magnitude, 1e-12 * r0);
                double fdot = sqrtMu / (rm * r0) * (psi * s - 1) * chi;
                double gdot = 1 - chi2 / rm * c;
                v = r * fdot + v * gdot;
                r = rn;
            }
        }

        // Time of flight (times sqrt(mu)) at a universal anomaly; its derivative is the radius.
        private static double Flight(double chi, double rv, double alpha, double r0, out double radius)
        {
            double psi = chi * chi * alpha;
            Stumpff(psi, out double c, out double s);
            double chi2 = chi * chi;
            radius = rv * chi * (1 - psi * s) + (1 - alpha * r0) * chi2 * c + r0;
            return rv * chi2 * c + (1 - alpha * r0) * chi2 * chi * s + r0 * chi;
        }

        private static bool Solves(double chi, double rv, double alpha, double r0, double target)
        {
            double t = Flight(chi, rv, alpha, r0, out double radius);
            // The radius term is the error that rounding chi itself would cause.
            double scale = Math.Abs(target) + Math.Abs(r0 * chi) + Math.Abs(radius * chi);
            return Math.Abs(t - target) <= 1e-7 * scale;
        }

        // The flight time only grows with chi, so a bracketed Newton iteration cannot fail.
        private static double Bracket(double rv, double alpha, double r0, double target)
        {
            double sign = target < 0 ? -1 : 1;
            double lo = 0, hi = Math.Sqrt(r0);
            for (int i = 0; i < 1100; i++)
            {
                double t = sign * Flight(sign * hi, rv, alpha, r0, out _);
                if (!(t < sign * target)) break; // overflow counts as past the target
                lo = hi;
                hi *= 2;
            }
            double x = 0.5 * (lo + hi);
            for (int i = 0; i < 200; i++)
            {
                double f = sign * (Flight(sign * x, rv, alpha, r0, out double radius) - target);
                if (f == 0) break;
                if (f < 0) lo = x; else hi = x;
                double next = x - f / radius;
                if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
                if (next == x || hi - lo <= 4e-16 * hi) break;
                x = next;
            }
            return sign * x;
        }

        private static void Stumpff(double psi, out double c, out double s)
        {
            if (psi > 1e-3)
            {
                double q = Math.Sqrt(psi);
                c = (1 - Math.Cos(q)) / psi;
                s = (q - Math.Sin(q)) / (psi * q);
            }
            else if (psi < -1e-3)
            {
                double q = Math.Sqrt(-psi);
                c = (Math.Cosh(q) - 1) / -psi;
                s = (Math.Sinh(q) - q) / (-psi * q);
            }
            else
            {
                c = 0.5 - psi / 24 + psi * psi / 720;
                s = 1.0 / 6 - psi / 120 + psi * psi / 5040;
            }
        }

        /// <summary>Relative state from elements (elliptic); angles in radians.</summary>
        public static void ToState(double mu, double a, double e, double inclination, double node, double argPeri,
            double meanAnomaly, out Vector3D r, out Vector3D v)
        {
            double m = Math.IEEERemainder(meanAnomaly, 2 * Math.PI);
            double ea = e < 0.8 ? m : (m >= 0 ? Math.PI : -Math.PI);
            for (int i = 0; i < 50; i++)
            {
                double d = (ea - e * Math.Sin(ea) - m) / (1 - e * Math.Cos(ea));
                ea -= d;
                if (Math.Abs(d) < 1e-13) break;
            }
            double cosE = Math.Cos(ea), sinE = Math.Sin(ea), b = Math.Sqrt(1 - e * e);
            double x = a * (cosE - e), y = a * b * sinE;
            double rate = Math.Sqrt(mu / a) / (1 - e * cosE);
            double vx = -rate * sinE, vy = rate * b * cosE;

            double cO = Math.Cos(node), sO = Math.Sin(node), ci = Math.Cos(inclination), si = Math.Sin(inclination);
            double cw = Math.Cos(argPeri), sw = Math.Sin(argPeri);
            var px = new Vector3D(cO * cw - sO * sw * ci, sO * cw + cO * sw * ci, sw * si);
            var qx = new Vector3D(-cO * sw - sO * cw * ci, -sO * sw + cO * cw * ci, cw * si);
            r = px * x + qx * y;
            v = px * vx + qx * vy;
        }

        /// <summary>Semi-major axis (negative if unbound) and eccentricity of a relative state.</summary>
        public static void ToShape(double mu, Vector3D r, Vector3D v, out double a, out double e)
        {
            double rm = r.Magnitude;
            double energy = v.MagnitudeSquared / 2 - mu / rm;
            a = -mu / (2 * energy);
            var h = Vector3D.Cross(r, v);
            e = (Vector3D.Cross(v, h) / mu - r / rm).Magnitude;
        }

        /// <summary>Closest distance of the conic through a relative state.</summary>
        public static double Periapsis(double mu, Vector3D r, Vector3D v)
        {
            ToShape(mu, r, v, out _, out double e);
            return Vector3D.Cross(r, v).MagnitudeSquared / (mu * (1 + e));
        }

        /// <summary>Fluid Roche limit for a satellite of density <paramref name="satelliteDensity"/>.</summary>
        public static double RocheLimit(double primaryRadius, double primaryDensity, double satelliteDensity) =>
            2.44 * primaryRadius * Math.Pow(primaryDensity / Math.Max(satelliteDensity, 1e-9), 1.0 / 3.0);
    }
}
