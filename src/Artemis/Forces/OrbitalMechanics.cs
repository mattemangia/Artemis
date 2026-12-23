using System;
using System.Collections.Generic;
using Artemis.Bodies;
using Artemis.Core;
using Artemis.Planetary;

namespace Artemis.Forces
{
    /// <summary>
    /// Orbital elements for Kepler orbits.
    /// </summary>
    public struct OrbitalElements
    {
        /// <summary>
        /// Semi-major axis (average radius). Negative for a hyperbola, positive infinity for a
        /// parabola.
        /// </summary>
        public double SemiMajorAxis;

        /// <summary>Semi-latus rectum h²/mu: finite for every conic, 0 for a radial trajectory.</summary>
        public double SemiLatusRectum;

        /// <summary>
        /// Eccentricity (0 = circle, 0-1 = ellipse, 1 = parabola, >1 = hyperbola). A radial
        /// trajectory (straight at or away from the primary) has 1 whatever its energy.
        /// </summary>
        public double Eccentricity;

        /// <summary>Inclination in radians.</summary>
        public double Inclination;

        /// <summary>Longitude of ascending node in radians.</summary>
        public double LongitudeAscendingNode;

        /// <summary>Argument of periapsis in radians.</summary>
        public double ArgumentOfPeriapsis;

        /// <summary>
        /// Mean anomaly at epoch: E - e sin E (radians) on an ellipse, e sinh H - H on a
        /// hyperbola, D + D³/3 with D = tan(true anomaly / 2) on a parabola (0 if also radial).
        /// </summary>
        public double MeanAnomalyAtEpoch;

        /// <summary>Orbital period in seconds; positive infinity for an unbound orbit.</summary>
        public double Period;

        /// <summary>Periapsis (closest approach) distance; 0 for a radial trajectory.</summary>
        public double Periapsis => SemiLatusRectum > 0
            ? SemiLatusRectum / (1 + Eccentricity)
            : Eccentricity == 1 ? 0 : SemiMajorAxis * (1 - Eccentricity);

        /// <summary>Apoapsis (farthest point) distance; positive infinity for an unbound orbit.</summary>
        public double Apoapsis => IsBound ? SemiMajorAxis * (1 + Eccentricity) : double.PositiveInfinity;

        /// <summary>Whether this is a closed (bound) orbit, i.e. its energy is negative.</summary>
        public bool IsBound => Eccentricity <= 1.0 && SemiMajorAxis > 0 && !double.IsPositiveInfinity(SemiMajorAxis);

        /// <summary>Whether this is a circular orbit.</summary>
        public bool IsCircular => Eccentricity < 0.01;
    }

    /// <summary>
    /// Orbital body representing a celestial object with mass.
    /// </summary>
    public class CelestialBody
    {
        /// <summary>Unique identifier.</summary>
        public string Id { get; set; } = Guid.NewGuid().ToString();

        /// <summary>Display name.</summary>
        public string Name { get; set; } = "Body";

        /// <summary>Position in space.</summary>
        public Vector3D Position { get; set; }

        /// <summary>Velocity.</summary>
        public Vector3D Velocity { get; set; }

        /// <summary>Mass in kg.</summary>
        public double Mass { get; set; }

        /// <summary>Radius in meters.</summary>
        public double Radius { get; set; }

        /// <summary>Atmosphere height in meters (0 if none).</summary>
        public double AtmosphereHeight { get; set; }

        /// <summary>Atmosphere density at the surface.</summary>
        public double AtmosphereDensity { get; set; }

        /// <summary>Visual color (ARGB).</summary>
        public uint Color { get; set; } = 0xFFFFFFFF;

        /// <summary>Parent body (for moons, etc.).</summary>
        public CelestialBody? Parent { get; set; }

        /// <summary>Whether this is a fixed body (like a sun).</summary>
        public bool IsFixed { get; set; }

        /// <summary>Gravitational parameter (G * M).</summary>
        public double Mu => PhysicsConstants.GravitationalConstant * Mass;

        /// <summary>Surface gravity (m/s²).</summary>
        public double SurfaceGravity => Mass > 0 && Radius > 0
            ? PhysicsConstants.GravitationalConstant * Mass / (Radius * Radius)
            : 0;

        /// <summary>Escape velocity at surface.</summary>
        public double EscapeVelocity => Radius > 0
            ? Math.Sqrt(2 * Mu / Radius)
            : 0;
    }

    /// <summary>
    /// Orbital mechanics simulation for space physics.
    /// Supports N-body simulation and Kepler orbit propagation.
    /// </summary>
    public class OrbitalMechanics
    {
        #region Fields

        private readonly List<CelestialBody> _bodies;
        // Relative state of each Kepler orbit at the moment it was taken.
        private readonly Dictionary<string, (Vector3D R, Vector3D V, double Epoch)> _orbits;
        private readonly Dictionary<string, List<Vector3D>> _trajectoryHistory;
        private double _time;

        #endregion

        #region Properties

        /// <summary>Gets all celestial bodies.</summary>
        public IReadOnlyList<CelestialBody> Bodies => _bodies;

        /// <summary>Gets or sets whether to use N-body simulation (true) or Kepler (false).</summary>
        public bool UseNBody { get; set; } = true;

        /// <summary>
        /// Gets or sets the gravitational softening length in metres. Softening keeps
        /// the force finite during very close encounters, at the price of weakening
        /// gravity at distances comparable to it (a value of 1000 km shortens the
        /// pull on a low Earth orbit by about 2%). It defaults to 0, which gives exact
        /// Newtonian gravity; set it only for simulations with near-collisions.
        /// </summary>
        public double Softening { get; set; }

        /// <summary>Gets or sets whether to record trajectory history.</summary>
        public bool RecordTrajectory { get; set; } = false;

        /// <summary>Gets or sets max trajectory history points.</summary>
        public int MaxTrajectoryPoints { get; set; } = 1000;

        /// <summary>Current simulation time.</summary>
        public double Time => _time;

        /// <summary>Time scale multiplier.</summary>
        public double TimeScale { get; set; } = 1.0;

        #endregion

        #region Constructors

        /// <summary>
        /// Creates a new orbital mechanics system.
        /// </summary>
        public OrbitalMechanics()
        {
            _bodies = new List<CelestialBody>();
            _orbits = new Dictionary<string, (Vector3D, Vector3D, double)>();
            _trajectoryHistory = new Dictionary<string, List<Vector3D>>();
        }

        #endregion

        #region Body Management

        /// <summary>
        /// Adds a celestial body.
        /// </summary>
        public void AddBody(CelestialBody body)
        {
            _bodies.Add(body);
            _trajectoryHistory[body.Id] = new List<Vector3D>();
        }

        /// <summary>
        /// Removes a celestial body.
        /// </summary>
        public bool RemoveBody(CelestialBody body)
        {
            _trajectoryHistory.Remove(body.Id);
            _orbits.Remove(body.Id);
            return _bodies.Remove(body);
        }

        /// <summary>
        /// Gets a body by ID.
        /// </summary>
        public CelestialBody? GetBody(string id)
        {
            return _bodies.Find(b => b.Id == id);
        }

        /// <summary>
        /// Clears all bodies.
        /// </summary>
        public void Clear()
        {
            _bodies.Clear();
            _orbits.Clear();
            _trajectoryHistory.Clear();
            _time = 0;
        }

        #endregion

        #region Update

        /// <summary>
        /// Updates the orbital simulation.
        /// </summary>
        public void Update(double deltaTime)
        {
            deltaTime *= TimeScale;
            if (deltaTime <= 0) return;

            if (UseNBody)
            {
                UpdateNBody(deltaTime);
            }
            else
            {
                UpdateKepler(deltaTime);
            }

            _time += deltaTime;

            // Record trajectories
            if (RecordTrajectory)
            {
                foreach (var body in _bodies)
                {
                    var history = _trajectoryHistory[body.Id];
                    history.Add(body.Position);
                    if (history.Count > MaxTrajectoryPoints)
                    {
                        history.RemoveAt(0);
                    }
                }
            }
        }

        private void UpdateNBody(double deltaTime)
        {
            int n = _bodies.Count;
            var accelerations = new Vector3D[n];

            // Calculate accelerations (O(n²))
            for (int i = 0; i < n; i++)
            {
                if (_bodies[i].IsFixed) continue;

                for (int j = 0; j < n; j++)
                {
                    if (i == j) continue;

                    var r = _bodies[j].Position - _bodies[i].Position;
                    double distSq = r.MagnitudeSquared + Softening * Softening;
                    if (distSq <= 0) continue; // coincident bodies exert no defined force
                    double forceMag = PhysicsConstants.GravitationalConstant * _bodies[j].Mass / distSq;

                    accelerations[i] += r.Normalized * forceMag;
                }
            }

            // Velocity Verlet integration
            for (int i = 0; i < n; i++)
            {
                if (_bodies[i].IsFixed) continue;

                // Update velocity (half step)
                _bodies[i].Velocity += accelerations[i] * (deltaTime * 0.5);

                // Update position
                _bodies[i].Position += _bodies[i].Velocity * deltaTime;
            }

            // Recalculate accelerations at new positions
            var newAccelerations = new Vector3D[n];
            for (int i = 0; i < n; i++)
            {
                if (_bodies[i].IsFixed) continue;

                for (int j = 0; j < n; j++)
                {
                    if (i == j) continue;

                    var r = _bodies[j].Position - _bodies[i].Position;
                    double distSq = r.MagnitudeSquared + Softening * Softening;
                    if (distSq <= 0) continue;
                    double forceMag = PhysicsConstants.GravitationalConstant * _bodies[j].Mass / distSq;

                    newAccelerations[i] += r.Normalized * forceMag;
                }
            }

            // Update velocity (second half step)
            for (int i = 0; i < n; i++)
            {
                if (_bodies[i].IsFixed) continue;
                _bodies[i].Velocity += newAccelerations[i] * (deltaTime * 0.5);
            }
        }

        private void UpdateKepler(double deltaTime)
        {
            // For each body with a parent, propagate its two body state. The universal variable
            // solver covers every conic, including radial ones (which rebound at the focus).
            foreach (var body in _bodies)
            {
                if (body.IsFixed || body.Parent == null) continue;

                if (!_orbits.TryGetValue(body.Id, out var orbit))
                {
                    orbit = (body.Position - body.Parent.Position, body.Velocity - body.Parent.Velocity, _time);
                    _orbits[body.Id] = orbit;
                }

                // Always from the stored state, so errors do not build up step after step.
                var r = orbit.R;
                var v = orbit.V;
                Kepler.Propagate(body.Parent.Mu, ref r, ref v, _time + deltaTime - orbit.Epoch);
                body.Position = body.Parent.Position + r;
                body.Velocity = body.Parent.Velocity + v;
            }
        }

        private Vector3D RotateOrbitToSpace(double x, double y, double omega, double i, double w)
        {
            double cosO = Math.Cos(omega);
            double sinO = Math.Sin(omega);
            double cosI = Math.Cos(i);
            double sinI = Math.Sin(i);
            double cosW = Math.Cos(w);
            double sinW = Math.Sin(w);

            double xSpace = (cosO * cosW - sinO * sinW * cosI) * x + (-cosO * sinW - sinO * cosW * cosI) * y;
            double ySpace = (sinO * cosW + cosO * sinW * cosI) * x + (-sinO * sinW + cosO * cosW * cosI) * y;
            double zSpace = (sinW * sinI) * x + (cosW * sinI) * y;

            return new Vector3D(xSpace, ySpace, zSpace);
        }

        #endregion

        #region Orbital Calculations

        /// <summary>
        /// Calculates orbital elements from position and velocity, for any conic. Unbound orbits
        /// have an infinite <see cref="OrbitalElements.Period"/> and apoapsis. Without gravity or
        /// with coincident bodies there is no orbit: everything is 0 and the period infinite.
        /// </summary>
        public OrbitalElements CalculateOrbitalElements(CelestialBody body, CelestialBody primary)
        {
            var r = body.Position - primary.Position;
            var v = body.Velocity - primary.Velocity;
            double mu = primary.Mu;
            double rMag = r.Magnitude;
            if (!(mu > 0) || !(rMag > 0)) return new OrbitalElements { Period = double.PositiveInfinity };

            // Specific angular momentum
            var h = Vector3D.Cross(r, v);
            double hMag = h.Magnitude;
            bool radial = !(hMag > 1e-12 * rMag * v.Magnitude);

            // Eccentricity vector
            var eVec = radial ? r / -rMag : Vector3D.Cross(v, h) / mu - r / rMag;
            double e = radial ? 1 : eVec.Magnitude;
            double p = radial ? 0 : hMag * hMag / mu;
            const double circular = 1e-9;

            // Semi-major axis, from 1/a which stays finite through the parabola.
            double alpha = 2 / rMag - v.MagnitudeSquared / mu;
            bool parabolic = Math.Abs(alpha * rMag) < 1e-12;
            bool bound = !parabolic && alpha > 0;
            double a = parabolic ? double.PositiveInfinity : 1 / alpha;
            // Rounding must not leave the eccentricity on the wrong side of 1.
            e = parabolic ? 1 : bound ? Math.Min(e, 1) : Math.Max(e, 1);

            // Orbit normal; a radial line lies in many planes, take the one nearest the reference.
            Vector3D normal;
            if (radial)
            {
                var dir = r / rMag;
                var up = new Vector3D(0, 0, 1) - dir * dir.Z;
                normal = up.Magnitude > 1e-6 ? up.Normalized : Vector3D.Cross(dir, new Vector3D(1, 0, 0)).Normalized;
            }
            else normal = h / hMag;

            // Inclination from the reference normal (+Z, the XY plane is the reference plane).
            double inc = Math.Acos(Math.Max(-1.0, Math.Min(1.0, normal.Z)));

            // Ascending node direction, or +X for equatorial orbits.
            var n = Vector3D.Cross(new Vector3D(0, 0, 1), normal);
            double nMag = n.Magnitude;
            double omega = 0;
            var node = new Vector3D(1, 0, 0);
            if (nMag > 1e-10)
            {
                node = n / nMag;
                omega = Math.Atan2(node.Y, node.X);
                if (omega < 0) omega += 2 * Math.PI;
            }
            var ahead = Vector3D.Cross(normal, node); // 90 degrees after the node, along the motion

            // Argument of periapsis (0 for circular orbits, which then start at the node).
            double w = 0;
            if (e > circular)
            {
                w = Math.Atan2(Vector3D.Dot(eVec, ahead), Vector3D.Dot(eVec, node));
                if (w < 0) w += 2 * Math.PI;
            }

            double rv = Vector3D.Dot(r, v);
            double M;
            if (parabolic)
            {
                double D = radial ? 0 : rv / Math.Sqrt(mu * p);
                M = D + D * D * D / 3;
            }
            else if (bound)
            {
                double E;
                if (e < 0.5)
                {
                    // From the true anomaly, which is well defined down to circles.
                    double trueAnomaly = Math.Atan2(Vector3D.Dot(r, ahead), Vector3D.Dot(r, node)) - w;
                    E = 2 * Math.Atan2(
                        Math.Sqrt(1 - e) * Math.Sin(trueAnomaly / 2),
                        Math.Sqrt(1 + e) * Math.Cos(trueAnomaly / 2));
                }
                else E = Math.Atan2(rv / Math.Sqrt(mu * a), 1 - rMag / a);
                M = E - e * Math.Sin(E);
            }
            else
            {
                double sinhH = rv / Math.Sqrt(-mu * a) / e;
                double H = Math.Sign(sinhH) * Math.Log(Math.Abs(sinhH) + Math.Sqrt(sinhH * sinhH + 1));
                M = e * sinhH - H;
            }

            return new OrbitalElements
            {
                SemiMajorAxis = a,
                SemiLatusRectum = p,
                Eccentricity = e,
                Inclination = inc,
                LongitudeAscendingNode = omega,
                ArgumentOfPeriapsis = w,
                MeanAnomalyAtEpoch = M,
                Period = bound ? 2 * Math.PI * Math.Sqrt(a * a * a / mu) : double.PositiveInfinity
            };
        }

        /// <summary>
        /// Creates a circular orbit around a primary body.
        /// </summary>
        public void SetCircularOrbit(CelestialBody body, CelestialBody primary, double radius, double inclination = 0)
        {
            double orbitalSpeed = Math.Sqrt(primary.Mu / radius);

            // Position on orbital plane
            body.Position = primary.Position + new Vector3D(radius, 0, 0);

            // Velocity perpendicular to position, tilted by inclination
            double vx = 0;
            double vy = orbitalSpeed * Math.Cos(inclination);
            double vz = orbitalSpeed * Math.Sin(inclination);

            body.Velocity = primary.Velocity + new Vector3D(vx, vy, vz);
            body.Parent = primary;

            StoreOrbit(body, primary);
        }

        /// <summary>
        /// Creates an elliptical orbit.
        /// </summary>
        public void SetEllipticalOrbit(
            CelestialBody body,
            CelestialBody primary,
            double periapsis,
            double apoapsis,
            double inclination = 0,
            double argumentOfPeriapsis = 0)
        {
            double a = (periapsis + apoapsis) / 2;
            double e = (apoapsis - periapsis) / (apoapsis + periapsis);

            // Start at periapsis
            double radius = periapsis;
            double orbitalSpeed = Math.Sqrt(primary.Mu * (2 / radius - 1 / a));

            // Position at periapsis
            var posDir = RotateOrbitToSpace(1, 0, 0, inclination, argumentOfPeriapsis);
            body.Position = primary.Position + posDir * radius;

            // Velocity perpendicular to position
            var velDir = RotateOrbitToSpace(0, 1, 0, inclination, argumentOfPeriapsis);
            body.Velocity = primary.Velocity + velDir * orbitalSpeed;

            body.Parent = primary;
            StoreOrbit(body, primary);
        }

        private void StoreOrbit(CelestialBody body, CelestialBody primary) =>
            _orbits[body.Id] = (body.Position - primary.Position, body.Velocity - primary.Velocity, _time);

        /// <summary>
        /// Calculates the velocity needed for a Hohmann transfer orbit.
        /// </summary>
        public (double deltaV1, double deltaV2) CalculateHohmannTransfer(
            CelestialBody primary,
            double startRadius,
            double endRadius)
        {
            double mu = primary.Mu;

            // Transfer orbit semi-major axis
            double a = (startRadius + endRadius) / 2;

            // Velocities
            double v1 = Math.Sqrt(mu / startRadius);
            double vTransfer1 = Math.Sqrt(mu * (2 / startRadius - 1 / a));
            double deltaV1 = vTransfer1 - v1;

            double v2 = Math.Sqrt(mu / endRadius);
            double vTransfer2 = Math.Sqrt(mu * (2 / endRadius - 1 / a));
            double deltaV2 = v2 - vTransfer2;

            return (deltaV1, deltaV2);
        }

        /// <summary>
        /// Gets the trajectory history for a body.
        /// </summary>
        public IReadOnlyList<Vector3D> GetTrajectory(string bodyId)
        {
            return _trajectoryHistory.TryGetValue(bodyId, out var history)
                ? history
                : Array.Empty<Vector3D>();
        }

        #endregion

        #region Sphere of Influence

        /// <summary>
        /// Calculates the sphere of influence radius.
        /// </summary>
        public double CalculateSphereOfInfluence(CelestialBody body, CelestialBody primary)
        {
            if (body.Parent != primary) return 0;

            var r = body.Position - primary.Position;
            double a = r.Magnitude; // Approximate as current distance

            return a * Math.Pow(body.Mass / primary.Mass, 0.4);
        }

        /// <summary>
        /// Finds the dominant gravitational body at a position.
        /// </summary>
        public CelestialBody? FindDominantBody(Vector3D position)
        {
            CelestialBody? dominant = null;
            double maxAccel = 0;

            foreach (var body in _bodies)
            {
                var r = body.Position - position;
                double distSq = r.MagnitudeSquared;
                if (distSq < 1) continue;

                double accel = body.Mu / distSq;
                if (accel > maxAccel)
                {
                    maxAccel = accel;
                    dominant = body;
                }
            }

            return dominant;
        }

        #endregion

        #region Presets

        /// <summary>Creates the Sun.</summary>
        public static CelestialBody CreateSun() => new()
        {
            Name = "Sun",
            Mass = 1.989e30,
            Radius = 6.96e8,
            Color = 0xFFFFFF00,
            IsFixed = true
        };

        /// <summary>Creates Earth.</summary>
        public static CelestialBody CreateEarth() => new()
        {
            Name = "Earth",
            Mass = 5.972e24,
            Radius = 6.371e6,
            Color = 0xFF4488FF
        };

        /// <summary>Creates the Moon.</summary>
        public static CelestialBody CreateMoon() => new()
        {
            Name = "Moon",
            Mass = 7.342e22,
            Radius = 1.737e6,
            Color = 0xFFCCCCCC
        };

        /// <summary>Creates Mars.</summary>
        public static CelestialBody CreateMars() => new()
        {
            Name = "Mars",
            Mass = 6.39e23,
            Radius = 3.39e6,
            Color = 0xFFFF6644
        };

        /// <summary>Creates Jupiter.</summary>
        public static CelestialBody CreateJupiter() => new()
        {
            Name = "Jupiter",
            Mass = 1.898e27,
            Radius = 6.991e7,
            Color = 0xFFDDCC88
        };

        /// <summary>Creates a small asteroid.</summary>
        public static CelestialBody CreateAsteroid(double mass = 1e10, double radius = 100) => new()
        {
            Name = "Asteroid",
            Mass = mass,
            Radius = radius,
            Color = 0xFF888888
        };

        #endregion
    }
}
