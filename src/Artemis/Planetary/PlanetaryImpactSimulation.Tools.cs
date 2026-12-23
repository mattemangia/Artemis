using System;
using System.Collections.Generic;
using Artemis.Core;

namespace Artemis.Planetary
{
    /// <summary>A connected lump of particles.</summary>
    public sealed class Clump
    {
        /// <summary>Mass in kg.</summary>
        public double Mass;
        /// <summary>Particle count.</summary>
        public int Count;
        /// <summary>World position of the centre of mass.</summary>
        public Vector3D Position;
        /// <summary>World velocity of the centre of mass.</summary>
        public Vector3D Velocity;
        /// <summary>Equivalent radius in metres.</summary>
        public double Radius;
        /// <summary>Spin angular momentum about the centre.</summary>
        public Vector3D Spin;
        /// <summary>Layer mass fractions.</summary>
        public Composition Composition;
        /// <summary>Mean temperature of the outer part, K.</summary>
        public double SurfaceTemperature;
        /// <summary>Mean temperature of the inner part, K.</summary>
        public double CoreTemperature;
        /// <summary>RMS radial velocity about the centre divided by sqrt(GM/R).</summary>
        public double Agitation;
    }

    /// <summary>Distribution of the mass around the largest remnant.</summary>
    public sealed class ImpactOutcome
    {
        /// <summary>Largest connected remnant.</summary>
        public double LargestMass;
        /// <summary>Second largest lump.</summary>
        public double SecondMass;
        /// <summary>Loose mass on bound orbits that clear the remnant (disk, moonlets).</summary>
        public double OrbitingMass;
        /// <summary>Loose bound mass that will fall back.</summary>
        public double FallbackMass;
        /// <summary>Unbound mass.</summary>
        public double EscapingMass;
    }

    /// <summary>Saved state of a <see cref="PlanetaryImpactSimulation"/>.</summary>
    public sealed class ImpactSnapshot
    {
        internal int Count, Bodies;
        internal double Time;
        internal Vector3D Origin, FrameVelocity;
        internal float[][] Data = Array.Empty<float[]>();
        internal byte[] Layer = Array.Empty<byte>();
        internal int[] Body = Array.Empty<int>();
    }

    public sealed partial class PlanetaryImpactSimulation
    {
        // ---------------------------------------------------------------- external bodies

        private readonly List<(Vector3D Position, double Mass, double Radius)> _external = new();
        private double[] _absorbedMass = Array.Empty<double>();
        private Vector3D[] _tideForce = Array.Empty<Vector3D>(), _tideImpulse = Array.Empty<Vector3D>();

        /// <summary>World impulse an external body's tide gave the particles since the last call, N s.</summary>
        public Vector3D DrainTidalImpulse(int index)
        {
            var j = _tideImpulse[index];
            _tideImpulse[index] = Vector3D.Zero;
            return j;
        }
        private Vector3D[] _absorbedMomentum = Array.Empty<Vector3D>();

        /// <summary>
        /// Bodies outside the simulation: world position, mass, radius. They exert their tidal
        /// field (relative to the local origin) and swallow particles that reach their surface.
        /// </summary>
        public void SetExternalBodies(IReadOnlyList<(Vector3D Position, double Mass, double Radius)> bodies)
        {
            _external.Clear();
            for (int i = 0; i < bodies.Count; i++) _external.Add(bodies[i]);
            if (_absorbedMass.Length < _external.Count)
            {
                _absorbedMass = new double[_external.Count];
                _absorbedMomentum = new Vector3D[_external.Count];
                _tideForce = new Vector3D[_external.Count];
                _tideImpulse = new Vector3D[_external.Count];
            }
            _externalDirty = true;
        }

        /// <summary>Mass and world momentum swallowed by an external body since the last call.</summary>
        public void DrainAbsorbed(int index, out double mass, out Vector3D momentum)
        {
            mass = _absorbedMass[index];
            momentum = _absorbedMomentum[index];
            _absorbedMass[index] = 0;
            _absorbedMomentum[index] = Vector3D.Zero;
        }

        private Vector3D _pullCentre;
        private double _pullRadius, _pullStrength;

        /// <summary>User tool: accelerates particles within the radius towards a point (negative pushes), m/s^2.</summary>
        public void SetPull(Vector3D worldPoint, double radius, double acceleration)
        {
            _pullCentre = worldPoint; _pullRadius = radius; _pullStrength = acceleration;
            _externalDirty = true;
        }

        /// <summary>Releases the pull tool.</summary>
        public void ClearPull() { _pullStrength = 0; _externalDirty = true; }

        private void ApplyExternalForces()
        {
            double accel = _lu / (_vu * _vu);
            for (int e = 0; e < _external.Count; e++)
            {
                var d = (_external[e].Position - Origin) / _lu;
                double dist = d.Magnitude;
                if (dist <= 0) continue;
                double gm = _g * _external[e].Mass / _mu;
                var dir = d / dist;
                double k = gm / (dist * dist * dist);
                double direct = gm / (dist * dist);
                double sx = 0, sy = 0, sz = 0;
                for (int i = 0; i < Count; i++)
                {
                    float bx = _ax[i], by = _ay[i], bz = _az[i];
                    double rx = _x[i], ry = _y[i], rz = _z[i];
                    double far = 400 * (rx * rx + ry * ry + rz * rz);
                    if (dist * dist > far)
                    {
                        double along = 3 * (rx * dir.X + ry * dir.Y + rz * dir.Z);
                        _ax[i] += (float)(k * (along * dir.X - rx));
                        _ay[i] += (float)(k * (along * dir.Y - ry));
                        if (Dimensions == 3) _az[i] += (float)(k * (along * dir.Z - rz));
                    }
                    else
                    {
                        double qx = d.X - rx, qy = d.Y - ry, qz = d.Z - rz;
                        double r2 = qx * qx + qy * qy + qz * qz + 1;
                        double f = gm / (r2 * Math.Sqrt(r2));
                        _ax[i] += (float)(f * qx - direct * dir.X);
                        _ay[i] += (float)(f * qy - direct * dir.Y);
                        if (Dimensions == 3) _az[i] += (float)(f * qz - direct * dir.Z);
                    }
                    sx += (double)_m[i] * (_ax[i] - bx); sy += (double)_m[i] * (_ay[i] - by); sz += (double)_m[i] * (_az[i] - bz);
                }
                _tideForce[e] = new Vector3D(sx, sy, sz) * (_mu * _vu * _vu / _lu);
            }
            if (_pullStrength != 0)
            {
                var c = (_pullCentre - Origin) / _lu;
                double radius = _pullRadius / _lu;
                for (int i = 0; i < Count; i++)
                {
                    var d = new Vector3D(c.X - _x[i], c.Y - _y[i], Dimensions == 3 ? c.Z - _z[i] : 0);
                    double dist = d.Magnitude;
                    if (dist > radius || dist <= 0) continue;
                    var a = d * (_pullStrength * accel / dist * Math.Min(1, 4 * dist / radius));
                    _ax[i] += (float)a.X; _ay[i] += (float)a.Y; _az[i] += (float)a.Z;
                }
            }
            // Strong tides also limit the step.
            if (_external.Count > 0)
                for (int i = 0; i < Count; i++)
                {
                    float a2 = _ax[i] * _ax[i] + _ay[i] * _ay[i] + _az[i] * _az[i];
                    if (a2 > 0) _dtStable = Math.Min(_dtStable, 0.4f * (float)Math.Sqrt(_sp[i] / Math.Sqrt(a2)));
                }
        }

        private void AbsorbIntoExternal()
        {
            for (int e = 0; e < _external.Count; e++)
            {
                var d = (_external[e].Position - Origin) / _lu;
                double r = _external[e].Radius / _lu;
                for (int i = Count - 1; i >= 0; i--)
                {
                    double dx = _x[i] - d.X, dy = _y[i] - d.Y, dz = _z[i] - d.Z;
                    if (dx * dx + dy * dy + dz * dz > r * r) continue;
                    double m = _m[i] * _mu;
                    _absorbedMass[e] += m;
                    _absorbedMomentum[e] += (FrameVelocity + new Vector3D(_vx[i], _vy[i], _vz[i]) * _vu) * m;
                    RemoveParticle(i);
                }
            }
        }

        private void RemoveParticle(int i)
        {
            int last = --Count;
            _x[i] = _x[last]; _y[i] = _y[last]; _z[i] = _z[last];
            _vx[i] = _vx[last]; _vy[i] = _vy[last]; _vz[i] = _vz[last];
            _ax[i] = _ax[last]; _ay[i] = _ay[last]; _az[i] = _az[last];
            _u[i] = _u[last]; _du[i] = _du[last];
            _m[i] = _m[last]; _v0[i] = _v0[last]; _sp[i] = _sp[last]; _b[i] = _b[last];
            _eta[i] = _eta[last]; _phi[i] = _phi[last]; _t0[i] = _t0[last]; _coh[i] = _coh[last];
            _layer[i] = _layer[last]; _body[i] = _body[last];
            _dirty = _outputDirty = true;
        }

        /// <summary>Moves the frame so the particle centre of mass is at the origin and at rest.</summary>
        public void Recentre()
        {
            double cx = 0, cy = 0, cz = 0, vx = 0, vy = 0, vz = 0, m = 0;
            for (int i = 0; i < Count; i++)
            {
                double mi = _m[i];
                cx += mi * _x[i]; cy += mi * _y[i]; cz += mi * _z[i];
                vx += mi * _vx[i]; vy += mi * _vy[i]; vz += mi * _vz[i];
                m += mi;
            }
            if (m <= 0) return;
            float fx = (float)(cx / m), fy = (float)(cy / m), fz = (float)(cz / m);
            float wx = (float)(vx / m), wy = (float)(vy / m), wz = (float)(vz / m);
            for (int i = 0; i < Count; i++)
            {
                _x[i] -= fx; _y[i] -= fy; _z[i] -= fz;
                _vx[i] -= wx; _vy[i] -= wy; _vz[i] -= wz;
            }
            Origin += new Vector3D(fx, fy, fz) * _lu;
            FrameVelocity += new Vector3D(wx, wy, wz) * _vu;
            _outputDirty = true;
        }

        /// <summary>Takes over all particles of another simulation of the same dimensions, in world coordinates.</summary>
        public void Append(PlanetaryImpactSimulation other)
        {
            if (other.Dimensions != Dimensions) throw new ArgumentException("Dimensions differ", nameof(other));
            int start = Count;
            EnsureCapacity(start + other.Count);
            double l = other._lu / _lu, v = other._vu / _vu, m = other._mu / _mu;
            float pressure = (float)(m * v * v / Math.Pow(l, Dimensions));
            var offset = (other.Origin - Origin) / _lu;
            var drift = (other.FrameVelocity - FrameVelocity) / _vu;
            for (int i = 0; i < other.Count; i++)
            {
                int j = start + i;
                _x[j] = (float)(offset.X + other._x[i] * l); _y[j] = (float)(offset.Y + other._y[i] * l); _z[j] = (float)(offset.Z + other._z[i] * l);
                _vx[j] = (float)(drift.X + other._vx[i] * v); _vy[j] = (float)(drift.Y + other._vy[i] * v); _vz[j] = (float)(drift.Z + other._vz[i] * v);
                _u[j] = (float)(other._u[i] * v * v); _du[j] = 0;
                _m[j] = (float)(other._m[i] * m); _v0[j] = (float)(other._v0[i] * Math.Pow(l, Dimensions));
                _sp[j] = (float)(other._sp[i] * l); _b[j] = other._b[i] * pressure; _coh[j] = other._coh[i] * pressure;
                _t0[j] = other._t0[i]; _layer[j] = other._layer[i]; _body[j] = _bodyCounter + other._body[i];
            }
            _bodyCounter += other._bodyCounter;
            Count = start + other.Count;
            _dirty = _outputDirty = true;
        }

        // ---------------------------------------------------------------- user tools

        /// <summary>Gives a total impulse (N s) to the particles within a radius, stronger at the centre.</summary>
        public void ApplyImpulse(Vector3D worldPoint, double radius, Vector3D impulse)
        {
            var c = (worldPoint - Origin) / _lu;
            double r = radius / _lu, weight = 0;
            for (int pass = 0; pass < 2; pass++)
                for (int i = 0; i < Count; i++)
                {
                    double dx = _x[i] - c.X, dy = _y[i] - c.Y, dz = Dimensions == 3 ? _z[i] - c.Z : 0;
                    double d = Math.Sqrt(dx * dx + dy * dy + dz * dz);
                    if (d >= r) continue;
                    double w = 1 - d / r;
                    if (pass == 0) { weight += w * _m[i]; continue; }
                    var dv = impulse * (w / (weight * _mu * _vu));
                    _vx[i] += (float)dv.X; _vy[i] += (float)dv.Y;
                    if (Dimensions == 3) _vz[i] += (float)dv.Z;
                }
            _dirty = _outputDirty = true;
        }

        /// <summary>Adds heat (J per kg) to the particles within a radius.</summary>
        public void Heat(Vector3D worldPoint, double radius, double joulePerKg)
        {
            var c = (worldPoint - Origin) / _lu;
            double r = radius / _lu;
            for (int i = 0; i < Count; i++)
            {
                double dx = _x[i] - c.X, dy = _y[i] - c.Y, dz = _z[i] - c.Z;
                if (dx * dx + dy * dy + dz * dz < r * r) _u[i] = (float)Math.Max(0, _u[i] + joulePerKg / (_vu * _vu));
            }
            _dirty = _outputDirty = true;
        }

        private float[][] StateArrays() => new[] { _x, _y, _z, _vx, _vy, _vz, _u, _m, _v0, _sp, _b, _t0, _coh };

        /// <summary>Saves the particle state.</summary>
        public ImpactSnapshot Save()
        {
            var arrays = StateArrays();
            var s = new ImpactSnapshot
            {
                Count = Count, Bodies = _bodyCounter, Time = Time, Origin = Origin, FrameVelocity = FrameVelocity,
                Data = new float[arrays.Length][], Layer = Layer.ToArray(), Body = Body.ToArray(),
            };
            for (int k = 0; k < arrays.Length; k++) s.Data[k] = new ReadOnlySpan<float>(arrays[k], 0, Count).ToArray();
            // Restored, it starts by working out the forces anew: going on from here must do the same.
            RenewForces();
            return s;
        }

        // Works out all forces from the state as it is, instead of going on with those of the last step.
        // Density and potential stay what they were: they have been seen.
        private void RenewForces()
        {
            var eta = new ReadOnlySpan<float>(_eta, 0, Count).ToArray();
            var phi = new ReadOnlySpan<float>(_phi, 0, Count).ToArray();
            _dirty = true;
            EnsureEvaluated();
            Array.Copy(eta, _eta, Count);
            Array.Copy(phi, _phi, Count);
        }

        /// <summary>Restores a state saved by this instance.</summary>
        public void Restore(ImpactSnapshot s)
        {
            EnsureCapacity(s.Count);
            Count = s.Count; _bodyCounter = s.Bodies; Time = s.Time; Origin = s.Origin; FrameVelocity = s.FrameVelocity;
            var arrays = StateArrays();
            for (int k = 0; k < arrays.Length; k++) Array.Copy(s.Data[k], arrays[k], s.Count);
            Array.Copy(s.Layer, _layer, s.Count);
            Array.Copy(s.Body, _body, s.Count);
            _dirty = _outputDirty = true;
        }

        // ---------------------------------------------------------------- analysis

        private int[] _parent = Array.Empty<int>();

        private int Root(int i)
        {
            while (_parent[i] != i) i = _parent[i] = _parent[_parent[i]];
            return i;
        }

        /// <summary>
        /// Friends-of-friends lumps, largest first. <paramref name="clumpOf"/> receives the lump index
        /// of every particle.
        /// </summary>
        public List<Clump> FindClumps(int[]? clumpOf = null)
        {
            var result = new List<Clump>();
            if (Count == 0) return result;
            EnsureEvaluated();
            if (_parent.Length < Count) _parent = new int[_x.Length];
            for (int i = 0; i < Count; i++) _parent[i] = i;
            var order = _tree.Order;
            for (int group = 0; group < _tree.GroupCount; group++)
            {
                _tree.GetGroup(group, out int start, out int count);
                // The links are shorter than the reach of the kernel, so these are all that can matter.
                var near = Candidates(group, start, count, 0);
                for (int s = start; s < start + count; s++)
                for (int k = 0; k < near.Count; k++)
                {
                    if (near.Index[k] <= s) continue;
                    int i = order[s], j = order[near.Index[k]];
                    float dx = _x[i] - _x[j], dy = _y[i] - _y[j], dz = _z[i] - _z[j];
                    float link = 0.75f * (_sp[i] + _sp[j]);
                    if (dx * dx + dy * dy + dz * dz > link * link) continue;
                    int a = Root(i), b = Root(j);
                    if (a != b) _parent[a] = b;
                }
            }

            var lumps = new Dictionary<int, List<int>>();
            for (int i = 0; i < Count; i++)
            {
                int r = Root(i);
                if (!lumps.TryGetValue(r, out var l)) lumps[r] = l = new List<int>();
                l.Add(i);
            }
            var members = new List<List<int>>(lumps.Values);
            var masses = new Dictionary<List<int>, double>();
            foreach (var l in members)
            {
                double m = 0;
                foreach (int i in l) m += _m[i];
                masses[l] = m;
            }
            members.Sort((a, b) => masses[b].CompareTo(masses[a]));

            double u2 = _vu * _vu;
            for (int c = 0; c < members.Count; c++)
            {
                var list = members[c];
                double m = masses[list];
                var x = Vector3D.Zero;
                var v = Vector3D.Zero;
                double volume = 0;
                foreach (int i in list)
                {
                    x += new Vector3D(_x[i], _y[i], _z[i]) * _m[i];
                    v += new Vector3D(_vx[i], _vy[i], _vz[i]) * _m[i];
                    volume += _v0[i] / Math.Max(_eta[i], 1);
                    if (clumpOf != null) clumpOf[i] = c;
                }
                x /= m;
                v /= m;
                double radius = Dimensions == 3 ? Math.Pow(3 * volume / (4 * Math.PI), 1.0 / 3.0) : Math.Sqrt(volume / Math.PI);
                var spin = Vector3D.Zero;
                double iron = 0, rock = 0, water = 0, gas = 0, outer = 0, outerT = 0, inner = 0, innerT = 0, radial = 0;
                foreach (int i in list)
                {
                    var r = new Vector3D(_x[i], _y[i], _z[i]) - x;
                    var w = new Vector3D(_vx[i], _vy[i], _vz[i]) - v;
                    double mi = _m[i];
                    spin += Vector3D.Cross(r, w) * mi;
                    var layer = (PlanetLayer)_layer[i];
                    if (layer == PlanetLayer.IronCore) iron += mi;
                    else if (layer == PlanetLayer.Water || layer == PlanetLayer.Ice) water += mi;
                    else if (layer >= PlanetLayer.Gas && layer <= PlanetLayer.Plasma) gas += mi;
                    else rock += mi;
                    double t = _t0[i] + _u[i] * u2 / PlanetMaterials.Get(layer).SpecificHeat;
                    double d = r.Magnitude;
                    if (d > 0.75 * radius) { outer += mi; outerT += mi * t; }
                    else { inner += mi; innerT += mi * t; }
                    if (d > 0) { double vr = Vector3D.Dot(w, r) / d; radial += mi * vr * vr; }
                }
                double escape = Math.Sqrt(_g * m / Math.Max(radius, 0.5));
                result.Add(new Clump
                {
                    Mass = m * _mu, Count = list.Count, Position = Origin + x * _lu, Velocity = FrameVelocity + v * _vu,
                    Radius = radius * _lu, Spin = spin * (_mu * _lu * _vu), Composition = new Composition(iron, rock, water, gas),
                    SurfaceTemperature = outer > 0 ? outerT / outer : 0, CoreTemperature = inner > 0 ? innerT / inner : 0,
                    Agitation = list.Count > 1 && escape > 0 ? Math.Sqrt(radial / m) / escape : 0,
                });
            }
            return result;
        }

        /// <summary>Classifies the mass around the largest remnant from its two body orbits.</summary>
        public ImpactOutcome AnalyzeDebris()
        {
            var of = new int[Count];
            var clumps = FindClumps(of);
            var o = new ImpactOutcome();
            if (clumps.Count == 0) return o;
            var main = clumps[0];
            o.LargestMass = main.Mass;
            o.SecondMass = clumps.Count > 1 ? clumps[1].Mass : 0;
            double mu = G * main.Mass;
            for (int i = 0; i < Count; i++)
            {
                if (of[i] == 0) continue;
                var r = Origin + new Vector3D(_x[i], _y[i], _z[i]) * _lu - main.Position;
                var v = FrameVelocity + new Vector3D(_vx[i], _vy[i], _vz[i]) * _vu - main.Velocity;
                double m = _m[i] * _mu;
                if (v.MagnitudeSquared / 2 >= mu / r.Magnitude) o.EscapingMass += m;
                else if (Kepler.Periapsis(mu, r, v) < 1.05 * main.Radius || r.Magnitude < 1.05 * main.Radius) o.FallbackMass += m;
                else o.OrbitingMass += m;
            }
            return o;
        }

        /// <summary>A body built from a lump; kind and look follow its composition.</summary>
        private CelestialBody ToBody(Clump c)
        {
            var k = c.Composition;
            var kind = k.Gas > 0.5 ? BodyKind.GasGiant : k.Water > 0.4 ? BodyKind.Dwarf : c.Radius < 2e5 ? BodyKind.Asteroid : BodyKind.Rocky;
            var body = new CelestialBody
            {
                Kind = kind, Mass = c.Mass, Radius = c.Radius, Composition = k, Position = c.Position, Velocity = c.Velocity,
                SurfaceTemperature = c.SurfaceTemperature, CoreTemperature = c.CoreTemperature,
                Name = "Remnant", NameIt = "Residuo", GravityMultiplier = _gravity,
            };
            double l = c.Spin.Magnitude;
            if (l > 0)
            {
                body.SpinAxis = c.Spin / l;
                body.SpinPeriod = Math.Max(0.4 * c.Mass * c.Radius * c.Radius * 2 * Math.PI / l, 0.7 * body.BreakUpPeriod);
            }
            else body.SpinPeriod = 0;
            return body;
        }

        /// <summary>Lumps holding at least a fraction of the mass, as bodies, largest first.</summary>
        public List<CelestialBody> ToCelestialBodies(double minimumFraction = 0.02)
        {
            var clumps = FindClumps();
            var list = new List<CelestialBody>();
            double total = TotalMass;
            foreach (var c in clumps)
                if (list.Count == 0 || (c.Mass >= minimumFraction * total && c.Count >= 10)) list.Add(ToBody(c));
            return list;
        }

        internal CelestialBody BodyFromClump(Clump c) => ToBody(c);

        /// <summary>
        /// Gives a small solid body the shape of the matter it is made from: the particles whose clump
        /// (<paramref name="of"/>, from <see cref="FindClumps"/>) is marked in <paramref name="mine"/>.
        /// Position and spin of the body must be final.
        /// </summary>
        internal void Shape(CelestialBody body, int[] of, bool[] mine)
        {
            body.Outline = null;
            if (body.Radius >= BodyOutline.LargestRadius || body.Kind == BodyKind.Star || body.Composition.Gas > 0.5) return;
            var members = new List<int>();
            var centre = Vector3D.Zero;
            double mass = 0;
            for (int i = 0; i < Count; i++)
            {
                if (!mine[of[i]]) continue;
                members.Add(i);
                GetParticleState(i, out var x, out _, out double m, out _);
                centre += (x - body.Position) * m;
                mass += m;
            }
            if (members.Count < 12) return;
            centre /= mass;
            // Matter that fell in from afar moves the centre of mass a little; if a lot, the shape is that of the lump alone.
            if (centre.Magnitude < 0.2 * body.Radius) centre = Vector3D.Zero;
            var points = new Vector3D[members.Count];
            var volumes = new double[members.Count];
            double cell = Math.Pow(_lu, Dimensions);
            for (int n = 0; n < points.Length; n++)
            {
                int i = members[n];
                GetParticleState(i, out var x, out _, out _, out _);
                points[n] = BodyOutline.ToBodyFrame(body, x - body.Position - centre);
                volumes[n] = _v0[i] / Math.Max(_eta[i], 1) * cell;
            }
            body.Outline = BodyOutline.FromMatter(points, volumes, Dimensions);
        }

        internal void GetParticleState(int i, out Vector3D position, out Vector3D velocity, out double mass, out PlanetLayer layer)
        {
            position = Origin + new Vector3D(_x[i], _y[i], _z[i]) * _lu;
            velocity = FrameVelocity + new Vector3D(_vx[i], _vy[i], _vz[i]) * _vu;
            mass = _m[i] * _mu;
            layer = (PlanetLayer)_layer[i];
        }
    }
}
