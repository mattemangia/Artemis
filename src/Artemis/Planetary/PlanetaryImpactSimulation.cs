using System;
using System.Runtime.CompilerServices;
using System.Collections.Generic;
using System.Numerics;
using System.Threading.Tasks;
using Artemis.Core;

namespace Artemis.Planetary
{
    /// <summary>
    /// Self gravitating SPH-like particle simulation of bodies made of layered material, 2D or 3D.
    /// Density is a volume based estimate (quiet across layer boundaries), the equation of state is
    /// Tait plus a thermal term, shocks heat through artificial viscosity. Pair forces are
    /// antisymmetric, gravity uses a Barnes-Hut tree. Positions are floats relative to
    /// <see cref="Origin"/>, velocities relative to <see cref="FrameVelocity"/>.
    /// </summary>
    public sealed partial class PlanetaryImpactSimulation
    {
        private const float Support = 2.2f;      // kernel support in particle spacings

        /// <summary>2 (z locked to 0) or 3.</summary>
        public int Dimensions { get; }
        /// <summary>Number of particles.</summary>
        public int Count { get; private set; }
        /// <summary>Simulated seconds.</summary>
        public double Time { get; private set; }
        /// <summary>World position of the local origin; moves with the frame.</summary>
        public Vector3D Origin { get; set; }
        /// <summary>World velocity of the local frame.</summary>
        public Vector3D FrameVelocity { get; set; }
        private double _gravity = 1;
        /// <summary>Scales the gravitational constant (taken from the first body unless set).</summary>
        public double GravityMultiplier
        {
            get => _gravity;
            set
            {
                if (value == _gravity || !(value > 0)) return;
                _gravity = value;
                if (!_unitsSet) return;
                _g = (float)(G * _mu / (_lu * _vu * _vu));
                _dirty = _outputDirty = true;
            }
        }
        private double G => Kepler.G * _gravity;
        /// <summary>Linear artificial viscosity.</summary>
        public float ViscosityAlpha { get; set; } = 1.0f;
        /// <summary>Quadratic artificial viscosity.</summary>
        public float ViscosityBeta { get; set; } = 2.0f;
        /// <summary>Timestep safety factor.</summary>
        public float Courant { get; set; } = 0.35f;
        /// <summary>Barnes-Hut opening angle.</summary>
        public float Theta { get => _tree.Theta; set => _tree.Theta = value; }

        // Units: length = spacing of the first body, velocity, particle mass.
        private double _lu = 1, _vu = 1, _mu = 1, _tu = 1;
        private float _g;
        private bool _unitsSet, _dirty = true;
        private float _alpha;                  // kernel normalisation
        private float _softening = 0.6f;
        private readonly BarnesHutTree _tree = new();
        private readonly ParallelOptions _parallel = new();

        // Persistent state, original order, internal units.
        private float[] _x = Array.Empty<float>(), _y = Array.Empty<float>(), _z = Array.Empty<float>();
        private float[] _vx = Array.Empty<float>(), _vy = Array.Empty<float>(), _vz = Array.Empty<float>();
        private float[] _ax = Array.Empty<float>(), _ay = Array.Empty<float>(), _az = Array.Empty<float>();
        private float[] _u = Array.Empty<float>(), _du = Array.Empty<float>();
        private float[] _m = Array.Empty<float>(), _v0 = Array.Empty<float>(), _sp = Array.Empty<float>(), _b = Array.Empty<float>();
        private float[] _eta = Array.Empty<float>(), _phi = Array.Empty<float>(), _t0 = Array.Empty<float>(), _coh = Array.Empty<float>();
        private byte[] _layer = Array.Empty<byte>();
        private int[] _body = Array.Empty<int>();

        // Output (SI).
        private float[] _ox = Array.Empty<float>(), _oy = Array.Empty<float>(), _oz = Array.Empty<float>();
        private float[] _ovx = Array.Empty<float>(), _ovy = Array.Empty<float>(), _ovz = Array.Empty<float>();
        private float[] _ot = Array.Empty<float>(), _od = Array.Empty<float>(), _oh = Array.Empty<float>();
        private bool _outputDirty = true;

        /// <summary>X relative to <see cref="Origin"/>, m.</summary>
        public ReadOnlySpan<float> X => Out(ref _ox);
        /// <summary>Y relative to <see cref="Origin"/>, m.</summary>
        public ReadOnlySpan<float> Y => Out(ref _oy);
        /// <summary>Z relative to <see cref="Origin"/>, m.</summary>
        public ReadOnlySpan<float> Z => Out(ref _oz);
        /// <summary>X velocity relative to <see cref="FrameVelocity"/>, m/s.</summary>
        public ReadOnlySpan<float> VX => Out(ref _ovx);
        /// <summary>Y velocity, m/s.</summary>
        public ReadOnlySpan<float> VY => Out(ref _ovy);
        /// <summary>Z velocity, m/s.</summary>
        public ReadOnlySpan<float> VZ => Out(ref _ovz);
        /// <summary>Temperature, K.</summary>
        public ReadOnlySpan<float> Temperature => Out(ref _ot);
        /// <summary>Density, kg/m^3 (2D: the equivalent bulk density).</summary>
        public ReadOnlySpan<float> Density => Out(ref _od);
        /// <summary>Smoothing (kernel support) radius, m.</summary>
        public ReadOnlySpan<float> SmoothingRadius => Out(ref _oh);
        /// <summary>Material layer (<see cref="PlanetLayer"/>).</summary>
        public ReadOnlySpan<byte> Layer => new ReadOnlySpan<byte>(_layer, 0, Count);
        /// <summary>Body each particle started in.</summary>
        public ReadOnlySpan<int> Body => new ReadOnlySpan<int>(_body, 0, Count);

        /// <summary>Creates an empty simulation.</summary>
        public PlanetaryImpactSimulation(int dimensions = 3)
        {
            if (dimensions != 2 && dimensions != 3) throw new ArgumentOutOfRangeException(nameof(dimensions));
            Dimensions = dimensions;
            _alpha = KernelNormalisation(dimensions);
        }

        // Normalises the Wendland C2 sum over an ideal lattice (hexagonal or FCC) to one.
        private static float KernelNormalisation(int dim)
        {
            double sum = 0;
            double v0 = dim == 2 ? Math.Sqrt(3) / 2 : 1 / Math.Sqrt(2);
            foreach (var p in Lattice(dim, 4))
            {
                double q = p.Magnitude / Support;
                if (q < 1) sum += Math.Pow(1 - q, 4) * (4 * q + 1);
            }
            return (float)(Math.Pow(Support, dim) / (v0 * sum));
        }

        // Unit spacing lattice points within the given radius of the origin.
        private static IEnumerable<Vector3D> Lattice(int dim, double radius)
        {
            int n = (int)(radius * 1.5) + 2;
            double s = Math.Sqrt(0.5);
            if (dim == 2)
            {
                for (int j = -n; j <= n; j++)
                    for (int i = -2 * n; i <= 2 * n; i++)
                    {
                        var p = new Vector3D(i + 0.5 * j, j * Math.Sqrt(3) / 2, 0);
                        if (p.MagnitudeSquared <= radius * radius) yield return p;
                    }
            }
            else
            {
                int m = (int)(radius / s) + 2;
                for (int i = -m; i <= m; i++)
                    for (int j = -m; j <= m; j++)
                        for (int k = -m; k <= m; k++)
                        {
                            if (((i + j + k) & 1) != 0) continue;
                            var p = new Vector3D(i * s, j * s, k * s);
                            if (p.MagnitudeSquared <= radius * radius) yield return p;
                        }
            }
        }

        private void EnsureCapacity(int n)
        {
            if (n <= _x.Length) return;
            int cap = Math.Max(n, _x.Length * 3 / 2) + 16;
            Array.Resize(ref _x, cap); Array.Resize(ref _y, cap); Array.Resize(ref _z, cap);
            Array.Resize(ref _vx, cap); Array.Resize(ref _vy, cap); Array.Resize(ref _vz, cap);
            Array.Resize(ref _ax, cap); Array.Resize(ref _ay, cap); Array.Resize(ref _az, cap);
            Array.Resize(ref _u, cap); Array.Resize(ref _du, cap);
            Array.Resize(ref _m, cap); Array.Resize(ref _v0, cap); Array.Resize(ref _sp, cap); Array.Resize(ref _b, cap);
            Array.Resize(ref _eta, cap); Array.Resize(ref _phi, cap); Array.Resize(ref _t0, cap); Array.Resize(ref _coh, cap);
            Array.Resize(ref _layer, cap); Array.Resize(ref _body, cap);
        }

        private float[] Out(ref float[] a)
        {
            SyncOutput();
            // Callers see exactly Count entries.
            if (a.Length != Count) Array.Resize(ref a, Count);
            return a;
        }

        private void SyncOutput()
        {
            if (!_outputDirty) return;
            EnsureEvaluated();
            _outputDirty = false;
            if (_ox.Length != Count)
            {
                _ox = new float[Count]; _oy = new float[Count]; _oz = new float[Count];
                _ovx = new float[Count]; _ovy = new float[Count]; _ovz = new float[Count];
                _ot = new float[Count]; _od = new float[Count]; _oh = new float[Count];
            }
            float lu = (float)_lu, vu = (float)_vu;
            double u2 = _vu * _vu;
            for (int i = 0; i < Count; i++)
            {
                var info = PlanetMaterials.Get((PlanetLayer)_layer[i]);
                _ox[i] = _x[i] * lu; _oy[i] = _y[i] * lu; _oz[i] = _z[i] * lu;
                _ovx[i] = _vx[i] * vu; _ovy[i] = _vy[i] * vu; _ovz[i] = _vz[i] * vu;
                _ot[i] = (float)Math.Max(3, _t0[i] + _u[i] * u2 / info.SpecificHeat);
                _od[i] = (float)(info.Density * _eta[i]);
                _oh[i] = Support * _sp[i] * lu;
            }
        }

        /// <summary>Total particle mass, kg.</summary>
        public double TotalMass
        {
            get
            {
                double m = 0;
                for (int i = 0; i < Count; i++) m += _m[i];
                return m * _mu;
            }
        }

        /// <summary>World linear momentum.</summary>
        public Vector3D Momentum()
        {
            double px = 0, py = 0, pz = 0, m = 0;
            for (int i = 0; i < Count; i++) { px += (double)_m[i] * _vx[i]; py += (double)_m[i] * _vy[i]; pz += (double)_m[i] * _vz[i]; m += _m[i]; }
            return new Vector3D(px, py, pz) * (_mu * _vu) + FrameVelocity * (m * _mu);
        }

        /// <summary>Angular momentum about the local origin in the local frame.</summary>
        public Vector3D AngularMomentum()
        {
            var l = Vector3D.Zero;
            for (int i = 0; i < Count; i++)
                l += Vector3D.Cross(new Vector3D(_x[i], _y[i], _z[i]), new Vector3D(_vx[i], _vy[i], _vz[i])) * _m[i];
            return l * (_mu * _lu * _vu);
        }

        /// <summary>Kinetic, gravitational, elastic and thermal energy in the local frame, J.</summary>
        public void Energy(out double kinetic, out double gravitational, out double elastic, out double thermal)
        {
            EnsureEvaluated();
            double k = 0, g = 0, e = 0, t = 0;
            for (int i = 0; i < Count; i++)
            {
                k += 0.5 * _m[i] * ((double)_vx[i] * _vx[i] + (double)_vy[i] * _vy[i] + (double)_vz[i] * _vz[i]);
                g += 0.5 * _m[i] * _phi[i];
                t += (double)_m[i] * _u[i];
                double eta = _eta[i];
                if (eta > 1)
                {
                    double gamma = PlanetMaterials.Get((PlanetLayer)_layer[i]).Gamma;
                    e += _v0[i] * _b[i] * ((Math.Pow(eta, gamma - 1) - 1) / (gamma - 1) + 1 / eta - 1);
                }
            }
            double unit = _mu * _vu * _vu;
            kinetic = k * unit; gravitational = g * unit; elastic = e * unit; thermal = t * unit;
        }

        /// <summary>Sum of the four energy terms.</summary>
        public double TotalEnergy()
        {
            Energy(out double k, out double g, out double e, out double t);
            return k + g + e + t;
        }

        // ---------------------------------------------------------------- stepping

        /// <summary>Largest stable step in seconds for the current state.</summary>
        public double StableStep
        {
            get { EnsureEvaluated(); return _dtStable * _tu; }
        }

        /// <summary>Advances up to <paramref name="simSeconds"/>; returns the time really simulated.</summary>
        public double Advance(double simSeconds, int maxSubSteps = 100)
        {
            if (Count == 0) return 0;
            double done = 0;
            for (int i = 0; i < maxSubSteps && done < simSeconds * (1 - 1e-9); i++)
            {
                double dt = StableStep;
                double remaining = simSeconds - done;
                if (dt >= remaining) dt = remaining;
                else if (2 * dt > remaining) dt = remaining / 2;
                StepInternal((float)(dt / _tu));
                done += dt;
            }
            return done;
        }

        /// <summary>One stable step; returns its length in seconds.</summary>
        public double Step() => Advance(double.MaxValue / 4, 1);

        private void EnsureEvaluated()
        {
            if (Count == 0) return;
            if (!_dirty)
            {
                // Bodies outside changed, the particles did not: the forces among these still hold.
                if (_externalDirty) CompleteForces();
                return;
            }
            _dirty = false;
            _gravityCount = -1;
            Array.Copy(_vx, _pvxFor(Count), Count);
            Array.Copy(_vy, _pvy, Count);
            Array.Copy(_vz, _pvz, Count);
            Array.Copy(_u, _pu, Count);
            Evaluate();
        }

        private float[] _pvx = Array.Empty<float>(), _pvy = Array.Empty<float>(), _pvz = Array.Empty<float>(), _pu = Array.Empty<float>();

        private float[] _pvxFor(int n)
        {
            if (_pvx.Length < n)
            {
                int cap = _x.Length;
                _pvx = new float[cap]; _pvy = new float[cap]; _pvz = new float[cap]; _pu = new float[cap];
            }
            return _pvx;
        }

        private void StepInternal(float dt)
        {
            EnsureEvaluated();
            float h = 0.5f * dt;
            for (int e = 0; e < _external.Count; e++) _tideImpulse[e] += _tideForce[e] * (0.5 * dt * _tu);
            _pvxFor(Count);
            for (int i = 0; i < Count; i++)
            {
                _vx[i] += _ax[i] * h; _vy[i] += _ay[i] * h; _vz[i] += _az[i] * h;
                _u[i] += _du[i] * h;
                _x[i] += _vx[i] * dt; _y[i] += _vy[i] * dt; _z[i] += _vz[i] * dt;
                _pvx[i] = _vx[i] + _ax[i] * h; _pvy[i] = _vy[i] + _ay[i] * h; _pvz[i] = _vz[i] + _az[i] * h;
                _pu[i] = Math.Max(0, _u[i] + _du[i] * h);
            }
            _gravityAge += dt;
            _gravityUses++;
            Evaluate();
            for (int i = 0; i < Count; i++)
            {
                _vx[i] += _ax[i] * h; _vy[i] += _ay[i] * h; _vz[i] += _az[i] * h;
                _u[i] = Math.Max(0, _u[i] + _du[i] * h);
            }
            for (int e = 0; e < _external.Count; e++) _tideImpulse[e] += _tideForce[e] * (0.5 * dt * _tu);
            Time += dt * _tu;
            Origin += FrameVelocity * (dt * _tu);
            _outputDirty = true;
            if (_external.Count > 0) AbsorbIntoExternal();
        }

        // ---------------------------------------------------------------- forces

        // Sorted working copies.
        private float[] _sh = Array.Empty<float>(), _svx = Array.Empty<float>(), _svy = Array.Empty<float>(), _svz = Array.Empty<float>();
        private float[] _sv0 = Array.Empty<float>(), _su = Array.Empty<float>(), _sb = Array.Empty<float>(), _scoh = Array.Empty<float>();
        private float[] _sax = Array.Empty<float>(), _say = Array.Empty<float>(), _saz = Array.Empty<float>(), _sphi = Array.Empty<float>();
        private float[] _seta = Array.Empty<float>(), _sA = Array.Empty<float>(), _sAth = Array.Empty<float>(), _scs = Array.Empty<float>();
        private float[] _sdu = Array.Empty<float>(), _sdt = Array.Empty<float>(), _srho = Array.Empty<float>();
        private byte[] _sl = Array.Empty<byte>();
        private int[] _nbCount = Array.Empty<int>();
        // Per particle, the vectors of candidates of its group that hold a neighbour: found with the density,
        // used again for the forces. The tree does not change in between, so the candidates are the same.
        private const int MaxBlocks = 96;
        private ushort[] _blocks = Array.Empty<ushort>();
        private int[] _blockCount = Array.Empty<int>();
        private (int[] Index, int Count)[] _near = Array.Empty<(int[], int)>();
        private float _dtStable, _dtInternal;
        private bool _externalDirty;
        private readonly WorkSharing _team = new();
        private Action<int>? _densityJob, _forceJob;

        // Gravity has a time step of its own. Between asteroids it changes over many minutes, while the shock
        // needs steps of a tenth of a second: the same field serves until a hundredth of the time in which it
        // could move a particle by its own size. Between planets that is less than one step.
        private const float GravityHold = 0.01f;
        private const int GravityUses = 8;
        private float[] _gx = Array.Empty<float>(), _gy = Array.Empty<float>(), _gz = Array.Empty<float>();
        private float _gravityAge, _gravityLimit;
        private int _gravityUses, _gravityCount = -1;
        private bool _walkGravity;

        private void Evaluate()
        {
            int n = Count;
            _walkGravity = _gravityCount != n || _gravityUses >= GravityUses || _gravityAge > _gravityLimit;
            _tree.Build(_x, _y, _z, _m, n);
            if (_sh.Length < n)
            {
                int cap = _x.Length;
                _sh = new float[cap]; _svx = new float[cap]; _svy = new float[cap]; _svz = new float[cap];
                _sv0 = new float[cap]; _su = new float[cap]; _sb = new float[cap]; _scoh = new float[cap];
                _sax = new float[cap]; _say = new float[cap]; _saz = new float[cap]; _sphi = new float[cap];
                _seta = new float[cap]; _sA = new float[cap]; _sAth = new float[cap]; _scs = new float[cap];
                _sdu = new float[cap]; _sdt = new float[cap]; _srho = new float[cap]; _sl = new byte[cap];
                _nbCount = new int[cap]; _blocks = new ushort[cap * MaxBlocks]; _blockCount = new int[cap];
            }
            if (_near.Length < _tree.GroupCount)
            {
                int had = _near.Length;
                Array.Resize(ref _near, _tree.GroupCount + _tree.GroupCount / 4);
                for (int g = had; g < _near.Length; g++) _near[g].Index = Array.Empty<int>();
            }
            var order = _tree.Order;
            for (int s = 0; s < n; s++)
            {
                int i = order[s];
                float h = Support * _sp[i];
                _sh[s] = h;
                _svx[s] = _pvx[i]; _svy[s] = _pvy[i]; _svz[s] = _pvz[i];
                _sv0[s] = _v0[i]; _su[s] = _pu[i]; _sb[s] = _b[i]; _scoh[s] = _coh[i]; _sl[s] = _layer[i];
            }

            _tree.SetReach(_sh);
            _densityJob ??= DensityGroup;
            _team.Run(_tree.GroupCount, _densityJob, _parallel);
            if (_walkGravity) KeepGravity(n);
            _forceJob ??= ForceGroup;
            _team.Run(_tree.GroupCount, _forceJob, _parallel);

            float dtMin = float.MaxValue;
            for (int s = 0; s < n; s++)
            {
                int i = order[s];
                _du[i] = _sdu[s];
                _eta[i] = _seta[s];
                _phi[i] = _sphi[s];
                if (_sdt[s] < dtMin) dtMin = _sdt[s];
            }
            _dtInternal = dtMin;
            CompleteForces();
        }

        // Forces of the particles on each other, from the last evaluation, and those from outside.
        private void CompleteForces()
        {
            _externalDirty = false;
            var order = _tree.Order;
            for (int s = 0; s < Count; s++)
            {
                int i = order[s];
                _ax[i] = _sax[s]; _ay[i] = _say[s]; _az[i] = _saz[s];
            }
            _dtStable = _dtInternal;
            ApplyExternalForces();
        }

        // The tree is not exactly symmetric; self-gravity must not push the body as a whole.
        private void KeepGravity(int n)
        {
            double fx = 0, fy = 0, fz = 0, total = 0;
            var order = _tree.Order;
            for (int s = 0; s < n; s++)
            {
                double m = _m[order[s]];
                fx += m * _sax[s]; fy += m * _say[s]; fz += m * _saz[s];
                total += m;
            }
            if (total <= 0) total = 1;
            float x = (float)(fx / total), y = (float)(fy / total), z = (float)(fz / total);
            if (_gx.Length < n) { _gx = new float[_x.Length]; _gy = new float[_x.Length]; _gz = new float[_x.Length]; }
            float quickest = 0;
            for (int s = 0; s < n; s++)
            {
                int i = order[s];
                float ax = _sax[s] - x, ay = _say[s] - y, az = _saz[s] - z;
                _sax[s] = _gx[i] = ax; _say[s] = _gy[i] = ay; _saz[s] = _gz[i] = az;
                quickest = Math.Max(quickest, (ax * ax + ay * ay + az * az) / (_sp[i] * _sp[i]));
            }
            _gravityAge = 0;
            _gravityUses = 0;
            _gravityCount = n;
            // The square root of size over acceleration, for the particle where it is shortest.
            _gravityLimit = quickest > 0 ? GravityHold / (float)Math.Sqrt(Math.Sqrt(quickest)) : float.MaxValue;
        }

        // Particles near enough to a group to touch any of it, followed by lanes far away from everything.
        [MethodImpl(Lanes.Optimized)]
        private BarnesHutTree.Scratch Candidates(int group, int start, int count, int columns)
        {
            _tree.GetGroupBounds(group, out var min, out var max);
            float hg = 0;
            for (int s = start; s < start + count; s++) hg = Math.Max(hg, _sh[s]);
            var list = BarnesHutTree.ThreadScratch;
            _tree.QueryNear(min, max, hg, list);
            int width = Vector<float>.Count;
            list.EnsureRoom(width);
            list.EnsureColumns(columns);
            for (int k = 0; k < list.Count; k++) list.M[k] = _sh[list.Index[k]];
            for (int k = list.Count; k < list.Count + width; k++) { list.X[k] = list.Y[k] = list.Z[k] = 1e18f; list.M[k] = 0; }
            return list;
        }

        // Needed at full speed from the first step of the first collision.
        [MethodImpl(Lanes.Optimized)]
        private void DensityGroup(int group)
        {
            _tree.GetGroup(group, out int start, out int count);
            if (_walkGravity) _tree.GroupGravity(group, _g, _softening, _sax, _say, _saz, _sphi);
            else
                for (int s = start; s < start + count; s++)
                {
                    int i = _tree.Order[s];
                    _sax[s] = _gx[i]; _say[s] = _gy[i]; _saz[s] = _gz[i]; _sphi[s] = _phi[i];
                }
            var list = Candidates(group, start, count, 1);
            ref var near = ref _near[group];
            if (near.Index.Length < list.Count) near.Index = new int[list.Count + list.Count / 4 + 16];
            Array.Copy(list.Index, near.Index, list.Count);
            near.Count = list.Count;
            int width = Vector<float>.Count, candidates = list.Count;
            float[] X = list.X, Y = list.Y, Z = list.Z, H = list.M, V0 = list.Extra[0];
            for (int k = 0; k < candidates; k++) V0[k] = _sv0[list.Index[k]];
            for (int k = candidates; k < candidates + width; k++) V0[k] = 0;

            bool flat = Dimensions == 2;
            // Room for the whole vectors written past the end.
            Span<ushort> blocks = candidates < 8192 ? stackalloc ushort[candidates / width + 8] : new ushort[candidates / width + 8];
            var half = new Vector<float>(0.5f);
            var one = Vector<float>.One;
            var four = new Vector<float>(4f);
            // Keeps the root finite where a particle meets itself.
            var tiny = new Vector<float>(1e-24f);
            for (int s = start; s < start + count; s++)
            {
                var px = new Vector<float>(_tree.SX[s]);
                var py = new Vector<float>(_tree.SY[s]);
                var pz = new Vector<float>(_tree.SZ[s]);
                var vh = new Vector<float>(_sh[s]);
                var sum = Vector<float>.Zero;
                var found = Vector<int>.Zero;
                int used = 0;
                // Which vectors matter is unpredictable: noting them down without a branch is the fast way.
                int b0 = Lanes.Within(X, Y, Z, H, candidates, px, py, pz, vh, blocks, ref used);
                for (int b = b0; b * width < candidates; b++)
                {
                    int k = b * width;
                    var dx = Lanes.At(X, k) - px;
                    var dy = Lanes.At(Y, k) - py;
                    var dz = Lanes.At(Z, k) - pz;
                    var h = (Lanes.At(H, k) + vh) * half;
                    blocks[used] = (ushort)b;
                    used += Vector.LessThanAny(Lanes.MulAdd(dx, dx, Lanes.MulAdd(dy, dy, dz * dz)), h * h) ? 1 : 0;
                }
                _blockCount[s] = used <= MaxBlocks ? used : -1;
                if (used <= MaxBlocks) blocks.Slice(0, used).CopyTo(_blocks.AsSpan(s * MaxBlocks));
                for (int b = 0; b < used; b++)
                {
                    int k = blocks[b] * width;
                    var dx = Lanes.At(X, k) - px;
                    var dy = Lanes.At(Y, k) - py;
                    var dz = Lanes.At(Z, k) - pz;
                    var r2 = Lanes.MulAdd(dx, dx, Lanes.MulAdd(dy, dy, dz * dz));
                    var h = (Lanes.At(H, k) + vh) * half;
                    var mask = Vector.LessThan(r2, h * h);
                    var inverse = one / h;
                    var q = r2 * Lanes.InverseRoot(r2 + tiny) * inverse;
                    var t = one - q;
                    var t2 = t * t;
                    var kernel = t2 * t2 * Lanes.MulAdd(four, q, one) * inverse * inverse;
                    if (!flat) kernel *= inverse;
                    // The particle itself is among them, at distance zero.
                    sum = Lanes.MulAdd(Lanes.At(V0, k), Vector.ConditionalSelect(mask, kernel, Vector<float>.Zero), sum);
                    found -= mask;
                }
                float eta = _alpha * Lanes.Sum(sum);
                _nbCount[s] = Vector.Dot(found, Vector<int>.One) - 1;
                _seta[s] = eta;
                _srho[s] = _tree.SM[s] / _sv0[s] * eta;

                var info = PlanetMaterials.Get((PlanetLayer)_sl[s]);
                float gamma = (float)info.Gamma;
                float rho0 = _tree.SM[s] / _sv0[s];
                float thermal = (float)info.Grueneisen * rho0 * eta * _su[s];
                float cold = eta > 1 ? _sb[s] * (Pow(eta, gamma) - 1) : Math.Max(_sb[s] * (Pow(eta, gamma) - 1), -_scoh[s]);
                float volume = _sv0[s] / (eta * eta);
                _sA[s] = (cold + thermal) * volume;
                _sAth[s] = thermal * volume;
                float stiff = _sb[s] * gamma * Pow(Math.Max(eta, 1), gamma - 1) + (float)info.Grueneisen * rho0 * _su[s];
                _scs[s] = (float)Math.Sqrt(stiff / rho0);
            }
        }

        private static float Pow(float x, float gamma)
        {
            if (gamma == 4) { float s = x * x; return s * s; }
            if (gamma == 2) return x * x;
            if (gamma == 5) { float s = x * x; return s * s * x; }
            return (float)Math.Pow(x, gamma);
        }

        [MethodImpl(Lanes.Optimized)]
        private void ForceGroup(int group)
        {
            _tree.GetGroup(group, out int start, out int count);
            bool flat = Dimensions == 2;
            float[] M = _tree.SM;
            float alpha = ViscosityAlpha, beta = ViscosityBeta;
            var list = BarnesHutTree.ThreadScratch;
            var near = _near[group].Index;
            int width = Vector<float>.Count, candidates = _near[group].Count;
            list.Count = 0;
            list.EnsureRoom(candidates + width);
            list.EnsureColumns(8);
            float[] X = list.X, Y = list.Y, Z = list.Z, H = list.M;
            float[] VX = list.Extra[0], VY = list.Extra[1], VZ = list.Extra[2], V0 = list.Extra[3], A = list.Extra[4];
            float[] Sound = list.Extra[5], Rho = list.Extra[6], Mass = list.Extra[7];
            for (int k = 0; k < candidates; k++)
            {
                int j = near[k];
                X[k] = _tree.SX[j]; Y[k] = _tree.SY[j]; Z[k] = _tree.SZ[j]; H[k] = _sh[j];
                VX[k] = _svx[j]; VY[k] = _svy[j]; VZ[k] = _svz[j];
                V0[k] = _sv0[j]; A[k] = _sA[j]; Sound[k] = _scs[j];
                Rho[k] = _srho[j]; Mass[k] = M[j];
            }
            for (int k = candidates; k < candidates + width; k++) { X[k] = Y[k] = Z[k] = 1e18f; H[k] = 0; }
            for (int k = candidates; k < candidates + width; k++)
                VX[k] = VY[k] = VZ[k] = V0[k] = A[k] = Sound[k] = Rho[k] = Mass[k] = 0;

            Vector<float> zero = Vector<float>.Zero, one = Vector<float>.One, half = new(0.5f), tiny = new(1e-24f);
            Vector<float> slope = new(-20 * _alpha), vAlpha = new(alpha), vBeta = new(beta), soft = new(0.01f);
            for (int s = start; s < start + count; s++)
            {
                float vx = _svx[s], vy = _svy[s], vz = _svz[s], hi = _sh[s], ci = _scs[s];
                Vector<float> px = new(_tree.SX[s]), py = new(_tree.SY[s]), pz = new(_tree.SZ[s]);
                Vector<float> pvx = new(vx), pvy = new(vy), pvz = new(vz), vh = new(hi), v0 = new(_sv0[s]);
                Vector<float> ai = new(_sA[s]), athi = new(_sAth[s]), sound = new(ci), rhoi = new(_srho[s]);
                Vector<float> sx = zero, sy = zero, sz = zero, sheat = zero, slowest = zero, heaviest = new(M[s]);
                int all = _blockCount[s], used = all >= 0 ? all : (candidates + width - 1) / width;
                var blocks = _blocks.AsSpan(s * MaxBlocks, MaxBlocks);
                for (int b = 0; b < used; b++)
                {
                    int k = (all >= 0 ? blocks[b] : b) * width;
                    var dx = px - Lanes.At(X, k);
                    var dy = py - Lanes.At(Y, k);
                    var dz = pz - Lanes.At(Z, k);
                    var r2 = Lanes.MulAdd(dx, dx, Lanes.MulAdd(dy, dy, dz * dz));
                    var h = (Lanes.At(H, k) + vh) * half;
                    var mask = Vector.LessThan(r2, h * h);
                    var inverse = one / h;
                    var t = Vector.Max(one - r2 * Lanes.InverseRoot(r2 + tiny) * inverse, zero);
                    var inverse2 = inverse * inverse;
                    var w = slope * t * t * t * inverse2 * inverse2;
                    if (!flat) w *= inverse;
                    w = Vector.ConditionalSelect(mask, w, zero);
                    heaviest = Vector.Max(heaviest, Vector.ConditionalSelect(mask, Lanes.At(Mass, k), zero));

                    var vj = Lanes.At(V0, k);
                    var pressure = Lanes.MulAdd(ai, vj, Lanes.At(A, k) * v0);
                    var vr = Lanes.MulAdd(pvx - Lanes.At(VX, k), dx, Lanes.MulAdd(pvy - Lanes.At(VY, k), dy, (pvz - Lanes.At(VZ, k)) * dz));
                    var vdg = vr * w;
                    var heat = athi * vj;

                    // Artificial viscosity between particles that approach.
                    var hs = half * h;
                    var mu = Vector.ConditionalSelect(mask, Vector.Min(hs * vr / Lanes.MulAdd(soft * hs, hs, r2), zero), zero);
                    var c = half * (sound + Lanes.At(Sound, k));
                    var rho = half * (rhoi + Lanes.At(Rho, k));
                    var visc = rho * mu * (vBeta * mu - vAlpha * c) * v0 * vj;
                    pressure += visc;
                    heat = Lanes.MulAdd(half, visc, heat);
                    slowest = Vector.Min(slowest, mu);

                    sheat = Lanes.MulAdd(heat, vdg, sheat);
                    var push = pressure * w;
                    sx = Lanes.MulAdd(push, dx, sx); sy = Lanes.MulAdd(push, dy, sy); sz = Lanes.MulAdd(push, dz, sz);
                }
                float fx = -Lanes.Sum(sx), fy = -Lanes.Sum(sy), fz = -Lanes.Sum(sz), heatSum = Lanes.Sum(sheat);
                float muMax = Lanes.Largest(-slowest), heavy = Lanes.Largest(heaviest) / M[s];
                float inv = 1 / M[s];
                _sax[s] += fx * inv; _say[s] += fy * inv; _saz[s] += fz * inv;
                if (flat) _saz[s] = 0;
                _sdu[s] = heatSum * inv;

                // A light particle next to heavy ones responds faster than its own sound speed.
                float signal = (ci + 0.6f * (alpha * ci + beta * muMax)) * (float)Math.Sqrt(heavy);
                float dt = Courant * 0.5f * hi / Math.Max(signal, 1e-6f);
                float a = (float)Math.Sqrt(_sax[s] * _sax[s] + _say[s] * _say[s] + _saz[s] * _saz[s]);
                float sp = hi / Support;
                if (a > 0) dt = Math.Min(dt, 0.4f * (float)Math.Sqrt(sp / a));
                float speed = (float)Math.Sqrt(vx * vx + vy * vy + vz * vz);
                if (speed > 0 && _nbCount[s] > 3) dt = Math.Min(dt, 0.5f * sp / speed);
                _sdt[s] = dt;
            }
        }
    }
}
