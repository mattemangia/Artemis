// Long waves on the open sea, far finer than the climate grid: linear shallow water with bottom friction on a reduced
// latitude-longitude grid (rows near the poles hold half, a quarter... as many cells, so no cell is much narrower than
// it is tall and the time step stays long without any polar filter).
using System;
using System.Numerics;

namespace Artemis.Planetary.Surface
{
    /// <summary>
    /// Height of the sea above its resting level, m, on a grid of its own. Coasts are walls; land smaller than a cell
    /// closes part of the faces around it (see SeaWaveField.Porosity.cs); the speed follows the depth; the net volume of the waves is conserved. Same steps give the same bits whatever the threads and the
    /// vector width. Body-fixed frame as <see cref="PlanetSurface"/>.
    /// </summary>
    public sealed partial class SeaWaveField : IDisposable
    {
        /// <summary>Columns at the equator and rows.</summary>
        public int Width { get; }
        /// <summary>Rows.</summary>
        public int Height { get; }
        /// <summary>Radius of the body, m.</summary>
        public double Radius { get; }
        /// <summary>Surface gravity, m/s².</summary>
        public double Gravity { get; }
        // Sea level it was made for: with the first relief, it says where its shores are, now and after loading.
        internal double Level;
        /// <summary>Time since the newest impact, s.</summary>
        public double Age { get; private set; }
        /// <summary>
        /// Lets the heights fall with time as the rim wave law has them (A ∝ 1/distance). A non-dispersive wave on a
        /// sphere only spreads along its circumference; the rest stands for the dispersion and breaking left out.
        /// </summary>
        public bool SpreadingLoss { get; set; } = true;
        /// <summary>Largest height or depth of the waves after the last step, m.</summary>
        public float Peak { get; private set; }
        /// <summary>Steps taken by the last <see cref="Advance"/>.</summary>
        public int LastSteps { get; private set; }
        /// <summary>Longest stable time step, s.</summary>
        public double StableStep { get; }

        private const float Dry = 10f;
        private const double Manning = 0.025, SpreadExponent = 0.3;
        // Damps what the grid can barely hold (the rate grows as the square of the frequency): a wave of four cells
        // fades in about two hours, the long rim wave hardly at all. Seconds.
        private const double Damping = 4;

        // Row j holds _count[j] cells from _start[j]; one spare element before and after closes the circle.
        private readonly int[] _count, _start, _edge, _edgeStart;
        private readonly float[] _depth, _eta, _qx, _gx, _fx;
        // The heights the fluxes feel: with a little of their last change, which damps the shortest waves.
        private readonly float[] _head;
        // Faces between row j and j+1, as many as the finer of the two rows: flux southwards.
        private readonly float[] _qy, _gy, _fy;
        private readonly float[][] _north, _south;
        private readonly float[] _peak;
        private readonly double[] _area, _cellWidth, _faceLength;
        private readonly double _dy, _t0Default;
        private double _t0;
        private float _dt, _decay;
        private readonly RowPool _pool;
        private readonly bool _ownsPool;
        private readonly Action<int> _fluxRow, _heightRow;

        /// <summary>Makes a calm sea.</summary>
        /// <param name="radius">Radius of the body, m.</param>
        /// <param name="gravity">Gravity, m/s².</param>
        /// <param name="width">Columns at the equator, a multiple of 64.</param>
        /// <param name="depth">Depth of the water, m, by latitude and longitude (rad) and the size of the cell (rad);
        /// less than 10 m is land.</param>
        /// <param name="threads">Threads of its own.</param>
        public SeaWaveField(double radius, double gravity, int width, Func<double, double, double, double, float> depth, int threads = 1)
            : this(radius, gravity, width, depth, new RowPool(threads)) => _ownsPool = true;

        // With no porosity given, it is read from the depth function at points finer than the cells; with one given (a
        // saved wave) the depths are those of the cells themselves, asked in order.
        internal SeaWaveField(double radius, double gravity, int width, Func<double, double, double, double, float> depth, RowPool pool,
            Porosity? porosity = null, bool sample = true)
        {
            if (width < 64 || width % 64 != 0) throw new ArgumentOutOfRangeException(nameof(width));
            Radius = radius;
            Gravity = gravity;
            Width = width;
            Height = width / 2;
            _pool = pool;
            int h = Height;
            _count = new int[h];
            _start = new int[h];
            _area = new double[h];
            _cellWidth = new double[h];
            _peak = new float[h];
            double dLat = Math.PI / h;
            _dy = radius * dLat;
            int total = 0;
            for (int j = 0; j < h; j++)
            {
                double lat = Math.PI / 2 - (j + 0.5) * dLat;
                int n = Columns(width, j);
                _count[j] = n;
                _start[j] = total + 1;
                total += n + 2;
                double dLon = 2 * Math.PI / n;
                _area[j] = radius * radius * dLon * (Math.Sin(lat + dLat / 2) - Math.Sin(lat - dLat / 2));
                _cellWidth[j] = radius * Math.Cos(lat) * dLon;
            }
            _depth = new float[total];
            _eta = new float[total];
            _head = new float[total];
            _qx = new float[total];
            _gx = new float[total];
            _fx = new float[total];
            _edge = new int[h - 1];
            _edgeStart = new int[h - 1];
            _faceLength = new double[h - 1];
            _north = new float[h][];
            _south = new float[h][];
            int faces = 0;
            for (int j = 0; j < h - 1; j++)
            {
                int m = Math.Max(_count[j], _count[j + 1]);
                _edge[j] = m;
                _edgeStart[j] = faces;
                faces += m;
                _faceLength[j] = radius * Math.Cos(Math.PI / 2 - (j + 1) * dLat) * 2 * Math.PI / m;
            }
            _qy = new float[faces];
            _gy = new float[faces];
            _fy = new float[faces];
            _inverse = new float[total];
            Array.Fill(_inverse, 1f);
            for (int j = 0; j < h; j++)
            {
                _north[j] = new float[_count[j]];
                _south[j] = new float[_count[j]];
            }
            if (porosity == null && sample) porosity = Sample(depth, faces);
            else
                for (int j = 0; j < h; j++)
                {
                    double lat = Math.PI / 2 - (j + 0.5) * dLat, dLon = 2 * Math.PI / _count[j];
                    for (int i = 0; i < _count[j]; i++)
                    {
                        float d = depth(lat, -Math.PI + (i + 0.5) * dLon, dLat, dLon);
                        _depth[_start[j] + i] = d > Dry ? d : 0;
                    }
                }
            _porosity = porosity;
            porosity?.Storage.CopyTo(_inverse, 0);
            for (int k = 0; porosity != null && k < total; k++) _inverse[k] = 1 / _inverse[k];
            double stable = 1e9;
            for (int j = 0; j < h; j++)
            {
                int k = _start[j], n = _count[j];
                _depth[k - 1] = _depth[k + n - 1];
                _depth[k + n] = _depth[k];
                double deepest = 0;
                for (int i = 0; i < n; i++)
                {
                    Face(_depth[k + i], _depth[k + i + 1], _cellWidth[j], porosity?.East[k + i] ?? 1, out _gx[k + i], out _fx[k + i]);
                    deepest = Math.Max(deepest, _depth[k + i]);
                }
                if (deepest > 0)
                    stable = Math.Min(stable, 1 / (Math.Sqrt(gravity * deepest) * Math.Sqrt(1 / (_cellWidth[j] * _cellWidth[j]) + 1 / (_dy * _dy))));
                if (j == h - 1) continue;
                int m = _edge[j], e = _edgeStart[j];
                for (int i = 0; i < m; i++)
                    Face(_depth[k + i * n / m], _depth[_start[j + 1] + i * _count[j + 1] / m], _dy, porosity?.South[e + i] ?? 1,
                        out _gy[e + i], out _fy[e + i]);
            }
            StableStep = 0.7 * stable;
            _t0Default = 5 * _dy / Math.Sqrt(gravity * 4000);
            _t0 = _t0Default;
            _fluxRow = FluxRow;
            _heightRow = HeightRow;

            // A face partly closed lets through that share of the flux, which the narrow water runs faster to carry.
            void Face(float a, float b, double distance, float open, out float g, out float friction)
            {
                g = friction = 0;
                if (a <= 0 || b <= 0 || open <= 0) return;
                double d = 0.5 * (a + b);
                g = (float)(gravity * d * open / distance);
                friction = (float)(gravity * Manning * Manning / (Math.Pow(d, 1.0 / 3) * d * d * open));
            }
        }

        // A copy that shares nothing that changes (the grid and the depths never do).
        private SeaWaveField(SeaWaveField o, RowPool pool)
        {
            Width = o.Width; Height = o.Height; Radius = o.Radius; Gravity = o.Gravity; StableStep = o.StableStep;
            _count = o._count; _start = o._start; _edge = o._edge; _edgeStart = o._edgeStart; _depth = o._depth;
            _gx = o._gx; _fx = o._fx; _inverse = o._inverse; _porosity = o._porosity; _gy = o._gy; _fy = o._fy; _area = o._area; _cellWidth = o._cellWidth;
            _faceLength = o._faceLength; _dy = o._dy; _t0Default = o._t0Default; _t0 = o._t0; Age = o.Age; Peak = o.Peak;
            SpreadingLoss = o.SpreadingLoss; Level = o.Level;
            _eta = (float[])o._eta.Clone(); _head = (float[])o._head.Clone(); _qx = (float[])o._qx.Clone(); _qy = (float[])o._qy.Clone();
            _peak = new float[Height];
            _north = new float[Height][];
            _south = new float[Height][];
            for (int j = 0; j < Height; j++)
            {
                _north[j] = new float[_count[j]];
                _south[j] = new float[_count[j]];
            }
            _pool = pool;
            _fluxRow = FluxRow;
            _heightRow = HeightRow;
        }

        internal SeaWaveField Clone(RowPool pool) => new SeaWaveField(this, pool);

        // The field as it is, cell by cell (the spare ends of the rows are rebuilt on reading).
        internal void Write(StateWriter w)
        {
            // An odd width says that the porosity follows the depths.
            w.Int(Width + (_porosity == null ? 0 : 1));
            w.Double(Radius); w.Double(Gravity); w.Double(Age); w.Double(_t0); w.Bool(SpreadingLoss); w.Float(Peak); w.Double(Level);
            WriteCells(w, _depth);
            if (_porosity is { } p)
            {
                WriteCells(w, p.Storage);
                WriteCells(w, p.East);
                w.Array(p.South, p.South.Length);
            }
            WriteCells(w, _eta);
            WriteCells(w, _head);
            WriteCells(w, _qx);
            w.Array(_qy, _qy.Length);
        }

        internal static SeaWaveField Read(StateReader r, RowPool pool)
        {
            int width = r.Int(512, 1025);
            bool porous = (width & 1) != 0;
            width &= ~1;
            if (width != 512 && width != 1024) throw StateReader.Bad("sea grid");
            double radius = r.Range(1, 1e12), gravity = r.Range(0.001, 1e7), age = r.Range(0, 1e9), t0 = r.Range(1e-3, 1e12);
            bool loss = r.Bool();
            float peak = r.Float();
            double level = r.Range(-1e7, 1e7);
            int cells = 0, faces = 0, total = 0;
            for (int j = 0; j < width / 2; j++)
            {
                cells += Columns(width, j);
                total += Columns(width, j) + 2;
                if (j > 0) faces += Math.Max(Columns(width, j - 1), Columns(width, j));
            }
            var depth = r.Floats(cells, 0);
            var porosity = porous ? ReadPorosity(r, width, cells, total, faces) : null;
            int next = 0;
            var f = new SeaWaveField(radius, gravity, width, (_, _, _, _) => depth[next++], pool, porosity, false) { Age = age, SpreadingLoss = loss, Peak = peak, Level = level };
            f._t0 = t0;
            foreach (var field in new[] { f._eta, f._head, f._qx })
            {
                var from = r.Floats(cells);
                for (int j = 0, at = 0; j < f.Height; at += f._count[j++]) Array.Copy(from, at, field, f._start[j], f._count[j]);
            }
            r.Floats(f._qy.Length).CopyTo(f._qy, 0);
            f.CloseRows();
            return f;
        }

        // Cells of row j: halved towards the poles until none is narrower than 0.7 of its height.
        private static int Columns(int width, int j)
        {
            double lat = Math.PI / 2 - (j + 0.5) * Math.PI / (width / 2);
            int n = width;
            while (n > 4 && Math.Cos(lat) * width / n < 0.7) n /= 2;
            return n;
        }

        /// <summary>Stops the threads of its own.</summary>
        public void Dispose()
        {
            if (_ownsPool) _pool.Dispose();
        }

        /// <summary>Cells of the grid.</summary>
        public int Cells
        {
            get
            {
                int n = 0;
                foreach (int c in _count) n += c;
                return n;
            }
        }

        private void Locate(Vector3 direction, out int j, out int i)
        {
            var d = Vector3.Normalize(direction);
            double lat = Math.Asin(Math.Max(-1, Math.Min(1, d.Y))), lon = Math.Atan2(-d.Z, d.X);
            j = Math.Max(0, Math.Min(Height - 1, (int)((Math.PI / 2 - lat) / Math.PI * Height)));
            i = (int)((lon + Math.PI) / (2 * Math.PI) * _count[j]);
            i = (i % _count[j] + _count[j]) % _count[j];
        }

        /// <summary>Depth of the cell under a direction, m (0 on land).</summary>
        public float DepthAt(Vector3 direction)
        {
            Locate(direction, out int j, out int i);
            return _depth[_start[j] + i];
        }

        /// <summary>Height of the cell under a direction, m.</summary>
        public float HeightAt(Vector3 direction)
        {
            Locate(direction, out int j, out int i);
            return _eta[_start[j] + i];
        }

        /// <summary>Net volume of the waves, m³: zero but for rounding.</summary>
        public double Volume(out double moved)
        {
            double sum = 0;
            moved = 0;
            for (int j = 0; j < Height; j++)
            {
                double s = 0, a = 0;
                for (int k = _start[j], end = k + _count[j]; k < end; k++)
                {
                    s += _eta[k] / _inverse[k];
                    a += Math.Abs(_eta[k]) / _inverse[k];
                }
                sum += s * _area[j];
                moved += a * _area[j];
            }
            return sum;
        }

        /// <summary>Energy of the waves, J per unit of density: ½ ∫(g η² + q²/h).</summary>
        public double Energy()
        {
            double sum = 0;
            for (int j = 0; j < Height; j++)
            {
                for (int i = 0, k = _start[j]; i < _count[j]; i++, k++)
                {
                    sum += 0.5 * _area[j] * Gravity * _eta[k] * _eta[k] / _inverse[k];
                    // Each face carries the water of the strip around it: q² dA / h, with g h = gx × distance.
                    if (_gx[k] > 0) sum += 0.5 * _area[j] * Gravity * _qx[k] * _qx[k] / (_gx[k] * _cellWidth[j]);
                }
                if (j == Height - 1) continue;
                for (int i = 0, e = _edgeStart[j]; i < _edge[j]; i++, e++)
                    if (_gy[e] > 0) sum += 0.5 * _faceLength[j] * _dy * Gravity * _qy[e] * _qy[e] / (_gy[e] * _dy);
            }
            return sum;
        }

        /// <summary>
        /// Adds the young rim wave of a cavity: a crest heading outwards with a hollow behind it, of no net volume,
        /// with the height the rim wave law gives at the radius it is put (no closer than the grid can hold).
        /// </summary>
        /// <returns>False where there is no sea to carry it.</returns>
        public bool AddImpact(Vector3 centre, double cavityDiameter)
        {
            centre = Vector3.Normalize(centre);
            double water = DepthAt(centre);
            if (water <= 0 || !(cavityDiameter > 0)) return false;
            // Wide enough for the grid to carry it without a long tail of ripples of its own making.
            double rim = Math.Min(Radius, Math.Max(cavityDiameter / 2, 5 * _dy));
            double width = Math.Max(0.35 * rim, 2.4 * _dy);
            double height = Math.Min(PlanetSurface.RimWaveHeight(cavityDiameter, water, rim), 0.4 * water);
            double far = rim + 3 * width, cosFar = Math.Cos(Math.Min(Math.PI, far / Radius));

            double Crest(double r) { double x = (r - rim) / width; return Math.Exp(-x * x); }
            double Hollow(double r) { double x = (r - rim) / width + 1.7; return Math.Exp(-x * x / 1.7); }
            double Distance(int j, int i, out Vector3 d)
            {
                d = PlanetSurface.DirectionFromLatLon(Math.PI / 2 - (j + 0.5) * Math.PI / Height,
                    -Math.PI + (i + 0.5) * 2 * Math.PI / _count[j]);
                double c = Vector3.Dot(d, centre);
                return c < cosFar ? double.MaxValue : Radius * Math.Acos(Math.Max(-1, Math.Min(1, c)));
            }

            double crest = 0, hollow = 0;
            for (int j = 0; j < Height; j++)
                for (int i = 0; i < _count[j]; i++)
                {
                    if (_depth[_start[j] + i] <= 0) continue;
                    double r = Distance(j, i, out _);
                    if (r > far) continue;
                    crest += Crest(r) * _area[j] / _inverse[_start[j] + i];
                    hollow += Hollow(r) * _area[j] / _inverse[_start[j] + i];
                }
            if (!(hollow > 0)) return false;
            double share = crest / hollow;
            double Shape(double r) => r > far ? 0 : height * (Crest(r) - share * Hollow(r));

            double dLat = Math.PI / Height;
            for (int j = 0; j < Height; j++)
            {
                int n = _count[j];
                for (int i = 0; i < n; i++)
                {
                    int k = _start[j] + i;
                    if (_depth[k] > 0)
                    {
                        double r = Distance(j, i, out _);
                        float rise = (float)Shape(r);
                        _eta[k] += rise;
                        _head[k] += rise;
                    }
                    if (_gx[k] > 0)
                        _qx[k] += (float)Outwards(Math.PI / 2 - (j + 0.5) * dLat, -Math.PI + (i + 1) * 2 * Math.PI / n, true,
                            0.5 * (_depth[k] + _depth[k + 1]));
                }
                if (j == Height - 1) continue;
                int m = _edge[j], e = _edgeStart[j];
                for (int i = 0; i < m; i++)
                    if (_gy[e + i] > 0)
                        _qy[e + i] += (float)Outwards(Math.PI / 2 - (j + 1) * dLat, -Math.PI + (i + 0.5) * 2 * Math.PI / m, false,
                            0.5 * (_depth[_start[j] + i * _count[j] / m] + _depth[_start[j + 1] + i * _count[j + 1] / m]));
            }
            CloseRows();

            Age = 0;
            _t0 = rim / Math.Sqrt(Gravity * water);
            Peak = Math.Max(Peak, (float)(height * Math.Max(1, share)));
            return true;

            // Flux of a wave running straight away from the centre: q = η √(g h), along the face normal (east or south).
            double Outwards(double lat, double lon, bool east, double depth)
            {
                var d = PlanetSurface.DirectionFromLatLon(lat, lon);
                double c = Vector3.Dot(d, centre);
                if (c < cosFar) return 0;
                var away = d * (float)c - centre;
                if (away.LengthSquared() < 1e-12f) return 0;
                away = Vector3.Normalize(away);
                var normal = east
                    ? new Vector3((float)-Math.Sin(lon), 0, (float)-Math.Cos(lon))
                    : new Vector3((float)(Math.Sin(lat) * Math.Cos(lon)), (float)-Math.Cos(lat), (float)(-Math.Sin(lat) * Math.Sin(lon)));
                return Shape(Radius * Math.Acos(Math.Max(-1, Math.Min(1, c)))) * Math.Sqrt(Gravity * depth) * Vector3.Dot(away, normal);
            }
        }

        private void CloseRows()
        {
            for (int j = 0; j < Height; j++)
            {
                int k = _start[j], n = _count[j];
                _eta[k - 1] = _eta[k + n - 1];
                _eta[k + n] = _eta[k];
                _head[k - 1] = _head[k + n - 1];
                _head[k + n] = _head[k];
                _qx[k - 1] = _qx[k + n - 1];
                _qx[k + n] = _qx[k];
            }
        }

        /// <summary>Moves the waves on by some seconds, in as many stable steps as it takes.</summary>
        public void Advance(double seconds)
        {
            LastSteps = 0;
            if (!(seconds > 0)) return;
            int steps = (int)Math.Ceiling(seconds / StableStep);
            double dt = seconds / steps;
            _dt = (float)dt;
            for (int s = 0; s < steps; s++)
            {
                _decay = SpreadingLoss ? (float)Math.Pow((Age + _t0) / (Age + _t0 + dt), SpreadExponent) : 1f;
                _pool.For(Height, _fluxRow);
                _pool.For(Height, _heightRow);
                Age += dt;
            }
            LastSteps = steps;
            float peak = 0;
            foreach (float p in _peak) peak = Math.Max(peak, p);
            Peak = peak;
        }

        // q -= dt g h ∂η/∂x, then the implicit bottom friction and the spreading loss.
        private static void Flux(float[] q, int qAt, float[] g, float[] friction, int at, float[] from, int a, float[] to, int b,
            int count, float dt, float decay)
        {
            int i = 0, v = Vector<float>.Count;
            var vdt = new Vector<float>(dt);
            var vdecay = new Vector<float>(decay);
            for (; i + v <= count; i += v)
            {
                var f = new Vector<float>(q, qAt + i) - vdt * new Vector<float>(g, at + i) *
                    (new Vector<float>(to, b + i) - new Vector<float>(from, a + i));
                f = f / (Vector<float>.One + vdt * new Vector<float>(friction, at + i) * Vector.Abs(f)) * vdecay;
                f.CopyTo(q, qAt + i);
            }
            for (; i < count; i++)
            {
                float f = q[qAt + i] - dt * g[at + i] * (to[b + i] - from[a + i]);
                q[qAt + i] = f / (1f + dt * friction[at + i] * Math.Abs(f)) * decay;
            }
        }

        private void FluxRow(int j)
        {
            int k = _start[j], n = _count[j];
            Flux(_qx, k, _gx, _fx, k, _head, k, _head, k + 1, n, _dt, _decay);
            _qx[k - 1] = _qx[k + n - 1];
            if (j == Height - 1) return;
            int m = _edge[j], e = _edgeStart[j];
            // Where the two rows differ, the coarser one is spread over the faces of the finer one.
            float[] above = _head, below = _head;
            int a = k, b = _start[j + 1];
            if (n != m)
            {
                above = _south[j + 1];
                for (int i = 0; i < m; i++) above[i] = _head[k + i * n / m];
                a = 0;
            }
            else if (_count[j + 1] != m)
            {
                below = _north[j];
                for (int i = 0; i < m; i++) below[i] = _head[b + i * _count[j + 1] / m];
                b = 0;
            }
            Flux(_qy, e, _gy, _fy, e, above, a, below, b, m, _dt, _decay);
        }

        private void HeightRow(int j)
        {
            int k = _start[j], n = _count[j];
            float[] south = _qy, north = _qy;
            int s = 0, t = 0;
            float southLength = 0, northLength = 0;
            if (j < Height - 1)
            {
                s = _edgeStart[j];
                southLength = (float)_faceLength[j];
                int m = _edge[j];
                if (m != n)
                {
                    var sum = _south[j];
                    for (int i = 0; i < n; i++) sum[i] = _qy[s + 2 * i] + _qy[s + 2 * i + 1];
                    south = sum;
                    s = 0;
                }
            }
            if (j > 0)
            {
                t = _edgeStart[j - 1];
                northLength = (float)_faceLength[j - 1];
                int m = _edge[j - 1];
                if (m != n)
                {
                    var sum = _north[j];
                    for (int i = 0; i < n; i++) sum[i] = _qy[t + 2 * i] + _qy[t + 2 * i + 1];
                    north = sum;
                    t = 0;
                }
            }
            // The pole rows have no face towards the pole: any array serves, with length zero.
            float scale = (float)(_dt / _area[j]), side = (float)_dy, decay = _decay;
            int c = 0, v = Vector<float>.Count;
            var vscale = new Vector<float>(scale);
            var vside = new Vector<float>(side);
            var vsouth = new Vector<float>(southLength);
            var vnorth = new Vector<float>(northLength);
            var vdecay = new Vector<float>(decay);
            float damp = (float)(Damping / _dt);
            var vdamp = new Vector<float>(damp);
            var most = Vector<float>.Zero;
            for (; c + v <= n; c += v)
            {
                var old = new Vector<float>(_eta, k + c) * vdecay;
                var x = old - vscale * new Vector<float>(_inverse, k + c) * (vside * (new Vector<float>(_qx, k + c) - new Vector<float>(_qx, k + c - 1))
                    + vsouth * new Vector<float>(south, s + c) - vnorth * new Vector<float>(north, t + c));
                x.CopyTo(_eta, k + c);
                (x + vdamp * (x - old)).CopyTo(_head, k + c);
                most = Vector.Max(most, Vector.Abs(x));
            }
            float peak = 0;
            for (int i = 0; i < v; i++) peak = Math.Max(peak, most[i]);
            for (; c < n; c++)
            {
                float old = _eta[k + c] * decay;
                float x = old - scale * _inverse[k + c] * (side * (_qx[k + c] - _qx[k + c - 1]) + southLength * south[s + c] - northLength * north[t + c]);
                _eta[k + c] = x;
                _head[k + c] = x + damp * (x - old);
                peak = Math.Max(peak, Math.Abs(x));
            }
            _eta[k + n] = _eta[k];
            _head[k + n] = _head[k];
            _peak[j] = peak;
        }

        /// <summary>
        /// Writes the heights as an equirectangular image of <see cref="Width"/> × <see cref="Height"/> (row 0 north),
        /// and if asked how fast they change, m/s. Land next to the sea takes the values of that sea, so that a coast
        /// drawn finer than this grid shows no gap.
        /// </summary>
        public void FillImage(Span<float> image, Span<float> rate = default)
        {
            int w = Width, h = Height;
            bool moving = !rate.IsEmpty;
            if (image.Length < w * h || (moving && rate.Length < w * h)) throw new ArgumentException("Buffer is too small.");
            Span<bool> wet = new bool[w * h];
            float perDamping = (float)(1 / Damping), loss = SpreadingLoss ? (float)(SpreadExponent / (Age + _t0)) : 0;
            for (int j = 0; j < h; j++)
            {
                int k = _start[j], n = _count[j];
                for (int i = 0; i < w; i++)
                {
                    double x = (i + 0.5) * n / w - 0.5;
                    int a = (int)Math.Floor(x);
                    float f = (float)(x - a);
                    int left = k + (a + n) % n, right = k + (a + 1) % n, p = j * w + i;
                    float wl = _depth[left] > 0 ? 1 - f : 0, wr = _depth[right] > 0 ? f : 0;
                    wet[p] = wl + wr > 1e-3f;
                    image[p] = wet[p] ? (_eta[left] * wl + _eta[right] * wr) / (wl + wr) : 0;
                    // The last step's change of height is kept in what the damping added to it.
                    if (moving)
                        rate[p] = wet[p]
                            ? ((_head[left] - _eta[left]) * wl + (_head[right] - _eta[right]) * wr) / (wl + wr) * perDamping
                                - loss * image[p]
                            : 0;
                }
            }
            Smooth(image, wet);
            if (moving) Smooth(rate, wet);
            for (int j = 0; j < h; j++)
                for (int i = 0; i < w; i++)
                {
                    int p = j * w + i;
                    if (wet[p]) continue;
                    float sum = 0, change = 0;
                    int count = 0;
                    Take(image, rate, wet, j * w + (i + 1) % w);
                    Take(image, rate, wet, j * w + (i + w - 1) % w);
                    if (j > 0) Take(image, rate, wet, p - w);
                    if (j < h - 1) Take(image, rate, wet, p + w);
                    if (count == 0) continue;
                    image[p] = sum / count;
                    if (moving) rate[p] = change / count;

                    void Take(Span<float> from, Span<float> speed, Span<bool> mask, int q)
                    {
                        if (!mask[q]) return;
                        sum += from[q];
                        if (moving) change += speed[q];
                        count++;
                    }
                }
        }

        // For the flooding of the coasts: every cell with water, with its place (lat, lon).
        internal void WetCells(Action<int, double, double> cell)
        {
            double dLat = Math.PI / Height;
            for (int j = 0; j < Height; j++)
                for (int i = 0; i < _count[j]; i++)
                    if (_depth[_start[j] + i] > 0)
                        cell(_start[j] + i, Math.PI / 2 - (j + 0.5) * dLat, -Math.PI + (i + 0.5) * 2 * Math.PI / _count[j]);
        }

        internal float Raw(int index) => _eta[index];

        internal float DepthOf(int index) => _depth[index];
    }
}
