// The waves of impacts into the sea, simulated on a SeaWaveField made for the occasion. The climate grid keeps the
// water and its floods: it never carries the same wave, it only feels its height where sea meets land.
using System;
using System.Collections.Generic;
using System.Numerics;

namespace Artemis.Planetary.Surface
{
    public sealed partial class PlanetSurface
    {
        /// <summary>Waves lower than this, or older than <see cref="SeaLife"/>, are over.</summary>
        private const double SeaCalm = 3, SeaLife = 48 * 3600;

        private SeaWaveField? _sea;
        // Sea cells beside land, the fine cells within them, and the height of the waves there.
        private float[]? _coast;
        private float[] _shoreRise = Array.Empty<float>();
        private int[] _shore = Array.Empty<int>(), _shoreCells = Array.Empty<int>(), _shoreCount = Array.Empty<int>();

        /// <summary>
        /// Simulates the waves of impacts into the sea on a fine grid of their own (<see cref="SeaWaves"/>) instead of
        /// the climate grid.
        /// </summary>
        public bool FineSeaWaves { get; set; }

        /// <summary>
        /// Elevations of the body as first loaded, finer than the grid (equirectangular, row 0 north, longitude
        /// -180..180), asked for when an impact needs them. Null: the grid's own relief.
        /// </summary>
        public Func<(float[] Metres, int Width, int Height)?>? SeaBedSource { get; set; }

        /// <summary>The running fine waves, or null.</summary>
        public SeaWaveField? SeaWaves => _sea;

        /// <summary>
        /// Writes the running sea waves of a snapshot, if it has any. Apart from <see cref="WriteSnapshot"/>, so that
        /// states written without them still read.
        /// </summary>
        public static void WriteSeaWaves(StateWriter w, Snapshot s)
        {
            w.Bool(s.Sea != null);
            s.Sea?.Write(w);
        }

        /// <summary>Adds to a snapshot the sea waves written by <see cref="WriteSeaWaves"/>.</summary>
        public static void ReadSeaWaves(StateReader r, Snapshot s)
        {
            if (r.Bool()) s.Sea = SeaWaveField.Read(r, new RowPool(1));
        }

        private int SeaColumns => Radius >= 2.5e6 ? 1024 : 512;

        // Makes the waves of an impact on the fine grid, if there is sea enough there. Called before the crater is dug.
        private bool StartSeaWaves(Vector3 centre, double cavity, double gravity)
        {
            var field = _sea ?? BuildSea(gravity);
            if (field.DepthAt(centre) <= 50 || !field.AddImpact(centre, cavity)) return false;
            if (_sea == null)
            {
                _sea = field;
                FindShores();
            }
            return true;
        }

        private SeaWaveField BuildSea(double gravity)
        {
            var fine = SeaBedSource?.Invoke();
            double level = _seaLevel;
            var change = new float[_n];
            for (int k = 0; k < _n; k++) change[k] = fine == null ? _elevation[k] : _elevation[k] - _initialElevation[k];
            return new SeaWaveField(Radius, gravity, SeaColumns, (lat, lon, dLat, dLon) =>
            {
                double bed = Smooth(change, lat, lon);
                if (fine is { } map)
                {
                    double x = (lon + Math.PI) / (2 * Math.PI) * map.Width, y = (Math.PI / 2 - lat) / Math.PI * map.Height;
                    double hx = dLon / (2 * Math.PI) * map.Width / 2, hy = dLat / Math.PI * map.Height / 2;
                    int x0 = (int)Math.Floor(x - hx + 0.5), x1 = Math.Max(x0 + 1, (int)Math.Floor(x + hx + 0.5));
                    int y0 = Math.Max(0, (int)Math.Floor(y - hy + 0.5)), y1 = Math.Min(map.Height, Math.Max(y0 + 1, (int)Math.Floor(y + hy + 0.5)));
                    y0 = Math.Min(y0, map.Height - 1);
                    y1 = Math.Max(y1, y0 + 1);
                    double sum = 0;
                    for (int v = y0; v < y1; v++)
                        for (int u = x0; u < x1; u++)
                            sum += map.Metres[v * map.Width + (u % map.Width + map.Width) % map.Width];
                    bed += sum / ((x1 - x0) * (y1 - y0));
                }
                return (float)(level - bed);
            }, _pool) { Level = level };
        }

        // Bilinear value of a grid field.
        private double Smooth(float[] field, double lat, double lon)
        {
            double x = (lon + Math.PI) / (2 * Math.PI) * Width - 0.5, y = (Math.PI / 2 - lat) / Math.PI * Height - 0.5;
            int i = (int)Math.Floor(x), j = (int)Math.Floor(y);
            double fx = x - i, fy = y - j;
            int a = (i % Width + Width) % Width, b = (a + 1) % Width;
            int top = Math.Max(0, Math.Min(Height - 1, j)) * Width, bottom = Math.Max(0, Math.Min(Height - 1, j + 1)) * Width;
            return (field[top + a] * (1 - fx) + field[top + b] * fx) * (1 - fy) + (field[bottom + a] * (1 - fx) + field[bottom + b] * fx) * fy;
        }

        private void FindShores()
        {
            _coast = new float[_n];
            // Not the ground and the sea as they are now: a restored surface must find the same shores.
            float level = (float)_sea!.Level;
            var ground = _initialElevation;
            var shore = new bool[_n];
            for (int k = 0; k < _n; k++)
            {
                if (ground[k] > level) continue;
                int j = k / Width, i = k - j * Width;
                shore[k] = ground[j * Width + (i + 1) % Width] > level || ground[j * Width + (i + Width - 1) % Width] > level
                    || (j > 0 && ground[k - Width] > level) || (j < Height - 1 && ground[k + Width] > level);
            }
            var within = new Dictionary<int, List<int>>();
            _sea!.WetCells((cell, lat, lon) =>
            {
                int j = Math.Max(0, Math.Min(Height - 1, (int)((Math.PI / 2 - lat) / Math.PI * Height)));
                int i = (int)((lon + Math.PI) / (2 * Math.PI) * Width) % Width;
                int k = j * Width + i;
                if (shore[k]) Add(k, cell);
                if (ground[k] <= level) return;
                // Fine sea within a land cell: it is the shore of the sea cells beside it.
                Add(j * Width + (i + 1) % Width, cell);
                Add(j * Width + (i + Width - 1) % Width, cell);
                if (j > 0) Add(k - Width, cell);
                if (j < Height - 1) Add(k + Width, cell);
            });
            void Add(int k, int cell)
            {
                if (!shore[k]) return;
                if (!within.TryGetValue(k, out var list)) within[k] = list = new List<int>();
                list.Add(cell);
            }
            _shore = new int[within.Count];
            _shoreCount = new int[within.Count];
            var cells = new List<int>();
            int n = 0;
            for (int k = 0; k < _n; k++)
            {
                if (!within.TryGetValue(k, out var list)) continue;
                _shore[n] = k;
                _shoreCount[n++] = list.Count;
                cells.AddRange(list);
            }
            _shoreCells = cells.ToArray();
            // Running up into the shallows, which these cells are too wide to hold, a wave grows as depth^-1/4
            // (Green's law), here from the depth of the cell to 20 m, twice at most: the wall already doubles it.
            _shoreRise = new float[_shoreCells.Length];
            for (int c = 0; c < _shoreRise.Length; c++)
                _shoreRise[c] = (float)Math.Max(1, Math.Min(2, Math.Sqrt(Math.Sqrt(_sea.DepthOf(_shoreCells[c]) / 20))));
        }

        // Moves the fine waves on and notes their height along the shores, for the fluxes of the climate grid.
        private void StepSea(double dt)
        {
            if (_sea == null) return;
            _sea.Advance(dt);
            for (int s = 0, at = 0; s < _shore.Length; s++)
            {
                // The highest crest or the deepest hollow there: an average over a cell this wide would lose the wave.
                float most = 0;
                for (int end = at + _shoreCount[s]; at < end; at++)
                {
                    float h = _sea.Raw(_shoreCells[at]) * _shoreRise[at];
                    if (Math.Abs(h) > Math.Abs(most)) most = h;
                }
                _coast![_shore[s]] = most;
            }
            if (_sea.Age > SeaLife || (_sea.Age > 1800 && _sea.Peak < SeaCalm)) DropSea();
        }

        // When the fine waves are over, so is what the floods stirred on the climate grid: it would show as a second,
        // coarse wave. Water left on land drains as runoff.
        private void EndSea()
        {
            DropSea();
            _waveTime = 0;
            Array.Clear(_qx, 0, _n);
            Array.Clear(_qy, 0, _n);
        }

        private void DropSea()
        {
            _sea = null;
            _coast = null;
        }

        // The sea cavity of an impact whose wave runs on the fine grid: only the steam leaves the climate grid, evenly
        // from all seas (the hollow is already in the fine wave), and the crater in the bed leaves the sea level.
        private void FineCavity(float[] bed, double energy)
        {
            double held = 0, wet = 0;
            for (int k = 0; k < _n; k++)
            {
                double a = _rowArea[k / Width];
                if (_water[k] > 1 && _elevation[k] != bed[k])
                {
                    held += _water[k] * a;
                    _water[k] = Math.Max(0, _water[k] - (_elevation[k] - (double)bed[k]));
                    held -= _water[k] * a;
                }
                wet += _water[k] * a;
            }
            if (!(wet > 0)) return;
            // A tenth of the energy turns water into steam.
            double vapour = Math.Min(0.1 * energy / (2.6e6 * PlanetPhysics.WaterDensity), 0.4 * wet);
            double scale = (wet + held - vapour) / wet;
            for (int k = 0; k < _n; k++) _water[k] *= scale;
            _gas[(int)PlanetGas.H2O] += vapour * PlanetPhysics.WaterDensity;
        }
    }
}
