// Water cycle and ice ported from SimPlanet (MIT): HydrologySimulator, ClimateSimulator.SimulateRainfall.
// The tsunami of TsunamiSystem is replaced by a finite-volume shallow-water solver (local inertial form).
using System;

namespace Artemis.Planetary.Surface
{
    public sealed partial class PlanetSurface
    {
        private float[] _qx = null!, _qy = null!, _outScale = null!;
        private float[] _sortedBed = null!;
        private int[] _sortedCell = null!;
        private double[] _cumArea = null!, _cumVolume = null!;
        private bool _terrainDirty = true;
        private double _waveTime, _runoffPending;
        private float _subDt, _subDy;
        private float[] _subDx = null!;
        private Action<int> _fluxRow = null!, _limitRow = null!, _depthRow = null!;

        /// <summary>Most shallow-water sub-steps in one <see cref="Step"/>. Fewer keep a long step cheap, but its waves then travel slower.</summary>
        public int MaxWaveSteps { get; set; } = 48;

        /// <summary>Sub-steps taken by the last run of the shallow-water solver.</summary>
        public int LastWaveSteps { get; private set; }

        /// <summary>True while the shallow-water solver is running (tsunami or poured water).</summary>
        public bool WavesActive => _waveTime > 0 || _sea != null;

        private void InitWater()
        {
            _qx = new float[_n]; _qy = new float[_n]; _outScale = new float[_n];
            _sortedBed = new float[_n]; _sortedCell = new int[_n];
            _cumArea = new double[_n]; _cumVolume = new double[_n];
            _subDx = new float[Height];
            _fluxRow = FluxRow; _limitRow = LimitRow; _depthRow = DepthRow;
        }

        private void SortBed()
        {
            for (int k = 0; k < _n; k++) { _sortedBed[k] = _elevation[k]; _sortedCell[k] = k; }
            Array.Sort(_sortedBed, _sortedCell);
            double area = 0, volume = 0;
            for (int s = 0; s < _n; s++)
            {
                if (s > 0) volume += area * (_sortedBed[s] - _sortedBed[s - 1]);
                area += _rowArea[_sortedCell[s] / Width];
                _cumArea[s] = area;
                _cumVolume[s] = volume;
            }
            _terrainDirty = false;
        }

        private double LevelForVolume(double volume)
        {
            if (volume <= 0) return _sortedBed[0];
            int lo = 0, hi = _n - 1;
            while (lo < hi)
            {
                int mid = (lo + hi + 1) / 2;
                if (_cumVolume[mid] <= volume) lo = mid; else hi = mid - 1;
            }
            return _sortedBed[lo] + (volume - _cumVolume[lo]) / _cumArea[lo];
        }

        // Volume of surface water plus floating ice (ice standing in submerged cells).
        private double BasinVolume(double level)
        {
            double v = 0;
            for (int j = 0; j < Height; j++)
            {
                double s = 0;
                for (int k = j * Width, end = k + Width; k < end; k++)
                {
                    s += _water[k];
                    if (_elevation[k] < level) s += Math.Min(_ice[k], level - _elevation[k]);
                }
                v += s * _rowArea[j];
            }
            return v;
        }

        // Fixed-point iteration on the floating ice; the previous level is the starting guess inside a run.
        private double SeaLevel(int iterations)
        {
            if (_terrainDirty) SortBed();
            double level = iterations > 2 ? LevelForVolume(BasinVolume(double.MinValue)) : _seaLevel;
            for (int it = iterations > 2 ? 1 : 0; it < iterations; it++) level = LevelForVolume(BasinVolume(level));
            return level;
        }

        /// <summary>Fills the basins up to a level (m), replacing all surface water.</summary>
        public void SetSeaLevel(double level)
        {
            level = Finite(level, -1e6, 1e6);
            double before = Ledger().LiquidWater, after = 0;
            for (int k = 0; k < _n; k++)
            {
                _water[k] = Math.Max(0, level - _elevation[k] - _ice[k]);
                after += _water[k] * _rowArea[k / Width] * PlanetPhysics.WaterDensity;
            }
            _waterAdded += after - before;
            Array.Clear(_qx, 0, _n);
            Array.Clear(_qy, 0, _n);
            _waveTime = 0;
            DropSea();
            RefreshGlobals();
        }

        private void StepWater(double dt)
        {
            Precipitation(dt);
            // A step of many hours takes the fine waves past their life, and is not worth running them.
            if (dt > 6 * 3600 && _sea != null) EndSea();
            if (_waveTime > 0 && dt < 43200)
            {
                bool fine = _sea != null;
                RunShallowWater(dt);
                _waveTime = Math.Max(0, _waveTime - dt);
                if (fine && _sea == null) EndSea();
            }
            else
            {
                DropSea();
                if (_waveTime > 0)
                {
                    _waveTime = 0;
                    Array.Clear(_qx, 0, _n);
                    Array.Clear(_qy, 0, _n);
                }
                // Runoff is slow: short steps accumulate before it is worth a pass over the grid.
                _runoffPending += dt;
                if (_runoffPending >= 21600)
                {
                    Level(1 - Math.Exp(-_runoffPending / 2.6e6));
                    _runoffPending = 0;
                }
            }
        }

        // Runoff and ocean adjustment: relax towards a common sea level, conserving volume.
        private void Level(double blend)
        {
            if (blend <= 1e-9) return;
            double level = _seaLevel;
            double have = 0, want = 0;
            for (int k = 0; k < _n; k++)
            {
                double a = _rowArea[k / Width];
                have += _water[k] * a;
                double target = level - _elevation[k] - _ice[k];
                if (target > 0) want += target * a;
            }
            if (want <= 0 || have <= 0) return;
            double scale = have / want;
            for (int k = 0; k < _n; k++)
            {
                double target = Math.Max(0, level - _elevation[k] - _ice[k]) * scale;
                _water[k] += (target - _water[k]) * blend;
            }
        }

        // Exchanges water between the surface and the global vapour reservoir.
        private void Precipitation(double dt)
        {
            double equilibrium = 0;
            for (int j = 0; j < Height; j++) equilibrium += _rowVapourEq[j] * _rowArea[j] * Width;
            double vapour = _gas[(int)PlanetGas.H2O];
            double surface = 0;
            for (int j = 0; j < Height; j++)
            {
                double s = 0;
                for (int k = j * Width, end = k + Width; k < end; k++) s += _water[k] + _ice[k];
                surface += s * _rowArea[j] * PlanetPhysics.WaterDensity;
            }
            // The thin cloud a comet leaves over an airless world does not rain: it is lost to space.
            double lasting = vapour - Math.Min(vapour, _transientVapour);
            double target = Math.Min(equilibrium, lasting + surface);
            double change = (target - lasting) * (1 - Math.Exp(-dt / 8.6e5));
            // Latent heat limits how fast water can change phase.
            double flux = change > 0 ? _globals.AbsorbedFlux + _globals.EmittedFlux : _globals.EmittedFlux + 1;
            double budget = Math.Max(20, flux) * SurfaceArea * dt / PlanetPhysics.LatentVaporisation;
            if (change > budget) change = budget;
            if (change < -budget) change = -budget;

            if (change > 0) Evaporate(change);
            else if (change < 0) Condense(-change);
        }

        private void Evaporate(double mass)
        {
            double weightSum = 0, available = 0;
            for (int k = 0; k < _n; k++)
            {
                double a = _rowArea[k / Width] * PlanetPhysics.WaterDensity;
                double store = _water[k] + _ice[k];
                if (store <= 0) continue;
                available += store * a;
                double weight = Math.Min(store, 1) * Math.Min(SaturationColumn(_theta[k]), 3e6);
                _outScale[k] = (float)weight;
                weightSum += weight * a;
            }
            if (available <= 0) return;
            mass = Math.Min(mass, available);
            double removed = 0;
            if (weightSum > 0)
            {
                double perWeight = mass / weightSum;
                for (int k = 0; k < _n; k++)
                {
                    double store = _water[k] + _ice[k];
                    if (store <= 0) continue;
                    double a = _rowArea[k / Width] * PlanetPhysics.WaterDensity;
                    double take = Math.Min(store, perWeight * _outScale[k]);
                    removed += Take(k, take) * a;
                }
            }
            double rest = mass - removed;
            if (rest > mass * 1e-9 && available - removed > 0)
            {
                double fraction = Math.Min(1, rest / (available - removed));
                for (int k = 0; k < _n; k++)
                {
                    double a = _rowArea[k / Width] * PlanetPhysics.WaterDensity;
                    removed += Take(k, (_water[k] + _ice[k]) * fraction) * a;
                }
            }
            _gas[(int)PlanetGas.H2O] += removed;
        }

        private double Take(int k, double depth)
        {
            double liquid = Math.Min(_water[k], depth);
            _water[k] -= liquid;
            double solid = Math.Min(_ice[k], depth - liquid);
            _ice[k] -= solid;
            return liquid + solid;
        }

        private void Condense(double mass)
        {
            mass = Math.Min(mass, _gas[(int)PlanetGas.H2O]);
            double sum = 0;
            for (int j = 0; j < Height; j++)
                for (int k = j * Width, end = k + Width; k < end; k++)
                {
                    double weight = RainWeight(j, k);
                    _outScale[k] = (float)weight;
                    sum += weight * _rowArea[j];
                }
            if (!(sum > 0)) return;
            double perWeight = mass / sum / PlanetPhysics.WaterDensity;
            double added = 0;
            for (int j = 0; j < Height; j++)
                for (int k = j * Width, end = k + Width; k < end; k++)
                {
                    double depth = perWeight * _outScale[k];
                    if (_theta[k] - LapseOffset(k) < PlanetPhysics.FreezingPoint)
                    {
                        _ice[k] += depth;
                        // Ice sheets flow: beyond 3.5 km the excess leaves as meltwater/icebergs. A crust of ice that
                        // the world was made with (Europa) is no sheet, and stays as it is under the new frost.
                        double sheet = 3500 + _native[k];
                        if (_ice[k] > sheet && _elevation[k] >= _seaLevel)
                        {
                            _water[k] += _ice[k] - sheet;
                            _ice[k] = sheet;
                        }
                    }
                    else _water[k] += depth;
                    added += depth * _rowArea[j] * PlanetPhysics.WaterDensity;
                }
            _gas[(int)PlanetGas.H2O] -= added;
        }

        // Precipitation follows the circulation belts, humidity and windward slopes.
        private double RainWeight(int j, int k)
        {
            int i = k - j * Width;
            double lat = Math.Abs(_sinLat[j]);
            int upwind = lat < 0.5 || lat > 0.88 ? 1 : -1; // trades and polar easterlies blow from the east
            int src = j * Width + (i + upwind + Width) % Width;
            double climb = Math.Max(0, _elevation[k] - Math.Max(_elevation[src], (float)_seaLevel));
            double shadow = Math.Max(0, _elevation[src] - _elevation[k] - 500);
            double oro = (1 + Math.Min(1.5, climb / 1000)) / (1 + shadow / 1000);
            return _rainBelt[j] * oro * (0.05 + Math.Min(60, SaturationColumn(_theta[k])));
        }

        // ---------------------------------------------------------------- shallow water

        private void StartWaves(double duration) => _waveTime = Math.Max(_waveTime, duration);

        private void RunShallowWater(double dt)
        {
            double dy = Math.PI * Radius / Height;
            double dxEq = 2 * Math.PI * Radius / Width;
            double deepest = 1;
            for (int k = 0; k < _n; k++) deepest = Math.Max(deepest, _water[k]);
            // Zonal spacing is floored near the poles so the time step stays usable.
            double minDx = dxEq * 0.2;
            for (int j = 0; j < Height; j++) _subDx[j] = (float)Math.Max(dxEq * _cosLat[j], minDx);
            double stable = 0.6 * Math.Min(dy, minDx) / Math.Sqrt(_gravity * deepest) / 1.415;
            // Enough for the true wave speed up to about an hour of simulated time per call.
            int steps = (int)Math.Max(1, Math.Min(Math.Clamp(MaxWaveSteps, 1, 48), Math.Ceiling(dt / stable)));
            LastWaveSteps = steps;
            _subDy = (float)dy;
            _subDt = (float)Math.Min(stable, dt / steps);
            for (int s = 0; s < steps; s++)
            {
                // The fine waves keep their true speed however few steps this grid takes.
                StepSea(dt / steps);
                _pool.For(Height, _fluxRow);
                _pool.For(Height, _limitRow);
                _pool.For(Height, _depthRow);
            }
        }

        // q on the east and south faces of every cell, m²/s, with implicit bottom friction.
        private void FluxRow(int j)
        {
            int w = Width;
            float g = (float)_gravity, dt = _subDt;
            for (int i = 0; i < w; i++)
            {
                int k = j * w + i;
                _qx[k] = Flux(_qx[k], k, j * w + (i + 1) % w, _subDx[j], g, dt);
                _qy[k] = j < Height - 1 ? Flux(_qy[k], k, k + w, _subDy, g, dt) : 0;
            }
        }

        private float Flux(float q, int a, int b, float distance, float g, float dt)
        {
            float za = _elevation[a], zb = _elevation[b];
            float etaA = za + (float)_water[a], etaB = zb + (float)_water[b];
            // Where sea meets land, the fine waves push the water ashore and draw it back.
            if (_coast != null)
            {
                float level = (float)_seaLevel;
                if (za > level && zb <= level) etaB += _coast[b];
                else if (zb > level && za <= level) etaA += _coast[a];
            }
            float h = Math.Max(etaA, etaB) - Math.Max(za, zb);
            if (h <= 0.01f) return 0;
            q -= g * h * dt * (etaB - etaA) / distance;
            // Manning friction (n = 0.03).
            float h73 = h * h * MathF.Cbrt(h);
            q /= 1 + g * dt * 0.0009f * Math.Abs(q) / h73;
            return float.IsNaN(q) ? 0 : q;
        }

        // Scales outgoing fluxes so no cell can go negative.
        private void LimitRow(int j)
        {
            int w = Width;
            FaceLengths(j, out double ew, out double north, out double south);
            for (int i = 0; i < w; i++)
            {
                int k = j * w + i;
                double outflow = (Math.Max(0, _qx[k]) + Math.Max(0, -_qx[j * w + (i + w - 1) % w])) * ew
                                 + Math.Max(0, _qy[k]) * south
                                 + (j > 0 ? Math.Max(0, -_qy[k - w]) * north : 0);
                double volume = outflow * _subDt, stored = _water[k] * _rowArea[j];
                _outScale[k] = volume > stored ? (float)(stored / volume) : 1f;
            }
        }

        private void FaceLengths(int j, out double eastWest, out double north, out double south)
        {
            double dLat = Math.PI / Height;
            eastWest = Radius * dLat;
            north = Radius * Math.Max(0, Math.Cos(Math.PI / 2 - j * dLat)) * 2 * Math.PI / Width;
            south = Radius * Math.Max(0, Math.Cos(Math.PI / 2 - (j + 1) * dLat)) * 2 * Math.PI / Width;
        }

        private void DepthRow(int j)
        {
            int w = Width;
            FaceLengths(j, out double ew, out double north, out double south);
            double factor = _subDt / _rowArea[j];
            for (int i = 0; i < w; i++)
            {
                int k = j * w + i, west = j * w + (i + w - 1) % w, east = j * w + (i + 1) % w;
                double fe = _qx[k] * (double)(_qx[k] > 0 ? _outScale[k] : _outScale[east]);
                double fw = _qx[west] * (double)(_qx[west] > 0 ? _outScale[west] : _outScale[k]);
                double net = (fw - fe) * ew;
                if (j < Height - 1) net -= _qy[k] * (double)(_qy[k] > 0 ? _outScale[k] : _outScale[k + w]) * south;
                if (j > 0) net += _qy[k - w] * (double)(_qy[k - w] > 0 ? _outScale[k - w] : _outScale[k]) * north;
                double h = _water[k] + net * factor;
                _water[k] = h > 0 ? h : 0;
            }
        }
    }
}
