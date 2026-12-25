// Terrain generation and climate state layout ported from SimPlanet (MIT): PlanetMap, TerrainCell.
using System;
using System.Collections.Generic;
using System.Numerics;

namespace Artemis.Planetary.Surface
{
    /// <summary>
    /// Latitude-longitude surface and climate model of one planet or moon. Row 0 is the north pole side,
    /// column 0 starts at longitude -180°. Body-fixed frame: +Y north, +X longitude 0, -Z longitude 90° E.
    /// Not thread safe; call from one thread.
    /// </summary>
    public sealed partial class PlanetSurface : IDisposable
    {
        /// <summary>Columns (longitude).</summary>
        public int Width { get; }
        /// <summary>Rows (latitude).</summary>
        public int Height { get; }
        /// <summary>Mean radius, m.</summary>
        public double Radius { get; }
        /// <summary>Total surface area, m².</summary>
        public double SurfaceArea { get; }
        /// <summary>Forcing, editable at any time.</summary>
        public PlanetEnvironment Environment { get; }
        /// <summary>Simulated time, s.</summary>
        public double Time { get; private set; }
        /// <summary>Spin angle of the body-fixed frame about +Y, rad.</summary>
        public double RotationAngle { get; set; }

        private readonly int _n;
        private readonly RowPool _pool;

        // Cell fields (row-major). Temperatures are reduced to the datum; altitude cooling is added on read.
        private readonly float[] _elevation, _initialElevation, _theta, _biomass, _fire, _cloud;
        private readonly float[] _steam; // cloud cover over water boiled by an impact
        private bool _steaming;
        private readonly double[] _water, _ice, _lava;

        // Row geometry.
        private readonly double[] _rowArea, _sinLat, _cosLat;
        private readonly float[] _cosLon, _sinLon;

        private readonly double[] _gas = new double[6];
        private readonly double[] _condensed = new double[6];
        private readonly double[] _escaped = new double[6];
        private double _crustCarbon, _impactorMass, _waterAdded, _gasAdded, _outgassed;
        private PlanetGlobals _globals;
        private readonly List<SurfaceCrater> _craters = new List<SurfaceCrater>(64);

        /// <summary>Latest planet-wide values.</summary>
        public PlanetGlobals Globals => _globals;
        /// <summary>Craters created by impacts.</summary>
        public IReadOnlyList<SurfaceCrater> Craters => _craters;

        /// <summary>Surface elevation, m. Call <see cref="MarkTerrainDirty"/> after editing.</summary>
        public Span<float> Elevation => _elevation;
        /// <summary>Datum-reduced temperature, K. See <see cref="SurfaceTemperature"/> for the value at altitude.</summary>
        public Span<float> Temperature => _theta;
        /// <summary>Liquid water depth, m.</summary>
        public Span<double> Water => _water;
        /// <summary>Ice thickness, m of water equivalent.</summary>
        public Span<double> Ice => _ice;
        /// <summary>Magma depth, m.</summary>
        public Span<double> Lava => _lava;
        /// <summary>Living organic matter, kg/m².</summary>
        public Span<float> Biomass => _biomass;
        /// <summary>Wildfire intensity 0..1.</summary>
        public Span<float> Fire => _fire;
        /// <summary>Cloud cover 0..1 (diagnosed every step).</summary>
        public ReadOnlySpan<float> Clouds => _cloud;
        /// <summary>Share of each cell under steam from water boiled by a gradual impact, 0-1.</summary>
        public ReadOnlySpan<float> Steam => _steam;

        /// <summary>Creates a dry, airless, flat planet at 288 K.</summary>
        /// <param name="radius">Mean radius, m.</param>
        /// <param name="environment">Forcing; a default Earth-like one without stars if null.</param>
        /// <param name="width">Longitude cells.</param>
        /// <param name="height">Latitude cells.</param>
        /// <param name="threads">Worker threads; 0 uses up to four.</param>
        public PlanetSurface(double radius, PlanetEnvironment? environment = null, int width = 256, int height = 128, int threads = 0)
        {
            if (!(radius > 0) || double.IsInfinity(radius)) throw new ArgumentOutOfRangeException(nameof(radius));
            if (width < 8 || height < 4) throw new ArgumentOutOfRangeException(nameof(width), "Grid must be at least 8x4.");
            Width = width;
            Height = height;
            Radius = radius;
            SurfaceArea = 4 * Math.PI * radius * radius;
            Environment = environment ?? new PlanetEnvironment();
            _n = width * height;
            _pool = new RowPool(threads > 0 ? threads : Math.Min(4, global::System.Environment.ProcessorCount));

            _elevation = new float[_n];
            _initialElevation = new float[_n];
            _theta = new float[_n];
            _biomass = new float[_n];
            _fire = new float[_n];
            _cloud = new float[_n];
            _steam = new float[_n];
            _native = new float[_n];
            _water = new double[_n];
            _ice = new double[_n];
            _lava = new double[_n];
            _theta.AsSpan().Fill(288f);

            _rowArea = new double[height];
            _sinLat = new double[height];
            _cosLat = new double[height];
            _cosLon = new float[width];
            _sinLon = new float[width];
            double dLat = Math.PI / height, dLon = 2 * Math.PI / width;
            for (int j = 0; j < height; j++)
            {
                double top = Math.PI / 2 - j * dLat, lat = top - dLat / 2;
                _rowArea[j] = radius * radius * dLon * (Math.Sin(top) - Math.Sin(top - dLat));
                _sinLat[j] = Math.Sin(lat);
                _cosLat[j] = Math.Cos(lat);
            }
            for (int i = 0; i < width; i++)
            {
                double lon = -Math.PI + (i + 0.5) * dLon;
                _cosLon[i] = (float)Math.Cos(lon);
                _sinLon[i] = (float)Math.Sin(lon);
            }
            InitEnergy();
            InitWater();
            InitGeology(1);
            RefreshGlobals();
        }

        /// <summary>Area of a cell in row <paramref name="row"/>, m².</summary>
        public double CellArea(int row) => _rowArea[row];

        /// <summary>Body-fixed unit vector of latitude and longitude (rad).</summary>
        public static Vector3 DirectionFromLatLon(double lat, double lon) => new Vector3(
            (float)(Math.Cos(lat) * Math.Cos(lon)), (float)Math.Sin(lat), (float)(-Math.Cos(lat) * Math.Sin(lon)));

        /// <summary>Index of the cell containing a body-fixed direction.</summary>
        public int CellIndex(Vector3 direction)
        {
            var d = Normalize(direction);
            double lat = Math.Asin(Math.Max(-1, Math.Min(1, d.Y))), lon = Math.Atan2(-d.Z, d.X);
            int j = Math.Max(0, Math.Min(Height - 1, (int)((Math.PI / 2 - lat) / Math.PI * Height)));
            int i = (int)((lon + Math.PI) / (2 * Math.PI) * Width);
            return j * Width + ((i % Width) + Width) % Width;
        }

        /// <summary>Temperature of the ground at its altitude, K.</summary>
        public double SurfaceTemperature(int index) => Math.Max(2.7, _theta[index] - LapseOffset(index));

        /// <summary>Atmospheric mass of a gas, kg.</summary>
        public double GasMass(PlanetGas gas) => _gas[(int)gas];

        /// <summary>Sets an atmospheric gas mass, kg (recorded in the ledger). Water vapour counts as added water.</summary>
        public void SetGas(PlanetGas gas, double mass)
        {
            mass = Finite(mass, 0, 1e27);
            double delta = mass - _gas[(int)gas];
            _gas[(int)gas] = mass;
            if (gas == PlanetGas.H2O) _waterAdded += delta;
            else _gasAdded += delta;
            RefreshGlobals();
        }

        /// <summary>Adds (or removes, if negative) atmospheric gas, kg.</summary>
        public void AddGas(PlanetGas gas, double mass) => SetGas(gas, Math.Max(0, _gas[(int)gas] + Finite(mass, -1e27, 1e27)));

        // ---------------------------------------------------------------- terrain

        /// <summary>
        /// Loads elevations from an equirectangular map (row 0 north, longitude -180..180), area-averaged onto the grid.
        /// </summary>
        public void SetHeightMap(ReadOnlySpan<float> metres, int mapWidth, int mapHeight)
        {
            if (mapWidth < 1 || mapHeight < 1 || metres.Length < mapWidth * mapHeight) throw new ArgumentException("Bad height map size.");
            for (int j = 0; j < Height; j++)
            {
                int y0 = j * mapHeight / Height, y1 = Math.Max(y0 + 1, (j + 1) * mapHeight / Height);
                for (int i = 0; i < Width; i++)
                {
                    int x0 = i * mapWidth / Width, x1 = Math.Max(x0 + 1, (i + 1) * mapWidth / Width);
                    double sum = 0;
                    for (int y = y0; y < y1; y++)
                        for (int x = x0; x < x1; x++)
                            sum += metres[y * mapWidth + x];
                    _elevation[j * Width + i] = (float)Finite(sum / ((y1 - y0) * (x1 - x0)), -1e6, 1e6);
                }
            }
            CommitTerrain();
        }

        /// <summary>Loads a 16-bit height map scaled linearly between two elevations.</summary>
        public void SetHeightMap(ReadOnlySpan<ushort> samples, int mapWidth, int mapHeight, double minMetres, double maxMetres)
        {
            var metres = new float[mapWidth * mapHeight];
            for (int k = 0; k < metres.Length; k++) metres[k] = (float)(minMetres + samples[k] / 65535.0 * (maxMetres - minMetres));
            SetHeightMap(metres, mapWidth, mapHeight);
        }

        /// <summary>Seeded continents, ocean basins and mountain ranges (see <see cref="PlanetGenerator"/> for full planets).</summary>
        /// <param name="seed">Seed.</param>
        /// <param name="relief">Typical height range, m.</param>
        /// <param name="landFraction">Fraction of the area above the datum.</param>
        public void GenerateTerrain(int seed, double relief = 8000, double landFraction = 0.3)
        {
            var noise = new SphereNoise(seed);
            var raw = new float[_n];
            for (int j = 0; j < Height; j++)
                for (int i = 0; i < Width; i++)
                {
                    float x = (float)_cosLat[j] * _cosLon[i], y = (float)_sinLat[j], z = (float)_cosLat[j] * _sinLon[i];
                    raw[j * Width + i] = noise.Fractal(x * 1.6f + 11.3f, y * 1.6f + 5.7f, z * 1.6f + 2.1f, 6);
                }
            // Area-weighted percentile gives the requested land fraction.
            var keys = (float[])raw.Clone();
            var weights = new double[_n];
            for (int k = 0; k < _n; k++) weights[k] = _rowArea[k / Width];
            Array.Sort(keys, weights);
            double target = (1 - Math.Max(0, Math.Min(1, landFraction))) * SurfaceArea, sum = 0;
            float sea = keys[_n - 1];
            for (int k = 0; k < _n; k++)
            {
                sum += weights[k];
                if (sum >= target) { sea = keys[k]; break; }
            }
            for (int j = 0; j < Height; j++)
                for (int i = 0; i < Width; i++)
                {
                    int k = j * Width + i;
                    float x = (float)_cosLat[j] * _cosLon[i], y = (float)_sinLat[j], z = (float)_cosLat[j] * _sinLon[i];
                    float h = (raw[k] - sea) * (float)relief;
                    if (h > 0)
                    {
                        float ridge = 1 - Math.Abs(noise.Fractal(x * 4f - 7f, y * 4f, z * 4f + 9f, 4)) * 2.5f;
                        if (ridge > 0) h += ridge * ridge * ridge * (float)relief * 0.4f * Math.Min(1f, h / 500f);
                    }
                    else h *= 1.3f;
                    _elevation[k] = h;
                }
            InitGeology(seed);
            CommitTerrain();
        }

        private void CommitTerrain()
        {
            _elevation.AsSpan().CopyTo(_initialElevation);
            MarkTerrainDirty();
            RefreshGlobals();
        }

        /// <summary>Must be called after editing <see cref="Elevation"/> directly.</summary>
        public void MarkTerrainDirty() => _terrainDirty = true;

        // ---------------------------------------------------------------- ledger and outputs

        /// <summary>Where all masses are.</summary>
        public PlanetMassLedger Ledger()
        {
            var l = new PlanetMassLedger
            {
                Vapour = _gas[(int)PlanetGas.H2O], WaterEscaped = _escaped[(int)PlanetGas.H2O],
                CrustCarbon = _crustCarbon, ImpactorMass = _impactorMass, WaterAdded = _waterAdded,
                GasAdded = _gasAdded, WaterOutgassed = _outgassed
            };
            for (int j = 0; j < Height; j++)
            {
                double w = 0, ice = 0, b = 0;
                for (int k = j * Width, end = k + Width; k < end; k++)
                {
                    w += _water[k]; ice += _ice[k]; b += _biomass[k];
                }
                l.LiquidWater += w * _rowArea[j] * PlanetPhysics.WaterDensity;
                l.Ice += ice * _rowArea[j] * PlanetPhysics.WaterDensity;
                l.Biomass += b * _rowArea[j];
            }
            for (int g = 0; g < 6; g++)
            {
                l.Atmosphere += _gas[g];
                if (g == (int)PlanetGas.H2O) continue;
                l.CondensedGas += _condensed[g] + (g == (int)PlanetGas.CO2 ? _buriedCo2 : 0);
                l.EscapedGas += _escaped[g];
            }
            return l;
        }

        /// <summary>
        /// Writes the render maps: RGBA per cell (R ice, G 1-64 wildfire, 77-255 lava/incandescence, B vegetation, A cloud) and the
        /// elevation change since the terrain was loaded, m.
        /// </summary>
        public void FillRenderMaps(Span<byte> stateRgba, Span<float> height)
        {
            if (stateRgba.Length < _n * 4 || height.Length < _n) throw new ArgumentException("Render buffers are too small.");
            for (int k = 0; k < _n; k++)
            {
                // Rock shows no light of its own below some 800 K: Venus, at 737 K, is not streaked with lava.
                double hot = Math.Max((SurfaceTemperature(k) - 800) / 1200.0, Math.Min(1, _lava[k] * 2));
                double glow = hot > 0 ? 0.3 + 0.7 * hot : _fire[k] * 0.25;
                stateRgba[4 * k] = ToByte(FreshIce(k) / 0.5);
                stateRgba[4 * k + 1] = ToByte(glow);
                stateRgba[4 * k + 2] = ToByte(_biomass[k] / 8.0);
                stateRgba[4 * k + 3] = ToByte(_cloud[k]);
                height[k] = _elevation[k] - _initialElevation[k];
            }
        }

        /// <summary>Writes the water surface elevation per cell, m; NaN where dry. Shows tsunamis.</summary>
        public void FillWaterSurface(Span<float> surface)
        {
            if (surface.Length < _n) throw new ArgumentException("Buffer is too small.");
            for (int k = 0; k < _n; k++)
                surface[k] = _water[k] > 0.05 ? (float)(_elevation[k] + _water[k]) : float.NaN;
        }

        private static byte ToByte(double v) => (byte)(v <= 0 ? 0 : v >= 1 ? 255 : (int)(v * 255 + 0.5));

        private static double Finite(double v, double min, double max) =>
            double.IsNaN(v) ? Math.Max(0, min) : v < min ? min : v > max ? max : v;

        private static Vector3 Normalize(Vector3 v)
        {
            float len = v.LengthSquared();
            return len > 1e-20f && len < float.MaxValue ? v / MathF.Sqrt(len) : Vector3.UnitX;
        }

        // ---------------------------------------------------------------- snapshots

        /// <summary>Full copy of the mutable state.</summary>
        public sealed class Snapshot
        {
            internal float[] Elevation = null!, Initial = null!, Theta = null!, Biomass = null!, Fire = null!, Cloud = null!, Steam = null!;
            internal double[] Water = null!, Ice = null!, Lava = null!, Gas = null!, Condensed = null!, Escaped = null!, Scalars = null!;
            internal float[] FluxX = null!, FluxY = null!;
            internal SeaWaveField? Sea; // written apart, see WriteSeaWaves
            internal float[]? Native; // written apart, see WriteNativeIce
            internal float[]? NativeBiomass; // written apart, see WriteNativeBiomass
            internal int Seed;
            internal double VolcanicDrift;
            internal double[]? Climate; // written apart, see WriteClimate
            internal float[]? DeepSea;
            internal SurfaceCrater[] Craters = null!;
            internal StarLight[] Stars = null!;
            internal object[] Fronts = null!;
            internal PlanetGlobals Globals;
        }

        /// <summary>Captures the state including forcing.</summary>
        public Snapshot Save()
        {
            var e = Environment;
            return new Snapshot
            {
                Sea = _sea?.Clone(_pool), Native = (float[])_native.Clone(),
                NativeBiomass = (float[]?)_nativeBiomass?.Clone(),
                Elevation = (float[])_elevation.Clone(), Initial = (float[])_initialElevation.Clone(), Theta = (float[])_theta.Clone(),
                Biomass = (float[])_biomass.Clone(), Fire = (float[])_fire.Clone(), Cloud = (float[])_cloud.Clone(),
                Steam = (float[])_steam.Clone(), Fronts = _fronts.ConvertAll(f => (object)f.Clone()).ToArray(),
                Water = (double[])_water.Clone(), Ice = (double[])_ice.Clone(), Lava = (double[])_lava.Clone(),
                Gas = (double[])_gas.Clone(), Condensed = (double[])_condensed.Clone(), Escaped = (double[])_escaped.Clone(),
                FluxX = (float[])_qx.Clone(), FluxY = (float[])_qy.Clone(),
                Craters = _craters.ToArray(), Stars = e.Stars.ToArray(), Globals = _globals, Seed = _seed, VolcanicDrift = _volcanicDrift,
                Climate = new[] { _veil.Soot, _veil.Sulphate, _buriedCo2, _transientVapour, _lastStrike, _held },
                DeepSea = (float[]?)_deepSea?.Clone(),
                Scalars = new[]
                {
                    Time, RotationAngle, _crustCarbon, _impactorMass, _waterAdded, _gasAdded, _outgassed, _veil.Dust, _waveTime,
                    _magmaPool, _geologyTime, _volcanoState, e.Gravity, e.RotationPeriod, e.CoreHeatFlux, e.TidalHeatFlux,
                    e.EscapeVelocity, e.CoreTemperature, e.MagneticFieldOverride, e.RockAlbedo, e.Obliquity, e.OrbitalPeriod, _waterPending, _airPending, _parity ? 1 : 0, _runoffPending,
                    _seaLevel, _lapse, // from the last step: temperatures read before the next one use them
                    _tableGravity, _tableDryPressure // the vapour table is kept while the pressure barely changes
                }
            };
        }

        /// <summary>Restores a state captured from a surface with the same grid.</summary>
        public void Restore(Snapshot s)
        {
            if (s.Theta.Length != _n) throw new ArgumentException("Snapshot grid differs.");
            s.Elevation.CopyTo(_elevation, 0); s.Initial.CopyTo(_initialElevation, 0); s.Theta.CopyTo(_theta, 0);
            s.Biomass.CopyTo(_biomass, 0); s.Fire.CopyTo(_fire, 0); s.Cloud.CopyTo(_cloud, 0);
            s.Steam.CopyTo(_steam, 0);
            Array.Clear(_native, 0, _n);
            s.Native?.CopyTo(_native, 0);
            _nativeBiomass = (float[]?)s.NativeBiomass?.Clone();
            _steaming = Array.Exists(_steam, v => v > 0);
            _fronts.Clear();
            foreach (HeatFront f in s.Fronts) _fronts.Add(f.Clone());
            s.Water.CopyTo(_water, 0); s.Ice.CopyTo(_ice, 0); s.Lava.CopyTo(_lava, 0);
            s.Gas.CopyTo(_gas, 0); s.Condensed.CopyTo(_condensed, 0); s.Escaped.CopyTo(_escaped, 0);
            s.FluxX.CopyTo(_qx, 0); s.FluxY.CopyTo(_qy, 0);
            DropSea();
            _sea = s.Sea?.Clone(_pool);
            _craters.Clear(); _craters.AddRange(s.Craters);
            var e = Environment;
            e.Stars.Clear(); e.Stars.AddRange(s.Stars);
            _globals = s.Globals;
            if (s.Seed != _seed) InitGeology(s.Seed);
            _volcanicDrift = s.VolcanicDrift;
            var v = s.Scalars;
            Time = v[0]; RotationAngle = v[1]; _crustCarbon = v[2]; _impactorMass = v[3]; _waterAdded = v[4];
            _gasAdded = v[5]; _outgassed = v[6]; _veil = new AerosolVeil { Dust = v[7] };
            (_veil.Soot, _veil.Sulphate, _buriedCo2, _transientVapour, _lastStrike, _held) =
                s.Climate is { } c ? (c[0], c[1], c[2], c[3], c[4], c[5]) : (0, 0, 0, 0, -1e30, 0);
            _deepSea = s.DeepSea?.Length == Height + 1 ? (float[])s.DeepSea.Clone() : null; _waveTime = v[8]; _magmaPool = v[9]; _geologyTime = v[10];
            _volcanoState = v[11]; e.Gravity = v[12]; e.RotationPeriod = v[13]; e.CoreHeatFlux = v[14]; e.TidalHeatFlux = v[15];
            e.EscapeVelocity = v[16]; e.CoreTemperature = v[17]; e.MagneticFieldOverride = v[18]; e.RockAlbedo = v[19];
            e.Obliquity = v[20]; e.OrbitalPeriod = v[21];
            _waterPending = v[22]; _airPending = v[23]; _parity = v[24] != 0; _runoffPending = v[25];
            _seaLevel = v[26]; _lapse = v[27];
            _tableGravity = -1;
            if (v[28] > 0) BuildVapourTable(v[28], v[29]);
            MarkTerrainDirty();
            if (_sea != null) FindShores();
            // What the sky lets through is not saved with the other figures: tell it now rather than at the next step.
            _globals.DustOpticalDepth = _veil.Total;
            _globals.SootOpticalDepth = _veil.Soot;
            _globals.SunlightThroughVeil = _veil.Transmission(_globals.SurfacePressure);
        }

        /// <summary>Stops the worker threads.</summary>
        public void Dispose() => _pool.Dispose();
    }
}
