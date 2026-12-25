// Latitude-longitude energy balance ported from SimPlanet (MIT): ClimateSimulator (albedo, ice cycles,
// latitude belts) and rewritten in SI with an implicit solver.
using System;
using System.Numerics;

namespace Artemis.Planetary.Surface
{
    public sealed partial class PlanetSurface
    {
        private float[] _cap = null!, _slope = null!, _rhs = null!, _delta = null!, _next = null!;
        private float[] _scratch = null!;
        private double[] _rowSum = null!;
        private double[] _mA = null!, _mB = null!, _mC = null!, _mD = null!;
        private float[] _cloudBelt = null!, _rainBelt = null!;
        private Action<int> _forceRow = null!, _solveRow = null!, _phaseRow = null!;

        // Water vapour column saturation table against temperature (kg/m²).
        private const int TableSize = 2048;
        private const double TableStep = 0.5, TableMin = 150;
        private readonly double[] _satColumn = new double[TableSize];
        private double _tableGravity = -1, _tableDryPressure = -1;

        // Per-step values read by the row jobs.
        private double _dt, _pressure, _atmosCapacity, _gravity, _lapse, _diffusion, _landInertiaCap, _gasTau;
        private double _vapourScale, _hazeAlbedo, _rayleigh, _internalFlux, _dustTransmission, _seaLevel, _rockAlbedo;
        private bool _dayAverage, _annualMean, _parity;
        private double _waterPending, _airPending;
        private double[] _annual = null!;
        private int _starCount;
        private readonly Vector3[] _starDir = new Vector3[8];
        private readonly double[] _starFlux = new double[8];

        // Per-row accumulators (avoid sharing).
        private double[] _rowAbsorbed = null!, _rowEmitted = null!, _rowTau = null!, _rowVapourEq = null!, _rowReflected = null!, _rowIncident = null!;

        private void InitEnergy()
        {
            _cap = new float[_n]; _slope = new float[_n]; _rhs = new float[_n]; _delta = new float[_n]; _next = new float[_n];
            _scratch = new float[_n * 3];
            _rowSum = new double[Height];
            _mA = new double[Height]; _mB = new double[Height]; _mC = new double[Height]; _mD = new double[Height];
            _rowAbsorbed = new double[Height]; _rowEmitted = new double[Height]; _rowTau = new double[Height];
            _rowVapourEq = new double[Height]; _rowReflected = new double[Height]; _rowIncident = new double[Height];
            _annual = new double[Height];
            _cloudBelt = new float[Height];
            _rainBelt = new float[Height];
            for (int j = 0; j < Height; j++)
            {
                // Three-cell circulation: wet equator, dry subtropics, storm tracks (SimPlanet rainfall belts).
                double lat = Math.Asin(_sinLat[j]) * 180 / Math.PI, a = Math.Abs(lat);
                double itcz = Math.Exp(-(a / 13) * (a / 13)), storm = Math.Exp(-((a - 55) / 14) * ((a - 55) / 14));
                double dry = Math.Exp(-((a - 26) / 10) * ((a - 26) / 10));
                _cloudBelt[j] = (float)(0.85 + 0.35 * itcz + 0.3 * storm - 0.35 * dry);
                _rainBelt[j] = (float)(0.3 + 1.35 * itcz + storm - 0.2 * dry);
            }
            _forceRow = ForceRow;
            _solveRow = SolveRow;
            _phaseRow = PhaseRow;
        }

        private void BuildVapourTable(double gravity, double dryPressure)
        {
            if (Math.Abs(gravity - _tableGravity) < 1e-6 * gravity &&
                Math.Abs(dryPressure - _tableDryPressure) <= 0.05 * _tableDryPressure + 1) return;
            _tableGravity = gravity;
            _tableDryPressure = dryPressure;
            for (int k = 0; k < TableSize; k++)
            {
                double t = TableMin + k * TableStep;
                if (t >= PlanetPhysics.WaterCritical) { _satColumn[k] = 1e9; continue; }
                double es = PlanetPhysics.SaturationPressure(PlanetGas.H2O, t);
                // Trace vapour stays in the lowest 2.5 km; as it dominates it fills the whole column (steam).
                double share = es / (es + dryPressure + 1);
                share *= share;
                double shallow = 0.7 * es * 2500 / (461.5 * t);
                double full = es / gravity;
                _satColumn[k] = Math.Min(full, shallow + Math.Max(0, full - shallow) * share);
            }
        }

        private double SaturationColumn(double t)
        {
            double x = (t - TableMin) / TableStep;
            if (x <= 0) return _satColumn[0] * Math.Exp(Math.Max(-30, 0.15 * (t - TableMin)));
            if (x >= TableSize - 1) return 1e9;
            int k = (int)x;
            return _satColumn[k] + (_satColumn[k + 1] - _satColumn[k]) * (x - k);
        }

        private double LapseOffset(int k)
        {
            double h = _elevation[k] - _seaLevel;
            return h > 0 ? Math.Min(h, 30000) * _lapse : 0;
        }

        /// <summary>Advances the planet by <paramref name="dt"/> seconds (any size from milliseconds to millennia).</summary>
        public void Step(double dt)
        {
            if (!(dt > 0)) return;
            dt = Math.Min(dt, 1e11);
            if (!Struck)
            {
                Advance(dt);
                return;
            }
            // A struck world is walked in parts of exactly the same length, each under the sun of its own date, so that
            // its winter does not depend on how fast time runs: a day at a time while the blows play out, then a few
            // days. Shorter steps are gathered until a part is full, except while waves or lava move and when time
            // creeps, where they are taken as they come.
            double end = Time + dt;
            _wholeStep = double.IsNaN(Environment.SeasonPhase) ? dt : 0;
            if (dt < Creeping || _waveTime > 0 || ImpactHeatSpreading)
            {
                int n = (int)Math.Min(400, Math.Ceiling(dt / EarlyPart - 1e-9));
                for (int i = 0; i < n && (_waveTime > 0 || ImpactHeatSpreading || dt < Creeping); i++)
                {
                    double piece = dt / n;
                    _behind = Math.Max(0, end - Time - piece);
                    Advance(piece);
                }
                // What is left of a long step once the sea and the lava are still goes on below.
                dt = end - Time;
                if (!(dt > 1)) { _behind = _wholeStep = 0; return; }
            }
            double total = _held + dt;
            double early = Math.Max(0, _lastStrike + Settling - (end - total));
            int first = (int)Math.Floor(Math.Min(early, total) / EarlyPart + 1e-6);
            double after = total - first * EarlyPart;
            // Beyond a dozen years in one step the parts grow longer.
            double part = Math.Max(FinePart, after / 900);
            int rest = after >= early - first * EarlyPart ? (int)Math.Floor(after / part + 1e-6) : 0;
            _held = Math.Max(0, after - rest * part);
            double done = 0;
            for (int i = 0; i < first + rest; i++)
            {
                double piece = i < first ? EarlyPart : part;
                done += piece;
                _behind = Math.Max(0, total - done);
                Advance(piece);
            }
            _behind = _wholeStep = 0;
        }

        // Days after a blow that are followed a day at a time, and the step below which nothing of the climate can be
        // seen to move.
        private const double Settling = 60 * 86400.0, EarlyPart = 86400.0, Creeping = 3600;
        private double _held, _lastStrike = -1e30;

        private bool Struck => FineSteps || _veil.Total > 0.01 || _deepSea != null;

        /// <summary>Walks long steps in short parts even with a clear sky: set on a struck world and its twin by <see cref="Shadow"/>.</summary>
        public bool FineSteps { get; set; }

        private const double FinePart = 5 * 86400.0;
        // How long before the given sun the part being worked out ends, s; and the whole step when dates are unknown.
        private double _behind, _wholeStep;

        // The first star where it stood _behind seconds ago.
        private Vector3 SunThen(Vector3 now, PlanetEnvironment e)
        {
            double orbit = e.OrbitalPeriod;
            if (!(_behind > 0) || !(orbit > 0) || double.IsNaN(e.SeasonPhase) || double.IsInfinity(orbit)) return now;
            double y = Math.Sin(e.Obliquity) * Math.Sin(e.SeasonPhase - 2 * Math.PI * ((_behind / orbit) % 1.0));
            double flat = Math.Sqrt(now.X * now.X + now.Z * now.Z), want = Math.Sqrt(Math.Max(0, 1 - y * y));
            return flat > 1e-6 ? new Vector3((float)(now.X * want / flat), (float)y, (float)(now.Z * want / flat))
                : new Vector3((float)want, (float)y, 0);
        }

        private void Advance(double dt)
        {
            KeepDeepSea(dt);
            SpreadImpactHeat(dt);
            PrepareStep(dt);
            _pool.For(Height, _forceRow);
            SolveDiffusion();
            _pool.For(Height, _phaseRow);
            StepSlowProcesses(dt);

            double period = Environment.RotationPeriod;
            if (period != 0 && !double.IsInfinity(period) && !double.IsNaN(period))
                RotationAngle = (RotationAngle + 2 * Math.PI * ((dt / period) % 1.0)) % (2 * Math.PI);
            Time += dt;
            RefreshGlobals(false);
        }

        // Short steps share the hydrology and the air/geology work between alternate calls, carrying the time over.
        private void StepSlowProcesses(double dt)
        {
            _waterPending += dt;
            _airPending += dt;
            bool every = dt >= 86400 || WavesActive;
            _parity = !_parity;
            if (every || _parity)
            {
                StepWater(_waterPending);
                _waterPending = 0;
            }
            if (every || !_parity)
            {
                StepAtmosphere(_airPending);
                StepGeology(_airPending);
                _airPending = 0;
            }
        }

        // Vapour a cell would hold at saturation. Dry ground much hotter than the rest of the globe has nothing to
        // evaporate: counting it as moist would draw the humidity, and with it the clouds, away from everywhere else.
        private double VapourShape(int k, double theta)
        {
            double driest = Math.Max(330, _globals.MeanTemperature + 40);
            return Math.Min(SaturationColumn(theta > driest && _water[k] < 0.01 ? driest : theta), 3e6);
        }

        private void PrepareStep(double dt)
        {
            var e = Environment;
            _dt = dt;
            _gravity = Finite(e.Gravity, 0.01, 1e6);
            _pressure = Pressure();
            double vapourPressure = _gas[(int)PlanetGas.H2O] * _gravity / SurfaceArea;
            double dry = Math.Max(0, _pressure - vapourPressure);
            BuildVapourTable(_gravity, dry);
            _seaLevel = SeaLevel(2);
            _rockAlbedo = Finite(e.RockAlbedo, 0, 0.95);

            _lapse = 0.65 * _gravity / 1005 * _pressure / (_pressure + 2e4);
            double period = e.RotationPeriod;
            bool spinning = period != 0 && !double.IsInfinity(period) && !double.IsNaN(period);
            double absPeriod = spinning ? Math.Abs(period) : 3.15e7;
            _dayAverage = spinning && dt > absPeriod / 12;

            // Thermal inertia of dry regolith, rising with pore gas and moisture.
            double inertia = 250 + 1600 * _pressure / (_pressure + 3e4);
            // Heat capacities follow the length of the step, so a struck world is given those of its longest part.
            double slow = Struck && _dayAverage ? Math.Max(dt, FinePart) : dt;
            double timescale = Math.Max(Math.Min(absPeriod, 3.15e7), Math.Min(slow, 3.15e7));
            _landInertiaCap = inertia * Math.Sqrt(timescale / (2 * Math.PI));
            double column = _pressure / _gravity;
            // A deep atmosphere (Titan, Venus) warms and cools as a whole however short the step, as in HeatTarget.
            _atmosCapacity = 1000 * Math.Max(column * (0.1 + 0.9 * Math.Min(1, slow / 2.6e6)), column - 1.5e4);

            double rot = spinning ? Math.Max(0.5, Math.Min(4, Math.Sqrt(absPeriod / 86400))) : 4;
            _diffusion = Math.Min(200, 0.55 * Math.Pow(_pressure / 101325, 0.8) * rot);

            double pco2 = PartialPressure(PlanetGas.CO2), pch4 = PartialPressure(PlanetGas.CH4), ph2 = PartialPressure(PlanetGas.H2He);
            _gasTau = PlanetPhysics.GreenhouseOpticalDepth(pco2, pch4, ph2, _pressure, 0);
            // The vapour actually in the air, relative to what saturation would hold, scales every column.
            double vapourColumn = _gas[(int)PlanetGas.H2O] / SurfaceArea;
            double eq = 0;
            for (int j = 0; j < Height; j++)
            {
                double s = 0;
                int count = 0;
                for (int k = j * Width, end = k + Width; k < end; k += 4, count++) s += VapourShape(k, _theta[k]);
                eq += s / count * Width * _rowArea[j];
            }
            eq /= SurfaceArea;
            _vapourScale = eq > 1e-12 ? Math.Min(20, vapourColumn / eq) : 0;
            // A comet's vapour around an airless world is too thin for pressure to broaden its lines: no greenhouse.
            _vapourScale *= PlanetPhysics.Smooth((_pressure - 10) / 40);

            // Sulphuric haze builds up over dry, dense CO2 atmospheres (Venus).
            _hazeAlbedo = 0.74 * PlanetPhysics.Smooth((pco2 - 5e5) / 4e6) * (1 - PlanetPhysics.Smooth(_globals.OceanFraction * 10));
            _rayleigh = Math.Min(0.3, 0.035 * _pressure / 1e5);
            _internalFlux = Finite(e.CoreHeatFlux, 0, 1e9) + Finite(e.TidalHeatFlux, 0, 1e9);
            _dustTransmission = _veil.Transmission(_pressure, _hazeAlbedo);

            _starCount = Math.Min(e.Stars.Count, _starDir.Length);
            double cr = Math.Cos(RotationAngle), sr = Math.Sin(RotationAngle);
            for (int s = 0; s < _starCount; s++)
            {
                var star = e.Stars[s];
                var d = Normalize(star.Direction);
                if (s == 0) d = SunThen(d, e);
                // Inertial to body-fixed: longitude decreases by the spin angle.
                _starDir[s] = new Vector3((float)(d.X * cr - d.Z * sr), d.Y, (float)(d.X * sr + d.Z * cr));
                _starFlux[s] = Finite(star.Irradiance, 0, 1e12);
            }

            double orbit = Finite(e.OrbitalPeriod, 0, 1e18);
            _annualMean = e.Obliquity != 0 && orbit > 0 && Math.Max(dt, _wholeStep) > orbit / 3;
            if (!_annualMean) return;
            double tilt = Math.Sin(Finite(e.Obliquity, -Math.PI, Math.PI));
            for (int j = 0; j < Height; j++)
            {
                double mean = 0;
                for (int phase = 0; phase < 12; phase++)
                    mean += DailyMean(_sinLat[j], _cosLat[j], tilt * Math.Sin((phase + 0.5) * Math.PI / 6));
                double flux = 0;
                for (int s = 0; s < _starCount; s++) flux += _starFlux[s];
                _annual[j] = flux * mean / 12;
            }
        }

        // Daily-mean insolation factor of a latitude for a star at declination asin(sinD).
        private static double DailyMean(double sinLat, double cosLat, double sinD)
        {
            double cosD = Math.Sqrt(Math.Max(0, 1 - sinD * sinD));
            double a = sinLat * sinD, b = cosLat * cosD;
            double h0 = b < 1e-12 ? (a > 0 ? Math.PI : 0) : Math.Acos(Math.Max(-1, Math.Min(1, -a / b)));
            return (h0 * a + b * Math.Sin(h0)) / Math.PI;
        }

        private double Pressure()
        {
            double m = 0;
            for (int g = 0; g < 6; g++) m += _gas[g];
            return m * Finite(Environment.Gravity, 0.01, 1e6) / SurfaceArea;
        }

        private double PartialPressure(PlanetGas gas)
        {
            double moles = 0;
            for (int g = 0; g < 6; g++) moles += _gas[g] / PlanetPhysics.MolarMass((PlanetGas)g);
            if (moles <= 0) return 0;
            return Pressure() * (_gas[(int)gas] / PlanetPhysics.MolarMass(gas)) / moles;
        }

        // Radiative forcing of one row: builds capacity, secant cooling slope and net flux.
        private void ForceRow(int j)
        {
            int w = Width;
            double sinLat = _sinLat[j], cosLat = _cosLat[j];
            double absorbedSum = 0, emittedSum = 0, tauSum = 0, eqSum = 0, reflected = 0, incident = 0;
            const double sigma = PlanetPhysics.StefanBoltzmann * 0.96;
            const double RunawayLimit = 280;
            const double background = 2.725 * 2.725 * 2.725 * 2.725;

            // Daily-mean insolation is the same for the whole row.
            double daily = 0;
            if (_annualMean)
                daily = _annual[j];
            else if (_dayAverage)
                for (int s = 0; s < _starCount; s++) daily += _starFlux[s] * DailyMean(sinLat, cosLat, _starDir[s].Y);

            for (int i = 0; i < w; i++)
            {
                int k = j * w + i;
                double theta = _theta[k];

                double insolation = daily;
                if (!_dayAverage && !_annualMean)
                {
                    float nx = (float)cosLat * _cosLon[i], ny = (float)sinLat, nz = -(float)cosLat * _sinLon[i];
                    for (int s = 0; s < _starCount; s++)
                    {
                        float mu = nx * _starDir[s].X + ny * _starDir[s].Y + nz * _starDir[s].Z;
                        if (mu > 0) insolation += _starFlux[s] * mu;
                    }
                }

                double sat = VapourShape(k, theta);
                double vapour = sat * _vapourScale;
                double water = _water[k], ice = _ice[k];

                // Clouds need condensable vapour; steam atmospheres are overcast.
                double cloud = vapour / (vapour + 9.0) * _cloudBelt[j] * (water > 0.1 ? 1.0 : 0.75);
                cloud = Math.Min(0.95, Math.Max(cloud, _steam[k]));
                _cloud[k] = (float)cloud;

                // Surface albedo.
                double albedo = _rockAlbedo;
                double bio = Grown(_biomass, k);
                if (bio > 0) albedo += (0.13 - albedo) * Math.Min(1, bio / 4);
                if (water > 0) albedo += (0.06 - albedo) * Math.Min(1, water);
                if (ice > _native[k]) albedo += (0.62 - albedo) * Math.Min(1, (ice - _native[k]) / 0.5);
                if (_lava[k] > 0) albedo += (0.08 - albedo) * Math.Min(1, _lava[k] * 10);
                albedo += (0.48 - albedo) * cloud * (albedo < 0.48 ? 0.58 : 0.1);
                albedo += (1 - albedo) * _rayleigh;
                if (_hazeAlbedo > 0) albedo += (_hazeAlbedo - albedo) * Math.Min(1, _hazeAlbedo / 0.6);

                double absorbed = insolation * (1 - albedo) * _dustTransmission;
                double dryTau = _gasTau + 0.2 * cloud;
                double tau = dryTau + 0.052 * Math.Sqrt(vapour);
                double trap = 1.0 + 0.75 * Math.Min(tau, 1e5);
                double th2 = theta * theta;
                // Simpson-Nakajima limit: however thick, a steam atmosphere cannot throttle emission below
                // about 280 W/m², so it condenses again unless starlight exceeds that (runaway greenhouse).
                double limit = sigma * th2 * th2 / RunawayLimit;
                // The first 0.7 optical depths of vapour behave normally.
                double normal = 1.0 + 0.75 * (dryTau + 0.7);
                if (trap > limit) trap = Math.Min(trap, Math.Max(normal, limit));

                // Emission is set by the datum-reduced temperature, which makes mountains colder.
                double emit = sigma / trap;
                double olr = emit * (th2 * th2 - background);
                double forcing = absorbed + _internalFlux;
                double eqT = Math.Sqrt(Math.Sqrt(forcing / emit + background));
                double slope = emit * (eqT * eqT + th2) * (eqT + theta);

                double deep = DeepHeat(j, water + ice, theta);
                if (deep > 0) slope += DeepExchange;

                // Heat capacity: ocean mixed layer, ice or soil, plus coupled air and latent heat of the vapour.
                double cap = _landInertiaCap;
                if (water > 0) cap += Math.Min(water, 50) * 4.19e6;
                if (ice > 0) cap += Math.Min(ice, 3) * 2.0e6;
                if (_lava[k] > 0) cap += Math.Min(_lava[k], 100) * 3.6e6;
                cap += _atmosCapacity;
                if (water + ice > 0.01 && theta > 200 && theta < PlanetPhysics.WaterCritical && _vapourScale > 0)
                {
                    double dSat = (VapourShape(k, theta + 1) - sat) * Math.Min(1, _vapourScale);
                    cap += PlanetPhysics.LatentVaporisation * Math.Max(0, dSat);
                }

                _cap[k] = (float)Math.Min(cap, 1e30);
                _slope[k] = (float)slope;
                _rhs[k] = (float)(forcing - olr + deep);

                absorbedSum += absorbed;
                emittedSum += olr;
                tauSum += tau;
                eqSum += sat;
                incident += insolation;
                reflected += insolation * albedo;
            }
            _rowAbsorbed[j] = absorbedSum / w;
            _rowEmitted[j] = emittedSum / w;
            _rowTau[j] = tauSum / w;
            _rowVapourEq[j] = eqSum / w;
            _rowIncident[j] = incident / w;
            _rowReflected[j] = reflected / w;
        }

        // Implicit step (C/dt + B) d - div(D grad d) = F + div(D grad T), by zonal line relaxation plus a
        // zonal-mean meridional correction. Unconditionally stable and exact for dt -> infinity.
        private void SolveDiffusion()
        {
            _delta.AsSpan().Clear();
            int iterations = _dt > 21600 ? 2 : 1;
            for (int iteration = 0; iteration < iterations; iteration++)
            {
                _pool.For(Height, _solveRow);
                (_delta, _next) = (_next, _delta);
                CorrectZonalMean();
            }
            for (int k = 0; k < _n; k++)
            {
                float t = _theta[k] + _delta[k];
                _theta[k] = t >= 2.7f ? (t <= 1e5f ? t : 1e5f) : 2.7f;
            }
        }

        private void Conductances(int j, out double zonal, out double north, out double south, out double area)
        {
            double dLat = Math.PI / Height, dLon = 2 * Math.PI / Width;
            area = _rowArea[j] / (Radius * Radius);
            zonal = _diffusion * dLat / (_cosLat[j] * dLon);
            north = j > 0 ? _diffusion * Math.Cos(Math.PI / 2 - j * dLat) * dLon / dLat : 0;
            south = j < Height - 1 ? _diffusion * Math.Cos(Math.PI / 2 - (j + 1) * dLat) * dLon / dLat : 0;
        }

        private void SolveRow(int j)
        {
            int w = Width, row = j * w;
            Conductances(j, out double gz, out double gn, out double gs, out double area);
            var c = new Span<float>(_scratch, row, w);
            var y = new Span<float>(_scratch, _n + row, w);
            var z = new Span<float>(_scratch, 2 * _n + row, w);
            double invDt = 1.0 / _dt;

            // Cyclic tridiagonal system (Sherman-Morrison).
            double b0 = (_cap[row] * invDt + _slope[row]) * area + 2 * gz + gn + gs;
            double gamma = -b0;
            double prevC = 0, prevY = 0, prevZ = 0;
            for (int i = 0; i < w; i++)
            {
                int k = row + i;
                double diag = (_cap[k] * invDt + _slope[k]) * area + 2 * gz + gn + gs;
                if (i == 0) diag -= gamma;
                if (i == w - 1) diag -= gz * gz / gamma;
                double t = _theta[k];
                double r = _rhs[k] * area
                           + gz * ((double)_theta[row + (i + 1) % w] + _theta[row + (i + w - 1) % w] - 2 * t);
                if (j > 0) r += gn * (_theta[k - w] - t + _delta[k - w]);
                if (j < Height - 1) r += gs * (_theta[k + w] - t + _delta[k + w]);
                double u = i == 0 ? gamma : i == w - 1 ? -gz : 0;
                double a = i == 0 ? 0 : -gz;
                double inv = 1.0 / (diag - a * prevC);
                prevC = -gz * inv;
                prevY = (r - a * prevY) * inv;
                prevZ = (u - a * prevZ) * inv;
                c[i] = (float)prevC; y[i] = (float)prevY; z[i] = (float)prevZ;
            }
            for (int i = w - 2; i >= 0; i--)
            {
                y[i] -= c[i] * y[i + 1];
                z[i] -= c[i] * z[i + 1];
            }
            double factor = (y[0] - gz / gamma * y[w - 1]) / (1 + z[0] - gz / gamma * z[w - 1]);
            for (int i = 0; i < w; i++) _next[row + i] = (float)(y[i] - factor * z[i]);
        }

        private void CorrectZonalMean()
        {
            int w = Width, h = Height;
            double invDt = 1.0 / _dt;
            for (int j = 0; j < h; j++)
            {
                Conductances(j, out _, out double gn, out double gs, out double area);
                double diag = 0, residual = 0;
                for (int k = j * w, end = k + w; k < end; k++)
                {
                    double own = (_cap[k] * invDt + _slope[k]) * area;
                    double t = (double)_theta[k] + _delta[k];
                    double r = _rhs[k] * area - own * _delta[k];
                    if (j > 0) r += gn * ((double)_theta[k - w] + _delta[k - w] - t);
                    if (j < h - 1) r += gs * ((double)_theta[k + w] + _delta[k + w] - t);
                    diag += own;
                    residual += r;
                }
                _mA[j] = -gn * w;
                _mC[j] = -gs * w;
                _mB[j] = diag + (gn + gs) * w;
                _mD[j] = residual;
            }
            for (int j = 1; j < h; j++)
            {
                double m = _mA[j] / _mB[j - 1];
                _mB[j] -= m * _mC[j - 1];
                _mD[j] -= m * _mD[j - 1];
            }
            _rowSum[h - 1] = _mD[h - 1] / _mB[h - 1];
            for (int j = h - 2; j >= 0; j--) _rowSum[j] = (_mD[j] - _mC[j] * _rowSum[j + 1]) / _mB[j];
            for (int j = 0; j < h; j++)
            {
                float add = (float)_rowSum[j];
                if (float.IsNaN(add) || float.IsInfinity(add)) continue;
                for (int k = j * w, end = k + w; k < end; k++) _delta[k] += add;
            }
        }

        // Melting and freezing of ice and rock: the energy that would move T past a phase point goes into latent heat.
        private void PhaseRow(int j)
        {
            int w = Width;
            const double freezing = PlanetPhysics.FreezingPoint;
            for (int k = j * w, end = k + w; k < end; k++)
            {
                double offset = LapseOffset(k);
                double t = _theta[k] - offset;
                double response = _cap[k] + _slope[k] * _dt; // J/m²/K over this step
                double water = _water[k], ice = _ice[k], lava = _lava[k];

                if (ice > 0 && t > freezing)
                {
                    double energy = response * (t - freezing);
                    double latent = PlanetPhysics.LatentFusion * PlanetPhysics.WaterDensity;
                    double melt = Math.Min(ice, energy / latent);
                    _ice[k] = ice - melt;
                    _water[k] = water + melt;
                    t = freezing + (energy - melt * latent) / response;
                }
                else if (water > 0 && t < freezing)
                {
                    // Floating ice stops thickening when conduction through it carries only the internal heat.
                    double limit = Math.Min(4000, 2.2 * (freezing - t) / Math.Max(0.03, _internalFlux));
                    double energy = response * (freezing - t);
                    double latent = PlanetPhysics.LatentFusion * PlanetPhysics.WaterDensity;
                    // The crust a world was made with does not count: a pool on it freezes like any sea.
                    double freeze = Math.Max(0, Math.Min(Math.Min(water, limit + _native[k] - ice), energy / latent));
                    _ice[k] = ice + freeze;
                    _water[k] = water - freeze;
                    t = freezing - (energy - freeze * latent) / response;
                }

                const double rockLatent = PlanetPhysics.LatentRock * PlanetPhysics.RockDensity;
                if (t > PlanetPhysics.RockMeltingPoint)
                {
                    // Melting from below is capped at 100 km.
                    double energy = response * (t - PlanetPhysics.RockMeltingPoint);
                    double melt = Math.Max(0, Math.Min(1e5 - lava, energy / rockLatent));
                    _lava[k] = lava + melt;
                    t = PlanetPhysics.RockMeltingPoint + (energy - melt * rockLatent) / response;
                }
                else if (lava > 0)
                {
                    double energy = response * (PlanetPhysics.RockMeltingPoint - t);
                    double freeze = Math.Min(lava, energy / rockLatent);
                    _lava[k] = lava - freeze < 1e-6 ? 0 : lava - freeze;
                    t = PlanetPhysics.RockMeltingPoint - (energy - freeze * rockLatent) / response;
                }
                _theta[k] = (float)(t + offset);
            }
        }

        private void RefreshGlobals(bool recomputeSeaLevel = true)
        {
            _gravity = Finite(Environment.Gravity, 0.01, 1e6);
            if (recomputeSeaLevel) _seaLevel = SeaLevel(4);
            double fresh = 0;
            double mean = 0, ice = 0, ocean = 0, molten = 0, cloud = 0, min = double.MaxValue, max = 0;
            double absorbed = 0, emitted = 0, tau = 0, incident = 0, reflected = 0, total = 0;
            for (int j = 0; j < Height; j++)
            {
                double a = _rowArea[j] / SurfaceArea;
                double tSum = 0;
                int nIce = 0, nFresh = 0, nOcean = 0, nMolten = 0;
                double c = 0;
                for (int i = 0, k = j * Width; i < Width; i++, k++)
                {
                    double t = SurfaceTemperature(k);
                    tSum += t;
                    if (t < min) min = t;
                    if (t > max) max = t;
                    if (FreshIce(k) > 0.1) nFresh++;
                    if (_ice[k] > 0.1) nIce++;
                    else if (_water[k] > 1) nOcean++;
                    if (_lava[k] > 0.01 || t > 1300) nMolten++;
                    c += _cloud[k];
                }
                mean += a * tSum / Width;
                ice += a * nIce / Width;
                fresh += a * nFresh / Width;
                ocean += a * nOcean / Width;
                molten += a * nMolten / Width;
                cloud += a * c / Width;
                absorbed += a * _rowAbsorbed[j];
                emitted += a * _rowEmitted[j];
                tau += a * _rowTau[j];
                incident += a * _rowIncident[j];
                reflected += a * _rowReflected[j];
                total += a;
            }
            _globals.MeanTemperature = mean / total;
            _globals.MinTemperature = min;
            _globals.MaxTemperature = max;
            _globals.IceFraction = ice / total;
            _freshIce = fresh / total;
            _globals.OceanFraction = ocean / total;
            _globals.MoltenFraction = molten / total;
            _globals.CloudCover = cloud / total;
            _globals.AbsorbedFlux = absorbed / total;
            _globals.EmittedFlux = emitted / total;
            _globals.OpticalDepth = tau / total;
            _globals.Albedo = incident > 0 ? reflected / incident : 0;
            _globals.WaterLevel = _seaLevel;
            _globals.SurfacePressure = Pressure();
            _globals.MagneticField = MagneticField();
            _globals.DustOpticalDepth = _veil.Total;
            _globals.SootOpticalDepth = _veil.Soot;
            _globals.SunlightThroughVeil = _veil.Transmission(_globals.SurfacePressure, _hazeAlbedo);
            _globals.Classification = Classify();
        }

        private PlanetClass Classify()
        {
            var g = _globals;
            if (g.MoltenFraction > 0.3 || g.MeanTemperature > 1300) return PlanetClass.Molten;
            if (g.MeanTemperature > 400 && g.SurfacePressure > 1e4) return PlanetClass.Greenhouse;
            // A snowball is a world that froze over; one that has always been ice is just frozen.
            if (g.IceFraction > 0.7) return _freshIce > 0.5 ? PlanetClass.Snowball : PlanetClass.Frozen;
            if (g.OceanFraction > 0.92) return PlanetClass.OceanWorld;
            if (g.OceanFraction > 0.1 && g.MeanTemperature > 250) return PlanetClass.Temperate;
            if (g.SurfacePressure < 10) return PlanetClass.Barren;
            // Cold dry ground with little ice on it (Mars) is a desert.
            return g.MeanTemperature < 220 && g.IceFraction > 0.15 ? PlanetClass.Frozen : PlanetClass.Desert;
        }
    }
}
