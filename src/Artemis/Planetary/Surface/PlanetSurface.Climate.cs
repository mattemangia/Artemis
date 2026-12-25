// The veil of impacts and explosions over a surface, the gases they free and the water a comet brings.
using System;
using System.Numerics;

namespace Artemis.Planetary.Surface
{
    public sealed partial class PlanetSurface
    {
        private AerosolVeil _veil;
        // Frozen gas buried at the poles, freed only by the heat of a blow; water vapour on its way to space.
        private double _buriedCo2, _transientVapour;

        // What the zones of the deep sea were like before the veil came, K: under a colder sky the water there turns
        // over and gives its heat up, which is why even Chicxulub did not freeze the oceans (Brugger et al. 2017).
        private float[]? _deepSea;
        private const double DeepExchange = 3, SeasonSwing = 4; // W/m²/K, K

        // Heat from below into a cell with deep water that is colder than its zone was before, W/m². A few degrees
        // are the ordinary swing of the seasons and draw nothing.
        private double DeepHeat(int row, double depth, double theta) =>
            _deepSea != null && depth > 200 && _deepSea[row] - SeasonSwing > theta
                ? DeepExchange * (_deepSea[row] - SeasonSwing - theta) : 0;

        // Less than this (2 Gt of TNT) stirs no ocean and throws no frost around the globe.
        private const double FeltByTheWorld = 1e19;

        /// <summary>
        /// Treats this world as one that has been struck by nothing: the unstruck twin of a struck world follows the
        /// same rules and the same parts of time, so that the difference of the two is only what the blows did.
        /// </summary>
        public void Shadow(PlanetSurface struck)
        {
            FineSteps = struck.FineSteps = true;
            _lastStrike = struck._lastStrike;
            if (struck._deepSea != null) RememberDeepSea();
        }

        // Remembers the deep sea before a blow, or as a veil comes over a clear sky. What it holds is not endless: it
        // runs down over some twenty years of giving heat, and is forgotten after forty of clear sky.
        private void RememberDeepSea()
        {
            if (_deepSea != null) return;
            var zones = new float[Height + 1]; // the last one: seconds since the sky cleared
            for (int j = 0; j < Height; j++) zones[j] = (float)ZoneMean(j);
            _deepSea = zones;
        }

        private double ZoneMean(int row)
        {
            double sum = 0;
            for (int k = row * Width, end = k + Width; k < end; k++) sum += _theta[k];
            return sum / Width;
        }

        private void KeepDeepSea(double dt)
        {
            if (_deepSea == null)
            {
                if (_veil.Total > 0.01) RememberDeepSea();
                return;
            }
            double spent = 1 - Math.Exp(-dt / (20 * 3.156e7));
            for (int j = 0; j < Height; j++)
            {
                double gap = _deepSea[j] - SeasonSwing - ZoneMean(j);
                if (gap > 0) _deepSea[j] -= (float)(gap * spent);
            }
            if (_veil.Total > 0.01) _deepSea[Height] = 0;
            else if ((_deepSea[Height] += (float)dt) > 40 * 3.156e7) _deepSea = null;
        }

        /// <summary>The aerosol high in the air; setting it hands over the veil of a body without this model.</summary>
        public AerosolVeil Veil
        {
            get => _veil;
            set
            {
                _veil = default;
                _veil.Add(value);
                RefreshGlobals(false);
            }
        }

        /// <summary>Carbon dioxide frozen under the polar ground, kg.</summary>
        public double BuriedCarbonDioxide => _buriedCo2;

        /// <summary>Adds stratospheric dust, as optical depth.</summary>
        public void AddDust(double opticalDepth)
        {
            _veil.Add(new AerosolVeil { Dust = opticalDepth });
            _globals.DustOpticalDepth = _veil.Total;
        }

        /// <summary>Adds soot lofted into the stratosphere, kg.</summary>
        public void AddSoot(double kilograms)
        {
            if (!(_globals.SurfacePressure > ImpactClimate.LeastAir)) return;
            _veil.Add(new AerosolVeil { Soot = Finite(kilograms, 0, 1e18) * ImpactClimate.SootExtinction / SurfaceArea });
            RefreshGlobals(false);
        }

        /// <summary>
        /// Buries dry ice under the polar caps of a world with thin carbon dioxide air and ground cold enough to hold
        /// it (Mars: about four fifths of its present air under the south cap, Phillips et al. 2011, Science 332, 838).
        /// </summary>
        private void BuryPolarDryIce()
        {
            double total = 0;
            for (int g = 0; g < 6; g++) total += _gas[g];
            double pressure = _globals.SurfacePressure;
            if (_buriedCo2 > 0 || pressure < 50 || pressure > 5000 || _gas[(int)PlanetGas.CO2] < 0.8 * total) return;
            // A cold world: its poles frost over in winter.
            if (_globals.MeanTemperature > 235) return;
            _buriedCo2 = 0.6 * _gas[(int)PlanetGas.CO2];
            _gasAdded += _buriedCo2;
        }

        // Latent heat of dry ice, J/kg.
        private const double DryIce = 5.7e5;

        private bool Polar(int row) => Math.Abs(_sinLat[row]) > 0.96;

        // Heat put into polar ground frees the dry ice buried there, never more than lies under those cells.
        private void WarmCap(int cell, double joules)
        {
            int j = cell / Width;
            if (!(_buriedCo2 > 0) || !Polar(j)) return;
            double area = 0;
            for (int row = 0; row < Height; row++)
                if (Polar(row)) area += _rowArea[row] * Width;
            double freed = Math.Min(_buriedCo2, Math.Min(joules / DryIce, _buriedCo2 * _rowArea[j] / area));
            _buriedCo2 -= freed;
            _gas[(int)PlanetGas.CO2] += freed;
        }

        // The veil of an impact, and the carbon dioxide of carbonate rock.
        private void RaiseVeil(double energy)
        {
            double plants = 0, sea = _globals.OceanFraction;
            if (PartialPressure(PlanetGas.O2) > 1.4e4)
            {
                for (int k = 0; k < _n; k++)
                    if (_biomass[k] > 0.5f && _water[k] < 1) plants += _rowArea[k / Width];
                plants /= SurfaceArea;
            }
            _veil.Add(ImpactClimate.Veil(energy, SurfaceArea, _globals.SurfacePressure, plants, sea));
            double gas = ImpactClimate.CarbonateGas(energy, sea);
            _gas[(int)PlanetGas.CO2] += gas;
            _crustCarbon -= gas;
        }

        /// <summary>
        /// Water of a comet, kg, where it fell. Where liquid water cannot exist most of it makes a thin cloud that
        /// is lost to space within months, and a little freezes at the poles.
        /// </summary>
        public void DeliverWater(Vector3 direction, double radius, double kilograms)
        {
            if (_globals.SurfacePressure >= 611)
            {
                AddWater(direction, radius, kilograms);
                return;
            }
            kilograms = Finite(kilograms, 0, 1e25);
            // Share of a comet's water the cold traps keep: a few per cent (Stewart et al. 2011).
            double kept = 0.05 * kilograms, cap = 0;
            for (int j = 0; j < Height; j++)
                if (Polar(j)) cap += _rowArea[j] * Width;
            for (int k = 0; k < _n; k++)
                if (Polar(k / Width)) _ice[k] += kept / cap / PlanetPhysics.WaterDensity;
            _gas[(int)PlanetGas.H2O] += kilograms - kept;
            _transientVapour += kilograms - kept;
            _waterAdded += kilograms;
            RefreshGlobals();
        }

        // In thin air the frost a strike threw over a cold world does not stay: it sublimes and is trapped again at the
        // poles, the coldest ground (Leighton & Murray 1966), over about a year. The world's own ice stays put.
        private void TrapFrost(double dt)
        {
            if (_deepSea == null || _globals.SurfacePressure >= 5000) return;
            double share = 1 - Math.Exp(-dt / 3.156e7), moved = 0, cap = 0;
            for (int j = 0; j < Height; j++)
            {
                if (Polar(j)) { cap += _rowArea[j] * Width; continue; }
                for (int k = j * Width, end = k + Width; k < end; k++)
                {
                    double drift = FreshIce(k) * share;
                    _ice[k] -= drift;
                    moved += drift * _rowArea[j];
                }
            }
            if (moved <= 0) return;
            for (int j = 0; j < Height; j++)
                if (Polar(j))
                    for (int k = j * Width, end = k + Width; k < end; k++) _ice[k] += moved / cap;
        }

        // Sunlight splits the water of an unshielded cloud and its hydrogen leaves; thick ones last some months.
        private void LoseTransientVapour(double dt)
        {
            if (!(_transientVapour > 0)) return;
            double lost = Math.Min(_gas[(int)PlanetGas.H2O], _transientVapour * (1 - Math.Exp(-dt / (90 * 86400.0))));
            _gas[(int)PlanetGas.H2O] -= lost;
            _escaped[(int)PlanetGas.H2O] += lost;
            _transientVapour = Math.Max(0, _transientVapour - lost);
            if (_transientVapour < 1e6 || _gas[(int)PlanetGas.H2O] <= 0) _transientVapour = 0;
        }

        /// <summary>Writes the soot, sulphate and gas stores of a snapshot, apart from <see cref="WriteSnapshot"/>.</summary>
        public static void WriteClimate(StateWriter w, Snapshot s)
        {
            var c = s.Climate ?? new double[6];
            w.Array(c, 6);
            w.Bool(s.DeepSea != null);
            if (s.DeepSea == null) return;
            w.Int(s.DeepSea.Length);
            w.Array(s.DeepSea, s.DeepSea.Length);
        }

        /// <summary>Reads what <see cref="WriteClimate"/> wrote into the snapshot just read.</summary>
        public static void ReadClimate(StateReader r, Snapshot s)
        {
            s.Climate = r.Doubles(6, -1e31);
            if (r.Bool()) s.DeepSea = r.Floats(r.Int(0, 4097), 0);
        }
    }
}
