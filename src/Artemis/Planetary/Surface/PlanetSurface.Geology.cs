// Plates, volcanism, vegetation and wildfires simplified from SimPlanet (MIT): GeologicalSimulator.Tectonics,
// BiomeSimulator, ForestFireManager.
using System;
using System.Numerics;

namespace Artemis.Planetary.Surface
{
    public sealed partial class PlanetSurface
    {
        private const int PlateCount = 12, HotspotCount = 24;
        private byte[] _plate = null!;
        private readonly Vector3[] _plateSpin = new Vector3[PlateCount];
        private readonly int[] _hotspots = new int[HotspotCount];
        private float[] _bioScratch = null!;
        private double _magmaPool, _geologyTime, _volcanoState, _volcanicDrift;
        private int _seed = 1;

        private void InitGeology(int seed)
        {
            _seed = seed;
            _bioScratch ??= new float[_n];
            _plate ??= new byte[_n];
            var random = new DeterministicRandom(seed * 7919L + 13);
            var centres = new Vector3[PlateCount];
            for (int p = 0; p < PlateCount; p++)
            {
                centres[p] = random.Direction();
                // Surface speed of a few cm per year.
                _plateSpin[p] = random.Direction() * (float)(0.02 + 0.05 * random.NextDouble());
            }
            for (int k = 0; k < _n; k++)
            {
                var d = CellDirection(k);
                int best = 0;
                float dot = -2;
                for (int p = 0; p < PlateCount; p++)
                {
                    float c = Vector3.Dot(d, centres[p]);
                    if (c > dot) { dot = c; best = p; }
                }
                _plate[k] = (byte)best;
            }
            for (int h = 0; h < HotspotCount; h++) _hotspots[h] = CellIndex(random.Direction());
        }

        private Vector3 CellDirection(int k)
        {
            int j = k / Width, i = k - j * Width;
            return new Vector3((float)_cosLat[j] * _cosLon[i], (float)_sinLat[j], -(float)_cosLat[j] * _sinLon[i]);
        }

        private void StepGeology(double dt)
        {
            Volcanism(dt);
            Weathering(dt);
            Vegetation(dt);
            _geologyTime += dt;
            const double tick = 20000 * 3.156e7;
            if (_geologyTime >= tick)
            {
                double years = Math.Min(_geologyTime / 3.156e7, 2e7);
                _geologyTime = 0;
                Tectonics(years);
            }
        }

        private void Volcanism(double dt)
        {
            double flux = _internalFlux;
            // A cold core means no mantle melting.
            double activity = flux / 0.087 * PlanetPhysics.Smooth((Finite(Environment.CoreTemperature, 0, 1e5) - 1500) / 2500.0);
            if (!(activity > 0)) return;
            activity = Math.Min(activity, 1e5);
            double scale = SurfaceArea / 5.1e14;
            double years = dt / 3.156e7;

            // Outgassing (Earth: ~3e11 kg CO2 and ~1e11 kg H2O per year).
            double co2 = Math.Min(3e11 * activity * scale * years, 1e22);
            _gas[(int)PlanetGas.CO2] += co2;
            _crustCarbon -= co2;
            double steam = Math.Min(1e11 * activity * scale * years, 1e21);
            _gas[(int)PlanetGas.H2O] += steam;
            _outgassed += steam;

            _magmaPool = Math.Min(_magmaPool + 3e10 * activity * scale * years, SurfaceArea * 100);
            const double batch = 2e10;
            if (_magmaPool < batch) return;
            int events = (int)Math.Min(8, _magmaPool / batch);
            double volume = _magmaPool / events;
            _magmaPool = 0;
            bool intense = flux > 0.5;
            for (int n = 0; n < events; n++)
            {
                _volcanoState += 1;
                uint hash = unchecked((uint)((int)(_volcanoState % 1000003) * 73856093 ^ _seed * 19349663));
                int k = _hotspots[(hash >> 8) % HotspotCount];
                double depth = volume / _rowArea[k / Width];
                // Only vigorous eruptions leave a lava lake large enough to matter at grid scale.
                if (intense) _lava[k] += Math.Min(depth, 200);
                _elevation[k] += (float)Math.Min(depth, 200);
                // Re-sorting the hypsometry is only worth it once enough relief has changed.
                _volcanicDrift += Math.Min(depth, 200);
                if (_volcanicDrift > 50) { _volcanicDrift = 0; _terrainDirty = true; }
            }
        }

        // Silicate weathering removes CO2 where rain falls on warm rock: the long-term thermostat.
        private void Weathering(double dt)
        {
            double pco2 = PartialPressure(PlanetGas.CO2);
            if (pco2 <= 0 || _globals.OceanFraction < 0.01 || _globals.OceanFraction > 0.995) return;
            double t = _globals.MeanTemperature;
            if (t < 260 || t > 500) return;
            double rate = 3e11 * SurfaceArea / 5.1e14 * Math.Pow(pco2 / 40, 0.3) * Math.Exp(Math.Min(6, (t - 288) / 13.0));
            double removed = Math.Min(_gas[(int)PlanetGas.CO2] * 0.5, rate * dt / 3.156e7);
            _gas[(int)PlanetGas.CO2] -= removed;
            _crustCarbon += removed;
        }

        // Logistic growth, spreading, die-off and fire. CO2 + H2O <-> CH2O + O2 keeps the ledger closed.
        private void Vegetation(double dt)
        {
            bool alive = false;
            for (int k = 0; k < _n && !alive; k++) alive = _biomass[k] > 0 || _fire[k] > 0;
            if (!alive) return;
            double o2 = PartialPressure(PlanetGas.O2), co2 = PartialPressure(PlanetGas.CO2);
            bool canBurn = o2 > 1.4e4;
            double grown = 0;
            double years = dt / 3.156e7;
            // Plants starve below some 80 % of their light.
            double dark = Math.Min(1, Math.Max(0, 0.85 - _veil.Transmission(_globals.SurfacePressure)) / 0.5);
            double grow = 1 - Math.Exp(-years / 3), die = 1 - Math.Exp(-years / 0.5);
            double burnRate = 1 - Math.Exp(-dt / 86400), fireDecay = Math.Exp(-dt / 172800);
            double spread = Math.Min(1, dt / 43200);
            Array.Copy(_biomass, _bioScratch, _n);
            double availableCo2 = _gas[(int)PlanetGas.CO2], availableO2 = _gas[(int)PlanetGas.O2];

            for (int j = 0; j < Height; j++)
            {
                double area = _rowArea[j];
                for (int i = 0; i < Width; i++)
                {
                    int k = j * Width + i;
                    float b = _bioScratch[k];
                    float fire = _fire[k];
                    if (b <= 0 && fire <= 0)
                    {
                        float n = Grown(_bioScratch, j * Width + (i + 1) % Width) + Grown(_bioScratch, j * Width + (i + Width - 1) % Width)
                                  + (j > 0 ? Grown(_bioScratch, k - Width) : 0) + (j < Height - 1 ? Grown(_bioScratch, k + Width) : 0);
                        // Burnt ground of a native forest grows back by itself.
                        if (n <= 0 && !(_nativeBiomass?[k] > 0)) continue;
                    }
                    double t = SurfaceTemperature(k);
                    if (t > 520 && b > 0 && canBurn) fire = 1;

                    if (fire > 0.01f)
                    {
                        double burnt = canBurn ? _biomass[k] * burnRate * fire : 0;
                        if (burnt > 0)
                        {
                            _biomass[k] = (float)(_biomass[k] - burnt);
                            grown -= burnt * area;
                        }
                        if (canBurn && b > 0.5f && spread > 0)
                        {
                            float s = (float)(fire * spread * 0.7);
                            Catch(j * Width + (i + 1) % Width, s);
                            Catch(j * Width + (i + Width - 1) % Width, s);
                            if (j > 0) Catch(k - Width, s);
                            if (j < Height - 1) Catch(k + Width, s);
                        }
                        fire = canBurn && _biomass[k] > 0.1f ? (float)(fire * fireDecay) : 0;
                        _fire[k] = fire > 0.01f ? fire : 0;
                        continue;
                    }
                    _fire[k] = 0;

                    double neighbours = b;
                    if (b <= 0)
                        // Only what grew beyond a world's own vegetation spreads: its forests do not creep into its deserts.
                        neighbours = 0.01 * (Grown(_bioScratch, j * Width + (i + 1) % Width) + Grown(_bioScratch, j * Width + (i + Width - 1) % Width)
                                             + (j > 0 ? Grown(_bioScratch, k - Width) : 0) + (j < Height - 1 ? Grown(_bioScratch, k + Width) : 0));

                    bool habitable = t > 263 && t < 318 && _ice[k] < 0.5 && _water[k] < 5 && _lava[k] <= 0 && co2 > 5;
                    float own = _nativeBiomass?[k] ?? 0;
                    // Native vegetation sleeps through a cold season instead of dying of it.
                    bool dormant = own > 0 && !habitable && t > 225 && t <= 263 && _lava[k] <= 0 && _water[k] < 5;
                    double change;
                    if (dormant) change = 0;
                    else if (habitable)
                    {
                        double comfort = 1 - Math.Pow((t - 296) / 34, 2);
                        double capacity = 10 * Math.Max(0, comfort) * Math.Min(1, _rainBelt[j] * 0.8 + _water[k]);
                        // Where the world had vegetation of its own, that much is what the ground bears.
                        if (own > 0) capacity = b > own ? Math.Max(own, capacity) : own;
                        change = (capacity - neighbours) * grow;
                        if (b <= 0) change = Math.Max(0, change * 0.05);
                        // In the dark under a veil leaves wither, and nothing grows until the light is back.
                        if (dark > 0) change = Math.Min(change, 0) - b * die * dark;
                    }
                    else
                    {
                        change = -b * die;
                        if (t > 373 || _lava[k] > 0) change = -b;
                    }
                    if (change < -_biomass[k]) change = -_biomass[k];
                    // Growth cannot take more CO2 than the air holds.
                    if (change > 0 && change * area * 44 / 30 > availableCo2 * 0.001) change = 0;
                    if (change < 0 && -change * area * 32 / 30 > availableO2) change = 0;
                    float before = _biomass[k];
                    _biomass[k] = (float)Math.Max(0, before + change);
                    grown += (_biomass[k] - before) * area;
                }
            }
            if (grown == 0) return;
            _gas[(int)PlanetGas.CO2] = Math.Max(0, _gas[(int)PlanetGas.CO2] - grown * 44 / 30);
            _gas[(int)PlanetGas.O2] = Math.Max(0, _gas[(int)PlanetGas.O2] + grown * 32 / 30);
            _gas[(int)PlanetGas.H2O] -= grown * 18 / 30;
            if (_gas[(int)PlanetGas.H2O] < 0)
            {
                _waterAdded -= _gas[(int)PlanetGas.H2O];
                _gas[(int)PlanetGas.H2O] = 0;
            }
        }

        private void Catch(int k, float strength)
        {
            if (_biomass[k] > 0.5f && _water[k] < 1 && _fire[k] < strength) _fire[k] = strength;
        }

        // Convergent boundaries build ranges and trenches, divergent ones open rifts; rain erodes relief.
        private void Tectonics(double years)
        {
            double activity = Math.Min(3, _internalFlux / 0.087) * PlanetPhysics.Smooth((Finite(Environment.CoreTemperature, 0, 1e5) - 2500) / 2000.0);
            double cell = Math.PI * Radius / Height;
            bool erosion = _globals.OceanFraction > 0.01 && _globals.MeanTemperature > 250 && _globals.MeanTemperature < 370;
            double erode = erosion ? Math.Min(0.2, years / 5e7) : 0;
            for (int j = 1; j < Height - 1; j++)
                for (int i = 0; i < Width; i++)
                {
                    int k = j * Width + i, east = j * Width + (i + 1) % Width, south = k + Width;
                    for (int side = 0; side < 2; side++)
                    {
                        int other = side == 0 ? east : south;
                        if (_plate[k] == _plate[other] || activity <= 0) continue;
                        var p = CellDirection(k);
                        var q = CellDirection(other);
                        var v = Vector3.Cross(_plateSpin[_plate[k]] - _plateSpin[_plate[other]], p); // m/yr
                        var normal = Normalize(q - p);
                        double closing = Vector3.Dot(v, normal) * activity;
                        // Crustal shortening spread over the cell, limited by isostasy.
                        double uplift = Math.Max(-500, Math.Min(500, closing * years * 3000 / cell));
                        if (uplift > 0) uplift *= Math.Max(0, 1 - _elevation[k] / 9000.0);
                        else uplift *= Math.Max(0, 1 + _elevation[k] / 9000.0);
                        _elevation[k] += (float)uplift;
                    }
                    if (erode > 0 && _elevation[k] > _seaLevel)
                    {
                        float move = (float)((_elevation[k] - _elevation[south]) * erode * 0.25);
                        if (move > 0)
                        {
                            _elevation[k] -= move;
                            _elevation[south] += move * (float)(_rowArea[j] / _rowArea[j + 1]);
                        }
                    }
                }
            _terrainDirty = true;
        }
    }
}
