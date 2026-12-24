// Impact effects and editor actions. Crater scaling follows Collins, Melosh & Marcus (2005),
// "Earth Impact Effects Program"; the impact dust veil follows SimPlanet (MIT) volcanic aerosols.
using System;
using System.Numerics;

namespace Artemis.Planetary.Surface
{
    public sealed partial class PlanetSurface
    {
        /// <summary>
        /// Applies an impact: crater and ejecta deformation, melt, thermal pulse, dust, fires, air loss and tsunami.
        /// </summary>
        /// <param name="direction">Impact point, body-fixed.</param>
        /// <param name="energyJoules">Kinetic energy, J.</param>
        /// <param name="impactorRadius">Impactor radius, m.</param>
        /// <param name="impactorDensity">Impactor density, kg/m³.</param>
        /// <param name="angle">Angle from the horizontal, rad.</param>
        /// <param name="gradual">Let the heat travel outwards with the ejecta during the next steps instead of
        /// reaching the whole globe at once.</param>
        public SurfaceCrater ApplyImpact(Vector3 direction, double energyJoules, double impactorRadius,
            double impactorDensity, double angle = Math.PI / 4, bool gradual = false)
        {
            var centre = Normalize(direction);
            double energy = Finite(energyJoules, 0, 1e36);
            double radius = Finite(impactorRadius, 0, Radius);
            double density = Finite(impactorDensity, 1, 1e5);
            if (energy <= 0 || radius <= 0) return default;
            double gravity = Finite(Environment.Gravity, 0.01, 1e6);
            double sin = Math.Max(0.1, Math.Sin(Finite(angle, 0, Math.PI / 2)));
            double mass = 4.0 / 3 * Math.PI * radius * radius * radius * density;
            double speed = Math.Min(3e8, Math.Sqrt(2 * energy / mass));
            _impactorMass += mass;

            int at = CellIndex(centre);
            bool ocean = _water[at] + _ice[at] > 50;

            // Transient and final crater diameters.
            double transient = 1.161 * Math.Pow(density / 2700, 1.0 / 3) * Math.Pow(2 * radius, 0.78) *
                               Math.Pow(speed, 0.44) * Math.Pow(gravity, -0.22) * Math.Pow(sin, 1.0 / 3);
            double simpleLimit = 3200 * 9.81 / gravity;
            double diameter = 1.25 * transient <= simpleLimit
                ? 1.25 * transient
                : 1.17 * Math.Pow(transient, 1.13) / Math.Pow(simpleLimit, 0.13);
            diameter = Math.Min(diameter, Math.PI * Radius);
            double depth = diameter <= simpleLimit ? diameter / 5 : 294 * Math.Pow(diameter / 1000, 0.301) * 9.81 / Math.Max(gravity, 1);
            depth = Math.Min(depth, Math.Min(diameter / 5, Radius * 0.05));
            double melt = Math.Min(8.9e-12 * energy / sin, SurfaceArea * 2e4);

            var crater = new SurfaceCrater
            {
                Direction = centre, Diameter = diameter, Depth = depth, MeltVolume = melt,
                Energy = energy, Time = Time, InOcean = ocean
            };
            _craters.Add(crater);

            bool deep = _water[at] > 200;
            bool fine = FineSeaWaves && _water[at] > 50 && StartSeaWaves(centre, WaterCavityDiameter(radius, density, speed, gravity, sin), gravity);
            var bed = fine ? (float[])_elevation.Clone() : null;
            Excavate(centre, diameter / 2, depth, melt, !deep && !fine);
            if (fine) FineCavity(bed!, energy);
            else if (deep) OceanCavity(centre, energy, radius, density, speed, sin, gravity);
            // A save holds only so many fronts: past that the heat arrives at once.
            if (gradual && _fronts.Count < 256) _fronts.Add(NewFront(centre, diameter / 2, energy));
            else ThermalPulse(centre, diameter / 2, energy);

            // Dust and soot veil: about 3 optical depths for a Chicxulub-sized (4e23 J) event.
            if (_globals.SurfacePressure > 100)
                _dust = Math.Min(30, _dust + 3 * Math.Sqrt(energy / 4e23) * 5.1e14 / SurfaceArea);

            // Air blown off by giant impacts.
            double planetMass = gravity * Radius * Radius / (PlanetPhysics.Gravitational * Environment.GravityMultiplier);
            double escape = Finite(Environment.EscapeVelocity, 10, 3e8);
            double loss = Math.Min(0.6, 4 * energy / (0.5 * planetMass * escape * escape));
            if (loss > 1e-6)
                for (int g = 0; g < 6; g++)
                {
                    _escaped[g] += _gas[g] * loss;
                    _gas[g] *= 1 - loss;
                }

            if (ocean) StartWaves(1.7e5);
            MarkTerrainDirty();
            RefreshGlobals();
            return crater;
        }

        // Bowl plus ejecta blanket (thickness ~ r^-3); ejected rock volume matches the excavated one.
        private void Excavate(Vector3 centre, double craterRadius, double depth, double meltVolume, bool throwWater)
        {
            double angular = craterRadius / Radius;
            double dLat = Math.PI / Height;
            // Small craters are widened to one cell while keeping their volume.
            double drawn = Math.Max(angular, dLat * 0.75);
            double drawnDepth = depth * (angular / drawn) * (angular / drawn);
            double outer = Math.Min(Math.PI, drawn * 3);
            double cosOuter = Math.Cos(Math.Min(Math.PI, outer + dLat));

            double removed = 0, ejecta = 0, meltWeight = 0;
            for (int pass = 0; pass < 2; pass++)
            {
                double scale = pass == 1 && ejecta > 0 ? removed / ejecta : 0;
                for (int k = 0; k < _n; k++)
                {
                    var d = CellDirection(k);
                    if (Vector3.Dot(d, centre) < cosOuter) continue;
                    int j = k / Width;
                    // 3x3 sub-samples so the footprint is area accurate.
                    double bowl = 0, blanket = 0;
                    for (int sy = -1; sy <= 1; sy++)
                        for (int sx = -1; sx <= 1; sx++)
                        {
                            double lat = Math.PI / 2 - (j + 0.5 + sy / 3.0) * dLat;
                            double lon = -Math.PI + (k - j * Width + 0.5 + sx / 3.0) * 2 * Math.PI / Width;
                            double c = Vector3.Dot(DirectionFromLatLon(lat, lon), centre);
                            double x = Math.Acos(Math.Max(-1, Math.Min(1, c))) / drawn;
                            if (x < 1) bowl += (1 - x * x) / 9;
                            else if (x < 3) blanket += Math.Pow(x, -3) / 9;
                        }
                    if (pass == 0)
                    {
                        removed += bowl * drawnDepth * _rowArea[j];
                        ejecta += blanket * _rowArea[j];
                        meltWeight += bowl * _rowArea[j];
                        continue;
                    }
                    double change = -bowl * drawnDepth + blanket * scale;
                    _elevation[k] += (float)change;
                    if (bowl > 0)
                    {
                        _fire[k] = 0;
                        if (meltWeight > 0)
                            Melt(k, Math.Min(2e4, meltVolume * bowl / meltWeight));
                    }
                }
            }
            int centreCell = CellIndex(centre);
            if (meltWeight <= 0)
            {
                _elevation[centreCell] -= (float)(depth * Math.Min(1, Math.PI * craterRadius * craterRadius / _rowArea[centreCell / Width]));
                Melt(centreCell, meltVolume / _rowArea[centreCell / Width]);
            }
            if (throwWater) ThrowWater(centre, drawn, angular);
        }

        // Rock melts to lava; under a thick crust of ice (Europa, Pluto) it is the ice that turns into a pool of water.
        private void Melt(int k, double depth)
        {
            if (_ice[k] < 100)
            {
                _lava[k] += depth;
                return;
            }
            double melted = Math.Min(_ice[k], depth);
            _ice[k] -= melted;
            _water[k] += melted;
        }

        // Moves water out of the cavity into a surrounding ring, conserving volume.
        private void ThrowWater(Vector3 centre, double drawn, double angular)
        {
            double share = Math.Min(1, (angular / drawn) * (angular / drawn) * 2);
            double cosIn = Math.Cos(drawn), cosOut = Math.Cos(Math.Min(Math.PI, drawn * 2));
            double volume = 0, ringArea = 0;
            for (int k = 0; k < _n; k++)
            {
                double c = Vector3.Dot(CellDirection(k), centre);
                double a = _rowArea[k / Width];
                if (c >= cosIn)
                {
                    double moved = _water[k] * share;
                    _water[k] -= moved;
                    volume += moved * a;
                }
                else if (c >= cosOut && _water[k] > 1) ringArea += a;
            }
            if (volume <= 0) return;
            if (ringArea <= 0)
            {
                _water[CellIndex(centre)] += volume / _rowArea[CellIndex(centre) / Width];
                return;
            }
            double rise = volume / ringArea;
            for (int k = 0; k < _n; k++)
            {
                double c = Vector3.Dot(CellDirection(k), centre);
                if (c < cosIn && c >= cosOut && _water[k] > 1) _water[k] += rise;
            }
        }

        // A fifth of the energy returns as heat: part around the crater, part world-wide with re-entering ejecta.
        private void ThermalPulse(Vector3 centre, double craterRadius, double energy)
        {
            double near = Math.Max(craterRadius / Radius * 4, Math.PI / Height * 1.5);
            double cosNear = Math.Cos(Math.Min(Math.PI, near));
            double nearArea = 0;
            for (int k = 0; k < _n; k++)
                if (Vector3.Dot(CellDirection(k), centre) >= cosNear) nearArea += _rowArea[k / Width];
            double local = nearArea > 0 ? 0.1 * energy / nearArea : 0;
            double global = 0.1 * energy / SurfaceArea;
            var target = HeatTarget();

            for (int k = 0; k < _n; k++)
            {
                bool isNear = Vector3.Dot(CellDirection(k), centre) >= cosNear;
                double heat = global + (isNear ? local : 0); // J/m²
                Deposit(k, heat, heat > 5e7, target, 0);
            }
        }

        private (double Air, double Boiling, bool Burns) HeatTarget()
        {
            double air = 1000 * _globals.SurfacePressure / Math.Max(0.01, Environment.Gravity) * 0.1;
            // Clausius-Clapeyron, inverted for the pressure before the impact.
            double boiling = 1 / (1 / 373.15 - 461.5 / 2.35e6 * Math.Log(Math.Max(611, _globals.SurfacePressure) / 101325));
            boiling = Math.Max(273.15, Math.Min(PlanetPhysics.WaterCritical, boiling > 0 ? boiling : PlanetPhysics.WaterCritical));
            return (air, boiling, PartialPressure(PlanetGas.O2) > 1.4e4);
        }

        // Puts heat (J/m²) into one cell: melts ice, boils water, sets fire to plants and melts rock.
        private void Deposit(int k, double heat, bool ignites, (double Air, double Boiling, bool Burns) target, double steamVeil)
        {
            double air = target.Air, boiling = target.Boiling;
            ignites &= target.Burns;
            double water = _water[k];
            // Heated skin: about 0.3 m of rock or 2 m of water, plus the lower air.
            double cap = 1e6 + air + Math.Min(water, 2) * 4.19e6;
            if (ignites && _biomass[k] > 0.5f && water < 1) _fire[k] = 1;
            if (_ice[k] > 0)
            {
                double melted = Math.Min(_ice[k], heat * 0.5 / (PlanetPhysics.LatentFusion * PlanetPhysics.WaterDensity));
                _ice[k] -= melted;
                _water[k] += melted;
                heat -= melted * PlanetPhysics.LatentFusion * PlanetPhysics.WaterDensity;
            }
            // Water warms to its boiling point and then turns to steam; only what is left heats the bare floor.
            if (_water[k] > 0.01 && _theta[k] + heat / cap > boiling)
            {
                double mixed = air + Math.Min(_water[k], 50) * 4.19e6;
                double warming = Math.Max(0, boiling - _theta[k]) * mixed;
                if (heat <= warming)
                {
                    _theta[k] += (float)(heat / mixed);
                    return;
                }
                heat -= warming;
                double steam = Math.Min(_water[k], heat / (PlanetPhysics.LatentVaporisation * PlanetPhysics.WaterDensity));
                _water[k] -= steam;
                if (steamVeil > 0)
                {
                    _steam[k] = (float)Math.Min(1, _steam[k] + steam * steamVeil);
                    _steaming = true;
                }
                _gas[(int)PlanetGas.H2O] += steam * PlanetPhysics.WaterDensity * _rowArea[k / Width];
                heat = Math.Max(0, heat - steam * PlanetPhysics.LatentVaporisation * PlanetPhysics.WaterDensity);
                _theta[k] = (float)Math.Max(_theta[k], boiling);
                if (_water[k] > 0.01) return;
                cap = 1e6 + air;
            }
            double t = _theta[k] + heat / cap;
            if (t > PlanetPhysics.RockMeltingPoint)
            {
                double excess = (t - PlanetPhysics.RockMeltingPoint) * cap;
                double latent = PlanetPhysics.LatentRock * PlanetPhysics.RockDensity +
                                PlanetPhysics.RockDensity * 1200 * (PlanetPhysics.RockMeltingPoint - 300);
                double melt = Math.Max(0, Math.Min(5e4 - _lava[k], excess / latent));
                _lava[k] += melt;
                t = Math.Min(6000, PlanetPhysics.RockMeltingPoint + (excess - melt * latent) / cap);
            }
            _theta[k] = (float)Math.Max(_theta[k], t);
        }

        // ---------------------------------------------------------------- spreading impact heat

        // Ejecta and rock vapour carry the heat around the globe on ballistic paths: an hour to the far side of the Earth.
        private sealed class HeatFront
        {
            public Vector3 Centre;
            public double Near, Local, Global, Reach, Falloff, Speed, Age;

            public HeatFront Clone() => (HeatFront)MemberwiseClone();
            public double Heat(double angle) => Global * Math.Pow(Reach / (Reach + angle), Falloff) + (angle <= Near ? Local : 0);
            public double Arrival(double angle) => Math.Max(0, angle - Near) / Speed;

            /// <summary>Share of its heat a place has received at an age.</summary>
            public double Received(double angle, double age)
            {
                double arrival = Arrival(angle);
                return PlanetPhysics.Smooth((age - arrival) / (600 + 0.35 * arrival));
            }
            public double End => Arrival(Math.PI) * 1.35 + 600;
        }

        private readonly List<HeatFront> _fronts = new();

        /// <summary>True while the heat of a gradual impact is still spreading.</summary>
        public bool ImpactHeatSpreading => _fronts.Count > 0;

        private HeatFront NewFront(Vector3 centre, double craterRadius, double energy)
        {
            bool airless = _globals.SurfacePressure < 100;
            double near = Math.Min(Math.PI, Math.Max(craterRadius / Radius * 1.5, Math.PI / Height * 1.5));
            var front = new HeatFront
            {
                Centre = centre, Near = near,
                // Without air to carry it, little heat leaves the ejecta blanket.
                Reach = airless ? near : Math.Max(near, 0.35), Falloff = airless ? 4 : 1.5, Global = 1,
                Speed = Math.Max(300, 0.5 * Finite(Environment.EscapeVelocity, 10, 3e8)) / Radius,
            };
            double shape = 0, nearArea = 0;
            for (int k = 0; k < _n; k++)
            {
                double angle = Angle(k, centre), area = _rowArea[k / Width];
                shape += front.Heat(angle) * area;
                if (angle <= near) nearArea += area;
            }
            front.Global = (airless ? 0.001 : 0.1) * energy / Math.Max(shape, 1);
            front.Local = nearArea > 0 ? 0.1 * energy / nearArea : 0;
            return front;
        }

        private double Angle(int k, Vector3 centre) => Math.Acos(Math.Max(-1, Math.Min(1, Vector3.Dot(CellDirection(k), centre))));

        private void SpreadImpactHeat(double dt)
        {
            if (_steaming)
            {
                float keep = (float)Math.Exp(-dt / 86400);
                bool any = false;
                for (int k = 0; k < _n; k++) any |= (_steam[k] *= keep) > 0.01f;
                if (!any) Array.Clear(_steam, 0, _n);
                _steaming = any;
            }
            if (_fronts.Count == 0) return;
            var target = HeatTarget();
            foreach (var front in _fronts)
            {
                double before = front.Age, after = front.Age += dt;
                for (int k = 0; k < _n; k++)
                {
                    double angle = Angle(k, front.Centre);
                    double from = front.Received(angle, before), to = front.Received(angle, after);
                    if (to <= from) continue;
                    double heat = front.Heat(angle);
                    Deposit(k, heat * (to - from), heat > 5e7 && to > 0.3 && from <= 0.3, target, 2);
                }
            }
            _fronts.RemoveAll(f => f.Age > f.End);
        }

        // ---------------------------------------------------------------- editor brushes

        private bool Brush(int k, Vector3 centre, double radius, out double weight)
        {
            double c = Vector3.Dot(CellDirection(k), centre);
            double angle = Math.Acos(Math.Max(-1, Math.Min(1, c)));
            weight = radius >= Math.PI ? 1 : 1 - PlanetPhysics.Smooth((angle / radius - 0.6) / 0.4);
            if (angle <= radius) return true;
            weight = 0;
            return false;
        }

        private double BrushRadius(double radius) => Math.Max(Finite(radius, 0, Math.PI), Math.PI / Height);

        /// <summary>Raises (or lowers) terrain in a round brush of angular radius <paramref name="radius"/> (rad).</summary>
        public void RaiseTerrain(Vector3 direction, double radius, double metres)
        {
            var c = Normalize(direction);
            radius = BrushRadius(radius);
            metres = Finite(metres, -1e5, 1e5);
            for (int k = 0; k < _n; k++)
                if (Brush(k, c, radius, out double w)) _elevation[k] += (float)(metres * w);
            MarkTerrainDirty();
            RefreshGlobals();
        }

        /// <summary>Adds <paramref name="delta"/> kelvin in a brush.</summary>
        public void PaintTemperature(Vector3 direction, double radius, double delta)
        {
            var c = Normalize(direction);
            radius = BrushRadius(radius);
            delta = Finite(delta, -1e5, 1e5);
            for (int k = 0; k < _n; k++)
                if (Brush(k, c, radius, out double w)) _theta[k] = (float)Math.Max(2.7, Math.Min(1e5, _theta[k] + delta * w));
            RefreshGlobals();
        }

        /// <summary>Sets the temperature of the whole planet, K.</summary>
        public void SetTemperature(double kelvin)
        {
            _theta.AsSpan().Fill((float)Finite(kelvin, 2.7, 1e5));
            RefreshGlobals();
        }

        /// <summary>Pours (or removes) a mass of water, kg, over a brush; a local pour starts waves.</summary>
        public void AddWater(Vector3 direction, double radius, double kilograms)
        {
            var c = Normalize(direction);
            radius = BrushRadius(radius);
            kilograms = Finite(kilograms, -1e25, 1e25);
            double area = 0;
            for (int k = 0; k < _n; k++)
                if (Brush(k, c, radius, out double w)) area += w * _rowArea[k / Width];
            if (!(area > 0)) return;
            double depth = kilograms / PlanetPhysics.WaterDensity / area;
            for (int k = 0; k < _n; k++)
            {
                if (!Brush(k, c, radius, out double w)) continue;
                double before = _water[k];
                _water[k] = Math.Max(0, before + depth * w);
                _waterAdded += (_water[k] - before) * _rowArea[k / Width] * PlanetPhysics.WaterDensity;
            }
            if (radius < 1) StartWaves(1.7e5);
            RefreshGlobals();
        }

        /// <summary>Adds water evenly to the basins.</summary>
        public void AddWater(double kilograms)
        {
            kilograms = Finite(kilograms, -1e25, 1e25);
            double added;
            if (kilograms >= 0)
            {
                double depth = kilograms / PlanetPhysics.WaterDensity / SurfaceArea;
                for (int k = 0; k < _n; k++) _water[k] += depth;
                added = kilograms;
                _seaLevel = SeaLevel(4);
                Level(1);
            }
            else
            {
                double total = Ledger().LiquidWater;
                double fraction = total > 0 ? Math.Min(1, -kilograms / total) : 0;
                for (int k = 0; k < _n; k++) _water[k] *= 1 - fraction;
                added = -total * fraction;
            }
            _waterAdded += added;
            RefreshGlobals();
        }

        /// <summary>Adds (or removes) ice thickness in a brush, m.</summary>
        public void AddIce(Vector3 direction, double radius, double metres)
        {
            var c = Normalize(direction);
            radius = BrushRadius(radius);
            metres = Finite(metres, -1e5, 1e5);
            for (int k = 0; k < _n; k++)
            {
                if (!Brush(k, c, radius, out double w)) continue;
                double before = _ice[k];
                _ice[k] = Math.Max(0, before + metres * w);
                _waterAdded += (_ice[k] - before) * _rowArea[k / Width] * PlanetPhysics.WaterDensity;
            }
            RefreshGlobals();
        }

        /// <summary>Spills magma of a given depth, m, in a brush.</summary>
        public void AddLava(Vector3 direction, double radius, double metres)
        {
            var c = Normalize(direction);
            radius = BrushRadius(radius);
            metres = Finite(metres, 0, 1e5);
            for (int k = 0; k < _n; k++)
            {
                if (!Brush(k, c, radius, out double w) || w <= 0) continue;
                _lava[k] += metres * w;
                _theta[k] = (float)Math.Max(_theta[k], PlanetPhysics.RockMeltingPoint + LapseOffset(k));
            }
            RefreshGlobals();
        }

        /// <summary>Plants (or removes) vegetation, kg/m².</summary>
        public void AddBiomass(Vector3 direction, double radius, double density)
        {
            var c = Normalize(direction);
            radius = BrushRadius(radius);
            density = Finite(density, -100, 100);
            double added = 0;
            for (int k = 0; k < _n; k++)
            {
                if (!Brush(k, c, radius, out double w)) continue;
                float before = _biomass[k];
                _biomass[k] = (float)Math.Max(0, before + density * w);
                added += (_biomass[k] - before) * _rowArea[k / Width];
            }
            _gasAdded += added; // seeded matter is external mass
            RefreshGlobals();
        }

        /// <summary>Starts wildfires where there is vegetation inside the brush.</summary>
        public void Ignite(Vector3 direction, double radius)
        {
            var c = Normalize(direction);
            radius = BrushRadius(radius);
            for (int k = 0; k < _n; k++)
                if (Brush(k, c, radius, out _) && _biomass[k] > 0) _fire[k] = 1;
        }

        /// <summary>Adds stratospheric dust or soot, as optical depth.</summary>
        public void AddDust(double opticalDepth)
        {
            _dust = Finite(_dust + opticalDepth, 0, 30);
            _globals.DustOpticalDepth = _dust;
        }

        /// <summary>Loads Earth-like air, the present sea level (datum) and Earth forcing for one sun at 1 AU.</summary>
        public void SetEarthLike(double obliquity = 0.4091, double orbitalPhase = 0)
        {
            var e = Environment;
            e.Obliquity = obliquity;
            e.Stars.Clear();
            e.Stars.Add(StarLight.FromSeason(obliquity, orbitalPhase, 1361));
            double area = SurfaceArea / 5.101e14;
            _gas[(int)PlanetGas.N2] = 3.9e18 * area;
            _gas[(int)PlanetGas.O2] = 1.19e18 * area;
            _gas[(int)PlanetGas.CO2] = 3.2e15 * area;
            _gas[(int)PlanetGas.CH4] = 5e12 * area;
            _gas[(int)PlanetGas.H2O] = 1.27e16 * area;
            SetSeaLevel(0);
            _waterAdded = 0;
            _gasAdded = 0;
            for (int j = 0; j < Height; j++)
                for (int k = j * Width, end = k + Width; k < end; k++)
                    _theta[k] = (float)(302 - 45 * _sinLat[j] * _sinLat[j]);
            RefreshGlobals();
        }
    }
}
