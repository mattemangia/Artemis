// Surface effects of a very large explosion (air burst, ground burst or one high above): heat, fires, crater,
// dust and soot, sea waves. Every amount follows from the yield and is spread over whole cells, so a blast far
// smaller than a cell changes that cell very little.
using System;
using System.Numerics;

namespace Artemis.Planetary.Surface
{
    /// <summary>Where an explosion happens.</summary>
    public enum SurfaceBlastHeight { Ground, Air, High }

    /// <summary>
    /// Sizes of one explosion: energy, J; radius of ignition, m; diameter and depth of the crater, m (ground only);
    /// diameter of the cavity blown into a sea, m (0 = too little to raise a wave worth following).
    /// </summary>
    public readonly record struct SurfaceBlast(double Energy, SurfaceBlastHeight Height, double ThermalRadius,
        double CraterDiameter, double CraterDepth, double SeaCavity);

    public sealed partial class PlanetSurface
    {
        // Above this the heat goes round the globe with the ejecta, as that of an impact.
        private const double GlobalBlast = 1e21;

        /// <summary>Applies an explosion at a body-fixed direction.</summary>
        public void ApplyBlast(Vector3 direction, in SurfaceBlast blast)
        {
            var centre = Normalize(direction);
            double energy = Finite(blast.Energy, 0, 1e36);
            if (energy <= 0) return;
            double gravity = Finite(Environment.Gravity, 0.01, 1e6);
            double thermal = Finite(blast.ThermalRadius, 0, Math.PI * Radius);
            bool high = blast.Height == SurfaceBlastHeight.High, ground = blast.Height == SurfaceBlastHeight.Ground;
            bool air = _globals.SurfacePressure > 100;
            int at = CellIndex(centre);
            bool sea = _water[at] > 200;

            double crater = ground && !sea ? Finite(blast.CraterDiameter, 0, Math.PI * Radius) : 0;
            double depth = Math.Min(Finite(blast.CraterDepth, 0, 1e6), Radius * 0.05);
            if (crater > 0) Excavate(centre, crater / 2, depth, Math.Min(8.9e-12 * energy, SurfaceArea * 2e4), false);
            if (!high && sea && blast.SeaCavity > 0 && FineSeaWaves) StartSeaWaves(centre, blast.SeaCavity, gravity);

            // About a third of an air burst leaves it as light; less reaches the ground from one at its surface or far above.
            double heat = (high ? 0.02 : ground ? 0.2 : 0.35) * energy;
            // A surface keeps only so many fronts in a save.
            if (energy > GlobalBlast && !high && _fronts.Count < 256) _fronts.Add(NewFront(centre, Math.Max(crater / 2, thermal / 8), energy));
            else HeatDisc(centre, thermal, heat);
            if (air && !high) Burn(centre, thermal, !sea);

            // Dust lofted by a surface burst, about 3e7 kg of fine grains a megaton, never more than the veil of an
            // impact of the same energy. Soot of the fires is added by Burn.
            if (air && ground && !sea)
                AddDust(Math.Min(6e10 * energy / 4.184e15 / SurfaceArea, 3 * Math.Sqrt(energy / 4e23) * 5.1e14 / SurfaceArea));

            double planetMass = gravity * Radius * Radius / (PlanetPhysics.Gravitational * Environment.GravityMultiplier);
            double escape = Finite(Environment.EscapeVelocity, 10, 3e8);
            double loss = high ? 0 : Math.Min(0.6, 4 * energy / (0.5 * planetMass * escape * escape));
            if (loss > 1e-6)
                for (int g = 0; g < 6; g++)
                {
                    _escaped[g] += _gas[g] * loss;
                    _gas[g] *= 1 - loss;
                }
            if (crater > 0) MarkTerrainDirty();
            RefreshGlobals();
        }

        // Spreads heat over a disc, by area; a disc smaller than a cell warms that cell by its share only.
        private void HeatDisc(Vector3 centre, double radius, double joules)
        {
            double cos = Math.Cos(Math.Min(Math.PI, radius / Radius)), area = 0;
            for (int k = 0; k < _n; k++)
                if (Vector3.Dot(CellDirection(k), centre) >= cos) area += _rowArea[k / Width];
            var target = HeatTarget();
            int at = CellIndex(centre);
            // Smaller than the cells it falls between.
            if (area < Math.PI * radius * radius || area <= 0)
            {
                Deposit(at, joules / _rowArea[at / Width], false, target, 0);
                return;
            }
            for (int k = 0; k < _n; k++)
                if (Vector3.Dot(CellDirection(k), centre) >= cos) Deposit(k, joules / area, false, target, 0);
        }

        // Wildfires: the share of each cell inside the ignition radius catches. Their soot rises with them: about
        // 0.01 kg of black carbon per square metre of vegetation burnt, 8000 m²/kg of extinction.
        private void Burn(Vector3 centre, double radius, bool centreIsLand)
        {
            if (!(PartialPressure(PlanetGas.O2) > 1.4e4) || !(radius > 0)) return;
            double angle = Math.Min(Math.PI, radius / Radius);
            double disc = 2 * Math.PI * Radius * Radius * (1 - Math.Cos(angle));
            double cos = Math.Cos(angle), burnt = 0;
            int at = CellIndex(centre);
            bool small = disc < 4 * _rowArea[at / Width];
            if (small)
            {
                if (centreIsLand && _biomass[at] > 0.5f) SetAlight(at, disc / _rowArea[at / Width], ref burnt);
            }
            else
            {
                for (int k = 0; k < _n; k++)
                    if (Vector3.Dot(CellDirection(k), centre) >= cos && _biomass[k] > 0.5f && _water[k] < 1) SetAlight(k, 1, ref burnt);
            }
            AddDust(0.01 * 8000 * burnt / SurfaceArea);
        }

        private void SetAlight(int k, double share, ref double area)
        {
            float before = _fire[k];
            float now = (float)Math.Min(1, before + share);
            _fire[k] = now;
            area += (now - before) * _rowArea[k / Width];
        }
    }
}
