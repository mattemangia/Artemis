// Atmosphere cycles and magnetosphere shielding ported from SimPlanet (MIT): AtmosphereSimulator,
// MagnetosphereSimulator. Condensation and escape are new.
using System;

namespace Artemis.Planetary.Surface
{
    public sealed partial class PlanetSurface
    {
        private readonly double[] _histogram = new double[128];

        private double MagneticField()
        {
            var e = Environment;
            return e.MagneticFieldOverride >= 0
                ? Math.Min(e.MagneticFieldOverride, 1e6)
                : PlanetPhysics.DynamoField(Finite(e.CoreTemperature, 0, 1e5), Finite(Math.Abs(e.RotationPeriod), 0, 1e30), Radius);
        }

        // Temperature of the coldest 3 % of the area: where volatiles are trapped.
        private double ColdTrapTemperature()
        {
            Array.Clear(_histogram, 0, _histogram.Length);
            int floor = BitConverter.SingleToInt32Bits(2.7f);
            for (int j = 0; j < Height; j++)
                for (int k = j * Width, end = k + Width; k < end; k++)
                {
                    // Float bit patterns are a piecewise-linear logarithm: eight bins per octave.
                    int bin = (BitConverter.SingleToInt32Bits((float)SurfaceTemperature(k)) - floor) >> 20;
                    _histogram[bin < 0 ? 0 : bin >= _histogram.Length ? _histogram.Length - 1 : bin] += _rowArea[j];
                }
            double sum = 0;
            for (int b = 0; b < _histogram.Length; b++)
            {
                sum += _histogram[b];
                if (sum >= 0.03 * SurfaceArea) return BitConverter.Int32BitsToSingle(floor + (b << 20) + (1 << 19));
            }
            return 3000;
        }

        private void StepAtmosphere(double dt)
        {
            Condensation(dt);
            Escape(dt);
            _veil.Settle(dt, _globals.SurfacePressure, _gravity);
            LoseTransientVapour(dt);
            TrapFrost(dt);
        }

        // Gases whose partial pressure exceeds saturation at the cold trap freeze out, and return when it warms.
        private void Condensation(double dt)
        {
            bool any = false;
            for (int g = 0; g < 6; g++) any |= g != (int)PlanetGas.H2O && _gas[g] + _condensed[g] > 0;
            if (!any) return;
            double cold = ColdTrapTemperature();
            double blend = 1 - Math.Exp(-dt / 8.6e6);
            for (int g = 0; g < 6; g++)
            {
                if (g == (int)PlanetGas.H2O) continue;
                double total = _gas[g] + _condensed[g];
                if (total <= 0) continue;
                double saturation = PlanetPhysics.SaturationPressure((PlanetGas)g, cold) * SurfaceArea / _gravity;
                double target = Math.Min(total, saturation);
                _gas[g] += (target - _gas[g]) * blend;
                _condensed[g] = total - _gas[g];
            }
        }

        // Jeans escape plus stellar-wind stripping; a magnetic field shields against the wind.
        private void Escape(double dt)
        {
            double flux = 0;
            var stars = Environment.Stars;
            for (int s = 0; s < stars.Count; s++) flux += Finite(stars[s].Irradiance, 0, 1e12);
            double ratio = flux / 1361;
            double vesc = Finite(Environment.EscapeVelocity, 10, 3e8);
            double exosphere = Math.Min(2e4, _globals.MeanTemperature + 750 * Math.Pow(ratio, 0.7));
            double shield = 1.0 / (1.0 + 10 * MagneticField());
            double moles = 0;
            for (int g = 0; g < 6; g++) moles += _gas[g] / PlanetPhysics.MolarMass((PlanetGas)g);
            if (moles <= 0) return;

            double wind = 1.2e-13 * ratio * Math.PI * Radius * Radius * Math.Pow(10000 / vesc, 2) * shield;
            for (int g = 0; g < 6; g++)
            {
                if (_gas[g] <= 0) continue;
                var gas = (PlanetGas)g;
                double molar = PlanetPhysics.MolarMass(gas);
                double fraction = _gas[g] / molar / moles;
                double m = molar / 6.022e23;
                double lambda = m * vesc * vesc / (2 * 1.381e-23 * exosphere);
                double speed = Math.Sqrt(1.381e-23 * exosphere / (2 * Math.PI * m));
                double jeans = 1e14 * fraction * speed * (1 + lambda) * Math.Exp(-lambda) * m * SurfaceArea;
                // Water is split high up and only its hydrogen leaves quickly; it is rate limited.
                if (gas == PlanetGas.H2O) jeans *= 0.01;
                double rate = jeans + wind * fraction;
                // Weakly bound gas blows off hydrodynamically.
                if (lambda < 10) rate += _gas[g] * Math.Exp(-lambda) / 1e6;
                double lost = _gas[g] * (1 - Math.Exp(-rate * dt / _gas[g]));
                _gas[g] -= lost;
                _escaped[g] += lost;
            }
        }
    }
}
