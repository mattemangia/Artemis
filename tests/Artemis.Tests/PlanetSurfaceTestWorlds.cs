using System.IO.Compression;
using System.Numerics;
using Artemis.Planetary.Surface;

namespace Artemis.Tests;

/// <summary>Reference bodies for the surface tests. Real DEMs are used when PLANET_ASSETS or a sibling TheSandbox checkout
/// provides them, otherwise seeded terrain.</summary>
internal static class PlanetSurfaceTestWorlds
{
    public const double Day = 86400, Year = 3.156e7;

    private static string? Assets()
    {
        var env = Environment.GetEnvironmentVariable("PLANET_ASSETS");
        if (!string.IsNullOrEmpty(env) && Directory.Exists(env)) return env;
        for (var d = new DirectoryInfo(AppContext.BaseDirectory); d != null; d = d.Parent)
        {
            var p = Path.Combine(d.FullName, "TheSandbox", "assets", "planets");
            if (Directory.Exists(p)) return p;
        }
        return null;
    }

    public static void LoadTerrain(PlanetSurface s, string name, double min, double max, int seed)
    {
        var dir = Assets();
        var file = dir == null ? null : Path.Combine(dir, name + "_height.r16.gz");
        if (file == null || !File.Exists(file))
        {
            s.GenerateTerrain(seed, (max - min) * 0.5, name == "earth" ? 0.29 : 0.6);
            return;
        }
        using var gz = new GZipStream(File.OpenRead(file), CompressionMode.Decompress);
        var bytes = new byte[2048 * 1024 * 2];
        gz.ReadExactly(bytes);
        var samples = new ushort[2048 * 1024];
        Buffer.BlockCopy(bytes, 0, samples, 0, bytes.Length);
        s.SetHeightMap(samples, 2048, 1024, min, max);
    }

    public static PlanetSurface Earth(double au = 1, int width = 128, int height = 64)
    {
        var s = new PlanetSurface(6.371e6, null, width, height);
        LoadTerrain(s, "earth", -9853.3, 6643.3, 3);
        s.SetEarthLike();
        SetDistance(s, au);
        return s;
    }

    public static void SetDistance(PlanetSurface s, double au, double obliquity = 0.4091, double phase = 0)
    {
        s.Environment.Stars.Clear();
        s.Environment.Stars.Add(StarLight.FromSeason(obliquity, phase, 1361 / (au * au)));
    }

    public static PlanetSurface Moon(int width = 128, int height = 64)
    {
        var env = new PlanetEnvironment
        {
            Gravity = 1.62, RotationPeriod = 29.53 * Day, CoreHeatFlux = 0.015, EscapeVelocity = 2380,
            CoreTemperature = 1600, RockAlbedo = 0.11
        };
        var s = new PlanetSurface(1.7374e6, env, width, height);
        LoadTerrain(s, "moon", -8813.4, 10639.8, 5);
        env.Stars.Add(new StarLight(Vector3.UnitX, 1361));
        s.SetTemperature(250);
        return s;
    }

    public static PlanetSurface Mars(int width = 128, int height = 64)
    {
        var env = new PlanetEnvironment
        {
            Gravity = 3.72, RotationPeriod = 88642, CoreHeatFlux = 0.02, EscapeVelocity = 5027,
            CoreTemperature = 2000, RockAlbedo = 0.25
        };
        var s = new PlanetSurface(3.3895e6, env, width, height);
        LoadTerrain(s, "mars", -8246.9, 21149.1, 7);
        env.Stars.Add(StarLight.FromSeason(0.44, 0, 1361 / (1.524 * 1.524)));
        s.SetGas(PlanetGas.CO2, 2.4e16);
        s.SetGas(PlanetGas.N2, 7e14);
        s.SetTemperature(215);
        return s;
    }

    public static void Run(PlanetSurface s, double dt, int steps)
    {
        for (int i = 0; i < steps; i++) s.Step(dt);
    }

    public static bool AllFinite(PlanetSurface s)
    {
        for (int k = 0; k < s.Width * s.Height; k++)
            if (!float.IsFinite(s.Temperature[k]) || !float.IsFinite(s.Elevation[k]) || !double.IsFinite(s.Water[k]) ||
                !double.IsFinite(s.Ice[k]) || !double.IsFinite(s.Lava[k]) || !float.IsFinite(s.Biomass[k]) || s.Water[k] < 0 || s.Ice[k] < 0)
                return false;
        var g = s.Globals;
        return double.IsFinite(g.MeanTemperature) && double.IsFinite(g.SurfacePressure) && double.IsFinite(g.OpticalDepth)
               && double.IsFinite(g.WaterLevel) && double.IsFinite(s.Ledger().TotalWater) && double.IsFinite(s.Ledger().Atmosphere);
    }
}
