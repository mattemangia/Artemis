using Artemis.Nuclear;

namespace Artemis.Tests;

public class ReactorTests
{
    [Fact]
    public void BothDesignsHoldRatedPowerWhenNothingIsTouched()
    {
        foreach (var plant in new[] { ReactorPlant.Graphite(), ReactorPlant.HeavyWater() })
        {
            double fuel = plant.FuelTemperatureK, coolant = plant.CoolantTemperatureK, pressure = plant.PressureMPa;
            plant.Step(60);
            Assert.InRange(plant.PowerFraction, 0.999, 1.001);
            Assert.InRange(plant.FuelTemperatureK, fuel - 0.1, fuel + 0.1);
            Assert.InRange(plant.CoolantTemperatureK, coolant - 0.1, coolant + 0.1);
            Assert.InRange(plant.PressureMPa, pressure - 0.1, pressure + 0.1);
            Assert.False(plant.Meltdown);
            Assert.Equal(0, plant.ExplosionCount);
        }
    }

    [Fact]
    public void GraphiteVoidCoefficientIsPositiveAndHeavyWatersIsNegative()
    {
        var graphite = ReactorPlant.Graphite();
        var heavy = ReactorPlant.HeavyWater();
        double beforeG = graphite.Reactivity(), beforeH = heavy.Reactivity();
        graphite.VoidFraction = 0.8;
        heavy.VoidFraction = 0.8;
        Assert.True(graphite.Reactivity() > beforeG);
        Assert.True(heavy.Reactivity() < beforeH);
    }

    [Fact]
    public void GraphiteAtPowerLosesItsPumpAndRunsAwayPastRuptureAndMeltdown()
    {
        var plant = ReactorPlant.Graphite();
        plant.SetPump(0);
        plant.Step(25);
        Assert.True(plant.PressureRuptured, "the pressure boundary should have failed");
        Assert.True(plant.SteamExplosionCount > 0);
        Assert.True(plant.Exploded, "hydrogen should have exploded");
        Assert.True(plant.Meltdown);
        Assert.True(plant.MeltFraction >= 0.25);
        Assert.True(plant.ReleaseFraction > 0.3);
        Assert.True(plant.ReleasedActivityBq > 1e17);
    }

    [Fact]
    public void HeavyWaterWithTheSameFaultSlowsDownAndNeedsTheRodsOutToMelt()
    {
        var safe = ReactorPlant.HeavyWater();
        safe.SetPump(0);
        safe.Step(25);
        Assert.False(safe.Meltdown);
        Assert.False(safe.Exploded);
        Assert.True(safe.PowerFraction < 0.25, $"power fell only to {safe.PowerFraction:0.00}");
        Assert.True(safe.FuelTemperatureK < 1000);

        var hurt = ReactorPlant.HeavyWater();
        hurt.SetPump(0);
        hurt.SetRods(0);
        hurt.Step(30);
        Assert.True(hurt.Meltdown);
        Assert.True(hurt.Exploded);
        Assert.True(hurt.PeakFuelTemperatureK > 1500);
    }

    [Fact]
    public void ScramInsertsTheRodsAndStopsFission()
    {
        var plant = ReactorPlant.Graphite();
        plant.Scram();
        plant.SetRods(0); // refused: an emergency shutdown cannot be withdrawn by the slider
        plant.Step(15);
        Assert.True(plant.Scrammed);
        Assert.Equal(1, plant.RodInsertion, 3);
        Assert.True(plant.PowerFraction < 0.3, $"power is still {plant.PowerFraction:0.00}");
        Assert.False(plant.Exploded);
        Assert.Contains("emergency", plant.Status.En);
    }

    [Fact]
    public void XenonBuildsAfterShutdownAndAddsNegativeReactivity()
    {
        var plant = ReactorPlant.Graphite();
        plant.Scram();
        plant.Step(30);
        Assert.True(plant.Xenon > plant.Iodine, "the xenon peak should follow iodine decay");
        Assert.True(plant.Xenon > 1, "the xenon inventory should have grown past its full-power value");
        var withoutXenon = plant.Clone();
        withoutXenon.Xenon = 1;
        Assert.True(plant.Reactivity() < withoutXenon.Reactivity());
    }

    [Fact]
    public void ResetRestoresTheExactStartingState()
    {
        var plant = ReactorPlant.Graphite();
        plant.SetPump(0.2);
        plant.SetRods(0.2);
        plant.Step(12);
        Assert.True(plant.PowerFraction != 1 || plant.FuelTemperatureK != plant.NominalFuelTemperatureK);
        plant.Reset();
        Assert.Equal(1, plant.PowerFraction);
        Assert.Equal(plant.NominalFuelTemperatureK, plant.FuelTemperatureK);
        Assert.Equal(plant.NominalCoolantTemperatureK, plant.CoolantTemperatureK);
        Assert.Equal(plant.InitialRodInsertion, plant.RodInsertion);
        Assert.Equal(1, plant.CoolantFlow);
        Assert.False(plant.Scrammed);
        Assert.Equal(0, plant.ExplosionCount);
    }

    [Fact]
    public void CloneIsIndependent()
    {
        var heat = ReactorPlant.HeavyWater();
        var copy = heat.Clone();
        heat.SetPump(0);
        heat.Step(8);
        Assert.Equal(1, copy.CoolantFlow);
        Assert.Equal(copy.NominalFuelTemperatureK, copy.FuelTemperatureK);
        Assert.NotEqual(heat.PowerFraction, copy.PowerFraction);
    }
}
