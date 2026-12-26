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

    // Real CANDU reactors gain 10 to 15 mk when the coolant boils away, the RBMK of 1986 some 4 to 5 beta.
    [Fact]
    public void VoidAddsReactivityToBothAndFarMoreToGraphite()
    {
        double Gain(ReactorPlant p)
        {
            double before = p.Reactivity();
            p.VoidFraction = 1;
            return p.Reactivity() - before;
        }
        double graphite = Gain(ReactorPlant.Graphite()), heavy = Gain(ReactorPlant.HeavyWater());
        Assert.InRange(heavy, 0.010, 0.015);
        Assert.InRange(graphite, 0.02, 0.035);
    }

    [Fact]
    public void ASmallMoveOfTheRodsFindsANewEquilibrium()
    {
        var up = ReactorPlant.Graphite();
        up.SetRods(0.50);
        up.Step(60);
        Assert.InRange(up.PowerFraction, 1.1, 1.5);
        double then = up.PowerFraction;
        up.Step(20);
        Assert.InRange(up.PowerFraction / then, 0.95, 1.05);
        Assert.Equal(0, up.ExplosionCount);
        foreach (var plant in new[] { ReactorPlant.Graphite(), ReactorPlant.HeavyWater() })
        {
            plant.SetRods(0.60);
            plant.Step(60);
            Assert.InRange(plant.PowerFraction, 0.4, 0.9);
        }
    }

    [Fact]
    public void ProtectionSavesBothFromALostPumpAndItsAbsenceNeither()
    {
        foreach (var plant in new[] { ReactorPlant.Graphite(), ReactorPlant.HeavyWater() })
        {
            var unprotected = plant.Clone();
            plant.Protection = true;
            unprotected.Protection = false;
            plant.SetPump(0);
            unprotected.SetPump(0);
            plant.Step(200);
            unprotected.Step(30);
            Assert.True(plant.Scrammed && plant.Tripped);
            Assert.False(plant.PressureRuptured);
            Assert.True(plant.CladdingDamage < 0.01, $"{plant.Moderator} {plant.CladdingDamage}");
            Assert.True(plant.FuelTemperatureK < 800);
            Assert.True(unprotected.Exploded);
        }
        Assert.False(ReactorPlant.Graphite().Protection);
        Assert.True(ReactorPlant.HeavyWater().Protection);
    }

    [Fact]
    public void TheSlowRodsOfGraphiteMustGoInAtOnce()
    {
        ReactorPlant ScramAfter(ReactorPlant p, double seconds)
        {
            p.Protection = false;
            p.SetPump(0);
            p.Step(seconds);
            p.Scram();
            p.Step(60);
            return p;
        }
        Assert.False(ScramAfter(ReactorPlant.Graphite(), 3).Exploded);
        Assert.True(ScramAfter(ReactorPlant.Graphite(), 5).Exploded);
        Assert.False(ScramAfter(ReactorPlant.HeavyWater(), 5).PressureRuptured);
    }

    [Fact]
    public void AfterTheExplosionNothingIsGeneratedAndTheFuelStaysInBounds()
    {
        var plant = ReactorPlant.Graphite();
        plant.SetPump(0);
        plant.Step(15);
        Assert.True(plant.Exploded);
        Assert.True(plant.PowerFraction < 0.001, $"power {plant.PowerFraction}");
        Assert.Equal(0, plant.ElectricPowerMW);
        plant.SetPump(1);
        plant.Step(300);
        Assert.True(plant.PowerFraction < 1e-6);
        Assert.InRange(plant.PeakFuelTemperatureK, 2000, 3000);
        Assert.InRange(plant.FuelTemperatureK, 293, 2600);
    }

    [Fact]
    public void ABrokenCoreIsNoReactorButDoesNotBlowUpByItself()
    {
        var plant = ReactorPlant.HeavyWater();
        plant.Destroy();
        plant.Step(20);
        Assert.True(plant.Wrecked);
        Assert.False(plant.ExplosionPending);
        Assert.True(plant.PowerFraction < 1e-6 && plant.ReleaseFraction > 0.1);
        Assert.Contains("destroyed", plant.Status.En);
        plant.Reset();
        Assert.False(plant.Wrecked || plant.Exploded);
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

    [Fact]
    public void FissionDiesWithTheBurstAndTheHydrogenComesAfterIt()
    {
        foreach (var plant in new[] { ReactorPlant.Graphite(), ReactorPlant.HeavyWater() })
        {
            plant.Protection = false;
            plant.SetPump(0);
            while (!plant.PressureRuptured && plant.TimeSeconds < 30) plant.Step(0.01);
            Assert.True(plant.PressureRuptured);
            Assert.False(plant.Exploded);
            double burst = plant.TimeSeconds;
            while (!plant.Exploded && plant.TimeSeconds < 60) plant.Step(0.01);
            Assert.InRange(plant.TimeSeconds - burst, 1, 6);
            plant.Step(1.5);
            Assert.True(plant.PowerFraction < 0.05, $"{plant.Moderator} {plant.PowerFraction}");
            Assert.Equal(2, plant.ExplosionCount);
        }
    }
}
