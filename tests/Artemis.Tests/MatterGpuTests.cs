using Artemis.Matter;
using Xunit.Abstractions;
using Quaternion = System.Numerics.Quaternion;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Tests;

/// <summary>The substeps of the bonded solver on an OpenCL device against those on the processor.</summary>
public class MatterGpuTests(ITestOutputHelper output)
{
    private static MatterWorld World(bool gpu, float h = 0.05f, float c = 200, bool gravity = true, bool ground = true, float air = 0)
    {
        var w = new MatterWorld(new MatterWorldSettings
        {
            Dimensions = 3, Spacing = h, SoundSpeedLimit = c, Capacity = 30000, AirDensity = air, Threads = 2,
            Gravity = gravity ? new Vector3(0, -9.81f, 0) : Vector3.Zero,
            BoundsMin = new Vector3(-50, ground ? 0 : -50, -50), BoundsMax = new Vector3(50, 50, 50),
            SolidBounds = ground ? MatterBounds.MinY : MatterBounds.None,
        });
        if (gpu)
        {
            w.UseGpu = true;
            w.GpuAcceptsCpuDevice = true;
            w.GpuMinParticles = 0;
        }
        return w;
    }

    private static MatterMaterial M(string id) => MatterMaterials.ById(id);

    private static void Run(MatterWorld w, float seconds)
    {
        float target = w.Time + seconds;
        for (int i = 0; i < 100000 && w.Time < target - seconds * 1e-4f; i++)
            w.Advance(target - w.Time, 64);
    }

    private static void AssertOnDevice(MatterWorld w)
    {
        Assert.Null(w.GpuError);
        Assert.True(w.GpuSteps > 0, "nothing ran on the device: " + w.GpuBlocker());
    }

    private struct Result
    {
        public double Kinetic, Elastic, Height;
        public int Broken, Fragments;
        public Vector3 Momentum;
        public override string ToString() => $"KE {Kinetic:0.0} J, elastic {Elastic:0.0} J, mean height {Height:0.0000} m, broken {Broken}, fragments {Fragments}, p {Momentum}";
    }

    private static Result Measure(MatterWorld w, int bondsAtStart)
    {
        var e = w.GetEnergies();
        double height = 0, mass = 0;
        for (int i = 0; i < w.Count; i++)
        {
            if ((w.State[i] & (byte)MatterState.Alive) == 0) continue;
            float m = w.ParticleMass(i);
            height += m * w.Y[i]; mass += m;
        }
        int fragments = 0;
        for (int b = 0; b < w.BodyCount; b++) fragments += w.CountFragments(b);
        var p = w.TotalMomentum();
        return new Result
        {
            Kinetic = e.Kinetic, Elastic = e.Elastic, Height = height / mass, Broken = bondsAtStart - Bonds(w), Fragments = fragments,
            Momentum = new Vector3((float)p.X, (float)p.Y, (float)p.Z),
        };
    }

    private static int Bonds(MatterWorld w)
    {
        int n = 0;
        for (int i = 0; i < w.Count; i++)
            if ((w.State[i] & (byte)MatterState.Alive) != 0) n += w.Probe(i).Bonds;
        return n / 2;
    }

    // A ball through a brick wall beside falling blocks of wood, steel and rubber.
    internal static MatterWorld Impact(bool gpu, float nudge = 0)
    {
        var w = World(gpu);
        w.AddBody(new BoxShape(0.15f, 0.8f, 1.2f), M("brick"), new Vector3(0, 0.4f, 0), Quaternion.Identity, Vector3.Zero);
        w.AddBody(new SphereShape(0.18f), M("steel_mild"), new Vector3(-0.6f, 0.4f, 0), Quaternion.Identity, new Vector3(18 + nudge, 1, 0));
        w.AddBody(new BoxShape(0.4f, 0.4f, 0.4f), M("oak"), new Vector3(1.0f, 0.9f, 0), Quaternion.CreateFromYawPitchRoll(0.3f, 0.2f, 0.1f), new Vector3(nudge, -2, 0));
        w.AddBody(new SphereShape(0.2f), M("rubber"), new Vector3(1.0f, 1.6f, 0.05f), Quaternion.Identity, new Vector3(0, -3, nudge));
        w.AddBody(new BoxShape(0.3f, 0.3f, 0.3f), M("aluminium_6061"), new Vector3(0, 1.5f, 0), Quaternion.CreateFromYawPitchRoll(0.5f, 0.4f, 0.2f), new Vector3(0, -4, 0));
        return w;
    }

    // Means over runs that differ by half a thousandth of a speed. The standard deviations were
    // measured over 24 runs on each side, whose means agreed (broken bonds 3279 on the processor
    // and 3261 on the device, fragments 107.3 and 106.3).
    [OpenCLFact]
    public void TheMaterialsBehaveAsOnTheProcessor()
    {
        const int Runs = 6;
        List<Result> Play(bool gpu) => Enumerable.Range(1, Runs).Select(k =>
        {
            using var w = Impact(gpu, 0.0005f * k);
            int bonds = Bonds(w);
            Run(w, 0.25f);
            if (gpu) AssertOnDevice(w);
            return Measure(w, bonds);
        }).ToList();
        AssertSameMeans(Play(false), Play(true),
            ("kinetic energy", 1450, r => r.Kinetic),
            ("elastic energy", 200, r => r.Elastic),
            ("mean height", 0.0033, r => r.Height),
            ("broken bonds", 52, r => r.Broken),
            ("fragments", 5.2, r => r.Fragments),
            ("momentum x", 155, r => r.Momentum.X),
            ("momentum y", 265, r => r.Momentum.Y));
    }

    // Fails where the two means are further apart than three standard errors of their difference.
    private void AssertSameMeans<T>(List<T> cpu, List<T> device, params (string Name, double Deviation, Func<T, double> Of)[] measures)
    {
        var failed = new List<string>();
        foreach (var (name, deviation, of) in measures)
        {
            double a = cpu.Average(of), b = device.Average(of), limit = 3 * deviation * Math.Sqrt(1.0 / cpu.Count + 1.0 / device.Count);
            output.WriteLine($"{name}: {a:0.####} on the processor, {b:0.####} on the device, apart at most {limit:0.####}");
            if (Math.Abs(a - b) > limit) failed.Add(name);
        }
        Assert.Empty(failed);
    }

    // Two particles joined by one bond, pulled apart or pushed together by their own speeds.
    private static MatterWorld Pair(bool gpu, string material, float speed)
    {
        var w = World(gpu, gravity: false, ground: false);
        float a = 0.05f / MathF.Sqrt(2);
        w.AddBody(new BoxShape(2 * a, 2 * a, a), M(material), new Vector3(0.3f, 0.7f, -0.2f), Quaternion.Identity, Vector3.Zero);
        Assert.Equal(2, w.Count);
        Assert.Equal(1, Bonds(w));
        var along = Vector3.Normalize(new Vector3(w.X[1] - w.X[0], w.Y[1] - w.Y[0], w.Z[1] - w.Z[0]));
        var across = Vector3.Normalize(Vector3.Cross(along, Vector3.UnitZ));
        w.Blow(1, along * speed + across * 0.3f * MathF.Abs(speed), 1);
        return w;
    }

    // Two loose particles that meet off centre: a spring, a dashpot and friction.
    private static MatterWorld Meeting(bool gpu, string material, float speed)
    {
        var w = World(gpu, gravity: false, ground: false);
        var tiny = new SphereShape(0.01f);
        w.AddBody(tiny, M(material), new Vector3(-0.05f, 0.5f, 0), Quaternion.Identity, new Vector3(speed, 0, 0));
        w.AddBody(tiny, M(material), new Vector3(0.05f, 0.52f, 0.01f), Quaternion.Identity, new Vector3(-speed, 0, 0));
        Assert.Equal(2, w.Count);
        return w;
    }

    private static void AssertSameParticles(MatterWorld cpu, MatterWorld gpu, float position, float speed)
    {
        for (int i = 0; i < cpu.Count; i++)
        {
            var a = cpu.Probe(i);
            var b = gpu.Probe(i);
            Assert.True(Vector3.Distance(a.Position, b.Position) <= position, $"particle {i}: {a.Position} against {b.Position}");
            Assert.True(Vector3.Distance(a.Velocity, b.Velocity) <= speed, $"particle {i}: {a.Velocity} against {b.Velocity}");
            Assert.Equal(a.Bonds, b.Bonds);
            Assert.InRange(b.Temperature, a.Temperature - 0.01f, a.Temperature + 0.01f);
        }
    }

    [OpenCLFact]
    public void OneBond_ElasticYieldingAndBreaking_AsOnTheProcessor()
    {
        // (material, speed of one end): ringing, plastic flow, a brittle bond past its end, a ductile one too.
        foreach (var (material, speed) in new[] { ("steel_mild", 0.5f), ("steel_mild", 6f), ("steel_mild", -8f), ("glass", 1f), ("oak", 3f),
                     ("brick", 8f), ("lead", 12f), ("steel_mild", 40f) })
        {
            using var cpu = Pair(false, material, speed);
            using var gpu = Pair(true, material, speed);
            Run(cpu, 0.004f);
            Run(gpu, 0.004f);
            AssertOnDevice(gpu);
            output.WriteLine($"{material} {speed}: bonds {Bonds(cpu)}/{Bonds(gpu)}, x {cpu.X[1]:R}/{gpu.X[1]:R}, v {cpu.VX[1]:R}/{gpu.VX[1]:R}");
            AssertSameParticles(cpu, gpu, 2e-6f, 2e-4f * MathF.Abs(speed) + 1e-4f);
        }
    }

    [OpenCLFact]
    public void OneContact_AsOnTheProcessor()
    {
        foreach (var (material, speed) in new[] { ("rubber", 1f), ("steel_mild", 3f), ("brick", 6f) })
        {
            using var cpu = Meeting(false, material, speed);
            using var gpu = Meeting(true, material, speed);
            Run(cpu, 0.08f / speed);
            Run(gpu, 0.08f / speed);
            AssertOnDevice(gpu);
            output.WriteLine($"{material} {speed}: v {cpu.VX[0]:R}/{gpu.VX[0]:R}, {cpu.VY[0]:R}/{gpu.VY[0]:R}");
            Assert.True(cpu.VX[0] < speed * 0.9f, "they did not meet");
            AssertSameParticles(cpu, gpu, 2e-6f, 2e-4f * speed + 1e-4f);
        }
    }

    // A particle sliding and bouncing on the floor, under gravity and in air, far from the origin and slow.
    [OpenCLFact]
    public void TheFloorTheAirAndSlowMotionFarFromTheOrigin_AsOnTheProcessor()
    {
        foreach (var (x, velocity, seconds, gravity) in new[] { (0f, new Vector3(2, -4, 1), 0.3f, true), (40f, new Vector3(0.001f, 0, 0.0007f), 0.5f, false) })
        {
            MatterWorld Make(bool gpu)
            {
                var w = World(gpu, air: 1.225f, gravity: gravity);
                w.Settings.AllowSleeping = false;
                w.AddBody(new SphereShape(0.01f), M("rubber"), new Vector3(x, velocity.Y < 0 ? 0.4f : 0.025f, -x), Quaternion.Identity, velocity);
                return w;
            }
            using var cpu = Make(false);
            using var gpu = Make(true);
            Run(cpu, seconds);
            Run(gpu, seconds);
            AssertOnDevice(gpu);
            output.WriteLine($"x {cpu.X[0]:R}/{gpu.X[0]:R}, y {cpu.Y[0]:R}/{gpu.Y[0]:R}, vx {cpu.VX[0]:R}/{gpu.VX[0]:R}");
            AssertSameParticles(cpu, gpu, 2e-5f, 2e-3f);
            // A millimetre a second at forty metres moves less in a substep than a float can tell apart there.
            if (!gravity) Assert.InRange(gpu.X[0] - x, 0.0003f, 0.0006f);
        }
    }

    // A plank hung on a pin that swings into a wall, a spring between two blocks and a motor turning a bar.
    private static MatterWorld Machine(bool gpu)
    {
        var w = World(gpu);
        w.Settings.AllowSleeping = false;
        int plank = w.AddBody(new BoxShape(0.8f, 0.1f, 0.2f), M("oak"), new Vector3(0.4f, 1.2f, 0), Quaternion.Identity, Vector3.Zero);
        w.AddBody(new BoxShape(0.1f, 0.5f, 0.3f), M("brick"), new Vector3(0.3f, 0.25f, 0), Quaternion.Identity, Vector3.Zero);
        Assert.True(w.AddPin(plank, -1, new Vector3(0.02f, 1.2f, 0)) >= 0);
        int low = w.AddBody(new BoxShape(0.2f, 0.2f, 0.2f), M("steel_mild"), new Vector3(2, 0.1f, 0), Quaternion.Identity, Vector3.Zero);
        int high = w.AddBody(new BoxShape(0.2f, 0.2f, 0.2f), M("rubber"), new Vector3(2, 0.7f, 0), Quaternion.Identity, Vector3.Zero);
        Assert.True(w.AddSpring(low, new Vector3(2, 0.2f, 0), high, new Vector3(2, 0.6f, 0), 3000, 20) >= 0);
        int bar = w.AddBody(new BoxShape(0.6f, 0.1f, 0.1f), M("aluminium_6061"), new Vector3(-2, 1, 0), Quaternion.Identity, Vector3.Zero);
        Assert.True(w.AddMotor(-1, bar, new Vector3(-2, 1, 0), Vector3.UnitZ, 6, 500) >= 0);
        return w;
    }

    [OpenCLFact]
    public void JointsAsOnTheProcessor()
    {
        using var cpu = Machine(false);
        using var gpu = Machine(true);
        Run(cpu, 0.5f);
        Run(gpu, 0.5f);
        AssertOnDevice(gpu);
        for (int b = 0; b < cpu.BodyCount; b++)
        {
            var a = cpu.GetBodyStats(b);
            var d = gpu.GetBodyStats(b);
            output.WriteLine($"body {b}: {a.CenterOfMass}/{d.CenterOfMass} v {a.MeanVelocity}/{d.MeanVelocity} damage {a.Damage}/{d.Damage}");
            Assert.True(Vector3.Distance(a.CenterOfMass, d.CenterOfMass) < 0.03f, $"body {b}: {a.CenterOfMass} against {d.CenterOfMass}");
        }
        Assert.Equal(cpu.Joints.Select(j => j.Broken), gpu.Joints.Select(j => j.Broken));
        foreach (var (a, d) in cpu.Joints.Zip(gpu.Joints))
            if (a.Kind == MatterJointKind.Motor) Assert.InRange(d.Angle, a.Angle - 0.05f, a.Angle + 0.05f);
    }

    // Everything the device hands back to the host: panes that shatter, a small thing that strikes,
    // a wall asleep that is hit, matter that leaves the world and a charge set off by a blow.
    internal static MatterWorld Range(bool gpu, int k = 0)
    {
        var w = World(gpu);
        w.AddBody(new BoxShape(0.05f, 0.7f, 0.9f), M("glass"), new Vector3(0, 0.35f, 0), Quaternion.Identity, Vector3.Zero);
        w.AddBody(new BoxShape(0.05f, 0.7f, 0.9f), M("glass_tempered"), new Vector3(0.6f, 0.35f, 0), Quaternion.Identity, Vector3.Zero);
        var points = new Vector3[8];
        for (int n = 0; n < 8; n++) points[n] = new Vector3(-0.5f + 0.012f * (n & 1), 0.4f + 0.012f * (n >> 1 & 1), 0.012f * (n >> 2 & 1));
        Assert.True(w.AddCluster(points, Enumerable.Repeat(M("lead"), 8).ToArray(), ReadOnlySpan<float>.Empty, 0.015f, 0.02f, new Vector3(250 + 0.02f * k, 0, 0)) >= 0);
        int wall = w.AddBody(new BoxShape(0.15f, 0.6f, 0.6f), M("brick"), new Vector3(1.4f, 0.3f, 0), Quaternion.Identity, Vector3.Zero);
        w.Rest(wall);
        w.AddBody(new BoxShape(0.2f, 0.2f, 0.2f), M("oak"), new Vector3(1.4f, 0.75f, 0), Quaternion.Identity, new Vector3(0, -5 + 0.001f * k, 0));
        // Past the open side of the world.
        w.AddBody(new BoxShape(0.15f, 0.15f, 0.15f), M("oak"), new Vector3(49.7f, 1f, 0), Quaternion.Identity, new Vector3(8, 0, 0));
        w.AddBody(new BoxShape(0.2f, 0.2f, 0.2f), M("petn"), new Vector3(-3, 0.1f, 0), Quaternion.Identity, Vector3.Zero);
        w.AddBody(new SphereShape(0.1f), M("steel_mild"), new Vector3(-3, 0.7f, 0), Quaternion.Identity, new Vector3(0, -700 + 0.02f * k, 0));
        return w;
    }

    [OpenCLFact]
    public void WhatTheHostDoesAfterASubstepStillHappens()
    {
        var cpu = new List<(Result R, double Lost, int Detonations, int Marks)>();
        var gpu = cpu.ToList();
        var events = new MatterEvent[4096];
        foreach (var (device, nudge) in new[] { (false, 0), (false, 1), (false, -1), (true, 0) })
        {
            using var w = Range(device, nudge);
            int before = Bonds(w), detonations = 0;
            bool gas = false;
            for (int k = 0; k < 40; k++)
            {
                Run(w, 0.005f);
                gas |= w.GpuBlocker() == "explosion gas";
                foreach (var e in events.AsSpan(0, w.DrainEvents(events))) if (e.Kind == MatterEventKind.Detonation) detonations++;
            }
            Assert.Equal(w.TotalMass(), w.Ledger.MassPresent, 3);
            var measured = (Measure(w, before), w.Ledger.MassOutOfBounds, detonations, w.Marks.Count);
            (device ? gpu : cpu).Add(measured);
            output.WriteLine($"{(device ? "GPU" : "CPU")} {measured.Item1}, out of the world {measured.Item2:0.000} kg, detonations {detonations}, marks {measured.Item4}, {w.GpuSteps} substeps in {w.GpuBatches} batches");
            if (device)
            {
                AssertOnDevice(w);
                Assert.True(gas, "the blast should go back to the processor");
            }
        }
        var r = gpu[0];
        Assert.True(cpu[0].Detonations > 0 && cpu[0].Lost > 0 && cpu[0].Marks > 0, "the scene should do all of it");
        Assert.Equal(cpu[0].Detonations, r.Detonations);
        Assert.True(r.Marks > 0);
        Assert.Equal(cpu[0].Lost, r.Lost, 3);
    }

    // The same scene, broken bonds and fragments, over runs that differ by thousandths. It is chaotic:
    // single runs cannot be compared, means can. The standard deviations were measured over 72 runs on
    // each side, whose means agreed (broken bonds 1932.2 on the processor, 1931.4 on the device).
    // A difference beyond three standard errors of the two means fails. (The tempered pane has two
    // outcomes on either side, whole or diced, when the bullet is slower than these.)
    [OpenCLFact]
    public void TheFirstBlowsBreakAsMuchAsOnTheProcessor()
    {
        const int Runs = 8;
        List<(int[] Broken, int Fragments)> Play(bool gpu) => Enumerable.Range(1, Runs).Select(k =>
        {
            using var w = Range(gpu, k);
            var broken = BondsByBody(w);
            Run(w, 0.005f);
            Run(w, 0.005f);
            if (gpu) AssertOnDevice(w);
            var after = BondsByBody(w);
            return (broken.Select((n, b) => n - after[b]).ToArray(), Enumerable.Range(0, w.BodyCount).Sum(b => w.CountFragments(b)));
        }).ToList();
        AssertSameMeans<(int[] Broken, int Fragments)>(Play(false), Play(true),
            ("broken bonds", 99, r => r.Broken.Sum()),
            ("fragments", 15, r => r.Fragments),
            ("glass pane", 15, r => r.Broken[0]),
            ("tempered pane", 9, r => r.Broken[1]),
            ("brick wall", 88, r => r.Broken[3]));
    }

    // An oak plank that an iron ball goes through. A crack goes round the splinters on both sides: where it did not on
    // the device, that broke 2978 bonds against 2958 (2962 with it). The deviations are those of these runs.
    [OpenCLFact]
    public void WoodSplintersAsOnTheProcessor()
    {
        const int Runs = 12;
        List<(int Broken, int Fragments)> Play(bool gpu) => Enumerable.Range(1, Runs).Select(k =>
        {
            using var w = World(gpu, gravity: false, ground: false);
            int plank = w.AddBody(new BoxShape(0.2f, 1.4f, 0.5f), M("oak"), new Vector3(0, 0.8f, 0), Quaternion.Identity, Vector3.Zero);
            w.AddBody(new SphereShape(0.15f), M("iron"), new Vector3(-0.32f, 0.8f, 0), Quaternion.Identity, new Vector3(60 + 0.01f * k, 0, 0));
            int bonds = BondsByBody(w)[plank];
            for (int n = 0; n < 4; n++) Run(w, 0.005f);
            if (gpu) AssertOnDevice(w);
            return (bonds - BondsByBody(w)[plank], w.CountFragments(plank));
        }).ToList();
        AssertSameMeans<(int Broken, int Fragments)>(Play(false), Play(true), ("broken bonds", 10, r => r.Broken), ("fragments", 2.5, r => r.Fragments));
    }

    private static int[] BondsByBody(MatterWorld w)
    {
        var n = new int[w.BodyCount];
        for (int i = 0; i < w.Count; i++)
            if ((w.State[i] & (byte)MatterState.Alive) != 0 && w.Probe(i) is { Body: >= 0 } p) n[p.Body] += p.Bonds;
        return n.Select(x => x / 2).ToArray();
    }

    [Fact]
    public void WhatTheDeviceCannotDoStaysOnTheProcessor()
    {
        using var w = World(true);
        w.AddBody(new BoxShape(0.2f, 0.2f, 0.2f), M("water"), new Vector3(0, 1, 0), Quaternion.Identity, Vector3.Zero);
        Assert.Equal("moving liquid", w.GpuBlocker());
        w.Advance(0.001f, 100);
        Assert.False(w.LastStepOnGpu);
        Assert.Equal(0, w.GpuSteps);
        w.GpuMinParticles = 100000;
        Assert.Equal("few particles in motion", w.GpuBlocker());
    }

    [OpenCLFact]
    public void TheSameCallsGiveTheSameBits()
    {
        byte[] State()
        {
            using var w = Impact(true);
            Run(w, 0.05f);
            AssertOnDevice(w);
            var stream = new MemoryStream();
            w.WriteState(stream);
            return stream.ToArray();
        }
        Assert.Equal(State(), State());
    }

    // Only what the host changed is sent again: the result must be the bits of sending everything.
    [OpenCLFact]
    public void SendingOnlyWhatTheHostChangedGivesTheSameBits()
    {
        (byte[] State, long Sent) Play(bool all)
        {
            using var w = Impact(true);
            w.GpuSendAll = all;
            var edits = new Action[]
            {
                () => w.ApplyImpulse(new Vector3(1, 0.9f, 0), 0.3f, new Vector3(0, 40, 5)),
                () => w.Heat(new Vector3(0, 0.4f, 0), 0.3f, 400),
                () => w.SetVelocity(2, new Vector3(-3, 1, 0)),
                () => w.SetAnchored(4, true),
                () => w.TransformBody(3, Quaternion.CreateFromAxisAngle(Vector3.UnitY, 0.4f), new Vector3(1, 1.6f, 0), new Vector3(0, 0.5f, 0)),
                () => w.SetAnchored(4, false),
                () => w.Paint(new Vector3(0, 0.2f, 0), 0.25f, M("glass")),
                () => w.RemoveInRadius(new Vector3(0, 0.7f, 0.5f), 0.12f),
                () => w.AddBody(new BoxShape(0.2f, 0.2f, 0.2f), M("oak"), new Vector3(0.6f, 1.4f, 0), Quaternion.Identity, new Vector3(0, -2, 0)),
                () => w.RemoveBody(3),
            };
            foreach (var edit in edits)
            {
                Run(w, 0.01f);
                edit();
                Run(w, 0.01f);
            }
            AssertOnDevice(w);
            var stream = new MemoryStream();
            w.WriteState(stream);
            return (stream.ToArray(), w.GpuBytesSent);
        }
        var changed = Play(false);
        var everything = Play(true);
        output.WriteLine($"sent {changed.Sent:N0} bytes against {everything.Sent:N0}");
        Assert.Equal(everything.State, changed.State);
        Assert.True(changed.Sent < everything.Sent / 2);
    }

    // The same when slow things fall asleep, which the device does not do by itself.
    [OpenCLFact]
    public void SendingOnlyWhatChangedWhileThingsFallAsleepGivesTheSameBits()
    {
        byte[] Play(bool all)
        {
            var w = World(true);
            using var _ = w;
            w.GpuSendAll = all;
            w.AddBody(new BoxShape(0.3f, 0.2f, 0.3f), M("brick"), new Vector3(0, 0.1f, 0), Quaternion.Identity, Vector3.Zero);
            w.AddBody(new BoxShape(0.3f, 0.2f, 0.3f), M("oak"), new Vector3(1, 0.1f, 0), Quaternion.Identity, Vector3.Zero);
            w.AddBody(new SphereShape(0.1f), M("steel_mild"), new Vector3(3, 2.5f, 0), Quaternion.Identity, new Vector3(-3.5f, 0, 0));
            Run(w, 1.2f);
            Assert.True(w.AwakeCount < w.Count, "nothing fell asleep");
            AssertOnDevice(w);
            var stream = new MemoryStream();
            w.WriteState(stream);
            return stream.ToArray();
        }
        Assert.Equal(Play(true), Play(false));
    }

    // A driver that cannot compile the kernels leaves the world on the processor and says why.
    [OpenCLFact]
    public void AKernelThatDoesNotCompileLeavesTheWorldOnTheProcessor()
    {
        using var w = Impact(true);
        w.GpuSourceForTests = "__kernel void matter_step( {";
        Run(w, 0.01f);
        Assert.Contains("clBuildProgram", w.GpuError);
        Assert.False(w.UseGpu);
        Assert.Equal(0, w.GpuSteps);
        Assert.InRange(w.Time, 0.0099f, 0.0101f);
    }

    [OpenCLFact]
    public void ADriverFailureWhileTheHostHoldsJointsPutsTheirParticlesBack()
    {
        using var cpu = Machine(false);
        using var w = Machine(true);
        w.GpuFaultInJoints = 2;
        Run(cpu, 0.2f);
        Run(w, 0.2f);
        Assert.Contains("injected", w.GpuError);
        for (int b = 0; b < cpu.BodyCount; b++)
            Assert.True(Vector3.Distance(cpu.GetBodyStats(b).CenterOfMass, w.GetBodyStats(b).CenterOfMass) < 0.01f, $"body {b}");
    }

    [OpenCLFact]
    public void ADriverFailureLeavesTheWorldOnTheProcessorWithNothingLost()
    {
        using var w = Impact(true);
        w.GpuFaultAtBatch = 3;
        Run(w, 0.05f);
        Assert.NotNull(w.GpuError);
        Assert.False(w.UseGpu);
        Assert.False(w.LastStepOnGpu);
        Assert.InRange(w.Time, 0.0499f, 0.0501f);
        for (int i = 0; i < w.Count; i++) Assert.True(float.IsFinite(w.X[i] + w.VX[i]));
    }
}
