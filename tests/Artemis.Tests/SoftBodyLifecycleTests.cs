using System.Numerics;
using Artemis.Core;
using Artemis.Particles;

namespace Artemis.Tests;

/// <summary>
/// Soft bodies that change while they are simulated: created, dissolved, pinned,
/// losing particles, handed from one solver to the other. Every scene runs on the
/// CPU and, where there is a device, on OpenCL.
/// </summary>
public class SoftBodyLifecycleTests
{
    private const float Dt = 1f / 60f;

    private static MassiveParticleSystem World(bool gpu, float gravity = 0)
    {
        var system = new MassiveParticleSystem(20_000, new AABB(new Vector3D(-10, 0, -10), new Vector3D(10, 20, 10)))
        {
            Friction = 0.5f,
            Restitution = 0.1f,
            Damping = 1f,
            Gravity = new Vector3(0, gravity, 0),
            AllowOpenCLCpuDevice = true
        };
        if (gpu)
        {
            system.UseGPU = true;
            Assert.True(system.UseGPU, system.GpuError);
        }
        return system;
    }

    private static TriangleMesh Box(Vector3 center, Vector3 size)
        => TriangleMesh.CreateBox(center - size / 2, center + size / 2);

    private static void Run(MassiveParticleSystem system, double seconds)
    {
        for (int i = 0; i < (int)Math.Round(seconds / Dt); i++)
            system.Update(Dt);
    }

    private static Vector3[] Positions(MassiveParticleSystem system, int first, int count)
        => Enumerable.Range(first, count).Select(i => system.GetParticle(i).Position).ToArray();

    [Fact] public void A_body_can_be_created_while_another_is_moving() => CreateWhileMoving(false);
    [OpenCLFact] public void A_body_can_be_created_while_another_is_moving_on_the_gpu() => CreateWhileMoving(true);

    private static void CreateWhileMoving(bool gpu)
    {
        var system = World(gpu);
        system.SpawnSoftBodyFromMesh(Box(new Vector3(-3, 5, 0), new Vector3(0.6f)), 0.05f, out int first, stiffness: 0.5f, damping: 0);
        system.SetSoftBodyVelocity(first, Vector3.Zero, new Vector3(0, 3, 0));
        Run(system, 0.8);

        int n = system.SpawnSoftBodyFromMesh(Box(new Vector3(3, 5, 0), new Vector3(0.8f)), 0.05f, out int second, stiffness: 0.5f);
        var rest = Positions(system, system.Count - n, n);
        Run(system, 0.8);

        Assert.InRange(system.GetSoftBodyAngularVelocity(first).Y, 2.8f, 3.2f);
        var after = Positions(system, system.Count - n, n);
        for (int i = 0; i < n; i++)
            Assert.True(Vector3.Distance(rest[i], after[i]) < 1e-3f, $"the new body moved by {Vector3.Distance(rest[i], after[i])} m on its own");
        Assert.Equal(2, system.SoftBodyCount);
        Assert.True(system.IsSoftBodyAlive(second));
    }

    [Fact] public void Dissolving_a_body_does_not_disturb_the_others() => DissolveNextToAnother(false);
    [OpenCLFact] public void Dissolving_a_body_does_not_disturb_the_others_on_the_gpu() => DissolveNextToAnother(true);

    private static void DissolveNextToAnother(bool gpu)
    {
        Vector3[] Simulate(bool dissolve)
        {
            var system = World(gpu);
            int a = system.SpawnSoftBodyFromMesh(Box(new Vector3(-3, 5, 0), new Vector3(0.7f)), 0.05f, out int first, stiffness: 0.5f);
            int b = system.SpawnSoftBodyFromMesh(Box(new Vector3(3, 5, 0), new Vector3(0.3f, 1.2f, 0.3f)), 0.05f, out int second, stiffness: 0.5f);
            system.SetSoftBodyVelocity(second, Vector3.Zero, new Vector3(0, 0, 3));
            Run(system, 1.0);     // the second body is now upside down
            if (dissolve) system.DissolveSoftBody(first);
            Run(system, 0.1);
            return Positions(system, a, b);
        }

        var alone = Simulate(false);
        var next = Simulate(true);
        for (int i = 0; i < alone.Length; i++)
            Assert.True(Vector3.Distance(alone[i], next[i]) < 1e-3f, $"particle {i} was thrown {Vector3.Distance(alone[i], next[i])} m off");
    }

    [Fact] public void Frozen_particles_hold_a_soft_body_up() => HangFromPins(false);
    [OpenCLFact] public void Frozen_particles_hold_a_soft_body_up_on_the_gpu() => HangFromPins(true);

    private static void HangFromPins(bool gpu)
    {
        var system = World(gpu, -9.81f);
        int n = system.SpawnSoftBodyFromMesh(Box(new Vector3(0, 6, 0), new Vector3(0.5f, 1f, 0.5f)), 0.05f, out int body, stiffness: 0.4f);
        var start = Positions(system, 0, n);
        float top = start.Max(p => p.Y);
        var pins = Enumerable.Range(0, n).Where(i => start[i].Y > top - 0.01f).ToArray();
        foreach (int i in pins) system.SetFrozen(i, true);

        Run(system, 4);

        foreach (int i in pins)
            Assert.Equal(start[i], system.GetParticle(i).Position);
        float lowest = Positions(system, 0, n).Min(p => p.Y);
        Assert.InRange(lowest, 4.5f, 5.55f);     // it hangs, a little stretched, and does not come down
        Assert.True(system.GetSoftBodyVelocity(body).Length() < 0.05f);
    }

    [Fact] public void Losing_particles_does_not_propel_a_soft_body() => LoseHalf(false, compact: false);
    [OpenCLFact] public void Losing_particles_does_not_propel_a_soft_body_on_the_gpu() => LoseHalf(true, compact: false);
    [Fact] public void Compacting_a_soft_body_does_not_propel_it() => LoseHalf(false, compact: true);

    // Heavier towards one side, and the other side dies: what is left has no reason to move.
    private static void LoseHalf(bool gpu, bool compact)
    {
        var system = World(gpu);
        for (int z = 0; z < 6; z++)
            for (int y = 0; y < 6; y++)
                for (int x = 0; x < 10; x++)
                    system.AddParticle(new Vector3(x, y + 50, z) * 0.1f, Vector3.Zero, 1f + x * 0.5f, 0.05f,
                        lifetime: (x + y) % 5 < 2 ? 0.2f : float.MaxValue);
        int body = system.CreateSoftBody(0, system.Count, stiffness: 0.5f);
        Run(system, 0.3);
        Assert.True(system.AliveCount < system.Count);
        if (compact) system.Compact();
        var survivors = Enumerable.Range(0, system.Count).Where(i => system.GetParticle(i).IsAlive).ToArray();
        var before = survivors.Select(i => system.GetParticle(i).Position).ToArray();

        Run(system, 2);

        Assert.True(system.IsSoftBodyAlive(body));
        for (int k = 0; k < survivors.Length; k++)
        {
            float moved = Vector3.Distance(before[k], system.GetParticle(survivors[k]).Position);
            Assert.True(moved < 1e-2f, $"particle {survivors[k]} drifted by {moved} m");
        }
    }

    [Fact]
    public void Compact_does_not_dissolve_a_body_of_three_particles()
    {
        var system = World(false);
        for (int i = 0; i < 3; i++)
            system.AddParticle(new Vector3(i * 0.1f, 5, 0), Vector3.Zero, 1f, 0.05f);
        int body = system.CreateSoftBody(0, 3);
        Run(system, 0.1);
        system.Compact();
        Run(system, 0.1);
        Assert.True(system.IsSoftBodyAlive(body));
        Assert.Equal(3, system.GetSoftBodyParticleCount(body));
    }

    [Fact]
    public void Particles_left_without_a_cluster_become_loose_grains()
    {
        // Two blobs in one body; most of the second dies, too few remain to hold a shape.
        var system = World(false);
        for (int i = 0; i < 27; i++)
            system.AddParticle(new Vector3(i % 3, 50 + i / 3 % 3, i / 9) * 0.1f, Vector3.Zero, 1f, 0.05f);
        for (int i = 0; i < 27; i++)
            system.AddParticle(new Vector3(20 + i % 3, 50 + i / 3 % 3, i / 9) * 0.1f, Vector3.Zero, 1f, 0.05f, lifetime: i < 2 ? float.MaxValue : 0.1f);
        int body = system.CreateSoftBody(0, 54);
        Run(system, 0.2);
        system.Compact();
        Run(system, 0.1);

        Assert.Equal(29, system.Count);
        Assert.Equal(27, system.GetSoftBodyParticleCount(body));
        Assert.Equal(body, system.GetParticleSoftBody(0));
        Assert.Equal(-1, system.GetParticleSoftBody(27));
        Assert.Equal(-1, system.GetParticleSoftBody(28));
    }

    [OpenCLFact]
    public void Changing_solver_does_not_change_the_motion()
    {
        float[] Spin(bool change)
        {
            var system = World(change);
            system.SpawnSoftBodyFromMesh(Box(new Vector3(0, 5, 0), new Vector3(0.3f, 1.2f, 0.3f)), 0.05f, out int body, stiffness: 0.5f, damping: 0);
            system.SetSoftBodyVelocity(body, Vector3.Zero, new Vector3(0, 0, 3));
            var spin = new float[4];
            for (int turn = 0; turn < spin.Length; turn++)
            {
                bool gpu = change && turn % 2 == 0;
                system.UseGPU = gpu;
                Run(system, 1.0);
                Assert.Equal(gpu, system.LastUpdateUsedGpu);
                spin[turn] = system.GetSoftBodyAngularVelocity(body).Z;
            }
            return spin;
        }

        var steady = Spin(false);
        var changing = Spin(true);
        Assert.True(steady[^1] > 2.5f, $"the body stopped spinning by itself ({steady[^1]} rad/s)");
        for (int turn = 0; turn < steady.Length; turn++)
            Assert.InRange(changing[turn], steady[turn] - 0.01f, steady[turn] + 0.01f);
    }

    [OpenCLFact]
    public void Many_threads_can_read_the_results_of_a_gpu_update()
    {
        var system = World(true, -9.81f);
        for (int i = 0; i < 15_000; i++)
            system.AddParticle(new Vector3(i % 100 * 0.12f - 6, 5 + i / 100 % 50 * 0.12f, i / 5000 * 0.12f), Vector3.Zero, 1f, 0.05f);

        for (int frame = 1; frame <= 15; frame++)
        {
            system.Update(Dt);
            var seen = new float[Environment.ProcessorCount * 2];
            Parallel.For(0, seen.Length, t => seen[t] = system.GetParticle(system.Count - 1).Position.Y);
            float expected = system.GetParticle(system.Count - 1).Position.Y;
            Assert.All(seen, y => Assert.Equal(expected, y));
        }
    }
}
