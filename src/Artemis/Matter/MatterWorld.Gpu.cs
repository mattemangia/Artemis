using System;
using System.Collections.Generic;
using System.Runtime.InteropServices;
#if !NETSTANDARD2_1
using Artemis.Compute;
#endif
using Float4 = System.Numerics.Vector4;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter
{
    // Substeps on a graphics card through OpenCL. The host arrays stay the state of the world.
    // What the device holds is kept a copy of: before a batch the state is packed and compared with
    // that copy, and only what differs is sent, so that nothing the host writes can be missed and
    // nothing has to mark it. After a batch only what the substeps changed is read back.
    // The device does what every substep does (bonds, contacts, integration, contact lists); it
    // stops a batch at the first substep after which the host has something to do (a particle to
    // wake, a pane to shatter, a particle to remove), and the host does it with its own code. Joints
    // stay on the host as well: while one moves, the particles it needs come back after every substep.
    /// <summary>What keeps substeps off the graphics card.</summary>
    public enum MatterGpuBlock
    {
        None,
        /// <summary>The card, its driver or OpenCL failed: <see cref="MatterWorld.GpuError"/> says how.</summary>
        Failed,
        FewParticles,
        ExplosionGas,
        Flows,
        TooManyMaterials,
        Liquid,
        /// <summary>A build without OpenCL.</summary>
        Unsupported,
    }

    public sealed partial class MatterWorld
    {
        private bool _useGpu;

        /// <summary>
        /// Runs substeps on an OpenCL GPU when the world allows it. Results are not bit-identical to
        /// the processor's, but the same calls on the same device give the same state. Off by default.
        /// </summary>
        public bool UseGpu
        {
            get => _useGpu;
            set => _useGpu = value;
        }

        /// <summary>Also accept an OpenCL device that is a processor (POCL), for tests.</summary>
        public bool GpuAcceptsCpuDevice { get; set; }

        /// <summary>Fewer awake particles than this stay on the processor.</summary>
        public int GpuMinParticles { get; set; } = 3000;

        /// <summary>Why the graphics card was given up, or null.</summary>
        public string? GpuError { get; private set; }

        /// <summary>Name of the device in use, or null before the first substep on it.</summary>
        public string? GpuDevice { get; private set; }

        /// <summary>Whether the last substep ran on the graphics card.</summary>
        public bool LastStepOnGpu { get; private set; }

        /// <summary>Substeps run on the graphics card since the world was made.</summary>
        public long GpuSteps { get; private set; }

        /// <summary>Times a batch was copied to the card, and lists were rebuilt there.</summary>
        public long GpuBatches { get; private set; }

        internal long GpuRebuilds { get; private set; }

        /// <summary>For tests: send the whole state before every batch.</summary>
        internal bool GpuSendAll { get; set; }

        /// <summary>Bytes of particle state copied to the card and back.</summary>
        internal long GpuBytesSent { get; private set; }
        internal long GpuBytesRead { get; private set; }

        /// <summary>Why the graphics card cannot take the next substeps.</summary>
        public MatterGpuBlock GpuBlock()
        {
#if NETSTANDARD2_1
            return MatterGpuBlock.Unsupported;
#else
            if (GpuError != null) return MatterGpuBlock.Failed;
            if (_awakeCount < GpuMinParticles) return MatterGpuBlock.FewParticles;
            if (_gasCount > 0) return MatterGpuBlock.ExplosionGas;
            if (_flows.Length > 0) return MatterGpuBlock.Flows;
            if (_used.Count > 1023) return MatterGpuBlock.TooManyMaterials;
            for (int i = 0; i < _count; i++)
                if ((_state[i] & LiquidBit) != 0 && IsAwake(_state[i])) return MatterGpuBlock.Liquid;
            return MatterGpuBlock.None;
#endif
        }

        /// <summary>The same in words, or null when it can.</summary>
        public string? GpuBlocker() => GpuBlock() switch
        {
            MatterGpuBlock.None => null,
            MatterGpuBlock.Failed => GpuError,
            MatterGpuBlock.FewParticles => "few particles in motion",
            MatterGpuBlock.ExplosionGas => "explosion gas",
            MatterGpuBlock.Flows => "jets or wind",
            MatterGpuBlock.TooManyMaterials => "too many materials",
            MatterGpuBlock.Liquid => "moving liquid",
            _ => "OpenCL is not supported on .NET Standard 2.1",
        };

#if NETSTANDARD2_1
        private bool TryGpuBatch(float left, int maxSteps, out int steps, out double done)
        {
            steps = 0; done = 0;
            return false;
        }

        private void DisposeGpu() { }
#else
        private const int Never = int.MaxValue;
        private const int FlagBroke = 1, FlagKill = 2, FlagTrigger = 4, FlagSleep = 8, FlagChanged = 16;
        private const int StrikesKept = 4;

        [StructLayout(LayoutKind.Sequential)]
        private struct Int4 { public int X, Y, Z, W; }

        [StructLayout(LayoutKind.Sequential)]
        private struct GpuParams
        {
            public float H, C, GX, GY, GZ, WX, WY, WZ, GLength, Air, MaxSpeed, ThermalScale, MaxDiffusion;
            public float MinX, MinY, MinZ, MaxX, MaxY, MaxZ, Ground, Moved2, InvCell;
            public int N, MaxSlots, MaxContacts, Materials, Dim, FullBonds, Solid, AllowSleep, SleepSteps, Sized, AnySoft;
            public int BucketMask, Ignored, Tracing;
        }

        [StructLayout(LayoutKind.Sequential)]
        private struct GpuInfo { public float Restitution, Trigger, Notch; public int Flags; }

        // One program per device for the whole process. Kernel arguments belong to the kernel
        // objects, so one world at a time uses it.
        private static readonly object GpuGate = new object();
        private static readonly Dictionary<IntPtr, OpenCLRuntime> GpuPrograms = new Dictionary<IntPtr, OpenCLRuntime>();

        private sealed class GpuState : IDisposable
        {
            public OpenCLRuntime Runtime = null!;
            public int Capacity, Slots, Table, IgnoredCapacity, Materials;
            public IntPtr Params, Org, PosA, PosB, VelA, VelB, Prm, Bonds, Meta, Work, Contacts, ContactCount;
            public IntPtr Pairs, Info, Ref, Acc, Impact, StrikeOn, StrikeSpeed, Wake, Ctl, Head, Next, Cell, Ignored, Scrapes;
            public Float4[] HScrapes = Array.Empty<Float4>();
            // The samples the batch has brought back so far, four each.
            public readonly List<Float4> Scraped = new();
            public float[] Times = Array.Empty<float>();
            public readonly GpuParams[] P = new GpuParams[1];
            public readonly int[] Control = new int[4];
            // What the device holds: the same layout as the packed arrays.
            public Float4[] MOrg = Array.Empty<Float4>(), MPos = Array.Empty<Float4>(), MVel = Array.Empty<Float4>(), MPrm = Array.Empty<Float4>();
            public Int4[] MMeta = Array.Empty<Int4>(), MWork = Array.Empty<Int4>(), MBonds = Array.Empty<Int4>();
            // Particles and bond slots the copy is good for; -1 when it is not.
            public int HeldN = -1, HeldSlots;
            public bool[] WasIntegrated = Array.Empty<bool>();
            public IntPtr Sums;
            public Float4[] HSums = Array.Empty<Float4>();
            public readonly nuint[] Global = new nuint[1];
            public Float4[] HOrg = Array.Empty<Float4>(), HPos = Array.Empty<Float4>(), HVel = Array.Empty<Float4>(), HPrm = Array.Empty<Float4>();
            public Float4[] HImpact = Array.Empty<Float4>(), HStrikeSpeed = Array.Empty<Float4>();
            public Int4[] HMeta = Array.Empty<Int4>(), HWork = Array.Empty<Int4>(), HStrikeOn = Array.Empty<Int4>(), HBonds = Array.Empty<Int4>();
            public int[] HWake = Array.Empty<int>();
            // Which particles the batch integrates, and those the host's joints need after each substep.
            public bool[] Integrated = Array.Empty<bool>(), Listed = Array.Empty<bool>();
            public int[] HList = Array.Empty<int>();
            public Float4[] HJointPos = Array.Empty<Float4>(), HJointVel = Array.Empty<Float4>();
            public IntPtr List, JointPos, JointVel;
            public int FlushEvery = 2;

            private void Release(ref IntPtr buffer) => Runtime.ReleaseBuffer(ref buffer);

            private IntPtr Buffer(long bytes) => Runtime.CreateBuffer(bytes);

            public void Ensure(int n, int slots, int maxContacts, int materials, int ignored)
            {
                if (n > Capacity)
                {
                    Free();
                    Capacity = n + n / 4 + 64;
                    int c = Capacity;
                    Params = Buffer(Marshal.SizeOf<GpuParams>());
                    Org = Buffer(c * 16L); PosA = Buffer(c * 16L); PosB = Buffer(c * 16L); VelA = Buffer(c * 16L); VelB = Buffer(c * 16L);
                    Prm = Buffer(c * 16L); Meta = Buffer(c * 16L); Work = Buffer(c * 16L); Ref = Buffer(c * 16L); Acc = Buffer(c * 48L);
                    Impact = Buffer(c * 16L); StrikeOn = Buffer(c * 16L); StrikeSpeed = Buffer(c * 16L); Wake = Buffer(c * 4L);
                    ContactCount = Buffer(c * 4L); Contacts = Buffer(c * 4L * maxContacts);
                    Next = Buffer(c * 4L); Cell = Buffer(c * 16L); Ctl = Buffer(16);
                    Table = 1024;
                    while (Table < c * 2) Table <<= 1;
                    Head = Buffer(Table * 4L);
                    Scrapes = Buffer(ScrapeRoom * 64L);
                    HOrg = new Float4[c]; HPos = new Float4[c]; HVel = new Float4[c]; HPrm = new Float4[c];
                    HImpact = new Float4[c]; HStrikeSpeed = new Float4[c];
                    HMeta = new Int4[c]; HWork = new Int4[c]; HStrikeOn = new Int4[c];
                    HWake = new int[c];
                    Integrated = new bool[c]; Listed = new bool[c]; HList = new int[c];
                    HJointPos = new Float4[c]; HJointVel = new Float4[c];
                    List = Buffer(c * 4L); JointPos = Buffer(c * 16L); JointVel = Buffer(c * 16L);
                    MOrg = new Float4[c]; MPos = new Float4[c]; MVel = new Float4[c]; MPrm = new Float4[c];
                    MMeta = new Int4[c]; MWork = new Int4[c];
                    WasIntegrated = new bool[c];
                    int blocks = (c + SumBlock - 1) / SumBlock;
                    Sums = Buffer(blocks * 48L);
                    HSums = new Float4[blocks * 3];
                    HeldN = -1;
                    Slots = 0;
                }
                if (slots > Slots)
                {
                    Release(ref Bonds);
                    Slots = slots;
                    Bonds = Buffer((long)Capacity * Slots * 16);
                    HBonds = new Int4[Capacity * Slots];
                    MBonds = new Int4[Capacity * Slots];
                    HeldN = -1;
                }
                if (materials > Materials)
                {
                    Release(ref Pairs); Release(ref Info);
                    Materials = materials + 8;
                    Pairs = Buffer(Materials * (long)Materials * Marshal.SizeOf<Pair>());
                    Info = Buffer(Materials * 16L);
                }
                if (ignored > IgnoredCapacity || Ignored == IntPtr.Zero)
                {
                    Release(ref Ignored);
                    IgnoredCapacity = ignored + 64;
                    Ignored = Buffer(IgnoredCapacity * 8L);
                }
            }

            private void Free()
            {
                Release(ref Params); Release(ref Org); Release(ref PosA); Release(ref PosB); Release(ref VelA); Release(ref VelB);
                Release(ref Prm); Release(ref Meta); Release(ref Work); Release(ref Ref); Release(ref Acc); Release(ref Impact);
                Release(ref StrikeOn); Release(ref StrikeSpeed); Release(ref Wake); Release(ref ContactCount); Release(ref Contacts);
                Release(ref Next); Release(ref Cell); Release(ref Ctl); Release(ref Head); Release(ref Bonds);
                Release(ref List); Release(ref JointPos); Release(ref JointVel); Release(ref Sums); Release(ref Scrapes);
                Capacity = 0; Slots = 0;
            }

            public void Dispose()
            {
                Free();
                Release(ref Pairs); Release(ref Info); Release(ref Ignored);
                Materials = 0;
            }
        }

        // Particles compared and sent together, and summed together on the device.
        private const int SendBlock = 256, SumBlock = 256;
        // Fast contacts the device can hold between two readings (as in the kernels): the batch stops when
        // half is used.
        private const int ScrapeRoom = 65536;
        private const int ChangedBonds = 1, ChangedImpact = 2, ChangedStrikes = 4, ChangedWake = 8;

        private GpuState? _gpu;
        private Action<int>? _packChunk;
        private readonly List<(int At, int Index)> _cracks = new List<(int, int)>();
        private readonly List<int> _wakes = new List<int>();
        private readonly int[] _impactEvents = new int[8];

        /// <summary>For tests: compiled instead of the kernels.</summary>
        internal string? GpuSourceForTests { get; set; }

        /// <summary>For tests: the batch with this number fails as if the driver had.</summary>
        internal long GpuFaultAtBatch { get; set; } = -1;
        /// <summary>For tests: the same, but after the host has stepped the joints within that batch.</summary>
        internal long GpuFaultInJoints { get; set; } = -1;

        private void DisposeGpu()
        {
            if (_gpu == null) return;
            lock (GpuGate) _gpu.Dispose();
            _gpu = null;
        }

        private GpuState? OpenGpu()
        {
            if (_gpu != null) return _gpu;
            OpenCLDeviceInfo? device = OpenCL.SelectDevice(GpuAcceptsCpuDevice);
            if (device == null)
            {
                GpuError = OpenCL.Refusal ?? "no OpenCL graphics card";
                return null;
            }
            OpenCLRuntime? runtime = null;
            if (GpuSourceForTests != null) runtime = new OpenCLRuntime(device, GpuSourceForTests, "-cl-std=CL1.2");
            else if (!GpuPrograms.TryGetValue(device.Device, out runtime))
            {
                runtime = new OpenCLRuntime(device, MatterKernels.Source, "-cl-std=CL1.2");
                // All the kernels now: a driver may refuse one only here, and nothing is at stake yet.
                foreach (string name in new[] { "matter_step", "matter_gather", "matter_scatter", "matter_cells", "matter_contacts", "matter_reduce", "fill_int" })
                    runtime.Kernel(name);
                GpuPrograms[device.Device] = runtime;
            }
            GpuDevice = device.Name;
            return _gpu = new GpuState { Runtime = runtime };
        }

        // Runs up to maxSteps substeps on the device. False when the world, or the device, is not fit.
        private bool TryGpuBatch(float left, int maxSteps, out int steps, out double done)
        {
            steps = 0; done = 0;
            LastStepOnGpu = false;
            if (!_useGpu || GpuBlocker() != null) return false;
            float dt = StableTimeStep;
            int count = (int)Math.Min(maxSteps, Math.Ceiling(left / (double)dt - 1e-3));
            if (count < 1) count = 1;
            // A detonation is the host's: stop before the substep that sets it off.
            if (_detonations.Count > 0) count = (int)Math.Min(count, Math.Max(0, (_nextDetonation - _time) / dt - 0.5));
            if (count < 1) return false;
            try
            {
                lock (GpuGate)
                {
                    GpuState? g = OpenGpu();
                    if (g == null) return false;
                    RunGpuBatch(g, dt, left, count, out steps, out done);
                }
            }
            catch (Exception e) when (e is OpenCLException || e is DllNotFoundException || e is EntryPointNotFoundException)
            {
                // Nothing of the batch has reached the host arrays, but for the particles of moving joints:
                // those go back to what was sent, and the processor carries on from there.
                if (_gpu != null) UndoJointSteps(_gpu);
                GpuError = e.Message;
                _useGpu = false;
                try { DisposeGpu(); }
                catch (OpenCLException) { _gpu = null; }
                steps = 0; done = 0;
                return false;
            }
            LastStepOnGpu = true;
            return true;
        }

        private void RunGpuBatch(GpuState g, float dt, float left, int count, out int executed, out double simulated)
        {
            OpenCLRuntime rt = g.Runtime;
            int n = _count;
            _sleepSteps = (int)Math.Min(4000, Math.Max(400, 0.2f / (0.3f * _h / _c)));
            _dt = dt;

            int slots = 1;
            for (int i = 0; i < n; i++)
                if (_nBonds[i] > slots && Alive(i)) slots = _nBonds[i];
            g.Ensure(n, slots, _maxContacts, _used.Count, _ignored.Count);
            GpuBatches++;
            if (GpuBatches == GpuFaultAtBatch) throw new OpenCLException("injected fault", -5);

            int chunks = (n + ChunkSize - 1) >> ChunkShift;
            _packChunk ??= PackChunk;
            _workers.Run(_packChunk, chunks, n / ParticlesPerThread - 1);
            Upload(g, n, slots, dt);
            g.Scraped.Clear();
            BuildContacts(g, n, 0);

            var done = 0;
            bool hostEvents = false, rebuild = false;
            IntPtr step = rt.Kernel("matter_step");
            SetStepArguments(g, step);
            var watch = new System.Diagnostics.Stopwatch();
            // Joints are the host's: while any moves, the queue waits after every substep for them.
            int held = ListJointParticles(g, n);
            bool jointsDone = false, woke = false;
            while (done < count && !hostEvents && !woke)
            {
                if (rebuild) { BuildContacts(g, n, done & 1); GpuRebuilds++; rebuild = false; }
                // The queue is handed over every few substeps, so that no command buffer keeps the
                // card for long (the desktop is drawn by the same card).
                int run = Math.Min(count - done, held > 0 ? 1 : 32);
                jointsDone = false;
                watch.Restart();
                g.Global[0] = (nuint)n;
                for (int k = 0; k < run; k++)
                {
                    int s = done + k;
                    bool even = (s & 1) == 0;
                    rt.SetArg(step, 2, even ? g.PosA : g.PosB); rt.SetArg(step, 3, even ? g.VelA : g.VelB);
                    rt.SetArg(step, 4, even ? g.PosB : g.PosA); rt.SetArg(step, 5, even ? g.VelB : g.VelA);
                    rt.SetArg(step, 22, s);
                    rt.SetArg(step, 23, StepLength(dt, left, count, s));
                    rt.Launch(step, g.Global);
                    if ((k + 1) % g.FlushEvery == 0) rt.Flush();
                }
                if (held > 0)
                {
                    IntPtr gather = rt.Kernel("matter_gather");
                    bool odd = (done & 1) == 0;   // the buffers substep 'done' wrote
                    var a = new[] { g.List, odd ? g.PosB : g.PosA, odd ? g.VelB : g.VelA, g.JointPos, g.JointVel };
                    for (int k = 0; k < a.Length; k++) rt.SetArg(gather, k, a[k]);
                    g.Global[0] = (nuint)held;
                    rt.Launch(gather, g.Global);
                }
                rt.ReadRange(g.Ctl, g.Control, 0, 4);
                if (g.Control[3] > 0) DrainScrapes(g);
                int halt = Math.Min(g.Control[0], g.Control[1]);
                int ran = halt == Never ? run : halt - done + 1;
                // About three milliseconds of work to a command buffer.
                double each = watch.Elapsed.TotalMilliseconds / Math.Max(1, ran);
                g.FlushEvery = (int)Math.Clamp(3.0 / Math.Max(each, 1e-3), 1, 16);
                if (halt == Never) done += run;
                else
                {
                    done = halt + 1;
                    hostEvents = g.Control[0] <= halt;
                    if (!hostEvents)
                    {
                        rebuild = true;
                        g.Control[1] = Never;
                        rt.WriteRange(g.Ctl, g.Control, 0, 4);
                    }
                }
                // After the last substep of the batch the joints run in Apply, after the host's own work.
                if (held > 0 && !hostEvents && done < count)
                {
                    int awake = _awakeCount;
                    StepJointsOnDevice(g, held, (done & 1) == 1, StepLength(dt, left, count, done - 1));
                    jointsDone = true;
                    woke = _awakeCount != awake;
                }
            }

            double time = 0;
            for (int s = 0; s < done; s++) time += StepLength(dt, left, count, s);
            // The state is in the buffers substep done - 1 wrote: from here on those are the first.
            if ((done & 1) != 0) { (g.PosA, g.PosB) = (g.PosB, g.PosA); (g.VelA, g.VelB) = (g.VelB, g.VelA); }
            Download(g, n, slots);
            _jointsOnDevice = 0;
            if (g.Times.Length < done) g.Times = new float[Math.Max(done, 256)];
            for (int s = 0; s < done; s++) g.Times[s] = StepLength(dt, left, count, s);
            Apply(g, n, slots, done, StepLength(dt, left, count, done - 1), time, jointsDone);
            executed = done;
            simulated = time;
        }

        // Takes what the substeps run so far have written of fast contacts, and empties the buffer for the next.
        private void DrainScrapes(GpuState g)
        {
            int written = g.Control[3], held = Math.Min(written, ScrapeRoom);
            if (g.HScrapes.Length == 0) g.HScrapes = new Float4[4 * ScrapeRoom];
            g.Runtime.ReadRange(g.Scrapes, g.HScrapes, 0, 4 * held);
            // With no room left the last substep is only partly told: leave it out, the same each time.
            float last = float.MaxValue;
            if (written > ScrapeRoom)
            {
                last = 0;
                for (int k = 0; k < held; k++) last = Math.Max(last, g.HScrapes[4 * k].X);
            }
            for (int k = 0; k < held; k++)
                if (g.HScrapes[4 * k].X < last)
                    for (int c = 0; c < 4; c++) g.Scraped.Add(g.HScrapes[4 * k + c]);
            g.Control[3] = 0;
            g.Runtime.WriteRange(g.Ctl, g.Control, 3, 1);
        }

        // The particles that joints in motion read or push: their patches, and for motors and torsion
        // springs the whole of the bodies they turn.
        private int ListJointParticles(GpuState g, int n)
        {
            int held = 0;
            void Add(int i)
            {
                if (g.Listed[i] || !g.Integrated[i]) return;
                g.Listed[i] = true;
                g.HList[held++] = i;
            }
            Array.Clear(g.Listed, 0, n);
            foreach (JointData data in _joints)
            {
                MatterJoint joint = data.Joint;
                if (joint.Broken) continue;
                bool drive = joint.Kind == MatterJointKind.Motor || joint.Kind == MatterJointKind.Torsion;
                if (!PatchAwake(data.A) && !PatchAwake(data.B) && !(joint.Kind == MatterJointKind.Motor && joint.TargetSpeed != 0)
                    && !(joint.Kind == MatterJointKind.Torsion && (joint.RestAngle != data.SeenRest || joint.Stiffness != data.SeenStiffness)))
                    continue;
                foreach (Patch patch in new[] { data.A, data.B })
                {
                    foreach (int i in patch.Index) Add(i);
                    if (drive && patch.Body >= 0)
                        foreach (int i in _bodies[patch.Body].Particles)
                            if (_body[i] == patch.Body) Add(i);
                }
            }
            if (held > 0) g.Runtime.WriteRange(g.List, g.HList, 0, held);
            return held;
        }

        private int _jointsOnDevice;

        private void UndoJointSteps(GpuState g)
        {
            for (int k = 0; k < _jointsOnDevice; k++)
            {
                int i = g.HList[k];
                Float4 p = g.HPos[i], v = g.HVel[i], o = g.HOrg[i];
                ref Node node = ref _node[i];
                node.X = (double)o.X + p.X; node.Y = (double)o.Y + p.Y; node.Z = (double)o.Z + p.Z;
                node.VX = v.X; node.VY = v.Y; node.VZ = v.Z;
            }
            _jointsOnDevice = 0;
        }

        // The host's joints on what the device wrote for their particles, and the result back.
        private void StepJointsOnDevice(GpuState g, int held, bool secondBuffer, float dt)
        {
            OpenCLRuntime rt = g.Runtime;
            rt.ReadRange(g.JointPos, g.HJointPos, 0, held);
            rt.ReadRange(g.JointVel, g.HJointVel, 0, held);
            for (int k = 0; k < held; k++)
            {
                int i = g.HList[k];
                Float4 p = g.HJointPos[k], v = g.HJointVel[k], o = g.HOrg[i];
                ref Node node = ref _node[i];
                node.X = (double)o.X + p.X; node.Y = (double)o.Y + p.Y; node.Z = (double)o.Z + p.Z;
                node.VX = v.X; node.VY = v.Y; node.VZ = v.Z;
            }
            _dt = dt;
            _jointsOnDevice = held;
            StepJoints(dt);
            for (int k = 0; k < held; k++)
            {
                int i = g.HList[k];
                ref Node node = ref _node[i];
                Float4 o = g.HOrg[i];
                g.HJointPos[k] = new Float4((float)(node.X - o.X), (float)(node.Y - o.Y), (float)(node.Z - o.Z), g.HJointPos[k].W);
                g.HJointVel[k] = new Float4(node.VX, node.VY, node.VZ, g.HJointVel[k].W);
            }
            if (GpuBatches == GpuFaultInJoints) throw new OpenCLException("injected fault", -5);
            rt.WriteRange(g.JointPos, g.HJointPos, 0, held);
            rt.WriteRange(g.JointVel, g.HJointVel, 0, held);
            IntPtr scatter = rt.Kernel("matter_scatter");
            var a = new[] { g.List, g.JointPos, g.JointVel, secondBuffer ? g.PosB : g.PosA, secondBuffer ? g.VelB : g.VelA };
            for (int n = 0; n < a.Length; n++) rt.SetArg(scatter, n, a[n]);
            g.Global[0] = (nuint)held;
            rt.Launch(scatter, g.Global);
        }

        // The last substep of a call may be shorter than the others.
        private static float StepLength(float dt, float left, int count, int s)
        {
            if (s < count - 1) return dt;
            float rest = (float)(left - (double)dt * s);
            return rest > 0 && rest < dt ? rest : dt;
        }

        private void PackChunk(int c)
        {
            GpuState g = _gpu!;
            int n = _count, end = Math.Min(n, (c + 1) << ChunkShift);
            // Positions are sent from the nearest point of a grid: it depends on the position alone,
            // so a particle the host left alone packs to the very bits the device holds.
            double cell = Math.Pow(2, Math.Ceiling(Math.Log(2 * _h, 2))), perCell = 1 / cell;
            for (int i = c << ChunkShift; i < end; i++)
            {
                ref Node a = ref _node[i];
                float ox = (float)(Math.Round(a.X * perCell) * cell), oy = (float)(Math.Round(a.Y * perCell) * cell),
                    oz = (float)(Math.Round(a.Z * perCell) * cell);
                g.HOrg[i] = new Float4(ox, oy, oz, _soft[i]);
                // What is left of the position, and all motion, is in pos.
                g.HPos[i] = new Float4((float)(a.X - ox), (float)(a.Y - oy), (float)(a.Z - oz), a.T);
                int body = _body[i];
                bool together = body >= 0 && body < _bodies.Count && _bodies[body].Together;
                int bits = _mx[i] | _state[i] << 10 | (together ? 1 << 18 : 0) | (_detTime[i] != float.MaxValue ? 1 << 19 : 0);
                g.HVel[i] = new Float4(a.VX, a.VY, a.VZ, bits);
                g.HPrm[i] = new Float4(_mass[i], _invMass[i], _heatCapacity[i], _anySized ? _size[i] : 0);
                int bonds = Alive(i) ? _nBonds[i] : 0;
                g.HMeta[i] = new Int4 { X = bonds, Y = _uid[i], Z = body, W = _cracked[i] ? -1 : Never };
                // Z: the substep in which a particle walled in by its bonds was laid bare.
                g.HWork[i] = new Int4 { X = _quiet[i], Z = Alive(i) && Interior(i) ? Never : -1 };
                g.Integrated[i] = IsAwake(_state[i]);
                int first = i * _slots;
                for (int s = 0; s < bonds; s++)
                {
                    Bond b = _bonds[first + s];
                    g.HBonds[s * n + i] = new Int4 { X = b.J, Y = Bits(b.Rest, 0), Z = Bits(b.Strength, 0), W = Bits(b.Plastic, 0) };
                }
            }
        }

        private static int Bits(float value, int _) => BitConverter.SingleToInt32Bits(value);

        private void Upload(GpuState g, int n, int slots, float dt)
        {
            OpenCLRuntime rt = g.Runtime;
            Vector3 gravity = Settings.Gravity, wind = Settings.Wind;
            if (_dim == 2) { gravity.Z = 0; wind.Z = 0; }
            float moved = SkinFactor * _h * 0.5f;
            var min = Settings.BoundsMin;
            var max = Settings.BoundsMax;
            g.P[0] = new GpuParams
            {
                H = _h, C = _c, GX = gravity.X, GY = gravity.Y, GZ = gravity.Z, WX = wind.X, WY = wind.Y, WZ = wind.Z,
                GLength = gravity.Length(), Air = Math.Max(0, Settings.AirDensity), MaxSpeed = _maxSpeed,
                ThermalScale = Settings.ThermalRateScale, MaxDiffusion = _maxDiffusion,
                MinX = min.X, MinY = min.Y, MinZ = min.Z, MaxX = max.X, MaxY = max.Y, MaxZ = max.Z,
                Ground = Settings.GroundFriction, Moved2 = moved * moved, InvCell = _inverseCell,
                N = n, MaxSlots = slots, MaxContacts = _maxContacts, Materials = _used.Count, Dim = _dim,
                FullBonds = FullBonds, Solid = (int)Settings.SolidBounds, AllowSleep = Settings.AllowSleeping ? 1 : 0,
                SleepSteps = _sleepSteps, Sized = _anySized ? 1 : 0, AnySoft = _anySoft ? 1 : 0,
                BucketMask = g.Table - 1, Ignored = _ignored.Count, Tracing = Tracing ? 1 : 0,
            };
            rt.WriteRange(g.Params, g.P, 0, 1);
            bool all = GpuSendAll || g.HeldN != n || g.HeldSlots < slots;
            (g.HeldN, g.HeldSlots) = (n, all ? slots : g.HeldSlots);
            // The second buffers hold what the first do for every particle that is not integrated.
            // One that has just stopped being may differ between them: send it again.
            for (int i = 0; i < n; i++)
            {
                if (g.WasIntegrated[i] && !g.Integrated[i]) g.MPos[i].W = g.MVel[i].W = float.NaN;
                g.WasIntegrated[i] = g.Integrated[i];
            }
            Send(rt, g.Org, g.HOrg, g.MOrg, 0, n, all);
            Send(rt, g.PosA, g.HPos, g.MPos, 0, n, all, g.PosB);
            Send(rt, g.VelA, g.HVel, g.MVel, 0, n, all, g.VelB);
            Send(rt, g.Prm, g.HPrm, g.MPrm, 0, n, all);
            Send(rt, g.Meta, g.HMeta, g.MMeta, 0, n, all);
            Send(rt, g.Work, g.HWork, g.MWork, 0, n, all);
            for (int s = 0; s < slots; s++) Send(rt, g.Bonds, g.HBonds, g.MBonds, s * n, n, all);
            // What the substeps only add to starts empty.
            rt.FillInt(g.Impact, 0, 4 * n);
            rt.FillInt(g.StrikeOn, 0, 4 * n);
            rt.FillInt(g.StrikeSpeed, 0, 4 * n);
            rt.FillInt(g.Wake, 0, n);
            rt.FillInt(g.Acc, 0, 12 * n);
            rt.WriteRange(g.Pairs, _pairs, 0, _pairs.Length);
            var info = new GpuInfo[_used.Count];
            for (int m = 0; m < info.Length; m++)
            {
                ref MaterialInfo d = ref _info[m];
                info[m] = new GpuInfo
                {
                    Restitution = d.Restitution, Trigger = d.Trigger, Notch = d.Notch,
                    Flags = (d.Explosive ? 1 : 0) | (d.Metal ? 2 : 0) | (d.Shard > 0 || d.Dice > 0 ? 4 : 0) | (d.Hard ? 8 : 0)
                        | (d.Crumbles ? 16 : 0) | (d.Cullet ? 32 : 0) | (d.Splinters ? 64 : 0),
                };
            }
            rt.WriteRange(g.Info, info, 0, info.Length);
            if (_ignored.Count > 0)
            {
                var pairs = new long[_ignored.Count];
                int k = 0;
                // Int2 (lower, higher) as the kernel reads it: low word first.
                foreach (long pair in _ignored) pairs[k++] = (long)(((ulong)pair >> 32) | ((ulong)pair << 32));
                Array.Sort(pairs);
                rt.WriteRange(g.Ignored, pairs, 0, pairs.Length);
            }
            g.Control[0] = g.Control[1] = Never;
            g.Control[2] = g.Control[3] = 0;
            rt.WriteRange(g.Ctl, g.Control, 0, 4);
        }

        private void BuildContacts(GpuState g, int n, int parity)
        {
            OpenCLRuntime rt = g.Runtime;
            IntPtr pos = parity == 0 ? g.PosA : g.PosB, vel = parity == 0 ? g.VelA : g.VelB;
            g.Global[0] = (nuint)n;
            rt.FillInt(g.Head, -1, g.Table);
            rt.FillInt(g.ContactCount, 0, n);
            IntPtr cells = rt.Kernel("matter_cells");
            var a = new[] { g.Params, g.Org, pos, vel, g.Head, g.Next, g.Cell };
            for (int k = 0; k < a.Length; k++) rt.SetArg(cells, k, a[k]);
            rt.Launch(cells, g.Global);
            IntPtr contacts = rt.Kernel("matter_contacts");
            a = new[] { g.Params, g.Org, pos, vel, g.Bonds, g.Meta, g.Head, g.Next, g.Cell, g.Contacts, g.ContactCount, g.Ref, g.Ignored };
            for (int k = 0; k < a.Length; k++) rt.SetArg(contacts, k, a[k]);
            rt.Launch(contacts, g.Global);
            rt.Flush();
        }

        private static void SetStepArguments(GpuState g, IntPtr step)
        {
            var a = new[] { g.Params, g.Org, g.PosA, g.VelA, g.PosB, g.VelB, g.Prm, g.Bonds, g.Meta, g.Work, g.Contacts, g.ContactCount,
                g.Pairs, g.Info, g.Ref, g.Acc, g.Impact, g.StrikeOn, g.StrikeSpeed, g.Wake, g.Ctl, g.Scrapes };
            for (int k = 0; k < a.Length; k++) g.Runtime.SetArg(step, k, a[k]);
        }

        private static ReadOnlySpan<byte> Bytes<T>(T[] data, int start, int count) where T : unmanaged =>
            MemoryMarshal.AsBytes(new ReadOnlySpan<T>(data, start, count));

        // Sends the blocks of n values from offset that differ from what the device holds, neighbouring
        // ones together, and notes that it holds them now.
        private void Send<T>(OpenCLRuntime rt, IntPtr buffer, T[] now, T[] held, int offset, int n, bool all, IntPtr second = default)
            where T : unmanaged
        {
            int from = -1;
            for (int at = 0; ; at += SendBlock)
            {
                bool differs = at < n
                    && (all || !Bytes(now, offset + at, Math.Min(SendBlock, n - at)).SequenceEqual(Bytes(held, offset + at, Math.Min(SendBlock, n - at))));
                if (differs && from < 0) from = at;
                else if (!differs && from >= 0)
                {
                    int count = Math.Min(at, n) - from;
                    Array.Copy(now, offset + from, held, offset + from, count);
                    rt.WriteRange(buffer, held, offset + from, count);
                    if (second != default) rt.WriteRange(second, held, offset + from, count);
                    GpuBytesSent += count * (long)Bytes(held, 0, 1).Length * (second != default ? 2 : 1);
                    from = -1;
                }
                if (at >= n) break;
            }
        }

        private void Read<T>(OpenCLRuntime rt, IntPtr buffer, T[] data, int count) where T : unmanaged
        {
            rt.ReadRange(buffer, data, 0, count);
            GpuBytesRead += count * (long)Bytes(data, 0, 1).Length;
        }

        // Positions, velocities and the counters of every particle; the rest only if a substep
        // said it wrote it.
        private void Download(GpuState g, int n, int slots)
        {
            OpenCLRuntime rt = g.Runtime;
            int changed = g.Control[2];
            Read(rt, g.PosA, g.MPos, n);
            Read(rt, g.VelA, g.MVel, n);
            Read(rt, g.Work, g.MWork, n);
            if ((changed & ChangedBonds) != 0)
            {
                Read(rt, g.Meta, g.MMeta, n);
                Read(rt, g.Bonds, g.MBonds, n * slots);
            }
            if ((changed & ChangedImpact) != 0) Read(rt, g.Impact, g.HImpact, n);
            else Array.Clear(g.HImpact, 0, n);
            if ((changed & ChangedStrikes) != 0)
            {
                Read(rt, g.StrikeOn, g.HStrikeOn, n);
                Read(rt, g.StrikeSpeed, g.HStrikeSpeed, n);
            }
            else Array.Clear(g.HStrikeSpeed, 0, n);
            if ((changed & ChangedWake) != 0) Read(rt, g.Wake, g.HWake, n);
            else Array.Clear(g.HWake, 0, n);

            // The impulses, for the ledger, are added up on the device.
            int blocks = (n + SumBlock - 1) / SumBlock;
            IntPtr reduce = rt.Kernel("matter_reduce");
            rt.SetArg(reduce, 0, g.Acc); rt.SetArg(reduce, 1, g.Sums); rt.SetArg(reduce, 2, n);
            g.Global[0] = (nuint)(3 * blocks);
            rt.Launch(reduce, g.Global);
            Read(rt, g.Sums, g.HSums, 3 * blocks);
            for (int b = 0; b < blocks; b++)
            {
                Float4 bounds = g.HSums[3 * b], supports = g.HSums[3 * b + 1], drag = g.HSums[3 * b + 2];
                _ledger.ImpulseBounds.Add(bounds.X, bounds.Y, bounds.Z);
                _ledger.ImpulseSupports.Add(supports.X, supports.Y, supports.Z);
                _ledger.ImpulseDrag.Add(drag.X, drag.Y, drag.Z);
            }
        }

        // Takes the result of a batch and does what the host does after a substep.
        private void Apply(GpuState g, int n, int slots, int done, float dt, double time, bool jointsDone)
        {
            long before = _steps;
            _dt = dt;
            _time += time;
            _steps += done;
            GpuSteps += done;

            _activeCount = 0;
            int chunks = (n + ChunkSize - 1) >> ChunkShift;
            for (int c = 0; c < chunks; c++)
            {
                if (_chunkAwake[c] <= 0) continue;
                _activeChunks[_activeCount++] = c;
                Chunk q = _chunks[c] ??= new Chunk();
                q.Broken.Clear(); q.Wake.Clear(); q.Sleep.Clear(); q.Kill.Clear(); q.Trigger.Clear(); q.Strikes.Clear(); q.Scrapes.Clear();
                q.EventCount = 0; q.MaxSpeed2 = 0; q.Moved = false;
                q.GX = q.GY = q.GZ = q.BX = q.BY = q.BZ = q.SX = q.SY = q.SZ = q.DX = q.DY = q.DZ = 0;
            }

            Vector3 gravity = Settings.Gravity;
            if (_dim == 2) gravity.Z = 0;
            _cracks.Clear();
            _wakes.Clear();
            for (int a = 0; a < _activeCount; a++)
            {
                int c = _activeChunks[a], end = Math.Min(n, (c + 1) << ChunkShift);
                Chunk q = _chunks[c];
                for (int i = c << ChunkShift; i < end; i++)
                {
                    if (!g.Integrated[i]) continue;
                    Float4 p = g.MPos[i], v = g.MVel[i], o = g.HOrg[i];
                    ref Node node = ref _node[i];
                    node.X = (double)o.X + p.X; node.Y = (double)o.Y + p.Y; node.Z = (double)o.Z + p.Z;
                    node.T = p.W; node.VX = v.X; node.VY = v.Y; node.VZ = v.Z;
                    _next[i] = node;
                    float speed2 = v.X * v.X + v.Y * v.Y + v.Z * v.Z;
                    if (speed2 > q.MaxSpeed2) q.MaxSpeed2 = speed2;
                    _quiet[i] = g.MWork[i].X;

                    double mass = _mass[i];
                    q.GX += mass * gravity.X * time; q.GY += mass * gravity.Y * time; q.GZ += mass * gravity.Z * time;

                    int flags = g.MWork[i].Y;
                    if ((flags & (FlagBroke | FlagChanged)) != 0) TakeBonds(g, n, i, flags, q);
                    int crackAt = g.MMeta[i].W;
                    if (crackAt >= 0 && crackAt != Never) _cracks.Add((crackAt, i));
                    if ((flags & FlagKill) != 0) q.Kill.Add(i);
                    if ((flags & FlagTrigger) != 0) q.Trigger.Add(i);
                    if ((flags & FlagSleep) != 0 && _quiet[i] >= _sleepSteps) q.Sleep.Add(i);
                    if (_anySized)
                        for (int k = 0; k < StrikesKept; k++)
                        {
                            float blow = k == 0 ? g.HStrikeSpeed[i].X : k == 1 ? g.HStrikeSpeed[i].Y : k == 2 ? g.HStrikeSpeed[i].Z : g.HStrikeSpeed[i].W;
                            if (!(blow > 0)) break;
                            Int4 on = g.HStrikeOn[i];
                            q.Strikes.Add((i, k == 0 ? on.X : k == 1 ? on.Y : k == 2 ? on.Z : on.W, blow));
                        }
                }
            }
            // Cracks in the order in which they appeared, as the substeps would have applied them.
            _cracks.Sort();
            foreach (var (_, i) in _cracks)
                if (!_cracked[i]) Crack(i);
            for (int i = 0; i < n; i++)
                if (g.HWake[i] != 0) _wakes.Add(i);
            if (_wakes.Count > 0 && _activeCount > 0) _chunks[_activeChunks[0]].Wake.AddRange(_wakes);

            // Sounds and sparks of the hardest blows.
            for (int a = 0; a < _activeCount; a++)
            {
                int c = _activeChunks[a], end = Math.Min(n, (c + 1) << ChunkShift);
                Chunk q = _chunks[c];
                for (int i = c << ChunkShift; i < end && q.EventCount < q.Events.Length; i++)
                {
                    Float4 hit = g.HImpact[i];
                    if (!(hit.X > 0) || !IsAwake(_state[i])) continue;
                    bool spark = hit.Z > 0 && Sparking(MatterMaterials.ByIndex(_mat[i]), MatterMaterials.ByIndex(_mat[(int)hit.Y])) != null;
                    q.Events[q.EventCount++] = new MatterEvent
                    {
                        Kind = spark ? MatterEventKind.Spark : MatterEventKind.Impact,
                        Position = (Position(i) + Position((int)hit.Y)) * 0.5f,
                        Velocity = Velocity(i), Intensity = hit.X, Material = _mat[i],
                    };
                }
            }

            // Grid and views follow the new positions; the host's contact lists are made again when it next steps.
            for (int a = 0; a < _activeCount; a++)
            {
                int c = _activeChunks[a], end = Math.Min(n, (c + 1) << ChunkShift);
                for (int i = c << ChunkShift; i < end; i++)
                {
                    if (!IsAwake(_state[i])) continue;
                    GridUpdate(i);
                    _refX[i] = (float)_node[i].X; _refY[i] = (float)_node[i].Y; _refZ[i] = (float)_node[i].Z;
                }
            }
            _fresh.Clear();
            _exposed.Clear();
            ApplyQueued();
            _listDirty = true;
            ApplyDeviceScrapes(g, n, done, before, _time - time);

            int slow = (int)(Multiples(before + done - 1, 16) - Multiples(before - 1, 16));
            if (slow > 0) SlowPass(dt * 16 * slow);
            if (!jointsDone) StepJoints(dt);
            long rests = Multiples(before + done, 32) - Multiples(before, 32);
            for (long k = 0; k < rests; k++) RestBodies();
        }

        // The fast contacts the substeps saw, put in the order of the processor whatever order the device
        // wrote them in: by substep, particle, then partner, the floor last; no more to a chunk than there.
        private void ApplyDeviceScrapes(GpuState g, int n, int done, long before, double start)
        {
            List<Float4> a = g.Scraped;
            int count = a.Count / 4;
            if (count == 0 || !Tracing) return;
            var keys = new (int Step, int I, int J, int At)[count];
            for (int k = 0; k < count; k++)
            {
                Float4 head = a[4 * k];
                int j = (int)head.Z;
                keys[k] = ((int)head.X, (int)head.Y, j < 0 ? int.MaxValue : j, k);
            }
            Array.Sort(keys);

            double time = _time;
            long steps = _steps;
            float dt = _dt;
            int at = 0, chunk = -1, kept = 0;
            double now = start;
            for (int s = 0; s < done && at < count; s++)
            {
                now += g.Times[s];
                _time = now; _steps = before + s + 1; _dt = g.Times[s];
                for (chunk = -1; at < count && keys[at].Step == s; at++)
                {
                    int i = keys[at].I, k = keys[at].At;
                    if (i >> ChunkShift != chunk) { chunk = i >> ChunkShift; kept = 0; }
                    int j = keys[at].J == int.MaxValue ? -1 : keys[at].J;
                    if (kept++ >= ScrapeLimit || (uint)i >= (uint)n || j >= n || !Alive(i) || j >= 0 && !Alive(j)) continue;
                    Float4 head = a[4 * k], v = a[4 * k + 1], p = a[4 * k + 2], q = a[4 * k + 3];
                    var pi = new Vector3(g.HOrg[i].X + p.X, g.HOrg[i].Y + p.Y, g.HOrg[i].Z + p.Z);
                    var pj = j < 0 ? default : new Vector3(g.HOrg[j].X + q.X, g.HOrg[j].Y + q.Y, g.HOrg[j].Z + q.Z);
                    if (j >= 0)
                    {
                        // The surface has moved on since: the contact goes with it.
                        bool first = q.W > p.W;
                        Vector3 moved = Position(first ? i : j) - (first ? pi : pj);
                        pi += moved; pj += moved;
                    }
                    Follow(new Scrape(i, j, head.W, v.W, new Vector3(v.X, v.Y, v.Z)), pi, pj, p.W, q.W);
                }
            }
            _time = time; _steps = steps; _dt = dt;
        }

        // How many multiples of a step count lie in 0..last.
        private static long Multiples(long last, int of) => last < 0 ? 0 : last / of + 1;

        // The bonds of one particle as the device left them; a partner that is not integrated gets
        // the same state on its end.
        private void TakeBonds(GpuState g, int n, int i, int flags, Chunk q)
        {
            int first = i * _slots;
            bool broke = false;
            for (int s = 0; s < _nBonds[i]; s++)
            {
                Int4 slot = g.MBonds[s * n + i];
                ref Bond b = ref _bonds[first + s];
                float rest = BitConverter.Int32BitsToSingle(slot.Y), plastic = BitConverter.Int32BitsToSingle(slot.W);
                if (b.J == slot.X && b.Rest == rest && b.Plastic == plastic) continue;
                b.J = slot.X; b.Rest = rest; b.Plastic = plastic;
                int j = slot.X < 0 ? ~slot.X : slot.X;
                if (slot.X < 0) broke = true;
                if (!IsAwake(_state[j]))
                {
                    MirrorBond(j, i, ref b);
                    if (slot.X < 0) q.Broken.Add(j);
                }
            }
            if (broke) q.Broken.Add(i);
        }
#endif
    }
}
