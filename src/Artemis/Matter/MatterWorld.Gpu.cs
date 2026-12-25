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
    // Substeps on a graphics card through OpenCL. The host arrays stay the state of the world:
    // a batch copies them to the device, runs many substeps there and copies the result back.
    // The device does what every substep does (bonds, contacts, integration, contact lists); it
    // stops a batch at the first substep after which the host has something to do (a particle to
    // wake, a pane to shatter, a particle to remove), and the host does it with its own code. Joints
    // stay on the host as well: while one moves, the particles it needs come back after every substep.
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

        /// <summary>Why the graphics card cannot take the next substeps, or null when it can.</summary>
        public string? GpuBlocker()
        {
#if NETSTANDARD2_1
            return "OpenCL is not supported on .NET Standard 2.1";
#else
            if (GpuError != null) return GpuError;
            if (_awakeCount < GpuMinParticles) return "few particles in motion";
            if (_gasCount > 0) return "explosion gas";
            if (_flows.Length > 0) return "jets or wind";
            if (_used.Count > 1023) return "too many materials";
            for (int i = 0; i < _count; i++)
                if ((_state[i] & LiquidBit) != 0 && IsAwake(_state[i])) return "moving liquid";
            return null;
#endif
        }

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
            public int BucketMask, Ignored;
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
            public IntPtr Pairs, Info, Ref, Acc, Impact, StrikeOn, StrikeSpeed, Wake, Ctl, Head, Next, Cell, Ignored;
            public readonly GpuParams[] P = new GpuParams[1];
            public readonly int[] Control = new int[4];
            public readonly nuint[] Global = new nuint[1];
            public Float4[] HOrg = Array.Empty<Float4>(), HPos = Array.Empty<Float4>(), HVel = Array.Empty<Float4>(), HPrm = Array.Empty<Float4>();
            public Float4[] HAcc = Array.Empty<Float4>(), HImpact = Array.Empty<Float4>(), HStrikeSpeed = Array.Empty<Float4>();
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
                    HOrg = new Float4[c]; HPos = new Float4[c]; HVel = new Float4[c]; HPrm = new Float4[c];
                    HAcc = new Float4[c * 3]; HImpact = new Float4[c]; HStrikeSpeed = new Float4[c];
                    HMeta = new Int4[c]; HWork = new Int4[c]; HStrikeOn = new Int4[c];
                    HWake = new int[c];
                    Integrated = new bool[c]; Listed = new bool[c]; HList = new int[c];
                    HJointPos = new Float4[c]; HJointVel = new Float4[c];
                    List = Buffer(c * 4L); JointPos = Buffer(c * 16L); JointVel = Buffer(c * 16L);
                    Slots = 0;
                }
                if (slots > Slots)
                {
                    Release(ref Bonds);
                    Slots = slots;
                    Bonds = Buffer((long)Capacity * Slots * 16);
                    HBonds = new Int4[Capacity * Slots];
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
                Release(ref List); Release(ref JointPos); Release(ref JointVel);
                Capacity = 0; Slots = 0;
            }

            public void Dispose()
            {
                Free();
                Release(ref Pairs); Release(ref Info); Release(ref Ignored);
                Materials = 0;
            }
        }

        private GpuState? _gpu;
        private Action<int>? _packChunk;
        private readonly List<(int At, int Index)> _cracks = new List<(int, int)>();
        private readonly List<int> _wakes = new List<int>();
        private readonly int[] _impactEvents = new int[8];

        /// <summary>For tests: the batch with this number fails as if the driver had.</summary>
        internal long GpuFaultAtBatch { get; set; } = -1;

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
                GpuError = "no OpenCL graphics card";
                return null;
            }
            if (!GpuPrograms.TryGetValue(device.Device, out OpenCLRuntime? runtime))
                GpuPrograms[device.Device] = runtime = new OpenCLRuntime(device, MatterKernels.Source, "-cl-std=CL1.2");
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
                // Nothing of the batch has reached the host arrays: the processor carries on from there.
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
                    rt.SetArg(step, 21, s);
                    rt.SetArg(step, 22, StepLength(dt, left, count, s));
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
            Download(g, n, slots, done);
            Apply(g, n, slots, done, StepLength(dt, left, count, done - 1), time, jointsDone);
            executed = done;
            simulated = time;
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
            StepJoints(dt);
            for (int k = 0; k < held; k++)
            {
                int i = g.HList[k];
                ref Node node = ref _node[i];
                Float4 o = g.HOrg[i];
                g.HJointPos[k] = new Float4((float)(node.X - o.X), (float)(node.Y - o.Y), (float)(node.Z - o.Z), g.HJointPos[k].W);
                g.HJointVel[k] = new Float4(node.VX, node.VY, node.VZ, g.HJointVel[k].W);
            }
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
            for (int i = c << ChunkShift; i < end; i++)
            {
                ref Node a = ref _node[i];
                float ox = (float)a.X, oy = (float)a.Y, oz = (float)a.Z;
                g.HOrg[i] = new Float4(ox, oy, oz, _soft[i]);
                // The origin is the position to float precision; what is left of it, and all motion, is in pos.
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
                g.HImpact[i] = default;
                g.HStrikeSpeed[i] = default;
                g.HStrikeOn[i] = default;
                g.HWake[i] = 0;
                g.Integrated[i] = IsAwake(_state[i]);
                g.HAcc[i] = default; g.HAcc[n + i] = default; g.HAcc[2 * n + i] = default;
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
                BucketMask = g.Table - 1, Ignored = _ignored.Count,
            };
            rt.WriteRange(g.Params, g.P, 0, 1);
            rt.WriteRange(g.Org, g.HOrg, 0, n);
            rt.WriteRange(g.PosA, g.HPos, 0, n); rt.WriteRange(g.PosB, g.HPos, 0, n);
            rt.WriteRange(g.VelA, g.HVel, 0, n); rt.WriteRange(g.VelB, g.HVel, 0, n);
            rt.WriteRange(g.Prm, g.HPrm, 0, n);
            rt.WriteRange(g.Meta, g.HMeta, 0, n);
            rt.WriteRange(g.Work, g.HWork, 0, n);
            rt.WriteRange(g.Impact, g.HImpact, 0, n);
            rt.WriteRange(g.StrikeOn, g.HStrikeOn, 0, n);
            rt.WriteRange(g.StrikeSpeed, g.HStrikeSpeed, 0, n);
            rt.WriteRange(g.Wake, g.HWake, 0, n);
            rt.WriteRange(g.Acc, g.HAcc, 0, 3 * n);
            rt.WriteRange(g.Bonds, g.HBonds, 0, n * slots);
            rt.WriteRange(g.Pairs, _pairs, 0, _pairs.Length);
            var info = new GpuInfo[_used.Count];
            for (int m = 0; m < info.Length; m++)
            {
                ref MaterialInfo d = ref _info[m];
                info[m] = new GpuInfo
                {
                    Restitution = d.Restitution, Trigger = d.Trigger, Notch = d.Notch,
                    Flags = (d.Explosive ? 1 : 0) | (d.Metal ? 2 : 0) | (d.Shard > 0 || d.Dice > 0 ? 4 : 0) | (d.Hard ? 8 : 0)
                        | (d.Crumbles ? 16 : 0) | (d.Cullet ? 32 : 0),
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
                g.Pairs, g.Info, g.Ref, g.Acc, g.Impact, g.StrikeOn, g.StrikeSpeed, g.Wake, g.Ctl };
            for (int k = 0; k < a.Length; k++) g.Runtime.SetArg(step, k, a[k]);
        }

        private void Download(GpuState g, int n, int slots, int done)
        {
            OpenCLRuntime rt = g.Runtime;
            rt.ReadRange((done & 1) == 0 ? g.PosA : g.PosB, g.HPos, 0, n);
            rt.ReadRange((done & 1) == 0 ? g.VelA : g.VelB, g.HVel, 0, n);
            rt.ReadRange(g.Work, g.HWork, 0, n);
            rt.ReadRange(g.Meta, g.HMeta, 0, n);
            rt.ReadRange(g.Wake, g.HWake, 0, n);
            rt.ReadRange(g.Acc, g.HAcc, 0, 3 * n);
            rt.ReadRange(g.Impact, g.HImpact, 0, n);
            if (_anySized)
            {
                rt.ReadRange(g.StrikeOn, g.HStrikeOn, 0, n);
                rt.ReadRange(g.StrikeSpeed, g.HStrikeSpeed, 0, n);
            }
            bool bonds = false;
            for (int i = 0; i < n && !bonds; i++) bonds = (g.HWork[i].Y & (FlagBroke | FlagChanged)) != 0;
            if (bonds) rt.ReadRange(g.Bonds, g.HBonds, 0, n * slots);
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
                q.Broken.Clear(); q.Wake.Clear(); q.Sleep.Clear(); q.Kill.Clear(); q.Trigger.Clear(); q.Strikes.Clear();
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
                    Float4 p = g.HPos[i], v = g.HVel[i], o = g.HOrg[i];
                    ref Node node = ref _node[i];
                    node.X = (double)o.X + p.X; node.Y = (double)o.Y + p.Y; node.Z = (double)o.Z + p.Z;
                    node.T = p.W; node.VX = v.X; node.VY = v.Y; node.VZ = v.Z;
                    _next[i] = node;
                    float speed2 = v.X * v.X + v.Y * v.Y + v.Z * v.Z;
                    if (speed2 > q.MaxSpeed2) q.MaxSpeed2 = speed2;
                    _quiet[i] = g.HWork[i].X;

                    double mass = _mass[i];
                    q.GX += mass * gravity.X * time; q.GY += mass * gravity.Y * time; q.GZ += mass * gravity.Z * time;
                    Float4 bounds = g.HAcc[i], supports = g.HAcc[n + i], drag = g.HAcc[2 * n + i];
                    q.BX += bounds.X; q.BY += bounds.Y; q.BZ += bounds.Z;
                    q.SX += supports.X; q.SY += supports.Y; q.SZ += supports.Z;
                    q.DX += drag.X; q.DY += drag.Y; q.DZ += drag.Z;

                    int flags = g.HWork[i].Y;
                    if ((flags & (FlagBroke | FlagChanged)) != 0) TakeBonds(g, n, i, flags, q);
                    int crackAt = g.HMeta[i].W;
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
                    q.Events[q.EventCount++] = new MatterEvent
                    {
                        Kind = hit.Z > 0 ? MatterEventKind.Spark : MatterEventKind.Impact,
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

            int slow = (int)(Multiples(before + done - 1, 16) - Multiples(before - 1, 16));
            if (slow > 0) SlowPass(dt * 16 * slow);
            if (!jointsDone) StepJoints(dt);
            long rests = Multiples(before + done, 32) - Multiples(before, 32);
            for (long k = 0; k < rests; k++) RestBodies();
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
                Int4 slot = g.HBonds[s * n + i];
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
