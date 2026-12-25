using System;
using System.Collections.Generic;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter
{
    /// <summary>
    /// Bonded-particle solver for solids, grains, liquids, detonation gas and
    /// explosives in 2D or 3D. SI units, one particle spacing per world, explicit
    /// semi-implicit Euler integration with substeps.
    /// </summary>
    /// <remarks>
    /// Particle indices are stable for the life of a particle; the slot of a removed
    /// particle is reused. Only awake particles cost time. The solver is
    /// deterministic: the same calls give the same bits whatever the thread
    /// scheduling. Public methods must not be called concurrently, except
    /// <see cref="DrainEvents"/>. In 2D a particle is a prism one spacing thick, so
    /// masses, forces and energies are those of a slab of depth h.
    /// </remarks>
    public sealed partial class MatterWorld : IDisposable
    {
        private const int ChunkShift = 8;
        private const int ChunkSize = 1 << ChunkShift;
        private const float SkinFactor = 0.35f;
        private const float GasSolidRange = 1.8f;
        private const byte AliveBit = (byte)MatterState.Alive;
        private const byte GasBit = (byte)MatterState.Gas;
        private const byte LiquidBit = (byte)MatterState.Liquid;
        private const byte SkipBits = (byte)(MatterState.Fixed | MatterState.Sleeping);
        private const byte SleepBit = (byte)MatterState.Sleeping;

        // State of one particle that changes every substep; double buffered. For a
        // particle that is not integrated both buffers hold the same value.
        [StructLayout(LayoutKind.Sequential)]
        // Positions are double: in float, a slow particle far from the origin cannot
        // move at all (v dt drops below half an ulp) and jitters for ever.
        private struct Node
        {
            public double X, Y, Z;
            public float T, Gas;
            public float VX, VY, VZ, Padding;
        }

        // Every bond is stored on both ends with identical state.
        private struct Bond
        {
            public int J;          // partner index; ~partner once broken, until compaction
            public float Rest;     // current rest length, flows plastically
            public float Strength; // strength factor shared by both ends; negative = tension only
            public float Plastic;  // accumulated plastic strain
        }

        private readonly int _dim, _slots, _capacity, _maxContacts;
        private readonly float _h, _c, _cellVolume, _gasRange;
        private int _count, _awakeCount;
        private double _time;
        private long _steps;
        private int _nextUid;
        private readonly Stack<int> _free = new Stack<int>();

        private Node[] _node, _next;
        private readonly ushort[] _mat, _mx;           // registry index, world local index
        private readonly byte[] _state;
        private readonly bool[] _cracked;
        private readonly int[] _body, _uid, _nBonds, _nBonds0, _quiet;
        private readonly float[] _mass, _invMass, _heatCapacity, _soft, _detTime, _fuel, _age;
        private readonly Bond[] _bonds;
        private readonly int[] _chunkAwake, _activeChunks;
        private int _activeCount;

        // Public structure-of-arrays views, refreshed on demand per chunk.
        private readonly float[] _px, _py, _pz, _vx, _vy, _vz, _temp, _damage;
        private readonly bool[] _viewDirty;
        private bool _anyViewDirty;

        private readonly MatterWorkers _workers;

        /// <summary>Creates a world.</summary>
        public MatterWorld(MatterWorldSettings settings)
        {
            Settings = settings ?? throw new ArgumentNullException(nameof(settings));
            if (settings.Dimensions != 2 && settings.Dimensions != 3)
                throw new ArgumentException("Dimensions must be 2 or 3.", nameof(settings));
            if (!(settings.Spacing > 0) || !(settings.SoundSpeedLimit > 0) || settings.Capacity <= 0)
                throw new ArgumentException("Spacing, sound speed and capacity must be positive.", nameof(settings));

            _dim = settings.Dimensions;
            _h = settings.Spacing;
            _c = settings.SoundSpeedLimit;
            _capacity = settings.Capacity;
            _cellVolume = _dim == 2 ? (float)(Math.Sqrt(3) / 2) * _h * _h * _h : _h * _h * _h / (float)Math.Sqrt(2);
            _slots = _dim == 2 ? 10 : 16;
            _maxContacts = _dim == 2 ? 24 : 40;
            _gasRange = _dim == 2 ? 2.5f : 2f;

            _node = new Node[_capacity];
            _next = new Node[_capacity];
            _mat = new ushort[_capacity];
            _mx = new ushort[_capacity];
            _state = new byte[_capacity];
            _cracked = new bool[_capacity];
            _size = new float[_capacity];
            _body = new int[_capacity];
            _uid = new int[_capacity];
            _nBonds = new int[_capacity];
            _nBonds0 = new int[_capacity];
            _quiet = new int[_capacity];
            _mass = new float[_capacity];
            _invMass = new float[_capacity];
            _heatCapacity = new float[_capacity];
            _soft = new float[_capacity];
            _detTime = new float[_capacity];
            _fuel = new float[_capacity];
            _age = new float[_capacity];
            _bonds = new Bond[_capacity * _slots];
            _px = new float[_capacity];
            _py = new float[_capacity];
            _pz = new float[_capacity];
            _vx = new float[_capacity];
            _vy = new float[_capacity];
            _vz = new float[_capacity];
            _temp = new float[_capacity];
            _damage = new float[_capacity];
            int chunkCount = (_capacity + ChunkSize - 1) >> ChunkShift;
            _chunkAwake = new int[chunkCount];
            _activeChunks = new int[chunkCount];
            _viewDirty = new bool[chunkCount];
            _chunks = new Chunk[chunkCount];
            AllocateGrid();

            int threads = settings.Threads > 0 ? settings.Threads : DefaultThreads;
            _workers = new MatterWorkers(Math.Max(0, threads - 1));
            _stepChunk = StepChunk;
            _neighbourChunk = NeighbourChunk;
        }

        /// <summary>
        /// The settings given at construction. Gravity, bounds, air, wind, temperature
        /// and rate options may be changed at any time (call <see cref="WakeAll"/> after).
        /// </summary>
        public MatterWorldSettings Settings { get; }

        /// <summary>Number of particle slots in use, including removed ones (check <see cref="State"/>).</summary>
        public int Count => _count;

        /// <summary>Particles currently being integrated.</summary>
        public int AwakeCount => _awakeCount;

        /// <summary>Simulated time, seconds.</summary>
        public float Time => (float)_time;

        /// <summary>Position X of every particle.</summary>
        public ReadOnlySpan<float> X { get { Sync(); return new ReadOnlySpan<float>(_px, 0, _count); } }
        /// <summary>Position Y of every particle.</summary>
        public ReadOnlySpan<float> Y { get { Sync(); return new ReadOnlySpan<float>(_py, 0, _count); } }
        /// <summary>Position Z of every particle.</summary>
        public ReadOnlySpan<float> Z { get { Sync(); return new ReadOnlySpan<float>(_pz, 0, _count); } }
        /// <summary>Velocity X.</summary>
        public ReadOnlySpan<float> VX { get { Sync(); return new ReadOnlySpan<float>(_vx, 0, _count); } }
        /// <summary>Velocity Y.</summary>
        public ReadOnlySpan<float> VY { get { Sync(); return new ReadOnlySpan<float>(_vy, 0, _count); } }
        /// <summary>Velocity Z.</summary>
        public ReadOnlySpan<float> VZ { get { Sync(); return new ReadOnlySpan<float>(_vz, 0, _count); } }
        /// <summary>Temperature, K.</summary>
        public ReadOnlySpan<float> Temperature { get { Sync(); return new ReadOnlySpan<float>(_temp, 0, _count); } }
        /// <summary>Fraction of the initial bonds that are lost, 0..1.</summary>
        public ReadOnlySpan<float> Damage { get { Sync(); return new ReadOnlySpan<float>(_damage, 0, _count); } }
        /// <summary>Material registry index, see <see cref="MatterMaterials.ByIndex"/>.</summary>
        public ReadOnlySpan<ushort> Material => new ReadOnlySpan<ushort>(_mat, 0, _count);
        /// <summary>Body id of every particle.</summary>
        public ReadOnlySpan<int> Body => new ReadOnlySpan<int>(_body, 0, _count);
        /// <summary>
        /// Number given to each particle when it is made. It tells a particle from the one that
        /// later reuses its slot.
        /// </summary>
        public ReadOnlySpan<int> Uid => new ReadOnlySpan<int>(_uid, 0, _count);
        /// <summary>Whether two particle slots hold a bond that is not broken.</summary>
        public bool AreBonded(int i, int j) => (uint)i < (uint)_count && (uint)j < (uint)_count && Bonded(i, j);
        /// <summary><see cref="MatterState"/> bits.</summary>
        public ReadOnlySpan<byte> State => new ReadOnlySpan<byte>(_state, 0, _count);

        /// <summary>Stops the worker threads and frees what the graphics card holds.</summary>
        public void Dispose()
        {
            DisposeGpu();
            _workers.Dispose();
        }

        private void Dirty(int i)
        {
            _viewDirty[i >> ChunkShift] = true;
            _anyViewDirty = true;
        }

        private void Sync()
        {
            if (!_anyViewDirty) return;
            int chunks = (_count + ChunkSize - 1) >> ChunkShift;
            for (int c = 0; c < chunks; c++)
            {
                if (!_viewDirty[c]) continue;
                _viewDirty[c] = false;
                int end = Math.Min(_count, (c + 1) << ChunkShift);
                for (int i = c << ChunkShift; i < end; i++)
                {
                    ref Node n = ref _node[i];
                    _px[i] = (float)n.X; _py[i] = (float)n.Y; _pz[i] = (float)n.Z;
                    _vx[i] = n.VX; _vy[i] = n.VY; _vz[i] = n.VZ;
                    _temp[i] = n.T;
                    int initial = _nBonds0[i];
                    _damage[i] = initial == 0 ? 0 : Math.Max(0f, 1f - CloseBonds(i) / (float)initial);
                }
            }
            _anyViewDirty = false;
        }

        private static bool IsAwake(byte state) => (state & AliveBit) != 0 && (state & SkipBits) == 0;

        // The only way particle state changes: keeps the awake bookkeeping and the
        // two node buffers consistent.
        private void SetState(int i, byte state)
        {
            bool was = IsAwake(_state[i]), now = IsAwake(state);
            _state[i] = state;
            if (was != now)
            {
                int d = now ? 1 : -1;
                _chunkAwake[i >> ChunkShift] += d;
                _awakeCount += d;
                if (_body[i] >= 0 && _body[i] < _bodies.Count) _bodies[_body[i]].Awake += d;
            }
            _next[i] = _node[i];
            Dirty(i);
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static ref T At<T>(T[] array, int index)
        {
#if NET5_0_OR_GREATER
            return ref Unsafe.Add(ref MemoryMarshal.GetArrayDataReference(array), index);
#else
            return ref array[index];
#endif
        }

        private bool Alive(int i) => (_state[i] & AliveBit) != 0;

        private Vector3 Position(int i) => new Vector3((float)_node[i].X, (float)_node[i].Y, (float)_node[i].Z);
        private Vector3 Velocity(int i) => new Vector3(_node[i].VX, _node[i].VY, _node[i].VZ);
    }
}
