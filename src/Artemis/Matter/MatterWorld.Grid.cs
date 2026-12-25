using System;
using System.Runtime.CompilerServices;

namespace Artemis.Matter
{
    // Hashed uniform grid kept as linked lists so that only awake particles are ever
    // re-inserted, and Verlet contact lists for the unbonded pairs.
    public sealed partial class MatterWorld
    {
        private int[] _head = Array.Empty<int>();
        private int[] _gridNext = Array.Empty<int>();
        private int[] _gridPrev = Array.Empty<int>();
        private int[] _bucket = Array.Empty<int>();
        private long[] _cell = Array.Empty<long>();
        private int[] _contacts = Array.Empty<int>();
        private int[] _contactCount = Array.Empty<int>();
        private float[] _refX = Array.Empty<float>(), _refY = Array.Empty<float>(), _refZ = Array.Empty<float>();
        private readonly System.Collections.Generic.List<int> _fresh = new System.Collections.Generic.List<int>();
        private readonly System.Collections.Generic.List<int> _exposed = new System.Collections.Generic.List<int>();
        private int _bucketMask;
        private float _inverseCell;
        private bool _listDirty;
        private readonly Action<int> _neighbourChunk;

        private readonly System.Collections.Generic.HashSet<long> _ignored = new System.Collections.Generic.HashSet<long>();

        private static long BodyPair(int a, int b) => a < b ? ((long)a << 32) | (uint)b : ((long)b << 32) | (uint)a;

        /// <summary>
        /// Turns contacts between two bodies on or off, for parts that move in
        /// different planes of a machine (an arm swinging inside its frame).
        /// </summary>
        public void SetCollision(int bodyA, int bodyB, bool collide)
        {
            if (!ValidBody(bodyA) || !ValidBody(bodyB) || bodyA == bodyB) return;
            if (collide) _ignored.Remove(BodyPair(bodyA, bodyB));
            else _ignored.Add(BodyPair(bodyA, bodyB));
            _listDirty = true;
        }

        private void AllocateGrid()
        {
            int size = 1024;
            while (size < _capacity * 2) size <<= 1;
            _bucketMask = size - 1;
            _head = new int[size];
            for (int i = 0; i < size; i++) _head[i] = -1;
            _gridNext = new int[_capacity];
            _gridPrev = new int[_capacity];
            _bucket = new int[_capacity];
            for (int i = 0; i < _capacity; i++) _bucket[i] = -1;
            _cell = new long[_capacity];
            _contacts = new int[_capacity * _maxContacts];
            _contactCount = new int[_capacity];
            _refX = new float[_capacity];
            _refY = new float[_capacity];
            _refZ = new float[_capacity];
            _inverseCell = 1f / (_h * (1f + SkinFactor));
        }

        private int CellOf(double v)
        {
            double c = Math.Floor(v * _inverseCell);
            return c > 1000000 ? 1000000 : c < -1000000 ? -1000000 : (int)c;
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static long Key(int x, int y, int z) =>
            ((long)(x + 0x100000) << 42) | ((long)(y + 0x100000) << 21) | (uint)(z + 0x100000);

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private int Hash(int x, int y, int z) => ((x * 73856093) ^ (y * 19349663) ^ (z * 83492791)) & _bucketMask;

        private void GridUpdate(int i)
        {
            int x = CellOf(_node[i].X), y = CellOf(_node[i].Y), z = _dim == 3 ? CellOf(_node[i].Z) : 0;
            long key = Key(x, y, z);
            if (_bucket[i] >= 0)
            {
                if (_cell[i] == key) return;
                GridRemove(i);
            }
            int b = Hash(x, y, z);
            _cell[i] = key;
            _bucket[i] = b;
            _gridPrev[i] = -1;
            _gridNext[i] = _head[b];
            if (_head[b] >= 0) _gridPrev[_head[b]] = i;
            _head[b] = i;
        }

        private void GridRemove(int i)
        {
            int b = _bucket[i];
            if (b < 0) return;
            int prev = _gridPrev[i], next = _gridNext[i];
            if (prev >= 0) _gridNext[prev] = next;
            else _head[b] = next;
            if (next >= 0) _gridPrev[next] = prev;
            _bucket[i] = -1;
        }

        private bool Bonded(int i, int j)
        {
            int first = i * _slots;
            for (int s = 0; s < _nBonds[i]; s++)
                if (_bonds[first + s].J == j) return true;
            return false;
        }

        private void AddContact(int i, int j)
        {
            int n = _contactCount[i];
            int first = i * _maxContacts;
            for (int s = 0; s < n; s++)
                if (_contacts[first + s] == j) return;
            if (n < _maxContacts)
            {
                _contacts[first + n] = j;
                _contactCount[i] = n + 1;
            }
        }

        // A particle with all its lattice neighbours bonded is walled in: nothing can
        // touch it without first breaking a bond, so it needs no contact list.
        private int FullBonds => _dim == 2 ? 6 : 12;

        // Bonds to the lattice neighbours: the long fibres of slender wood cover nothing.
        private int CloseBonds(int i)
        {
            int n = _nBonds[i];
            if (!_info[_mx[i]].Splinters) return n;
            int close = 0, first = i * _slots;
            for (int s = 0; s < n; s++)
                if (_bonds[first + s].Rest < 2f * _h) close++;
            return close;
        }

        // Gas reaches two layers deep, so while there is any, everyone keeps a list.
        private bool Interior(int i) => !(_anySized && _size[i] > 0) && CloseBonds(i) >= FullBonds && _gasCount == 0 && !(_anySupple && InSoftTissue(i));

        // Jelly shears and squashes so far that its neighbours' neighbours meet, or two bones inside it
        // do, with every bond still whole. Without contacts they would pass into each other and fly
        // apart once a bond broke.
        private bool InSoftTissue(int i)
        {
            if (_info[_mx[i]].Supple) return true;
            int first = i * _slots;
            for (int s = 0; s < _nBonds[i]; s++)
            {
                int j = _bonds[first + s].J;
                if (j >= 0 && _info[_mx[j]].Supple) return true;
            }
            return false;
        }

        // Particles that have just lost a neighbour: find what they can touch and
        // tell the other side, without rebuilding everyone's list.
        private void FindExposed()
        {
            foreach (int i in _exposed)
            {
                if (!IsAwake(_state[i])) continue;
                GridUpdate(i);
                _refX[i] = (float)_node[i].X; _refY[i] = (float)_node[i].Y; _refZ[i] = (float)_node[i].Z;
                FindContacts(i);
                for (int s = 0; s < _contactCount[i]; s++)
                    AddContact(_contacts[i * _maxContacts + s], i);
            }
            _exposed.Clear();
        }

        // Rebuilds the lists of every awake particle.
        private void RebuildNeighbours()
        {
            for (int a = 0; a < _activeCount; a++)
            {
                int c = _activeChunks[a];
                int end = Math.Min(_count, (c + 1) << ChunkShift);
                for (int i = c << ChunkShift; i < end; i++)
                {
                    if (!IsAwake(_state[i])) continue;
                    GridUpdate(i);
                    _refX[i] = (float)_node[i].X; _refY[i] = (float)_node[i].Y; _refZ[i] = (float)_node[i].Z;
                }
            }
            _workers.Run(_neighbourChunk, _activeCount, Helpers);
            _listDirty = false;
            _fresh.Clear();
            _exposed.Clear();
        }

        private void NeighbourChunk(int index)
        {
            int c = _activeChunks[index];
            int end = Math.Min(_count, (c + 1) << ChunkShift);
            for (int i = c << ChunkShift; i < end; i++)
                if (IsAwake(_state[i])) FindContacts(i);
        }

        private void FindContacts(int i)
        {
            if (Interior(i))
            {
                _contactCount[i] = 0;
                return;
            }
            double x = _node[i].X, y = _node[i].Y, z = _node[i].Z;
            int cx = CellOf(x), cy = CellOf(y), cz = _dim == 3 ? CellOf(z) : 0;
            bool gas = (_state[i] & GasBit) != 0;
            int reach = _gasCount > 0 ? 2 : 1;
            int rz = _dim == 3 ? reach : 0;
            float skin = SkinFactor * _h;
            float solidRange = _h + skin, gasSolid = GasSolidRange * _h + skin, gasGas = _gasRange * _h + skin;
            int first = i * _maxContacts, n = 0;
            for (int dz = -rz; dz <= rz; dz++)
                for (int dy = -reach; dy <= reach; dy++)
                    for (int dx = -reach; dx <= reach; dx++)
                    {
                        long key = Key(cx + dx, cy + dy, cz + dz);
                        for (int j = _head[Hash(cx + dx, cy + dy, cz + dz)]; j >= 0; j = _gridNext[j])
                        {
                            if (_cell[j] != key || j == i) continue;
                            float ex = (float)(_node[j].X - x), ey = (float)(_node[j].Y - y), ez = (float)(_node[j].Z - z);
                            float r2 = ex * ex + ey * ey + ez * ez;
                            bool otherGas = (_state[j] & GasBit) != 0;
                            float range = gas ? (otherGas ? gasGas : gasSolid) : (otherGas ? gasSolid : solidRange);
                            if (r2 < range * range && n < _maxContacts && !Interior(j) && !Bonded(i, j)
                                && (_ignored.Count == 0 || !_ignored.Contains(BodyPair(_body[i], _body[j]))))
                                _contacts[first + n++] = j;
                        }
                    }
            _contactCount[i] = n;
        }
    }
}
