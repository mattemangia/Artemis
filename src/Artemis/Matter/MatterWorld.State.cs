using System;
using System.Collections.Generic;
using System.IO;
using System.Text;
using Vector3 = System.Numerics.Vector3;
using Quaternion = System.Numerics.Quaternion;

namespace Artemis.Matter
{
    // The whole state of a world as bytes, for saved games.
    //
    // Little endian, not compressed (compress it outside; it shrinks to a fraction). Layout:
    //   header     magic, format version, solver version, dimensions, spacing, sound speed, capacity
    //   scalars    particle count, clocks, counters, ledger
    //   materials  id, and the mass, heat capacity and bond spread the columns below are coded against
    //   particles  one column per quantity. Floating point columns are stored as their bits XOR the
    //              value one expects (an untouched particle gives zeros), split into byte planes.
    //   bonds      partner offsets, then rest length, strength and plastic strain; the second end of a
    //              bond is coded against the first one
    //   contacts, grid chains, free slots, work lists, detonations, ignored pairs
    //   bodies     flags and particle lists
    //   joints     settings, state and both patches
    // Everything the solver reads is kept, in the order it reads it, so that a world read back steps
    // bit for bit like the one written. Pending events are dropped.
    public sealed partial class MatterWorld
    {
        /// <summary>Version of the byte layout of <see cref="WriteState"/>.</summary>
        public const int StateVersion = 5;
        private const int PlainStateVersion = 1, FlowStateVersion = 2, CarriedStateVersion = 3, SizedStateVersion = 4;

        /// <summary>Changes when the solver does in a way that gives a saved state another meaning.</summary>
        public const int SolverVersion = 1;

        private const uint StateMagic = 0x54534D41;   // "AMST"
        private const int JointLimit = 100_000, MaterialLimit = 4096;

        /// <summary>Writes the whole state of the world. The stream stays open.</summary>
        public void WriteState(Stream stream)
        {
            if (stream == null) throw new ArgumentNullException(nameof(stream));
            var w = new BinaryWriter(stream, Encoding.UTF8, true);
            int n = _count;
            w.Write(StateMagic);
            // What a world does not use is not written, so that older versions still read it.
            bool carried = _joints.Exists(j => j.Carried);
            int version = _traces.Count > 0 ? StateVersion : _anySized || _marks.Count > 0 ? SizedStateVersion : carried ? CarriedStateVersion : _flows.Length > 0 ? FlowStateVersion : PlainStateVersion;
            w.Write(version);
            w.Write(SolverVersion);
            w.Write(_dim);
            w.Write(_h);
            w.Write(_c);
            w.Write(_capacity);

            w.Write(n); w.Write(_nextUid); w.Write(_gasCount); w.Write(_nextJoint);
            w.Write(_time); w.Write(_steps);
            w.Write(_maxSpeed); w.Write(_gasSpeed); w.Write(_nextDetonation);
            w.Write(_listDirty); w.Write(_anySoft);
            WriteLedger(w, _ledger);

            int materials = _used.Count;
            var variation = new float[materials];
            w.Write(materials);
            for (int m = 0; m < materials; m++)
            {
                w.Write(MatterMaterials.ByIndex(_used[m]).Id);
                w.Write(_info[m].Mass);
                w.Write(_info[m].HeatCapacity);
                w.Write(variation[m] = _info[m].Variation);
            }
            w.Write(_bodies.Count);

            // Particles.
            w.Write(_state, 0, n);
            for (int i = 0; i < n; i++) WriteVar(w, _mx[i]);
            for (int i = 0, last = 0; i < n; i++) { WriteSigned(w, _body[i] - last); last = _body[i]; }
            for (int i = 0, last = 0; i < n; i++) { WriteSigned(w, _uid[i] - last - 1); last = _uid[i]; }
            for (int i = 0; i < n; i++) WriteVar(w, _nBonds[i]);
            for (int i = 0; i < n; i++) WriteVar(w, _nBonds0[i] ^ _nBonds[i]);
            for (int i = 0; i < n; i++) WriteVar(w, _quiet[i]);
            for (int i = 0; i < n; i++) w.Write(_cracked[i]);
            for (int i = 0; i < n; i++) WriteVar(w, _contactCount[i]);

            var column = new uint[n];
            void Column(Func<int, uint> value)
            {
                for (int i = 0; i < n; i++) column[i] = value(i);
                WritePlanes(w, column, n);
            }
            Column(i => Bits(_mass[i]) ^ Bits(_info[_mx[i]].Mass));
            Column(i => Bits(_invMass[i]) ^ Bits(1f / _mass[i]));
            Column(i => Bits(_heatCapacity[i]) ^ Bits(_info[_mx[i]].HeatCapacity));
            Column(i => Bits(_soft[i]) ^ Bits(1f));
            Column(i => Bits(_detTime[i]) ^ Bits(float.MaxValue));
            Column(i => Bits(_fuel[i]));
            Column(i => Bits(_age[i]));
            Column(i => Bits(_node[i].T) ^ Bits(293f));
            Column(i => Bits(_node[i].Gas));
            Column(i => Bits(_node[i].VX));
            Column(i => Bits(_node[i].VY));
            Column(i => Bits(_node[i].VZ));
            Column(i => Bits(_refX[i]) ^ Bits((float)_node[i].X));
            Column(i => Bits(_refY[i]) ^ Bits((float)_node[i].Y));
            Column(i => Bits(_refZ[i]) ^ Bits((float)_node[i].Z));
            var wide = new ulong[n];
            for (int axis = 0; axis < 3; axis++)
            {
                for (int i = 0; i < n; i++)
                    wide[i] = (ulong)BitConverter.DoubleToInt64Bits(axis == 0 ? _node[i].X : axis == 1 ? _node[i].Y : _node[i].Z);
                WritePlanes(w, wide, n);
            }

            // Bonds: who, then what.
            var rests = new List<uint>(n * 3);
            var strengths = new List<uint>(n * 3);
            var plastics = new List<uint>(n * 3);
            for (int i = 0; i < n; i++)
                for (int s = 0; s < _nBonds[i]; s++)
                {
                    Bond b = _bonds[i * _slots + s];
                    WriteSigned(w, b.J - i);
                    Bond expected = b.J < i && FindBond(b.J, i, out Bond other) ? other : Expected(i, b.J, variation);
                    rests.Add(Bits(b.Rest) ^ Bits(expected.Rest));
                    strengths.Add(Bits(b.Strength) ^ Bits(expected.Strength));
                    plastics.Add(Bits(b.Plastic) ^ Bits(expected.Plastic));
                }
            WritePlanes(w, rests.ToArray(), rests.Count);
            WritePlanes(w, strengths.ToArray(), strengths.Count);
            WritePlanes(w, plastics.ToArray(), plastics.Count);

            for (int i = 0; i < n; i++)
                for (int s = 0, last = i; s < _contactCount[i]; s++)
                {
                    int j = _contacts[i * _maxContacts + s];
                    WriteSigned(w, j - last);
                    last = j;
                }

            // The grid: every chain from its head, and how far each cell is from where the particle is.
            var heads = new List<int>();
            for (int i = 0; i < n; i++)
                if (_bucket[i] >= 0 && _gridPrev[i] < 0) heads.Add(i);
            WriteVar(w, heads.Count);
            int previous = 0;
            foreach (int head in heads)
            {
                int length = 0;
                for (int i = head; i >= 0; i = _gridNext[i]) length++;
                WriteVar(w, length);
                for (int i = head; i >= 0; i = _gridNext[i])
                {
                    WriteSigned(w, i - previous);
                    previous = i;
                    long key = _cell[i];
                    WriteSigned(w, (int)(key >> 42) - 0x100000 - CellOf(_node[i].X));
                    WriteSigned(w, (int)((key >> 21) & 0x1FFFFF) - 0x100000 - CellOf(_node[i].Y));
                    WriteSigned(w, (int)(key & 0x1FFFFF) - 0x100000 - (_dim == 3 ? CellOf(_node[i].Z) : 0));
                }
            }

            WriteList(w, _free.ToArray());   // top of the stack first
            WriteList(w, _fresh);
            WriteList(w, _exposed);
            WriteVar(w, _detonations.Count);
            foreach (Detonation d in _detonations) { WriteVar(w, d.Index); WriteVar(w, d.Uid); w.Write(d.Time); }
            WriteVar(w, _ignored.Count);
            foreach (long pair in _ignored) w.Write(pair);

            var listed = new List<int>();
            for (int b = 0; b < _bodies.Count; b++)
            {
                BodyRecord body = _bodies[b];
                w.Write((byte)((body.Together ? 1 : 0) | (body.Anchored ? 2 : 0) | (body.Rope ? 4 : 0)));
                WriteVar(w, body.Quiet);
                // Slots that have since died or passed to another body mean nothing: leave them out.
                listed.Clear();
                foreach (int i in body.Particles)
                    if (_body[i] == b && Alive(i)) listed.Add(i);
                WriteList(w, listed);
            }

            WriteVar(w, _joints.Count);
            foreach (JointData data in _joints)
            {
                MatterJoint j = data.Joint;
                w.Write((byte)j.Kind);
                w.Write(j.Id); w.Write(j.BodyA); w.Write(j.BodyB);
                Write(w, j.PointA); Write(w, j.PointB); Write(w, j.Axis);
                w.Write(j.RestLength); w.Write(j.Stiffness); w.Write(j.Damping); w.Write(j.TargetSpeed); w.Write(j.MaxTorque);
                w.Write(j.Angle); w.Write(j.RestAngle); w.Write(j.BreakLoad); w.Write(j.Load); w.Write(j.Broken);
                w.Write(data.SeenRest); w.Write(data.SeenStiffness);
                WritePatch(w, data.A);
                WritePatch(w, data.B);
                if (version >= CarriedStateVersion) { w.Write(data.Carried); Write(w, data.LocalAxis); Write(w, data.SeenAxis); }
            }
            if (version >= FlowStateVersion) WriteFlows(w, _flows, _nextFlow);
            if (version >= SizedStateVersion)
            {
                Column(i => Bits(_size[i]));
                WriteVar(w, _marks.Count);
                foreach (MatterMark mark in _marks)
                {
                    w.Write(mark.Uid); Write(w, mark.Offset); Write(w, mark.Direction); w.Write(mark.Energy); w.Write(mark.Time);
                }
            }
            if (version >= StateVersion) WriteTraces(w);
            w.Flush();
        }

        /// <summary>
        /// Replaces the state of the world with one written by <see cref="WriteState"/> in a world of
        /// the same dimensions, spacing, sound speed and capacity. The data is checked throughout:
        /// on <see cref="InvalidDataException"/> the world is left as it was.
        /// </summary>
        public void ReadState(Stream stream)
        {
            if (stream == null) throw new ArgumentNullException(nameof(stream));
            MatterSnapshot snapshot;
            try
            {
                using var r = new BinaryReader(stream, Encoding.UTF8, true);
                snapshot = Parse(r);
            }
            catch (Exception e) when (e is IOException && !(e is InvalidDataException) || e is ArgumentException
                || e is FormatException || e is IndexOutOfRangeException || e is OverflowException || e is KeyNotFoundException)
            {
                throw new InvalidDataException("The saved state is damaged.", e);
            }
            Restore(snapshot);
        }

        private static void Check(bool condition)
        {
            if (!condition) throw new InvalidDataException("The saved state is damaged.");
        }

        private static int ReadCount(BinaryReader r, int limit)
        {
            int v = ReadVar(r);
            Check(v >= 0 && v <= limit);
            return v;
        }

        private static float Real(float v)
        {
            Check(Math.Abs(v) <= float.MaxValue);
            return v;
        }

        private MatterSnapshot Parse(BinaryReader r)
        {
            Check(r.ReadUInt32() == StateMagic);
            int version = r.ReadInt32();
            if (version < PlainStateVersion || version > StateVersion) throw new InvalidDataException("The saved state has another format version.");
            if (r.ReadInt32() != SolverVersion) throw new InvalidDataException("The saved state comes from another version of the solver.");
            if (r.ReadInt32() != _dim || r.ReadSingle() != _h || r.ReadSingle() != _c || r.ReadInt32() != _capacity)
                throw new InvalidDataException("The saved state does not match the world (dimensions, spacing, stiffness or particle budget).");

            var s = new MatterSnapshot { Owner = this };
            int n = r.ReadInt32();
            Check(n >= 0 && n <= _capacity);
            s.Count = n;
            s.NextUid = r.ReadInt32();
            s.GasCount = r.ReadInt32();
            s.NextJoint = r.ReadInt32();
            Check(s.NextUid >= 0 && s.GasCount >= 0 && s.GasCount <= n && s.NextJoint >= 0);
            s.Time = r.ReadDouble();
            s.Steps = r.ReadInt64();
            Check(s.Time >= 0 && s.Time < 1e12 && s.Steps >= 0);
            s.MaxSpeed = Real(r.ReadSingle());
            s.GasSpeed = Real(r.ReadSingle());
            s.NextDetonation = Real(r.ReadSingle());
            s.ListDirty = r.ReadBoolean();
            s.AnySoft = r.ReadBoolean();
            s.Ledger = ReadLedger(r);

            int materials = r.ReadInt32();
            Check(materials >= 0 && materials <= MaterialLimit);
            var used = new int[materials];
            var mass0 = new float[materials];
            var heat0 = new float[materials];
            var variation = new float[materials];
            for (int m = 0; m < materials; m++)
            {
                string id = r.ReadString();
                if (!MatterMaterials.TryGet(id, out MatterMaterial material))
                    throw new InvalidDataException($"The saved state uses a material that is not installed: {id}");
                used[m] = MatterMaterials.IndexOf(material);
                Check(Array.IndexOf(used, used[m], 0, m) < 0);
                mass0[m] = r.ReadSingle();
                heat0[m] = r.ReadSingle();
                variation[m] = r.ReadSingle();
            }
            s.Used = used;
            int bodyCount = r.ReadInt32();
            // Bodies outlive their particles: many more than particles only after very long games.
            Check(bodyCount >= 0 && bodyCount <= 4 * _capacity + 100_000 && (n == 0 || bodyCount > 0));

            var state = r.ReadBytes(n);
            Check(state.Length == n);
            var mx = new ushort[n];
            var mat = new ushort[n];
            for (int i = 0; i < n; i++)
            {
                int m = ReadCount(r, materials - 1);
                mx[i] = (ushort)m;
                mat[i] = (ushort)used[m];
            }
            var body = new int[n];
            for (int i = 0, last = 0; i < n; i++)
            {
                last = body[i] = checked(last + ReadSigned(r));
                Check(last >= 0 && last < bodyCount);
            }
            var uid = new int[n];
            for (int i = 0, last = 0; i < n; i++)
            {
                last = uid[i] = checked(last + 1 + ReadSigned(r));
                Check(last >= 0 && last < s.NextUid);
            }
            var nBonds = new int[n];
            var nBonds0 = new int[n];
            var quiet = new int[n];
            var cracked = new bool[n];
            var contactCount = new int[n];
            for (int i = 0; i < n; i++) nBonds[i] = ReadCount(r, _slots);
            for (int i = 0; i < n; i++) { nBonds0[i] = ReadVar(r) ^ nBonds[i]; Check(nBonds0[i] >= 0); }
            for (int i = 0; i < n; i++) quiet[i] = ReadVar(r);
            for (int i = 0; i < n; i++) cracked[i] = r.ReadBoolean();
            for (int i = 0; i < n; i++) contactCount[i] = ReadCount(r, _maxContacts);

            float[] Column(Func<int, float> expected)
            {
                uint[] bits = ReadPlanes(r, n);
                var values = new float[n];
                for (int i = 0; i < n; i++) values[i] = Real(Single(bits[i] ^ Bits(expected(i))));
                return values;
            }
            var mass = Column(i => mass0[mx[i]]);
            for (int i = 0; i < n; i++) Check(mass[i] > 0);
            var invMass = Column(i => 1f / mass[i]);
            var heatCapacity = Column(i => heat0[mx[i]]);
            var soft = Column(_ => 1f);
            var detTime = Column(_ => float.MaxValue);
            var fuel = Column(_ => 0f);
            var age = Column(_ => 0f);
            var temperature = Column(_ => 293f);
            var gas = Column(_ => 0f);
            var vx = Column(_ => 0f);
            var vy = Column(_ => 0f);
            var vz = Column(_ => 0f);
            // The reference positions are coded against the positions, which come after.
            uint[] rx = ReadPlanes(r, n), ry = ReadPlanes(r, n), rz = ReadPlanes(r, n);
            var node = new Node[n];
            for (int axis = 0; axis < 3; axis++)
            {
                ulong[] bits = ReadWidePlanes(r, n);
                for (int i = 0; i < n; i++)
                {
                    double v = BitConverter.Int64BitsToDouble((long)bits[i]);
                    Check(Math.Abs(v) < 1e12);
                    if (axis == 0) node[i].X = v; else if (axis == 1) node[i].Y = v; else node[i].Z = v;
                }
            }
            var refX = new float[n];
            var refY = new float[n];
            var refZ = new float[n];
            for (int i = 0; i < n; i++)
            {
                Check((state[i] & AliveBit) == 0 || temperature[i] > 0 && invMass[i] > 0 && heatCapacity[i] > 0 && gas[i] >= 0);
                node[i].T = temperature[i];
                node[i].Gas = gas[i];
                node[i].VX = vx[i]; node[i].VY = vy[i]; node[i].VZ = vz[i];
                refX[i] = Real(Single(rx[i] ^ Bits((float)node[i].X)));
                refY[i] = Real(Single(ry[i] ^ Bits((float)node[i].Y)));
                refZ[i] = Real(Single(rz[i] ^ Bits((float)node[i].Z)));
            }

            var bonds = new Bond[n * _slots];
            long total = 0;
            for (int i = 0; i < n; i++)
                for (int k = 0; k < nBonds[i]; k++)
                {
                    int j = checked(i + ReadSigned(r));
                    Check(j >= 0 && j < n && j != i);
                    bonds[i * _slots + k].J = j;
                    total++;
                }
            Check(total <= int.MaxValue / 4);
            uint[] rest = ReadPlanes(r, (int)total), strength = ReadPlanes(r, (int)total), plastic = ReadPlanes(r, (int)total);
            for (int i = 0, at = 0; i < n; i++)
                for (int k = 0; k < nBonds[i]; k++, at++)
                {
                    ref Bond b = ref bonds[i * _slots + k];
                    Bond expected = default;
                    bool found = false;
                    if (b.J < i)
                        for (int t = 0; t < nBonds[b.J] && !found; t++)
                            if (bonds[b.J * _slots + t].J == i) { expected = bonds[b.J * _slots + t]; found = true; }
                    if (!found)
                    {
                        float spread = Math.Max(variation[mx[i]], variation[mx[b.J]]);
                        expected = new Bond { Rest = _h, Strength = BondStrength(uid[i], uid[b.J], spread, 1f) };
                    }
                    b.Rest = Real(Single(rest[at] ^ Bits(expected.Rest)));
                    b.Strength = Real(Single(strength[at] ^ Bits(expected.Strength)));
                    b.Plastic = Real(Single(plastic[at] ^ Bits(expected.Plastic)));
                    Check(b.Rest > 0);
                }

            var contacts = new int[n * _maxContacts];
            for (int i = 0; i < n; i++)
                for (int k = 0, last = i; k < contactCount[i]; k++)
                {
                    last = checked(last + ReadSigned(r));
                    Check(last >= 0 && last < n && last != i);
                    contacts[i * _maxContacts + k] = last;
                }

            var head = new int[_head.Length];
            for (int b = 0; b < head.Length; b++) head[b] = -1;
            var gridNext = new int[n];
            var gridPrev = new int[n];
            var bucket = new int[n];
            var cell = new long[n];
            for (int i = 0; i < n; i++) bucket[i] = -1;
            int chains = ReadCount(r, n);
            for (int c = 0, previous = 0; c < chains; c++)
            {
                int length = ReadCount(r, n);
                Check(length > 0);
                for (int k = 0, last = -1; k < length; k++)
                {
                    int i = previous = checked(previous + ReadSigned(r));
                    Check(i >= 0 && i < n && bucket[i] < 0);
                    int x = checked(CellOf(node[i].X) + ReadSigned(r));
                    int y = checked(CellOf(node[i].Y) + ReadSigned(r));
                    int z = checked((_dim == 3 ? CellOf(node[i].Z) : 0) + ReadSigned(r));
                    Check(Math.Abs(x) <= 1000001 && Math.Abs(y) <= 1000001 && Math.Abs(z) <= 1000001);
                    int b = Hash(x, y, z);
                    cell[i] = Key(x, y, z);
                    bucket[i] = b;
                    gridPrev[i] = last;
                    gridNext[i] = -1;
                    if (last < 0) { Check(head[b] < 0); head[b] = i; }
                    else { Check(bucket[last] == b); gridNext[last] = i; }
                    last = i;
                }
            }

            s.Free = ReadList(r, n);
            var seen = new bool[n];
            foreach (int i in s.Free)
            {
                Check(!seen[i] && (state[i] & AliveBit) == 0);
                seen[i] = true;
            }
            s.Fresh = ReadList(r, 4 * _capacity);
            foreach (int i in s.Fresh) Check(i < n);
            s.Exposed = ReadList(r, 4 * _capacity);
            foreach (int i in s.Exposed) Check(i < n);
            var detonations = new Detonation[ReadCount(r, 2 * _capacity)];
            for (int k = 0; k < detonations.Length; k++)
            {
                detonations[k] = new Detonation { Index = ReadCount(r, n - 1), Uid = ReadVar(r), Time = Real(r.ReadSingle()) };
            }
            s.Detonations = detonations;
            var ignored = new long[ReadCount(r, 1_000_000)];
            for (int k = 0; k < ignored.Length; k++) ignored[k] = r.ReadInt64();
            s.Ignored = ignored;

            var chunkAwake = new int[_chunkAwake.Length];
            int awake = 0;
            var listedIn = new bool[n];
            // Grown as read, so that a false count cannot make us allocate for bodies that are not there.
            var bodies = new List<object>();
            for (int b = 0; b < bodyCount; b++)
            {
                byte flags = r.ReadByte();
                var record = new BodyRecord
                {
                    Together = (flags & 1) != 0, Anchored = (flags & 2) != 0, Rope = (flags & 4) != 0, Quiet = ReadVar(r),
                };
                foreach (int i in ReadList(r, n))
                {
                    Check(i < n && !listedIn[i] && body[i] == b);
                    listedIn[i] = true;
                    record.Particles.Add(i);
                    if (IsAwake(state[i])) record.Awake++;
                }
                bodies.Add(record);
            }
            s.Bodies = bodies.ToArray();
            for (int i = 0; i < n; i++)
            {
                // A live particle belongs to the list of its body, or waking and removing would miss it.
                Check((state[i] & AliveBit) == 0 || listedIn[i]);
                if (!IsAwake(state[i])) continue;
                chunkAwake[i >> ChunkShift]++;
                awake++;
            }
            s.AwakeCount = awake;

            var joints = new object[ReadCount(r, JointLimit)];
            for (int k = 0; k < joints.Length; k++)
            {
                byte kind = r.ReadByte();
                Check(kind <= (byte)MatterJointKind.Slide);
                var j = new MatterJoint { Kind = (MatterJointKind)kind };
                j.Id = r.ReadInt32(); j.BodyA = r.ReadInt32(); j.BodyB = r.ReadInt32();
                j.PointA = ReadVector(r); j.PointB = ReadVector(r); j.Axis = ReadVector(r);
                j.RestLength = Real(r.ReadSingle()); j.Stiffness = Real(r.ReadSingle()); j.Damping = Real(r.ReadSingle());
                j.TargetSpeed = Real(r.ReadSingle()); j.MaxTorque = Real(r.ReadSingle());
                j.Angle = Real(r.ReadSingle()); j.RestAngle = Real(r.ReadSingle());
                j.BreakLoad = r.ReadSingle();   // infinite for joints that cannot break
                j.Load = r.ReadSingle(); j.Broken = r.ReadBoolean();
                var data = new JointData { Joint = j, SeenRest = r.ReadSingle(), SeenStiffness = r.ReadSingle() };
                data.A = ReadPatch(r, n, bodyCount);
                data.B = ReadPatch(r, n, bodyCount);
                if (version >= CarriedStateVersion) { data.Carried = r.ReadBoolean(); data.LocalAxis = ReadVector(r); data.SeenAxis = ReadVector(r); }
                Check(j.BodyA == data.A.Body && j.BodyB == data.B.Body && (data.A.Body >= 0 || data.B.Body >= 0));
                Check(j.Kind != MatterJointKind.Motor && j.Kind != MatterJointKind.Torsion && j.Kind != MatterJointKind.Slide || data.B.Body >= 0);
                joints[k] = data;
            }
            s.Joints = joints;
            if (version >= FlowStateVersion) { s.Flows = ReadFlows(r, out int nextFlow); s.NextFlow = nextFlow; }
            var size = version >= SizedStateVersion ? Column(_ => 0f) : new float[n];
            for (int i = 0; i < n; i++) Check(size[i] >= 0 && size[i] < _h);
            var marks = new MatterMark[version >= SizedStateVersion ? ReadCount(r, MarkLimit) : 0];
            for (int k = 0; k < marks.Length; k++)
            {
                marks[k] = new MatterMark { Uid = r.ReadInt32(), Offset = ReadVector(r), Direction = ReadVector(r), Energy = r.ReadSingle(), Time = r.ReadSingle() };
                Check(marks[k].Energy >= 0 && marks[k].Offset.LengthSquared() < 100 && marks[k].Direction.LengthSquared() < 4);
            }
            s.Marks = marks;
            if (version >= StateVersion) s.Traces = ReadTraces(r);

            var next = (Node[])node.Clone();
            // The order of StateArrays.
            s.Arrays = new Array[]
            {
                node, next, mat, mx, state, body, uid, nBonds, nBonds0, quiet, mass, invMass, heatCapacity, soft,
                detTime, fuel, age, bonds, chunkAwake, head, gridNext, gridPrev, bucket, cell, contacts, contactCount,
                refX, refY, refZ, cracked, size,
            };
            return s;
        }

        private bool FindBond(int owner, int partner, out Bond bond)
        {
            for (int s = 0; s < _nBonds[owner]; s++)
            {
                bond = _bonds[owner * _slots + s];
                if (bond.J == partner) return true;
            }
            bond = default;
            return false;
        }

        // A bond as AddBody makes it, to code an untouched one as zeros.
        private Bond Expected(int i, int j, float[] variation) =>
            new Bond { Rest = _h, Strength = BondStrength(_uid[i], _uid[j], Math.Max(variation[_mx[i]], variation[_mx[j]]), 1f) };

        private static uint Bits(float v) => unchecked((uint)BitConverter.SingleToInt32Bits(v));
        private static float Single(uint bits) => BitConverter.Int32BitsToSingle(unchecked((int)bits));

        private static void WriteVar(BinaryWriter w, int value)
        {
            uint v = unchecked((uint)value);
            while (v >= 0x80) { w.Write((byte)(v | 0x80)); v >>= 7; }
            w.Write((byte)v);
        }

        private static int ReadVar(BinaryReader r)
        {
            uint v = 0;
            for (int shift = 0; shift < 35; shift += 7)
            {
                byte b = r.ReadByte();
                v |= (uint)(b & 0x7F) << shift;
                if (b < 0x80) return unchecked((int)v);
            }
            throw new InvalidDataException("The saved state is damaged.");
        }

        // Small numbers of either sign become small unsigned ones.
        private static void WriteSigned(BinaryWriter w, int v) => WriteVar(w, unchecked((v << 1) ^ (v >> 31)));

        private static int ReadSigned(BinaryReader r)
        {
            uint v = unchecked((uint)ReadVar(r));
            return unchecked((int)(v >> 1) ^ -(int)(v & 1));
        }

        private static void WriteList(BinaryWriter w, IReadOnlyList<int> list)
        {
            WriteVar(w, list.Count);
            for (int k = 0, last = 0; k < list.Count; k++) { WriteSigned(w, list[k] - last - 1); last = list[k]; }
        }

        private static int[] ReadList(BinaryReader r, int limit)
        {
            var list = new int[ReadCount(r, limit)];
            for (int k = 0, last = 0; k < list.Length; k++)
            {
                last = list[k] = checked(last + 1 + ReadSigned(r));
                Check(last >= 0);
            }
            return list;
        }

        private static void WritePlanes(BinaryWriter w, uint[] values, int n)
        {
            var bytes = new byte[n];
            for (int plane = 0; plane < 32; plane += 8)
            {
                for (int i = 0; i < n; i++) bytes[i] = (byte)(values[i] >> plane);
                w.Write(bytes);
            }
        }

        private static void WritePlanes(BinaryWriter w, ulong[] values, int n)
        {
            var bytes = new byte[n];
            for (int plane = 0; plane < 64; plane += 8)
            {
                for (int i = 0; i < n; i++) bytes[i] = (byte)(values[i] >> plane);
                w.Write(bytes);
            }
        }

        private static uint[] ReadPlanes(BinaryReader r, int n)
        {
            var values = new uint[n];
            for (int plane = 0; plane < 32; plane += 8)
            {
                byte[] bytes = r.ReadBytes(n);
                Check(bytes.Length == n);
                for (int i = 0; i < n; i++) values[i] |= (uint)bytes[i] << plane;
            }
            return values;
        }

        private static ulong[] ReadWidePlanes(BinaryReader r, int n)
        {
            var values = new ulong[n];
            for (int plane = 0; plane < 64; plane += 8)
            {
                byte[] bytes = r.ReadBytes(n);
                Check(bytes.Length == n);
                for (int i = 0; i < n; i++) values[i] |= (ulong)bytes[i] << plane;
            }
            return values;
        }

        private static void Write(BinaryWriter w, Vector3 v) { w.Write(v.X); w.Write(v.Y); w.Write(v.Z); }
        private static Vector3 ReadVector(BinaryReader r) => new Vector3(Real(r.ReadSingle()), Real(r.ReadSingle()), Real(r.ReadSingle()));

        private static void WritePatch(BinaryWriter w, Patch p)
        {
            w.Write(p.Body);
            Write(w, p.World);
            WriteVar(w, p.Index.Length);
            for (int k = 0; k < p.Index.Length; k++)
            {
                WriteVar(w, p.Index[k]);
                WriteVar(w, p.Uid[k]);
                Write(w, p.Local[k]);
            }
            Write(w, p.Anchor);
            w.Write(p.Angle);
            w.Write(p.Rotation.X); w.Write(p.Rotation.Y); w.Write(p.Rotation.Z); w.Write(p.Rotation.W);
        }

        private static Patch ReadPatch(BinaryReader r, int particles, int bodies)
        {
            var p = new Patch { Body = r.ReadInt32(), World = ReadVector(r) };
            int n = ReadCount(r, particles);
            Check(p.Body >= -1 && p.Body < bodies && (p.Body < 0 ? n == 0 : n > 0));
            p.Index = new int[n];
            p.Uid = new int[n];
            p.Local = new Vector3[n];
            for (int k = 0; k < n; k++)
            {
                p.Index[k] = ReadCount(r, particles - 1);
                p.Uid[k] = ReadVar(r);
                p.Local[k] = ReadVector(r);
            }
            p.Anchor = ReadVector(r);
            p.Angle = Real(r.ReadSingle());
            p.Rotation = new Quaternion(Real(r.ReadSingle()), Real(r.ReadSingle()), Real(r.ReadSingle()), Real(r.ReadSingle()));
            return p;
        }

        private static void WriteLedger(BinaryWriter w, in MatterLedger l)
        {
            void V(MatterVector v) { w.Write(v.X); w.Write(v.Y); w.Write(v.Z); }
            w.Write(l.MassAdded); w.Write(l.MassOutOfBounds); w.Write(l.MassErased); w.Write(l.MassVented);
            w.Write(l.MassBurned); w.Write(l.EnergyCombustion); w.Write(l.EnergyRadiated);
            V(l.MomentumAdded); V(l.MomentumRemoved); V(l.ImpulseGravity); V(l.ImpulseBounds);
            V(l.ImpulseSupports); V(l.ImpulseUser); V(l.ImpulseDrag);
        }

        private static MatterLedger ReadLedger(BinaryReader r)
        {
            MatterVector V() => new MatterVector { X = r.ReadDouble(), Y = r.ReadDouble(), Z = r.ReadDouble() };
            var l = new MatterLedger
            {
                MassAdded = r.ReadDouble(), MassOutOfBounds = r.ReadDouble(), MassErased = r.ReadDouble(), MassVented = r.ReadDouble(),
                MassBurned = r.ReadDouble(), EnergyCombustion = r.ReadDouble(), EnergyRadiated = r.ReadDouble(),
            };
            l.MomentumAdded = V(); l.MomentumRemoved = V(); l.ImpulseGravity = V(); l.ImpulseBounds = V();
            l.ImpulseSupports = V(); l.ImpulseUser = V(); l.ImpulseDrag = V();
            return l;
        }
    }
}
