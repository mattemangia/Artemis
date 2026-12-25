using System;
using System.Collections.Generic;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter
{
    /// <summary>A saved state of a world; restoring it continues bit for bit.</summary>
    public sealed class MatterSnapshot
    {
        internal object Owner = null!;
        internal Array[] Arrays = Array.Empty<Array>();
        internal int Count, AwakeCount, NextUid, GasCount, NextJoint;
        internal double Time;
        internal long Steps;
        internal float MaxSpeed, GasSpeed, NextDetonation;
        internal bool ListDirty, AnySoft;
        internal int[] Free = Array.Empty<int>(), Fresh = Array.Empty<int>(), Exposed = Array.Empty<int>(), Used = Array.Empty<int>();
        internal Array Detonations = null!;
        internal object[] Bodies = Array.Empty<object>(), Joints = Array.Empty<object>();
        internal MatterLedger Ledger;
        internal long[] Ignored = Array.Empty<long>();
        internal Array Marks = Array.Empty<MatterMark>();
        internal MatterTrace[] Traces = Array.Empty<MatterTrace>();
        internal Array Flows = null!;
        internal int NextFlow;
    }

    public sealed partial class MatterWorld
    {
        private const int EventCapacity = 4096;
        private readonly MatterEvent[] _events = new MatterEvent[EventCapacity];
        private readonly object _eventGate = new object();
        private int _eventHead, _eventCount;
        private MatterLedger _ledger;

        /// <summary>Mass, momentum and energy that entered or left the world.</summary>
        public MatterLedger Ledger => _ledger;

        private void Emit(in MatterEvent e)
        {
            lock (_eventGate)
            {
                _events[(_eventHead + _eventCount) % EventCapacity] = e;
                if (_eventCount < EventCapacity) _eventCount++;
                else _eventHead = (_eventHead + 1) % EventCapacity; // oldest is overwritten
            }
        }

        /// <summary>Moves pending events into <paramref name="destination"/> and returns how many. Thread safe.</summary>
        public int DrainEvents(Span<MatterEvent> destination)
        {
            lock (_eventGate)
            {
                int n = Math.Min(destination.Length, _eventCount);
                for (int i = 0; i < n; i++) destination[i] = _events[(_eventHead + i) % EventCapacity];
                _eventHead = (_eventHead + n) % EventCapacity;
                _eventCount -= n;
                return n;
            }
        }

        /// <summary>Total mass in the world, kg (matches <see cref="MatterLedger.MassPresent"/>).</summary>
        public double TotalMass()
        {
            double mass = 0;
            for (int i = 0; i < _count; i++)
                if (Alive(i)) mass += _mass[i];
            return mass;
        }

        /// <summary>Total momentum of the particles that are not anchored.</summary>
        public MatterVector TotalMomentum()
        {
            var total = new MatterVector();
            for (int i = 0; i < _count; i++)
            {
                if (!Alive(i)) continue;
                double m = _mass[i];
                total.Add(m * _node[i].VX, m * _node[i].VY, m * _node[i].VZ);
            }
            return total;
        }

        /// <summary>Energy totals.</summary>
        public MatterEnergies GetEnergies()
        {
            var e = new MatterEnergies();
            for (int i = 0; i < _count; i++)
            {
                if (!Alive(i)) continue;
                ref Node n = ref _node[i];
                e.Kinetic += 0.5 * _mass[i] * ((double)n.VX * n.VX + (double)n.VY * n.VY + (double)n.VZ * n.VZ);
                e.Thermal += (double)_heatCapacity[i] * ((n.T - (double)Settings.AmbientTemperature));
                e.Gas += n.Gas;
                if ((_state[i] & (byte)MatterState.Detonated) == 0) e.Chemical += _info[_mx[i]].Energy;
                int first = i * _slots;
                for (int s = 0; s < _nBonds[i]; s++)
                {
                    Bond b = _bonds[first + s];
                    if (b.J < i) continue;
                    float stretch = Vector3.Distance(Position(i), Position(b.J)) - b.Rest;
                    if (b.Strength < 0 && stretch < 0) continue;
                    e.Elastic += 0.5 * _pairs[_mx[i] * _used.Count + _mx[b.J]].K * stretch * stretch;
                }
                if (!IsAwake(_state[i])) continue;
                first = i * _maxContacts;
                for (int s = 0; s < _contactCount[i]; s++)
                {
                    int j = _contacts[first + s];
                    if (!Alive(j) || IsAwake(_state[j]) && j < i || (_state[j] & GasBit) != 0 || (_state[i] & GasBit) != 0) continue;
                    float overlap = (_anySized ? Reach(_size[i], _size[j]) : _h) - Vector3.Distance(Position(i), Position(j));
                    if (overlap > 0 && !(_anySized && (Passes(_mx[i], _mx[j], _size[i], _size[j]) || OfOne(i, j)))) e.Elastic += 0.5 * _pairs[_mx[i] * _used.Count + _mx[j]].ContactK * overlap * overlap;
                }
            }
            return e;
        }

        /// <summary>Summary of one body.</summary>
        public MatterBodyStats GetBodyStats(int id)
        {
            var s = new MatterBodyStats { Min = new Vector3(float.MaxValue), Max = new Vector3(float.MinValue) };
            if (!ValidBody(id)) return default;
            Vector3 moment = Vector3.Zero, momentum = Vector3.Zero;
            int bonds = 0, initial = 0;
            foreach (int i in _bodies[id].Particles)
            {
                if (_body[i] != id || !Alive(i)) continue;
                Vector3 p = Position(i), v = Velocity(i);
                float m = _mass[i];
                s.Count++;
                s.Mass += m;
                s.Min = Vector3.Min(s.Min, p);
                s.Max = Vector3.Max(s.Max, p);
                moment += p * m;
                momentum += v * m;
                s.KineticEnergy += 0.5f * m * v.LengthSquared();
                bonds += CloseBonds(i);
                initial += _nBonds0[i];
            }
            if (s.Count == 0) return default;
            s.CenterOfMass = moment / s.Mass;
            s.MeanVelocity = momentum / s.Mass;
            s.Damage = initial > 0 ? Math.Max(0f, 1f - bonds / (float)initial) : 0f;
            return s;
        }

        /// <summary>
        /// Number of connected fragments of a body (bonded groups) with at least
        /// <paramref name="minParticles"/> particles.
        /// </summary>
        public int CountFragments(int id, int minParticles = 1)
        {
            if (!ValidBody(id)) return 0;
            var seen = new HashSet<int>();
            var queue = new Queue<int>();
            int fragments = 0;
            foreach (int seed in _bodies[id].Particles)
            {
                if (_body[seed] != id || !Alive(seed) || !seen.Add(seed)) continue;
                int size = 0;
                queue.Enqueue(seed);
                while (queue.Count > 0)
                {
                    int i = queue.Dequeue();
                    size++;
                    for (int s = 0; s < _nBonds[i]; s++)
                    {
                        int j = _bonds[i * _slots + s].J;
                        if (j >= 0 && seen.Add(j)) queue.Enqueue(j);
                    }
                }
                if (size >= minParticles) fragments++;
            }
            return fragments;
        }

        /// <summary>Everything about one particle.</summary>
        public MatterProbe Probe(int index)
        {
            if (index < 0 || index >= _count) throw new ArgumentOutOfRangeException(nameof(index));
            int initial = _nBonds0[index];
            return new MatterProbe
            {
                Position = Position(index), Velocity = Velocity(index), Material = MatterMaterials.ByIndex(_mat[index]),
                Mass = _mass[index], Temperature = _node[index].T, Bonds = CloseBonds(index), Body = _body[index],
                State = (MatterState)_state[index],
                Damage = initial == 0 ? 0 : Math.Max(0f, 1f - CloseBonds(index) / (float)initial),
            };
        }

        /// <summary>First particle hit by a ray, treating particles as spheres of diameter h.</summary>
        public bool Raycast(Vector3 origin, Vector3 direction, float maxDistance, out MatterHit hit)
        {
            hit = new MatterHit { Index = -1, Body = -1, Distance = maxDistance };
            if (!(direction.LengthSquared() > 0)) return false;
            direction = Vector3.Normalize(direction);
            float radius = 0.55f * _h;
            for (int i = 0; i < _count; i++)
            {
                if (!Alive(i) || (_state[i] & GasBit) != 0) continue;
                Vector3 to = Position(i) - origin;
                float along = Vector3.Dot(to, direction);
                float off = to.LengthSquared() - along * along;
                if (off > radius * radius) continue;
                float t = along - (float)Math.Sqrt(radius * radius - off);
                if (t < 0 || t >= hit.Distance) continue;
                hit.Index = i;
                hit.Body = _body[i];
                hit.Distance = t;
                hit.Point = origin + direction * t;
            }
            return hit.Index >= 0;
        }

        private Array[] StateArrays() => new Array[]
        {
            _node, _next, _mat, _mx, _state, _body, _uid, _nBonds, _nBonds0, _quiet, _mass, _invMass, _heatCapacity, _soft,
            _detTime, _fuel, _age, _bonds, _chunkAwake, _head, _gridNext, _gridPrev, _bucket, _cell, _contacts, _contactCount,
            _refX, _refY, _refZ, _cracked, _size,
        };

        // Elements of each state array that are meaningful for the current particle count.
        private int Used(int array, Array a)
        {
            if (a == _head || a == _chunkAwake) return a.Length;
            if (a == _bonds) return _count * _slots;
            if (a == _contacts) return _count * _maxContacts;
            return _count;
        }

        /// <summary>Copies the whole state, for editor reset and rewind.</summary>
        public MatterSnapshot Save()
        {
            Array[] live = StateArrays();
            var copy = new Array[live.Length];
            for (int k = 0; k < live.Length; k++)
            {
                int n = Used(k, live[k]);
                copy[k] = Array.CreateInstance(live[k].GetType().GetElementType()!, n);
                Array.Copy(live[k], copy[k], n);
            }
            var detonations = _detonations.ToArray();
            var bodies = new object[_bodies.Count];
            for (int b = 0; b < bodies.Length; b++) bodies[b] = Copy(_bodies[b]);
            var joints = new object[_joints.Count];
            for (int k = 0; k < joints.Length; k++) joints[k] = Copy(_joints[k]);
            return new MatterSnapshot
            {
                Owner = this, Flows = (FlowSlot[])_flows.Clone(), NextFlow = _nextFlow, Arrays = copy, Count = _count, AwakeCount = _awakeCount, NextUid = _nextUid, GasCount = _gasCount,
                NextJoint = _nextJoint, Time = _time, Steps = _steps, MaxSpeed = _maxSpeed, GasSpeed = _gasSpeed,
                NextDetonation = _nextDetonation, ListDirty = _listDirty, AnySoft = _anySoft, Free = _free.ToArray(), Fresh = _fresh.ToArray(), Exposed = _exposed.ToArray(),
                Used = _used.ToArray(), Detonations = detonations, Bodies = bodies, Joints = joints, Ledger = _ledger, Ignored = System.Linq.Enumerable.ToArray(_ignored), Marks = _marks.ToArray(), Traces = _traces.ToArray(),
            };
        }

        /// <summary>Returns the world to a saved state. Pending events are dropped.</summary>
        public void Restore(MatterSnapshot snapshot)
        {
            if (snapshot == null) throw new ArgumentNullException(nameof(snapshot));
            if (snapshot.Owner != this) throw new ArgumentException("The snapshot belongs to another world.", nameof(snapshot));
            Array[] live = StateArrays();
            // Slots made after the snapshot are free again: take them out of the grid, or a particle
            // made there later would be linked through stale neighbours.
            for (int i = snapshot.Count; i < _count; i++) { _bucket[i] = -1; _contactCount[i] = 0; _nBonds[i] = 0; _state[i] = 0; }
            // The node buffers swap every substep, so restore into whatever is current.
            for (int k = 0; k < live.Length; k++) Array.Copy(snapshot.Arrays[k], live[k], snapshot.Arrays[k].Length);
            _count = snapshot.Count;
            _awakeCount = snapshot.AwakeCount;
            _nextUid = snapshot.NextUid;
            _gasCount = snapshot.GasCount;
            _nextJoint = snapshot.NextJoint;
            _time = snapshot.Time;
            _steps = snapshot.Steps;
            _maxSpeed = snapshot.MaxSpeed;
            _gasSpeed = snapshot.GasSpeed;
            _nextDetonation = snapshot.NextDetonation;
            _listDirty = snapshot.ListDirty;
            _anySoft = snapshot.AnySoft;
            FindSized();
            _marks.Clear();
            if (snapshot.Marks != null) _marks.AddRange((MatterMark[])snapshot.Marks);
            _traces.Clear();
            _traces.AddRange(snapshot.Traces);
            _traceVersion++;
            _ledger = snapshot.Ledger;
            // The flows are replaced whole, never changed in place: a shallow copy is enough.
            _flows = snapshot.Flows == null ? Array.Empty<FlowSlot>() : (FlowSlot[])((FlowSlot[])snapshot.Flows).Clone();
            _nextFlow = snapshot.NextFlow;
            _ignored.Clear();
            foreach (long pair in snapshot.Ignored) _ignored.Add(pair);
            _free.Clear();
            for (int k = snapshot.Free.Length - 1; k >= 0; k--) _free.Push(snapshot.Free[k]);
            _fresh.Clear();
            _fresh.AddRange(snapshot.Fresh);
            _exposed.Clear();
            _exposed.AddRange(snapshot.Exposed);
            _used.Clear();
            _local.Clear();
            foreach (int global in snapshot.Used) { _local[global] = _used.Count; _used.Add(global); }
            RefreshMaterials();
            _detonations.Clear();
            _detonations.AddRange((Detonation[])snapshot.Detonations);
            _bodies.Clear();
            foreach (object b in snapshot.Bodies) _bodies.Add(Copy((BodyRecord)b));
            _joints.Clear();
            _jointViews.Clear();
            foreach (object j in snapshot.Joints)
            {
                JointData data = Copy((JointData)j);
                _joints.Add(data);
                _jointViews.Add(data.Joint);
            }
            lock (_eventGate) _eventCount = 0;
            for (int c = 0; c < _viewDirty.Length; c++) _viewDirty[c] = true;
            _anyViewDirty = true;
        }

        private static BodyRecord Copy(BodyRecord b)
        {
            var c = new BodyRecord { Together = b.Together, Anchored = b.Anchored, Rope = b.Rope, Awake = b.Awake, Quiet = b.Quiet };
            c.Particles.AddRange(b.Particles);
            return c;
        }

        private static JointData Copy(JointData d)
        {
            MatterJoint j = d.Joint;
            return new JointData
            {
                Joint = new MatterJoint
                {
                    Id = j.Id, Kind = j.Kind, BodyA = j.BodyA, BodyB = j.BodyB, PointA = j.PointA, PointB = j.PointB,
                    RestLength = j.RestLength, Stiffness = j.Stiffness, Damping = j.Damping, TargetSpeed = j.TargetSpeed,
                    MaxTorque = j.MaxTorque, Angle = j.Angle, RestAngle = j.RestAngle, Axis = j.Axis, BreakLoad = j.BreakLoad, Load = j.Load, Broken = j.Broken,
                },
                A = Copy(d.A),
                B = Copy(d.B),
                SeenRest = d.SeenRest,
                SeenStiffness = d.SeenStiffness,
                Carried = d.Carried,
                LocalAxis = d.LocalAxis,
                SeenAxis = d.SeenAxis,
            };
        }

        private static Patch Copy(Patch p) => new Patch
        {
            Body = p.Body, World = p.World, Index = p.Index, Uid = p.Uid, Local = p.Local, Anchor = p.Anchor,
            Angle = p.Angle, Rotation = p.Rotation,
        };
    }
}
