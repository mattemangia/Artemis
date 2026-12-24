using System;
using System.Collections.Generic;
using System.IO;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter
{
    /// <summary>
    /// Air set in motion by a machine: it is drawn in ahead of a mouth, driven along a duct and
    /// thrown out as a jet. Particles are dragged towards this velocity instead of towards rest.
    /// SI units; lengths are along <see cref="Axis"/>.
    /// </summary>
    public sealed class MatterFlow
    {
        /// <summary>Centre of the intake face.</summary>
        public Vector3 Origin;
        /// <summary>Unit direction from intake to exhaust.</summary>
        public Vector3 Axis = Vector3.UnitX;
        /// <summary>Bore of the duct.</summary>
        public float Radius = 0.3f;
        /// <summary>Radius of a centre body the stream goes round, 0 for an open bore.</summary>
        public float CoreRadius;
        public float Length = 1f;
        /// <summary>How far ahead of the intake the air is drawn in.</summary>
        public float Reach = 1.5f;
        /// <summary>Air speed at the intake face, m/s.</summary>
        public float IntakeSpeed = 15f;
        /// <summary>Air speed leaving the duct, m/s.</summary>
        public float Speed = 30f;
        public float JetLength = 6f;
        /// <summary>Growth of the radius of the jet per metre.</summary>
        public float Spread = 0.15f;
        /// <summary>Strength of the eddies in the jet, as a share of its speed.</summary>
        public float Turbulence = 0.15f;
        /// <summary>Rate (1/s) at which a loose particle of water takes the speed of the air at full strength.</summary>
        public float Coupling = 40f;
        /// <summary>Multiplier of the air drag of bonded particles at full strength.</summary>
        public float SolidDrag = 6f;
        /// <summary>The same in the jet behind the duct, which pushes much harder than its speed alone would.</summary>
        public float JetDrag = 6f;
        /// <summary>Temperature of the exhaust air, K; 0 heats nothing.</summary>
        public float Temperature;
        /// <summary>Rate (1/s) at which an exposed particle takes the temperature of hotter air.</summary>
        public float Heating = 1f;
        /// <summary>Stretch of the duct (fractions of its length) where loose fuel is lit.</summary>
        public float BurnerStart = 0.45f, BurnerEnd = 0.75f;
        /// <summary>Temperature given to flammable loose particles in the burner, K; 0 lights nothing.</summary>
        public float BurnerTemperature;
        /// <summary>Bodies the flow leaves alone: those of the machine itself.</summary>
        public int[] Exclude = Array.Empty<int>();

        public MatterFlow Clone()
        {
            var c = (MatterFlow)MemberwiseClone();
            c.Exclude = (int[])Exclude.Clone();
            return c;
        }

        /// <summary>
        /// Velocity of the air at a point and how strongly the flow holds there, 0..1.
        /// False outside the flow.
        /// </summary>
        public bool Sample(Vector3 point, out Vector3 velocity, out float weight)
        {
            velocity = default;
            weight = 0;
            Vector3 d = point - Origin;
            float s = d.X * Axis.X + d.Y * Axis.Y + d.Z * Axis.Z;
            Vector3 radial = d - Axis * s;
            float r = MathF.Sqrt(radial.X * radial.X + radial.Y * radial.Y + radial.Z * radial.Z);
            if (s > Length + JetLength || s < -Reach) return false;
            // Sideways of the axis; straight ahead the side does not matter but has to be fixed.
            Vector3 n = r > 1e-5f ? radial / r : Side();
            if (s < 0)
            {
                float outside = MathF.Max(0f, r - Radius);
                float distance = MathF.Sqrt(s * s + outside * outside);
                if (distance >= Reach) return false;
                float near = distance / Reach;
                weight = 1f - near * near;
                // Towards a point just inside the mouth, past the centre body.
                float ring = CoreRadius > 0
                    ? MathF.Min(MathF.Max(r, MathF.Min(1.6f * CoreRadius, 0.7f * Radius)), 0.7f * Radius)
                    : MathF.Min(r, 0.6f * Radius);
                // What comes from the side is first brought in front of the mouth, so as not to
                // run into the lip.
                float wide = MathF.Max(0f, MathF.Min(1f, (r - 0.8f * Radius) / (0.4f * Radius)));
                Vector3 to = Origin + Axis * (Radius * (0.3f - 1.1f * wide)) + n * ring - point;
                float length = to.Length();
                if (!(length > 1e-6f)) to = Axis; else to /= length;
                float fall = Radius / (Radius + distance);
                velocity = to * (IntakeSpeed * fall * MathF.Sqrt(fall) * weight);
                return true;
            }
            if (s <= Length)
            {
                if (r > Radius) return false;
                weight = 1f;
                float t = s / Length;
                float speed = IntakeSpeed + (Speed - IntakeSpeed) * t * t * (3f - 2f * t);
                float mid = CoreRadius > 0 ? 0.5f * (Radius + CoreRadius) : 0f;
                float half = CoreRadius > 0 ? 0.5f * (Radius - CoreRadius) : Radius;
                float steer = MathF.Max(-1f, MathF.Min(1f, (mid - r) / MathF.Max(1e-5f, half)));
                velocity = Axis * speed + n * (0.12f * speed * steer);
                return true;
            }
            float u = s - Length;
            float width = Radius + Spread * u;
            if (r >= width) return false;
            float along = u / JetLength;
            float decay = (1f - along * along) / (1f + 3f * along);
            float across = r / width;
            float edge = 1f - across * across * across * across;
            weight = MathF.Min(1f, 1.5f * decay) * edge;
            velocity = (Axis + n * (Spread * across)) * (Speed * MathF.Sqrt(MathF.Max(0f, decay)) * edge);
            // Eddies, fixed in space so that the same state always moves the same way.
            float eddy = Turbulence * velocity.Length() * MathF.Min(1f, u / (2f * Radius));
            velocity += new Vector3(
                MathF.Sin(17f * point.Y + 11f * point.Z + 5f * point.X),
                MathF.Sin(19f * point.X + 7f * point.Z + 3f * point.Y),
                Axis.Z != 0 || point.Z != Origin.Z ? MathF.Sin(13f * point.X + 23f * point.Y) : 0f) * eddy;
            return true;
        }

        private Vector3 Side()
        {
            var side = new Vector3(-Axis.Y, Axis.X, 0);
            float length = side.Length();
            return length > 1e-6f ? side / length : Vector3.UnitY;
        }
    }

    // Flows: local air streams that drag, heat and light the particles inside them.
    public sealed partial class MatterWorld
    {
        private struct FlowSlot
        {
            public int Id;
            public MatterFlow Flow;
        }

        private FlowSlot[] _flows = Array.Empty<FlowSlot>();
        private int _nextFlow;
        private const int FlowLimit = 1024;

        /// <summary>Adds a flow (copied) and returns its id.</summary>
        public int AddFlow(MatterFlow flow)
        {
            Validate(flow);
            var list = new FlowSlot[_flows.Length + 1];
            _flows.CopyTo(list, 0);
            int id = _nextFlow++;
            list[_flows.Length] = new FlowSlot { Id = id, Flow = flow.Clone() };
            _flows = list;
            return id;
        }

        /// <summary>Replaces a flow. False when there is none with that id.</summary>
        public bool UpdateFlow(int id, MatterFlow flow)
        {
            Validate(flow);
            for (int k = 0; k < _flows.Length; k++)
            {
                if (_flows[k].Id != id) continue;
                _flows[k].Flow = flow.Clone();
                return true;
            }
            return false;
        }

        public bool RemoveFlow(int id)
        {
            int at = Array.FindIndex(_flows, f => f.Id == id);
            if (at < 0) return false;
            var list = new FlowSlot[_flows.Length - 1];
            Array.Copy(_flows, list, at);
            Array.Copy(_flows, at + 1, list, at, list.Length - at);
            _flows = list;
            return true;
        }

        /// <summary>Copies of the flows, with their ids.</summary>
        public IReadOnlyList<(int Id, MatterFlow Flow)> Flows
        {
            get
            {
                var list = new (int, MatterFlow)[_flows.Length];
                for (int k = 0; k < list.Length; k++) list[k] = (_flows[k].Id, _flows[k].Flow.Clone());
                return list;
            }
        }

        private static void Validate(MatterFlow f)
        {
            if (f == null) throw new ArgumentNullException(nameof(f));
            if (!Finite(f.Origin) || !Finite(f.Axis) || !(f.Radius > 0) || !(f.Length > 0) || !(f.Reach > 0) || !(f.JetLength > 0))
                throw new ArgumentException("A flow needs a finite position and axis and positive sizes.", nameof(f));
        }

        // Sleeping particles the stream should move are woken; bonded ones only by a strong stream.
        private void WakeFlows()
        {
            for (int i = 0; i < _count; i++)
            {
                if ((_state[i] & (AliveBit | SleepBit)) != (AliveBit | SleepBit) || (_state[i] & (byte)MatterState.Fixed) != 0) continue;
                Vector3 p = Position(i);
                foreach (FlowSlot slot in _flows)
                {
                    if (!slot.Flow.Sample(p, out Vector3 u, out float w) || Array.IndexOf(slot.Flow.Exclude, _body[i]) >= 0) continue;
                    float speed = u.LengthSquared();
                    if (_nBonds[i] == 0 ? speed * w > 1f : speed > 64f && w > 0.2f) { Wake(i); break; }
                }
            }
        }

        /// <summary>
        /// Gives the bonded free particles of some bodies the same change of velocity, adding up to an
        /// impulse (N s): the push of an engine, which strains nothing. Returns false when any of
        /// those particles is anchored, and then moves nothing.
        /// </summary>
        public bool PushBodies(ReadOnlySpan<int> bodies, Vector3 impulse)
        {
            if (!Finite(impulse)) return false;
            if (_dim == 2) impulse.Z = 0;
            double mass = 0;
            foreach (int id in bodies)
            {
                if (!ValidBody(id)) continue;
                foreach (int i in _bodies[id].Particles)
                {
                    if (_body[i] != id || !Alive(i)) continue;
                    if ((_state[i] & (byte)MatterState.Fixed) != 0) return false;
                    if (_nBonds[i] > 0) mass += _mass[i];
                }
            }
            if (!(mass > 0)) return false;
            Vector3 dv = impulse / (float)mass;
            foreach (int id in bodies)
            {
                if (!ValidBody(id)) continue;
                foreach (int i in _bodies[id].Particles)
                    if (_body[i] == id && Alive(i) && _nBonds[i] > 0) Kick(i, Velocity(i) + dv);
            }
            return true;
        }

        /// <summary>Number of whole bonds a particle has; 0 for loose matter.</summary>
        public int BondCount(int index) => (uint)index < (uint)_count && Alive(index) ? _nBonds[index] : 0;

        public float ParticleMass(int index) => (uint)index < (uint)_count && Alive(index) ? _mass[index] : 0;

        /// <summary>The particle at the other end of each whole bond of a particle; returns how many were written.</summary>
        public int BondPartners(int index, Span<int> partners)
        {
            int count = Math.Min(BondCount(index), partners.Length);
            for (int s = 0; s < count; s++) partners[s] = _bonds[index * _slots + s].J;
            return count;
        }

        /// <summary>Takes a free particle's velocity a share (0..1) of the way to <paramref name="velocity"/>.</summary>
        public void Blow(int index, Vector3 velocity, float share)
        {
            if ((uint)index >= (uint)_count || !Alive(index) || !(share > 0)) return;
            Vector3 v = Velocity(index);
            Kick(index, v + (velocity - v) * Math.Min(1f, share));
        }

        /// <summary>
        /// Cuts solid matter: among the listed particles, breaks every bond between two that are
        /// given different pieces. Returns how many bonds were cut. Nothing is removed.
        /// </summary>
        public int Cut(ReadOnlySpan<int> particles, ReadOnlySpan<int> pieces)
        {
            if (particles.Length != pieces.Length) throw new ArgumentException("One piece per particle.", nameof(pieces));
            var piece = new Dictionary<int, int>(particles.Length);
            for (int k = 0; k < particles.Length; k++)
                if ((uint)particles[k] < (uint)_count && Alive(particles[k])) piece[particles[k]] = pieces[k];
            int cut = 0;
            foreach (int i in particles)
            {
                if (!piece.TryGetValue(i, out int own)) continue;
                int first = i * _slots;
                for (int s = _nBonds[i] - 1; s >= 0; s--)
                {
                    int j = _bonds[first + s].J;
                    if (j < 0 || !piece.TryGetValue(j, out int other) || other == own) continue;
                    RemoveSlot(j, i);
                    RemoveSlot(i, j);
                    AddContact(i, j);
                    AddContact(j, i);
                    Wake(i);
                    Wake(j);
                    cut++;
                }
            }
            return cut;
        }

        /// <summary>Puts out a burning particle and cools it below its ignition point.</summary>
        public void Quench(int index)
        {
            if ((uint)index >= (uint)_count || !Alive(index) || (_state[index] & (byte)MatterState.Burning) == 0) return;
            Wake(index);
            SetState(index, (byte)(_state[index] & ~(byte)MatterState.Burning));
            MaterialInfo m = _info[_mx[index]];
            float cool = m.Ignition > 0 ? Math.Min(_node[index].T, Math.Max(Settings.AmbientTemperature, m.Ignition - 150f)) : _node[index].T;
            SetTemperature(index, cool);
        }

        // What the flows do to one exposed particle: the velocity of the air around it, the extra
        // drag, and the temperature of the air or of the burner. Read only, safe in parallel.
        private bool FlowAt(FlowSlot[] flows, in Node a, int body, bool loose, int material, float mass,
            out Vector3 air, out float boost, out float grip, out float heat, out float heating, out float burner)
        {
            air = default;
            boost = 1;
            grip = heat = heating = burner = 0;
            bool any = false;
            var p = new Vector3((float)a.X, (float)a.Y, (float)a.Z);
            for (int k = 0; k < flows.Length; k++)
            {
                MatterFlow f = flows[k].Flow;
                if (!f.Sample(p, out Vector3 u, out float w) || Array.IndexOf(f.Exclude, body) >= 0) continue;
                any = true;
                air += u;
                if (loose) grip = MathF.Max(grip, f.Coupling * w * MathF.Min(2f, MathF.Sqrt(1000f * _cellVolume / mass)));
                Vector3 d = p - f.Origin;
                float s = (d.X * f.Axis.X + d.Y * f.Axis.Y + d.Z * f.Axis.Z) / f.Length;
                boost = MathF.Max(boost, 1f + ((s > 1f ? f.JetDrag : f.SolidDrag) - 1f) * w);
                if (f.Temperature > 0 && s > f.BurnerStart)
                {
                    float ambient = Settings.AmbientTemperature;
                    float t = ambient + (f.Temperature - ambient) / (1f + MathF.Max(0f, s - 1f) * f.Length / 2f);
                    if (t > heat) { heat = t; heating = f.Heating * w; }
                }
                if (loose && s >= f.BurnerStart && s <= f.BurnerEnd && f.BurnerTemperature > burner)
                {
                    MaterialInfo m = _info[material];
                    if (m.Combustion > 0 && m.Ignition > 0 && f.BurnerTemperature >= m.Ignition) burner = f.BurnerTemperature;
                }
            }
            return any;
        }

        private static void WriteFlows(BinaryWriter w, FlowSlot[] flows, int next)
        {
            w.Write(next);
            WriteVar(w, flows.Length);
            foreach (FlowSlot slot in flows)
            {
                MatterFlow f = slot.Flow;
                w.Write(slot.Id);
                Write(w, f.Origin); Write(w, f.Axis);
                w.Write(f.Radius); w.Write(f.CoreRadius); w.Write(f.Length); w.Write(f.Reach); w.Write(f.IntakeSpeed); w.Write(f.Speed);
                w.Write(f.JetLength); w.Write(f.Spread); w.Write(f.Coupling); w.Write(f.SolidDrag); w.Write(f.Temperature); w.Write(f.Heating);
                w.Write(f.BurnerStart); w.Write(f.BurnerEnd); w.Write(f.BurnerTemperature); w.Write(f.Turbulence); w.Write(f.JetDrag);
                WriteList(w, f.Exclude);
            }
        }

        private static FlowSlot[] ReadFlows(BinaryReader r, out int next)
        {
            next = r.ReadInt32();
            Check(next >= 0);
            var flows = new FlowSlot[ReadCount(r, FlowLimit)];
            for (int k = 0; k < flows.Length; k++)
            {
                int id = r.ReadInt32();
                var f = new MatterFlow
                {
                    Origin = ReadVector(r), Axis = ReadVector(r),
                    Radius = Real(r.ReadSingle()), CoreRadius = Real(r.ReadSingle()), Length = Real(r.ReadSingle()),
                    Reach = Real(r.ReadSingle()), IntakeSpeed = Real(r.ReadSingle()), Speed = Real(r.ReadSingle()),
                    JetLength = Real(r.ReadSingle()), Spread = Real(r.ReadSingle()), Coupling = Real(r.ReadSingle()),
                    SolidDrag = Real(r.ReadSingle()), Temperature = Real(r.ReadSingle()), Heating = Real(r.ReadSingle()),
                    BurnerStart = Real(r.ReadSingle()), BurnerEnd = Real(r.ReadSingle()), BurnerTemperature = Real(r.ReadSingle()),
                    Turbulence = Real(r.ReadSingle()), JetDrag = Real(r.ReadSingle()),
                };
                f.Exclude = ReadList(r, 100_000);
                Validate(f);
                flows[k] = new FlowSlot { Id = id, Flow = f };
            }
            return flows;
        }
    }
}
