using System;
using System.Collections.Generic;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter
{
    /// <summary>
    /// What a fast thing left on a surface it struck or slid along: a streak, or a ring where it met it
    /// head on. A record only: the heat of the friction is already in the particles.
    /// </summary>
    public struct MatterTrace
    {
        /// <summary>
        /// The particle of the surface the trace is fixed to, or -1 for the ground, and two beside it (-1 when it
        /// had none): the vectors below are given in the frame the three span, so that they turn with the surface.
        /// </summary>
        public int Uid, Beside, Across;
        /// <summary>First point of contact from the centre of that particle (world point on the ground).</summary>
        public Vector3 Offset;
        /// <summary>The way the striker moved when it arrived, unit.</summary>
        public Vector3 Way;
        /// <summary>Whether <see cref="Normal"/> is that of the surface and stays as it is.</summary>
        public bool Faced;
        /// <summary>
        /// Out of the surface (not unit): the open side of the struck particle, or else the sum of the contact
        /// normals. The contacts alone lean against the front of the thing and would tilt a streak.
        /// </summary>
        public Vector3 Normal;
        /// <summary>How far contact reached back and ahead of the first point along the surface, and into it, metres.</summary>
        public float Back, Ahead, Depth;
        /// <summary>Width across, metres.</summary>
        public float Width;
        /// <summary>Joules of friction work spent on the spot, by both sides.</summary>
        public float Energy;
        /// <summary>Highest flash temperature at the contact, K.</summary>
        public float Flash;
        /// <summary>Highest temperature of a layer of the surface that the sustained rubbing gives, K.</summary>
        public float Heat;
        /// <summary>World time of the first and last contact, seconds in contact, and the fastest sliding, m/s.</summary>
        public float Time, Last, Duration, Speed;
        /// <summary>Bodies of the striker and of the surface (-1 the ground).</summary>
        public int Striker, Surface;
        /// <summary>Registry indices of the material left behind (the softer one) and of the surface.</summary>
        public ushort Smear, Material;
        /// <summary>A hole burnt by a jet rather than a thing that touched.</summary>
        public bool Jet;

        /// <summary>The direction of the streak in the plane of the surface, unit, or zero.</summary>
        public Vector3 Tangent
        {
            get
            {
                Vector3 n = Unit(Normal);
                return Unit(Way - n * Vector3.Dot(Way, n));
            }
        }

        /// <summary>Length of the streak along the surface, metres.</summary>
        public float Length => Back + Ahead;

        /// <summary>A blow head on that did not travel along the surface.</summary>
        public bool Ring => !Jet && Math.Abs(Vector3.Dot(Way, Unit(Normal))) > 0.85f;

        /// <summary>Friction work per area of the trace, J/m^2.</summary>
        public float PerArea => Energy / Math.Max(1e-8f, (Length + Width) * Width);

        /// <summary>Seconds one point of the surface was rubbed.</summary>
        public float Rubbed => Duration * Width / Math.Max(1e-6f, Length + Width);

        internal static Vector3 Unit(Vector3 v) => v.LengthSquared() > 1e-12f ? Vector3.Normalize(v) : Vector3.Zero;
    }

    // Traces of fast contacts. The solver queues the contacts that are fast enough; here, serially
    // and in chunk order, they are gathered into one record for each pass of a thing over a surface.
    // Nothing moves or warms because of a trace, except that a surface rubbed long enough catches fire.
    public sealed partial class MatterWorld
    {
        /// <summary>Relative speed above which a contact is followed, m/s.</summary>
        public const float ScrapeSpeed = 8f;
        private const float ScrapeSpeed2 = ScrapeSpeed * ScrapeSpeed;
        private const float RingSpeed = 20f;
        private const float SeenDepth = 3e-4f;
        private const int TraceLimit = 192, ScrapeLimit = 256, TraceSearch = 48;

        private readonly struct Scrape
        {
            public readonly int I, J;                // J < 0: the ground
            public readonly float Force, Work;       // normal force N, friction work J
            public readonly Vector3 Velocity;        // of J seen from I (of I for the ground)
            public Scrape(int i, int j, float force, float work, Vector3 velocity) { I = i; J = j; Force = force; Work = work; Velocity = velocity; }
        }

        private readonly List<MatterTrace> _traces = new List<MatterTrace>();
        private int _traceVersion;

        /// <summary>Whether fast contacts leave traces (they do not change the motion either way).</summary>
        public bool Tracing { get; set; } = true;

        /// <summary>The traces left by fast contacts, oldest first.</summary>
        public IReadOnlyList<MatterTrace> Traces => _traces;

        private MatterTrace[] _traceCopy = Array.Empty<MatterTrace>();
        private int _copied;

        /// <summary>The traces as they are now, in an array that never changes: the same one until a trace does.</summary>
        public MatterTrace[] CopyTraces()
        {
            if (_copied != _traceVersion) { _traceCopy = _traces.Count == 0 ? Array.Empty<MatterTrace>() : _traces.ToArray(); _copied = _traceVersion; }
            return _traceCopy;
        }

        private void ApplyScrapes(Chunk q)
        {
            foreach (Scrape s in q.Scrapes)
            {
                if (!Tracing || !Alive(s.I) || s.J >= 0 && !Alive(s.J)) continue;
                bool floor = s.J < 0;
                Follow(s, Position(s.I), floor ? default : Position(s.J), floor ? 0 : Velocity(s.I).LengthSquared(), floor ? 0 : Velocity(s.J).LengthSquared());
            }
            q.Scrapes.Clear();
        }

        private static bool LeavesTraces(MatterMaterial m) =>
            (m.Phase == MatterPhase.Solid || m.Phase == MatterPhase.Explosive) && m.Id != "flesh" && m.Id != "muscle" && m.Id != "fat"
            && m.Id != "skin" && m.Id != "bone";

        /// <summary>Metals whose abraded dust burns: they throw sparks when something hard wears them.</summary>
        public static bool SparkingMetal(MatterMaterial m) =>
            m.Category == MatterCategory.Metal && (m.Id.StartsWith("steel", StringComparison.Ordinal) || m.Id == "cast_iron" || m.Id == "iron"
                || m.Id == "titanium" || m.Id == "uranium_du" || m.Id == "magnesium" || m.Id == "nickel_superalloy");

        // Hard enough to tear dust off a sparking metal: the sparking metals, tungsten, stone, concrete and ceramics.
        private static bool Wears(MatterMaterial m) =>
            SparkingMetal(m) || m.Id == "tungsten" || m.Id == "tungsten_carbide" || m.Category == MatterCategory.Rock
            || m.Category == MatterCategory.Construction && m.TensileStrength > 1e6f || m.Category == MatterCategory.Ceramic;

        /// <summary>The material of the pair that sparks, or null. Lead, copper, aluminium and soft things never do.</summary>
        public static MatterMaterial? Sparking(MatterMaterial a, MatterMaterial b) =>
            SparkingMetal(a) && Wears(b) ? a : SparkingMetal(b) && Wears(a) ? b : null;

        // Pressure a material bears before it gives way: what presses the two real surfaces together.
        private static float Hardness(MatterMaterial m) =>
            Math.Max(1e6f, m.YieldStrength > 0 ? 3f * m.YieldStrength : m.TensileStrength * m.CompressionFactor);

        private static float Diffusivity(MatterMaterial m) => m.ThermalConductivity / Math.Max(1f, m.Density * m.SpecificHeat);

        private static float Effusivity(MatterMaterial m) => (float)Math.Sqrt(m.ThermalConductivity * m.Density * m.SpecificHeat);

        /// <summary>
        /// Flash temperature at a sliding contact after Blok and Jaeger, K: a spot as wide as the load needs on
        /// the softer material, the surface seeing it pass at the given speed, the slider carrying it for the time
        /// given; never above the melting point of either.
        /// </summary>
        public static float FlashTemperature(MatterMaterial surface, MatterMaterial slider, float load, float speed,
            float time, float widest, float ambient)
        {
            float hard = Math.Min(Hardness(surface), Hardness(slider));
            float a = Math.Min(widest, (float)Math.Sqrt(Math.Max(0f, load) / (Math.PI * hard)));
            float mu = Math.Min(1f, 0.5f * (surface.Friction + slider.Friction));
            float flux = mu * hard * speed;
            if (!(flux > 0) || !(a > 0)) return ambient;
            // Stationary and fast-moving source; the slider holds the spot, which heats only as deep as time allows.
            float passing = flux * Math.Min(a, 1.6f * (float)Math.Sqrt(Diffusivity(surface) * a / Math.Max(speed, 0.01f))) / surface.ThermalConductivity;
            float held = flux * Math.Min(a, 1.13f * (float)Math.Sqrt(Diffusivity(slider) * Math.Max(time, a / speed))) / slider.ThermalConductivity;
            // Blok: the heat divides so that both faces are equally hot.
            float rise = 1f / (1f / Math.Max(1e-3f, passing) + 1f / Math.Max(1e-3f, held));
            float limit = Math.Min(Math.Min(surface.MeltingPoint, slider.MeltingPoint), 1800f);
            return Math.Min(ambient + rise, limit);
        }

        // Positions and squared speeds are those of the two at the contact: the host's, or what a device saw.
        private void Follow(in Scrape s, Vector3 pi, Vector3 pj, float vi, float vj)
        {
            int i = s.I, j = s.J;
            int striker = i, surface = j;
            Vector3 at = pi, under = pj;
            Vector3 velocity = s.Velocity;   // of the striker seen from the surface
            if (j >= 0)
            {
                if (vj > vi) { striker = j; surface = i; (at, under) = (under, at); }
                else velocity = -velocity;
            }
            MatterMaterial hit = MatterMaterials.ByIndex(_mat[striker]);
            MatterMaterial on = surface < 0 ? MatterMaterials.ById("concrete") : MatterMaterials.ByIndex(_mat[surface]);
            if (!LeavesTraces(hit) || !LeavesTraces(on)) return;
            float speed = velocity.Length();
            if (speed < ScrapeSpeed) return;

            Vector3 normal, point;
            if (surface < 0)
            {
                normal = Vector3.UnitY;
                point = at;
                point.Y = Settings.BoundsMin.Y;
            }
            else
            {
                normal = MatterTrace.Unit(at - under);
                if (normal == Vector3.Zero) return;
                float a = SizeOf(striker), b = SizeOf(surface);
                point = under + normal * (0.5f * b * Math.Min(1f, a / b));
            }
            Vector3 way = velocity / speed;
            float into = Math.Abs(Vector3.Dot(way, normal));
            float slide = speed * (float)Math.Sqrt(Math.Max(0f, 1f - into * into));
            int strikerBody = _body[striker], surfaceBody = surface < 0 ? -1 : _body[surface];
            float now = (float)_time;

            int k = _traces.Count - 1;
            MatterTrace t = default;
            for (int last = Math.Max(0, _traces.Count - TraceSearch); k >= last; k--)
            {
                t = _traces[k];
                if (t.Striker != strikerBody || t.Surface != surfaceBody || t.Jet || now - t.Last > 0.03f) continue;
                Vector3 from = Local(t, point, surface);
                Vector3 along = t.Tangent;
                float s0 = Math.Max(-t.Back, Math.Min(t.Ahead, Vector3.Dot(from, along)));
                if ((from - along * s0).Length() < t.Width + 3f * _h) break;
            }
            if (k < 0 || k < _traces.Count - TraceSearch)
            {
                // Something that only falls or leans does not mark: it takes a real blow, or sliding.
                if (slide < ScrapeSpeed && speed < RingSpeed) return;
                if (surface >= 0 && slide < ScrapeSpeed && _size[striker] > 0) return;   // small things leave marks of their own
                if (_traces.Count >= TraceLimit) Forget();
                t = new MatterTrace
                {
                    Uid = surface < 0 ? -1 : _uid[surface], Beside = -1, Across = -1, Width = WidthOf(strikerBody, striker, way), Time = now, Last = -1, Striker = strikerBody, Surface = surfaceBody,
                    Smear = _mat[striker], Material = surface < 0 ? (ushort)MatterMaterials.IndexOf(on) : _mat[surface],
                };
                if (surface >= 0 && Hardness(on) < Hardness(hit)) t.Smear = _mat[surface];
                if (surface >= 0) Beside2(surface, out t.Beside, out t.Across);
                TraceFrame(t, surface, out Vector3 x0, out Vector3 y0, out Vector3 z0, out Vector3 o0);
                t.Offset = surface < 0 ? point : In(point - o0, x0, y0, z0);
                t.Way = In(way, x0, y0, z0);
                Vector3 open = surface < 0 ? Vector3.UnitY : OpenSide(surface);
                if (open != Vector3.Zero) { t.Normal = In(open, x0, y0, z0); t.Faced = true; }
                k = _traces.Count;
                _traces.Add(t);
            }

            TraceFrame(t, surface, out Vector3 x, out Vector3 y, out Vector3 z, out _);
            Vector3 offset = Local(t, point, surface);
            if (!t.Faced) t.Normal += In(normal, x, y, z) * Math.Max(1f, s.Force);
            float reach = Vector3.Dot(offset, t.Tangent);
            t.Ahead = Math.Min(30f, Math.Max(t.Ahead, reach));
            t.Back = Math.Min(30f, Math.Max(t.Back, -reach));
            t.Depth = Math.Min(10f, Math.Max(t.Depth, Vector3.Dot(offset, t.Way)));
            if (t.Last != now) t.Duration += _dt;
            t.Last = now;
            t.Speed = Math.Max(t.Speed, slide);
            t.Energy += s.Work;
            float ambient = Settings.AmbientTemperature;
            t.Flash = Math.Max(t.Flash, FlashTemperature(on, hit, s.Force, slide, t.Duration, 0.5f * t.Width, ambient));

            // The layer under a spot rubbed for a while: a semi-infinite solid taking its share of the work.
            float rubbed = Math.Max(1e-5f, t.Rubbed);
            float share = Effusivity(on) / (Effusivity(on) + Effusivity(hit));
            float flux = share * t.PerArea / rubbed;
            // What shows is a layer a few tenths of a millimetre deep: a blow too short to warm that much
            // heats only a skin of microns, which nobody sees.
            float deep = share * t.PerArea / Math.Max(1f, on.Density * on.SpecificHeat * SeenDepth);
            float layer = Math.Min(t.Flash, ambient + Math.Min(deep, 1.13f * flux * (float)Math.Sqrt(rubbed) / Effusivity(on)));
            t.Heat = Math.Max(t.Heat, layer);
            _traces[k] = t;
            _traceVersion++;

            if (surface < 0) return;
            // Fire takes a layer a few tenths of a millimetre deep at ignition, which wood needs half a second to get.
            ref MaterialInfo m = ref _info[_mx[surface]];
            if (m.Combustion > 0 && m.Ignition > 0 && rubbed >= 0.5f && layer >= m.Ignition
                && (_state[surface] & (byte)(MatterState.Burning | MatterState.Burnt | MatterState.Gas | MatterState.Fixed)) == 0)
            {
                _fuel[surface] = 1f;
                Wake(surface);
                SetState(surface, (byte)(_state[surface] | (byte)MatterState.Burning));
            }
            if ((_steps & 7) == 0 && slide > ScrapeSpeed && t.Flash > 1100f && Sparking(on, hit) is { } metal)
                Emit(new MatterEvent
                {
                    Kind = MatterEventKind.Scrape, Position = point, Velocity = (way - normal * Vector3.Dot(way, normal)) * speed + normal * (0.15f * speed),
                    Intensity = slide, Material = (ushort)MatterMaterials.IndexOf(metal),
                });
        }

        // Room for a new trace: the faintest of the older half goes, so that a shower of debris does not wipe the grooves.
        private void Forget()
        {
            int faint = 0;
            for (int k = 1; k < TraceLimit / 2; k++)
                if (_traces[k].Energy < _traces[faint].Energy) faint = k;
            _traces.RemoveAt(faint);
        }

        private static Vector3 In(Vector3 v, Vector3 x, Vector3 y, Vector3 z) =>
            new Vector3(Vector3.Dot(v, x), Vector3.Dot(v, y), Vector3.Dot(v, z));

        /// <summary>
        /// The frame of a particle and two beside it; the axes of the world when they do not span one. The same
        /// three at rest give the frame the trace keeps in the material.
        /// </summary>
        public static void SpanFrame(Vector3 at, Vector3 beside, Vector3 across, out Vector3 x, out Vector3 y, out Vector3 z)
        {
            x = MatterTrace.Unit(beside - at);
            Vector3 other = across - at;
            y = MatterTrace.Unit(other - x * Vector3.Dot(other, x));
            if (x == Vector3.Zero || y == Vector3.Zero) { x = Vector3.UnitX; y = Vector3.UnitY; }
            z = Vector3.Cross(x, y);
        }

        private int Find(int uid, int near)
        {
            if (near >= 0)
            {
                if (_uid[near] == uid) return near;
                for (int s = 0; s < _nBonds[near]; s++)
                {
                    int j = _bonds[near * _slots + s].J;
                    if (j >= 0 && _uid[j] == uid) return j;
                }
            }
            for (int i = 0; i < _count; i++)
                if (_uid[i] == uid) return i;
            return -1;
        }

        private void TraceFrame(in MatterTrace t, int surface, out Vector3 x, out Vector3 y, out Vector3 z, out Vector3 origin)
        {
            x = Vector3.UnitX; y = Vector3.UnitY; z = Vector3.UnitZ; origin = default;
            if (t.Uid < 0) return;
            int a = Find(t.Uid, surface);
            if (a < 0) { origin = new Vector3(1e9f); return; }
            origin = Position(a);
            if (t.Beside < 0) return;
            int b = Find(t.Beside, a), c = Find(t.Across, a);
            if (b >= 0 && c >= 0) SpanFrame(origin, Position(b), Position(c), out x, out y, out z);
        }

        // A world point from the first point of a trace, in the axes of the trace.
        private Vector3 Local(in MatterTrace t, Vector3 point, int surface)
        {
            if (t.Uid < 0) return point - t.Offset;
            TraceFrame(t, surface, out Vector3 x, out Vector3 y, out Vector3 z, out Vector3 origin);
            return In(point - origin, x, y, z) - t.Offset;
        }

        // The way out of the body at a particle of its surface: away from those bonded to it. Zero inside.
        private Vector3 OpenSide(int i)
        {
            Vector3 at = Position(i), sum = default;
            for (int s = 0; s < _nBonds[i]; s++)
            {
                int j = _bonds[i * _slots + s].J;
                if (j >= 0) sum += MatterTrace.Unit(Position(j) - at);
            }
            return sum.Length() > 1f ? MatterTrace.Unit(-sum) : Vector3.Zero;
        }

        // Two particles bonded to this one that are not in line with it.
        private void Beside2(int i, out int beside, out int across)
        {
            beside = across = -1;
            Vector3 at = Position(i), first = default;
            for (int s = 0; s < _nBonds[i]; s++)
            {
                int j = _bonds[i * _slots + s].J;
                if (j < 0) continue;
                Vector3 d = MatterTrace.Unit(Position(j) - at);
                if (beside < 0) { beside = _uid[j]; first = d; }
                else if (Math.Abs(Vector3.Dot(d, first)) < 0.8f) { across = _uid[j]; return; }
            }
            beside = -1;
        }

        // How wide the thing is across its way: most of it, since only the middle of a round face bears hard.
        private float WidthOf(int body, int particle, Vector3 way)
        {
            Vector3 at = Position(particle);
            float far = 0;
            int seen = 0;
            foreach (int i in _bodies[body].Particles)
            {
                if (_body[i] != body || !Alive(i)) continue;
                Vector3 d = Position(i) - at;
                // Pieces that broke off and flew apart are not part of its face.
                if (d.LengthSquared() < 25f * _h * _h) far = Math.Max(far, (d - way * Vector3.Dot(d, way)).LengthSquared());
                if (++seen == 400) break;
            }
            float size = SizeOf(particle);
            return Math.Max(0.35f * size, Math.Min(5f * _h, 0.7f * ((float)Math.Sqrt(far) + 0.5f * size)));
        }

        /// <summary>
        /// Records the hot wall of a hole a jet cut from <paramref name="front"/>: nothing is heated, the
        /// surfaces around it only show it.
        /// </summary>
        public void Bore(Vector3 front, Vector3 direction, float length, float radius, float temperature)
        {
            if (!Tracing) return;
            Vector3 way = MatterTrace.Unit(direction);
            int copper = MatterMaterials.IndexOf(MatterMaterials.ById("copper"));
            var bodies = new List<int>();
            // One record on every body the jet went through, from where it met it.
            for (float s = 0; s <= length && bodies.Count < 8; s += _h)
            {
                Vector3 at = front + way * s;
                int best = -1;
                float nearest = radius + 2.5f * _h;
                nearest *= nearest;
                for (int i = 0; i < _count; i++)
                {
                    if (!Alive(i) || (_state[i] & GasBit) != 0) continue;
                    float d = Vector3.DistanceSquared(Position(i), at);
                    if (d < nearest && !bodies.Contains(_body[i])) { nearest = d; best = i; }
                }
                if (best < 0) continue;
                bodies.Add(_body[best]);
                if (_traces.Count >= TraceLimit) Forget();
                var t = new MatterTrace { Uid = _uid[best], Beside = -1, Across = -1 };
                Beside2(best, out t.Beside, out t.Across);
                TraceFrame(t, best, out Vector3 x, out Vector3 y, out Vector3 z, out Vector3 origin);
                Vector3 local = In(way, x, y, z);
                _traces.Add(new MatterTrace
                {
                    Uid = t.Uid, Beside = t.Beside, Across = t.Across, Offset = In(at - origin, x, y, z), Way = local, Normal = -local, Depth = length - s, Width = 2f * radius + _h,
                    Energy = 2e6f * (2f * radius + _h) * (2f * radius + _h), Flash = temperature, Heat = temperature, Time = (float)_time, Last = (float)_time,
                    Speed = 2000f, Striker = -1, Surface = _body[best], Smear = (ushort)copper, Material = _mat[best], Jet = true,
                });
                _traceVersion++;
            }
        }

        private void WriteTraces(System.IO.BinaryWriter w)
        {
            WriteVar(w, _traces.Count);
            foreach (MatterTrace t in _traces)
            {
                w.Write(t.Uid); w.Write(t.Beside); w.Write(t.Across); Write(w, t.Offset); Write(w, t.Way); Write(w, t.Normal);
                w.Write(t.Back); w.Write(t.Ahead); w.Write(t.Depth); w.Write(t.Width); w.Write(t.Energy); w.Write(t.Flash); w.Write(t.Heat);
                w.Write(t.Time); w.Write(t.Last); w.Write(t.Duration); w.Write(t.Speed); w.Write(t.Striker); w.Write(t.Surface);
                w.Write(MatterMaterials.ByIndex(t.Smear).Id); w.Write(MatterMaterials.ByIndex(t.Material).Id); w.Write(t.Jet); w.Write(t.Faced);
            }
        }

        private static MatterTrace[] ReadTraces(System.IO.BinaryReader r)
        {
            var traces = new MatterTrace[ReadCount(r, TraceLimit)];
            ushort Named()
            {
                if (!MatterMaterials.TryGet(r.ReadString(), out MatterMaterial m)) return 0;
                return (ushort)MatterMaterials.IndexOf(m);
            }
            for (int k = 0; k < traces.Length; k++)
            {
                var t = new MatterTrace { Uid = r.ReadInt32(), Beside = r.ReadInt32(), Across = r.ReadInt32(), Offset = ReadVector(r), Way = ReadVector(r), Normal = ReadVector(r) };
                t.Back = Real(r.ReadSingle()); t.Ahead = Real(r.ReadSingle()); t.Depth = Real(r.ReadSingle()); t.Width = Real(r.ReadSingle());
                t.Energy = Real(r.ReadSingle()); t.Flash = Real(r.ReadSingle()); t.Heat = Real(r.ReadSingle());
                t.Time = Real(r.ReadSingle()); t.Last = Real(r.ReadSingle()); t.Duration = Real(r.ReadSingle()); t.Speed = Real(r.ReadSingle());
                t.Striker = r.ReadInt32(); t.Surface = r.ReadInt32();
                t.Smear = Named(); t.Material = Named(); t.Jet = r.ReadBoolean(); t.Faced = r.ReadBoolean();
                Check(t.Width >= 0 && t.Width < 1000 && t.Energy >= 0 && t.Way.LengthSquared() < 4 && t.Back >= 0 && t.Ahead >= 0);
                traces[k] = t;
            }
            return traces;
        }
    }
}
