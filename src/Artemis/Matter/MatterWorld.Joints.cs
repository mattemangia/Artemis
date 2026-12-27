using System;
using System.Collections.Generic;
#if NET7_0_OR_GREATER
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.Arm;
using System.Runtime.Intrinsics.X86;
#endif
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter
{
    // Joints act on patches of particles. A patch is treated as a small rigid frame:
    // the force at the anchor point is spread so that linear and angular momentum
    // are exact.
    public sealed partial class MatterWorld
    {
        private sealed class Patch
        {
            public int Body = -1;
            public Vector3 World;                       // anchor when Body is the world
            public int[] Index = Array.Empty<int>();
            public int[] Uid = Array.Empty<int>();
            public Vector3[] Local = Array.Empty<Vector3>(); // particle offsets from the centroid at creation
            public Vector3 Anchor;                      // anchor offset from the centroid at creation
            public float Angle;                         // current rotation (2D)
            public System.Numerics.Quaternion Rotation = System.Numerics.Quaternion.Identity;
        }

        private sealed class JointData
        {
            public MatterJoint Joint = null!;
            public Patch A = null!, B = null!;
            public float SeenRest, SeenStiffness;
            // The axis of a motor or torsion spring as body A carries it, and the last one written to
            // the joint: another value there is a new setting.
            public bool Carried;
            public Vector3 LocalAxis, SeenAxis;
        }

        private readonly List<JointData> _joints = new List<JointData>();
        private readonly List<MatterJoint> _jointViews = new List<MatterJoint>();
        private int _nextJoint;

        /// <summary>The joints of the world, broken ones included until removed.</summary>
        public IReadOnlyList<MatterJoint> Joints => _jointViews;

        private Patch? MakePatch(int body, Vector3 point, bool whole = false)
        {
            if (body < 0) return new Patch { World = point };
            if (!ValidBody(body)) return null;
            var candidates = new List<(float d, int i)>();
            foreach (int i in _bodies[body].Particles)
                if (_body[i] == body && Alive(i)) candidates.Add((Vector3.DistanceSquared(Position(i), point), i));
            if (candidates.Count == 0) return null;
            candidates.Sort((a, b) => a.d != b.d ? a.d.CompareTo(b.d) : a.i.CompareTo(b.i));
            // A rope end is a single particle; anything else is a small rigid patch.
            int n = Math.Min(candidates.Count, whole ? candidates.Count : _bodies[body].Rope ? 1 : _dim == 2 ? 7 : 13);
            var patch = new Patch { Body = body, Index = new int[n], Uid = new int[n], Local = new Vector3[n] };
            Vector3 centroid = Vector3.Zero;
            float mass = 0;
            for (int k = 0; k < n; k++)
            {
                int i = candidates[k].i;
                patch.Index[k] = i;
                patch.Uid[k] = _uid[i];
                centroid += Position(i) * _mass[i];
                mass += _mass[i];
            }
            centroid /= mass;
            for (int k = 0; k < n; k++) patch.Local[k] = Position(patch.Index[k]) - centroid;
            patch.Anchor = n > 1 ? point - centroid : Vector3.Zero;
            return patch;
        }

        private int Register(MatterJoint joint, Patch? a, Patch? b)
        {
            if (a == null || b == null || a.Body < 0 && b.Body < 0) return -1;
            joint.Id = _nextJoint++;
            joint.BodyA = a.Body;
            joint.BodyB = b.Body;
            joint.PointA = a.Body < 0 ? a.World : a.World + CurrentAnchor(a);
            joint.PointB = b.Body < 0 ? b.World : CurrentAnchor(b);
            _joints.Add(new JointData { Joint = joint, A = a, B = b });
            _jointViews.Add(joint);
            foreach (Patch p in new[] { a, b })
                foreach (int i in p.Index) Wake(i);
            return joint.Id;
        }

        private Vector3 CurrentAnchor(Patch p)
        {
            Vector3 centroid = Vector3.Zero;
            float mass = 0;
            foreach (int i in p.Index) { centroid += Position(i) * _mass[i]; mass += _mass[i]; }
            return centroid / mass + p.Anchor;
        }

        private Vector3 RopePoint(int body, Vector3 point)
        {
            if (!ValidBody(body) || !_bodies[body].Rope) return point;
            Patch? patch = MakePatch(body, point);
            return patch == null ? point : Position(patch.Index[0]);
        }

        /// <summary>
        /// Pins a point of body A to a point of body B (-1 = a fixed world point). In
        /// 2D this is a hinge. Returns the joint id or -1.
        /// </summary>
        public int AddPin(int bodyA, int bodyB, Vector3 point, float breakForce = float.PositiveInfinity)
        {
            if (_dim == 2) point.Z = 0;
            // A pin on a rope sits exactly on the rope particle, so nothing is yanked into place.
            point = RopePoint(bodyB, RopePoint(bodyA, point));
            return Register(new MatterJoint { Kind = MatterJointKind.Pin, BreakLoad = breakForce }, MakePatch(bodyA, point), MakePatch(bodyB, point));
        }

        /// <summary>
        /// A hinge about an axis: one pin in 2D, two pins spaced along the axis in 3D.
        /// Returns the first joint id or -1.
        /// </summary>
        public int AddHinge(int bodyA, int bodyB, Vector3 point, Vector3 axis, float halfLength, float breakForce = float.PositiveInfinity)
        {
            if (_dim == 2) return AddPin(bodyA, bodyB, point, breakForce);
            axis = axis.LengthSquared() > 1e-12f ? Vector3.Normalize(axis) : Vector3.UnitZ;
            int first = AddPin(bodyA, bodyB, point - axis * halfLength, breakForce);
            if (first >= 0) AddPin(bodyA, bodyB, point + axis * halfLength, breakForce);
            return first;
        }

        /// <summary>
        /// A pin along which body B can slide, as a gun in its cradle: it holds B sideways, and B may go back against
        /// <paramref name="forward"/> by up to <paramref name="stroke"/> metres once more than <paramref name="hold"/>
        /// newtons push it. On the way out it is slowed by <paramref name="damping"/>, and by a spring of
        /// <paramref name="stiffness"/> on top of the hold, which then runs it back at <paramref name="returnSpeed"/> m/s.
        /// Returns the joint id or -1.
        /// </summary>
        public int AddSlide(int bodyA, int bodyB, Vector3 point, Vector3 forward, float stroke, float hold, float stiffness,
            float damping, float returnSpeed, float breakForce = float.PositiveInfinity)
        {
            if (!ValidBody(bodyB)) return -1;
            if (_dim == 2) point.Z = forward.Z = 0;
            forward = forward.LengthSquared() > 1e-12f ? Vector3.Normalize(forward) : Vector3.UnitX;
            var joint = new MatterJoint
            {
                Kind = MatterJointKind.Slide, Axis = forward, RestLength = Math.Max(0, stroke), MaxTorque = Math.Max(0, hold),
                Stiffness = Math.Max(0, stiffness), Damping = Math.Max(0, damping), TargetSpeed = Math.Max(0, returnSpeed), BreakLoad = breakForce,
            };
            return Register(joint, MakePatch(bodyA, point), MakePatch(bodyB, point));
        }

        /// <summary>
        /// A damped spring between two points; a negative rest length means the current one.
        /// With <paramref name="wholeB"/> it acts on all of body B by weight, as on a rigid body,
        /// instead of a small patch at the point: a pull at the centre of mass then moves even a
        /// slender or fragile body without straining it.
        /// </summary>
        public int AddSpring(int bodyA, Vector3 pointA, int bodyB, Vector3 pointB, float stiffness, float damping,
            float restLength = -1f, float breakForce = float.PositiveInfinity, bool wholeB = false)
        {
            if (_dim == 2) pointA.Z = pointB.Z = 0;
            var joint = new MatterJoint
            {
                Kind = MatterJointKind.Spring, Stiffness = Math.Max(0, stiffness), Damping = Math.Max(0, damping),
                RestLength = restLength >= 0 ? restLength : Vector3.Distance(pointA, pointB), BreakLoad = breakForce,
            };
            return Register(joint, MakePatch(bodyA, pointA), MakePatch(bodyB, pointB, wholeB));
        }

        /// <summary>
        /// Drives body B to turn at <paramref name="targetSpeed"/> rad/s relative to body
        /// A about the pivot, with at most <paramref name="maxTorque"/> N m. Combine it
        /// with a hinge to hold the pivot.
        /// </summary>
        public int AddMotor(int bodyA, int bodyB, Vector3 pivot, Vector3 axis, float targetSpeed, float maxTorque,
            float breakTorque = float.PositiveInfinity)
        {
            if (!ValidBody(bodyB)) return -1;
            axis = _dim == 2 || !(axis.LengthSquared() > 1e-12f) ? Vector3.UnitZ : Vector3.Normalize(axis);
            var joint = new MatterJoint
            {
                Kind = MatterJointKind.Motor, TargetSpeed = targetSpeed, MaxTorque = Math.Max(0, maxTorque), Axis = axis, BreakLoad = breakTorque,
            };
            return Register(joint, MakePatch(bodyA, pivot), MakePatch(bodyB, pivot));
        }

        /// <summary>
        /// A twisted-rope or coil spring about the pivot: torque
        /// -stiffness * (angle - restAngle) - damping * relative speed on body B, the
        /// opposite on A. <paramref name="restAngle"/> is measured from the pose at creation.
        /// </summary>
        public int AddTorsionSpring(int bodyA, int bodyB, Vector3 pivot, Vector3 axis, float stiffness, float damping,
            float restAngle, float breakTorque = float.PositiveInfinity)
        {
            if (!ValidBody(bodyB)) return -1;
            axis = _dim == 2 || !(axis.LengthSquared() > 1e-12f) ? Vector3.UnitZ : Vector3.Normalize(axis);
            var joint = new MatterJoint
            {
                Kind = MatterJointKind.Torsion, Stiffness = Math.Max(0, stiffness), Damping = Math.Max(0, damping),
                RestAngle = restAngle, Axis = axis, BreakLoad = breakTorque,
            };
            return Register(joint, MakePatch(bodyA, pivot), MakePatch(bodyB, pivot));
        }

        /// <summary>Removes a joint; releasing a latch or a sling is removing its pin.</summary>
        public void RemoveJoint(int id)
        {
            for (int k = 0; k < _joints.Count; k++)
            {
                if (_joints[k].Joint.Id != id) continue;
                foreach (Patch p in new[] { _joints[k].A, _joints[k].B })
                    foreach (int i in p.Index)
                        if (Alive(i)) Wake(i);
                _joints.RemoveAt(k);
                _jointViews.RemoveAt(k);
                return;
            }
        }

        /// <summary>The rope bodies a joint holds, also after it or the rope has broken.</summary>
        public IEnumerable<int> RopesOn(int joint)
        {
            foreach (JointData data in _joints)
            {
                if (data.Joint.Id != joint) continue;
                if (IsRope(data.A.Body)) yield return data.A.Body;
                if (IsRope(data.B.Body)) yield return data.B.Body;
            }
        }

        /// <summary>Removes every joint that holds a body, such as the second pin of a hinge in 3D.</summary>
        public void RemoveJointsOn(int body)
        {
            if (!ValidBody(body)) return;
            for (int k = _joints.Count - 1; k >= 0; k--)
                if (_joints[k].A.Body == body || _joints[k].B.Body == body)
                    RemoveJoint(_joints[k].Joint.Id);
        }

        /// <summary>Removes a rope together with every joint that ties it to something.</summary>
        public void RemoveRope(int body)
        {
            if (!IsRope(body)) return;
            RemoveJointsOn(body);
            RemoveBody(body);
        }

        private bool PatchIntact(Patch p)
        {
            for (int k = 0; k < p.Index.Length; k++)
                if (!Alive(p.Index[k]) || _uid[p.Index[k]] != p.Uid[k]) return false;
            return true;
        }

        private bool PatchAwake(Patch p)
        {
            foreach (int i in p.Index)
                if (IsAwake(_state[i])) return true;
            return false;
        }

        private struct Frame
        {
            public Vector3 Point, Velocity, Centroid, Drift, Turn;
            public float Mass, InverseEffective;
            public Matrix Inverse;
        }

        private struct Matrix
        {
            public Vector3 X, Y, Z; // rows of a symmetric matrix
            public Vector3 Times(Vector3 v) => new Vector3(Vector3.Dot(X, v), Vector3.Dot(Y, v), Vector3.Dot(Z, v));
        }

        // Rigid-frame estimate of a patch: centroid, rotation, velocity at the anchor.
        private Frame Solve(Patch p)
        {
            Frame f = default;
            if (p.Body < 0) { f.Point = p.World; return f; }
            Vector3 momentum = Vector3.Zero;
            foreach (int i in p.Index)
            {
                f.Centroid += Position(i) * _mass[i];
                momentum += Velocity(i) * _mass[i];
                f.Mass += _mass[i];
            }
            f.Centroid /= f.Mass;
            Vector3 v = momentum / f.Mass;

            // One pass over the patch: the covariance of rest and current offsets (for
            // the rotation), the inertia tensor and the spin.
            float cos = 0, sin = 0;
            Vector3 ax = Vector3.Zero, ay = Vector3.Zero, az = Vector3.Zero;
            float xx = 0, yy = 0, zz = 0, xy = 0, xz = 0, yz = 0;
            Vector3 spin = Vector3.Zero;
            for (int k = 0; k < p.Index.Length; k++)
            {
                int i = p.Index[k];
                Vector3 r = Position(i) - f.Centroid;
                Vector3 local = p.Local[k];
                if (_dim == 2)
                {
                    cos += local.X * r.X + local.Y * r.Y;
                    sin += local.X * r.Y - local.Y * r.X;
                }
                else
                {
                    ax += r * local.X;
                    ay += r * local.Y;
                    az += r * local.Z;
                }
                float m = _mass[i];
                xx += m * (r.Y * r.Y + r.Z * r.Z);
                yy += m * (r.X * r.X + r.Z * r.Z);
                zz += m * (r.X * r.X + r.Y * r.Y);
                xy -= m * r.X * r.Y;
                xz -= m * r.X * r.Z;
                yz -= m * r.Y * r.Z;
                spin += Vector3.Cross(r, (Velocity(i) - v) * m);
            }

            if (_dim == 2)
            {
                if (cos * cos + sin * sin > 1e-20f) p.Angle = (float)Math.Atan2(sin, cos);
                p.Rotation = System.Numerics.Quaternion.CreateFromAxisAngle(Vector3.UnitZ, p.Angle);
            }
            else
            {
                // Iterative rotation extraction (Mueller et al. 2016): each iteration
                // compares the columns of the rotation with those of the covariance.
                for (int iteration = 0; iteration < 4; iteration++)
                {
                    Vector3 rx = Vector3.Transform(Vector3.UnitX, p.Rotation);
                    Vector3 ry = Vector3.Transform(Vector3.UnitY, p.Rotation);
                    Vector3 rz = Vector3.Transform(Vector3.UnitZ, p.Rotation);
                    Vector3 torque = Vector3.Cross(rx, ax) + Vector3.Cross(ry, ay) + Vector3.Cross(rz, az);
                    float scale = Vector3.Dot(rx, ax) + Vector3.Dot(ry, ay) + Vector3.Dot(rz, az);
                    Vector3 w = torque / Math.Abs(scale + 1e-20f);
                    float angle = w.Length();
                    if (!(angle >= 1e-6f)) break;
                    p.Rotation = System.Numerics.Quaternion.Normalize(System.Numerics.Quaternion.CreateFromAxisAngle(w / angle, angle) * p.Rotation);
                }
            }

            // Regularise thin patches (a rope is a line).
            float floor = f.Mass * _h * _h * 0.1f;
            xx += floor; yy += floor; zz += floor;
            var c0 = new Vector3(yy * zz - yz * yz, xz * yz - xy * zz, xy * yz - xz * yy);
            float determinant = xx * c0.X + xy * c0.Y + xz * c0.Z;
            f.Inverse.X = c0 / determinant;
            f.Inverse.Y = new Vector3(c0.Y, xx * zz - xz * xz, xy * xz - xx * yz) / determinant;
            f.Inverse.Z = new Vector3(c0.Z, xy * xz - xx * yz, xx * yy - xy * xy) / determinant;

            f.Drift = v;
            f.Turn = f.Inverse.Times(spin);
            Hold(ref f, Vector3.Transform(p.Anchor, p.Rotation));
            return f;
        }

        // Where a patch is held, from its centroid.
        private static void Hold(ref Frame f, Vector3 arm)
        {
            f.Point = f.Centroid + arm;
            f.Velocity = f.Drift + Vector3.Cross(f.Turn, arm);
            float inertia = f.Inverse.Times(new Vector3(0, 0, 1)).Z;
            f.InverseEffective = 1f / f.Mass + arm.LengthSquared() * inertia;
        }

        // Applies an impulse at the anchor of a patch.
        private void Push(Patch p, Frame f, Vector3 impulse)
        {
            if (p.Body < 0)
            {
                _ledger.ImpulseSupports.Add(-impulse.X, -impulse.Y, -impulse.Z);
                return;
            }
            Vector3 linear = impulse / f.Mass;
            Vector3 angular = f.Inverse.Times(Vector3.Cross(f.Point - f.Centroid, impulse));
            foreach (int i in p.Index)
                AddVelocity(i, linear + Vector3.Cross(angular, Position(i) - f.Centroid));
        }

        private void AddVelocity(int i, Vector3 dv)
        {
            if (_dim == 2) dv.Z = 0;
            if (!IsAwake(_state[i]))
            {
                // Anchored particles take the impulse as a support.
                double m = _mass[i];
                _ledger.ImpulseSupports.Add(-m * dv.X, -m * dv.Y, -m * dv.Z);
                return;
            }
            float dt = _dt;
            ref Node n = ref _node[i];
            n.VX += dv.X; n.VY += dv.Y; n.VZ += dv.Z;
            n.X += dv.X * dt; n.Y += dv.Y * dt; n.Z += dv.Z * dt;
            Dirty(i);
        }

        private void StepJoints(float dt)
        {
            // Motors and torsion springs first: they turn whole bodies, whose totals are
            // gathered once, changed per joint and written back once.
            _driven = 0;
            StepJoints(dt, true);
            ApplyTurns();
            StepJoints(dt, false);
        }

        private void StepJoints(float dt, bool drives)
        {
            for (int k = 0; k < _joints.Count; k++)
            {
                JointData data = _joints[k];
                MatterJoint joint = data.Joint;
                if (joint.Broken) continue;
                if ((joint.Kind == MatterJointKind.Motor || joint.Kind == MatterJointKind.Torsion) != drives) continue;
                if (!PatchIntact(data.A) || !PatchIntact(data.B)) { joint.Broken = true; continue; }
                bool a = PatchAwake(data.A), b = PatchAwake(data.B);
                // A torsion spring at rest under load has found its equilibrium; it wakes
                // its bodies only when its setting is changed.
                bool driven = joint.Kind == MatterJointKind.Motor && joint.TargetSpeed != 0
                    || joint.Kind == MatterJointKind.Torsion && (joint.RestAngle != data.SeenRest || joint.Stiffness != data.SeenStiffness);
                data.SeenRest = joint.RestAngle;
                data.SeenStiffness = joint.Stiffness;
                if (!a && !b && !driven) continue;
                foreach (int i in data.A.Index) if ((_state[i] & SleepBit) != 0 && (b && Moving(data.B) || driven)) Wake(i);
                foreach (int i in data.B.Index) if ((_state[i] & SleepBit) != 0 && (a && Moving(data.A) || driven)) Wake(i);

                if (joint.Kind == MatterJointKind.Motor || joint.Kind == MatterJointKind.Torsion) { Drive(data, dt); continue; }

                Frame fa = Solve(data.A), fb = Solve(data.B);
                Vector3 forward = Vector3.Zero;
                if (joint.Kind == MatterJointKind.Slide)
                {
                    // B is held where A's point now is along its slide.
                    forward = Vector3.Normalize(Vector3.Transform(joint.Axis, data.B.Rotation));
                    joint.Angle = Vector3.Dot(fa.Point - fb.Point, forward);
                    Hold(ref fb, fb.Point + forward * joint.Angle - fb.Centroid);
                }
                joint.PointA = fa.Point;
                joint.PointB = fb.Point;
                Vector3 d = fb.Point - fa.Point;
                Vector3 rv = fb.Velocity - fa.Velocity;
                float inverse = fa.InverseEffective + fb.InverseEffective;
                if (!(inverse > 0)) continue;
                float effective = 1f / inverse;
                Vector3 force;
                if (joint.Kind == MatterJointKind.Pin)
                {
                    float omega = 0.2f / dt;
                    // No stiffer than the patch bonds can carry.
                    omega = Math.Min(omega, 0.6f * _c / _h);
                    force = d * (effective * omega * omega) + rv * (2f * 0.8f * effective * omega);
                }
                else if (joint.Kind == MatterJointKind.Slide)
                {
                    float omega = Math.Min(0.2f / dt, 0.6f * _c / _h);
                    float stiff = effective * omega * omega, damp = 2f * 0.8f * effective * omega;
                    float travel = joint.Angle, rate = -Vector3.Dot(rv, forward);
                    // The spring and its hold; slowed on the way out, and on the way back so as to keep its speed.
                    float push = joint.MaxTorque + Math.Min(joint.Stiffness, 0.04f * effective / (dt * dt)) * Math.Max(0, travel);
                    float drag = rate >= 0 ? joint.Damping : joint.TargetSpeed > 0 ? push / joint.TargetSpeed : 0;
                    push += Math.Min(drag, 0.2f * effective / dt) * rate;
                    // Home it rests against a stop, which only pulls; the other stop is at the end of the stroke.
                    push = Math.Min(push, stiff * travel + damp * rate);
                    if (travel > joint.RestLength) push = Math.Max(push, stiff * (travel - joint.RestLength) + damp * rate);
                    force = d * stiff + (rv + forward * rate) * damp - forward * push;
                }
                else
                {
                    float length = d.Length();
                    Vector3 along = length > 1e-9f ? d / length : Vector3.UnitX;
                    float stiffness = Math.Min(joint.Stiffness, 0.04f * effective / (dt * dt));
                    float damping = Math.Min(joint.Damping, 0.2f * effective / dt);
                    force = along * (stiffness * (length - joint.RestLength) + damping * Vector3.Dot(rv, along));
                }
                joint.Load = force.Length();
                if (joint.Load > joint.BreakLoad) { joint.Broken = true; continue; }
                if (joint.Load <= 0) continue;
                Push(data.A, fa, force * dt);
                Push(data.B, fb, force * -dt);
            }
        }

        /// <summary>
        /// Wakes every particle of a body: for whoever is about to drive a joint of a body at rest,
        /// since a world with nothing awake does not step.
        /// </summary>
        public void WakeBody(int body)
        {
            if (!ValidBody(body)) return;
            foreach (int i in _bodies[body].Particles)
                if (_body[i] == body && (_state[i] & SleepBit) != 0) Wake(i);
        }

        private bool Moving(Patch p)
        {
            foreach (int i in p.Index)
                if (Velocity(i).LengthSquared() > 4 * SleepSpeed * SleepSpeed) return true;
            return false;
        }

        private void Drive(JointData data, float dt)
        {
            MatterJoint joint = data.Joint;
            Frame pivot = data.A.Body < 0 ? Solve(data.B) : Solve(data.A);
            Vector3 axis = CarriedAxis(data);
            // A torsion spring between two free bodies is a pure couple. About the pivot, their flight would
            // count as rotation around it (r x v), and the spring's damping would brake them in mid air.
            bool couple = joint.Kind == MatterJointKind.Torsion && (joint.AboutCentres
                || data.A.Body >= 0 && !_bodies[data.A.Body].Anchored && !_bodies[data.B.Body].Anchored);
            Vector3 pivotB = couple ? Centre(data.B.Body, pivot.Point) : pivot.Point;
            Spin(data.B.Body, pivotB, axis, out float inertiaB, out float speedB);
            float inertiaA = 0, speedA = 0;
            Vector3 pivotA = pivot.Point;
            if (data.A.Body >= 0 && !_bodies[data.A.Body].Anchored)
            {
                if (couple) pivotA = Centre(data.A.Body, pivot.Point);
                Spin(data.A.Body, pivotA, axis, out inertiaA, out speedA);
            }
            joint.PointA = joint.PointB = pivot.Point;
            if (!(inertiaB > 0)) return;
            float reduced = inertiaA > 0 ? inertiaA * inertiaB / (inertiaA + inertiaB) : inertiaB;
            float relative = speedB - speedA;
            joint.Angle += relative * dt;
            float torque;
            if (joint.Kind == MatterJointKind.Torsion)
            {
                float stiffness = Math.Min(joint.Stiffness, 0.04f * reduced / (dt * dt));
                float damping = Math.Min(joint.Damping, 0.2f * reduced / dt);
                torque = -stiffness * (joint.Angle - joint.RestAngle) - damping * relative;
            }
            else
            {
                torque = (joint.TargetSpeed - relative) * reduced * Math.Min(1f / dt, 50f);
                torque = Math.Max(-joint.MaxTorque, Math.Min(joint.MaxTorque, torque));
            }
            joint.Load = Math.Abs(torque);
            if (joint.Load > joint.BreakLoad) { joint.Broken = true; return; }
            Twist(data.B.Body, pivotB, axis, torque * dt / inertiaB);
            if (inertiaA > 0) Twist(data.A.Body, pivotA, axis, -torque * dt / inertiaA);
        }

        // The axis turns with body A, as the axle of a wheel does with its car.
        private Vector3 CarriedAxis(JointData data)
        {
            MatterJoint joint = data.Joint;
            if (_dim == 2 || data.A.Body < 0) return joint.Axis;
            if (!data.Carried || joint.Axis != data.SeenAxis)
            {
                data.LocalAxis = Vector3.Transform(joint.Axis, System.Numerics.Quaternion.Conjugate(data.A.Rotation));
                data.Carried = true;
                data.SeenAxis = joint.Axis;
                return joint.Axis;
            }
            return joint.Axis = data.SeenAxis = Vector3.Normalize(Vector3.Transform(data.LocalAxis, data.A.Rotation));
        }

        // Centre of mass of the awake particles of a body.
        private Vector3 Centre(int body, Vector3 otherwise)
        {
            Turning t = Totals(body);
            return t.Mass > 0
                ? new Vector3((float)(t.OX + t.SX / t.Mass), (float)(t.OY + t.SY / t.Mass), (float)(t.OZ + t.SZ / t.Mass))
                : otherwise;
        }

        // Totals of the awake particles of a body about a reference point, and the
        // rigid change of velocity (dv = Turn x (position - reference) + Shift) that
        // joints have asked for but not yet written.
        private sealed class Turning
        {
            public int Body;
            public double OX, OY, OZ;
            public double Mass, SX, SY, SZ, XX, YY, ZZ, XY, XZ, YZ, PX, PY, PZ, LX, LY, LZ;
            public double WX, WY, WZ, CX, CY, CZ;
            public bool Turned;
        }

        private readonly List<Turning> _turning = new List<Turning>();
        private int _driven;

        private Turning Totals(int body)
        {
            for (int k = 0; k < _driven; k++)
                if (_turning[k].Body == body) return _turning[k];
            if (_driven == _turning.Count) _turning.Add(new Turning());
            Turning t = _turning[_driven++];
            t.Body = body;
            t.Turned = false;
            t.Mass = t.SX = t.SY = t.SZ = t.XX = t.YY = t.ZZ = t.XY = t.XZ = t.YZ = 0;
            t.PX = t.PY = t.PZ = t.LX = t.LY = t.LZ = t.WX = t.WY = t.WZ = t.CX = t.CY = t.CZ = 0;
#if NET7_0_OR_GREATER
            if (Settings.UseSimd)
            {
                if (Avx2.IsSupported) { SumBodyWide(t); return t; }
                if (AdvSimd.Arm64.IsSupported) { SumBody128(t); return t; }
            }
#endif
            SumBody(t);
            return t;
        }

        private void SumBody(Turning t)
        {
            bool first = true;
            foreach (int i in _bodies[t.Body].Particles)
            {
                if (_body[i] != t.Body || !IsAwake(_state[i])) continue;
                ref Node n = ref _node[i];
                if (first) { t.OX = n.X; t.OY = n.Y; t.OZ = n.Z; first = false; }
                double m = _mass[i], x = n.X - t.OX, y = n.Y - t.OY, z = n.Z - t.OZ;
                double vx = n.VX, vy = n.VY, vz = n.VZ;
                t.Mass += m;
                t.SX += m * x; t.SY += m * y; t.SZ += m * z;
                t.XX += m * x * x; t.YY += m * y * y; t.ZZ += m * z * z;
                t.XY += m * x * y; t.XZ += m * x * z; t.YZ += m * y * z;
                t.PX += m * vx; t.PY += m * vy; t.PZ += m * vz;
                t.LX += m * (y * vz - z * vy); t.LY += m * (z * vx - x * vz); t.LZ += m * (x * vy - y * vx);
            }
        }

#if NET7_0_OR_GREATER
        // The same sums with one particle's three components per register: the same
        // operations in the same order, so the results are bit for bit those of SumBody.
        [System.Runtime.CompilerServices.MethodImpl(System.Runtime.CompilerServices.MethodImplOptions.AggressiveOptimization)]
        private void SumBodyWide(Turning t)
        {
            var particles = _bodies[t.Body].Particles;
            var node = _node;
            Vector256<double> xyz = Vector256.Create(-1L, -1L, -1L, 0L).AsDouble();
            Vector256<double> origin = default, s = default, square = default, cross = default, momentum = default, angular = default;
            double mass = 0;
            bool first = true;
            for (int k = 0; k < particles.Count; k++)
            {
                int i = particles[k];
                if (_body[i] != t.Body || !IsAwake(_state[i])) continue;
                ref Node n = ref node[i];
                Vector256<double> position = Avx.And(Vector256.LoadUnsafe(ref n.X), xyz);
                if (first) { origin = position; t.OX = n.X; t.OY = n.Y; t.OZ = n.Z; first = false; }
                double m = _mass[i];
                Vector256<double> mm = Vector256.Create(m);
                Vector256<double> r = Avx.Subtract(position, origin);
                Vector256<double> v = Avx.ConvertToVector256Double(Vector128.LoadUnsafe(ref n.VX));
                Vector256<double> mr = Avx.Multiply(mm, r);
                mass += m;
                s = Avx.Add(s, mr);
                square = Avx.Add(square, Avx.Multiply(mr, r));
                // (xy, xz, yz)
                cross = Avx.Add(cross, Avx.Multiply(Avx2.Permute4x64(mr, 0xD0), Avx2.Permute4x64(r, 0xE9)));
                momentum = Avx.Add(momentum, Avx.Multiply(mm, v));
                // r x v
                Vector256<double> turn = Avx.Subtract(
                    Avx.Multiply(Avx2.Permute4x64(r, 0xC9), Avx2.Permute4x64(v, 0xD2)),
                    Avx.Multiply(Avx2.Permute4x64(r, 0xD2), Avx2.Permute4x64(v, 0xC9)));
                angular = Avx.Add(angular, Avx.Multiply(mm, turn));
            }
            t.Mass = mass;
            t.SX = s.GetElement(0); t.SY = s.GetElement(1); t.SZ = s.GetElement(2);
            t.XX = square.GetElement(0); t.YY = square.GetElement(1); t.ZZ = square.GetElement(2);
            t.XY = cross.GetElement(0); t.XZ = cross.GetElement(1); t.YZ = cross.GetElement(2);
            t.PX = momentum.GetElement(0); t.PY = momentum.GetElement(1); t.PZ = momentum.GetElement(2);
            t.LX = angular.GetElement(0); t.LY = angular.GetElement(1); t.LZ = angular.GetElement(2);
        }

        // The same again for registers of two doubles (Arm64 NEON; the two shuffles also
        // exist in SSE2, so the tests run it on x86 too). "Low" holds (x, y), "high" (z, 0).
        [System.Runtime.CompilerServices.MethodImpl(System.Runtime.CompilerServices.MethodImplOptions.AggressiveOptimization)]
        private void SumBody128(Turning t)
        {
            var particles = _bodies[t.Body].Particles;
            var node = _node;
            Vector128<double> lane0 = Vector128.Create(-1L, 0L).AsDouble();
            Vector128<double> originLow = default, originHigh = default, sLow = default, sHigh = default, squareLow = default, squareHigh = default;
            Vector128<double> crossLow = default, crossHigh = default, momentumLow = default, momentumHigh = default, angularLow = default, angularHigh = default;
            double mass = 0;
            bool first = true;
            for (int k = 0; k < particles.Count; k++)
            {
                int i = particles[k];
                if (_body[i] != t.Body || !IsAwake(_state[i])) continue;
                ref Node n = ref node[i];
                Vector128<double> positionLow = Vector128.LoadUnsafe(ref n.X);
                Vector128<double> positionHigh = Vector128.LoadUnsafe(ref n.Z) & lane0;
                if (first) { originLow = positionLow; originHigh = positionHigh; t.OX = n.X; t.OY = n.Y; t.OZ = n.Z; first = false; }
                double m = _mass[i];
                Vector128<double> mm = Vector128.Create(m);
                Vector128<double> rLow = positionLow - originLow, rHigh = positionHigh - originHigh;
                Vector128<float> velocity = Vector128.LoadUnsafe(ref n.VX);
                Vector128<double> vLow = Vector128.WidenLower(velocity), vHigh = Vector128.WidenUpper(velocity) & lane0;
                Vector128<double> mrLow = mm * rLow, mrHigh = mm * rHigh;
                mass += m;
                sLow += mrLow; sHigh += mrHigh;
                squareLow += mrLow * rLow; squareHigh += mrHigh * rHigh;
                // (xy, xz) and (yz, 0)
                crossLow += UnpackLow(mrLow, mrLow) * Straddle(rLow, rHigh);
                crossHigh += (UnpackHigh(mrLow, mrLow) & lane0) * rHigh;
                momentumLow += mm * vLow; momentumHigh += mm * vHigh;
                // r x v: (y vz - z vy, z vx - x vz) and x vy - y vx
                Vector128<double> turnLow = Straddle(rLow, rHigh) * UnpackLow(vHigh, vLow) - UnpackLow(rHigh, rLow) * Straddle(vLow, vHigh);
                Vector128<double> turn = rLow * Straddle(vLow, vLow);
                Vector128<double> turnHigh = (turn - UnpackHigh(turn, turn)) & lane0;
                angularLow += mm * turnLow; angularHigh += mm * turnHigh;
            }
            t.Mass = mass;
            t.SX = sLow.GetElement(0); t.SY = sLow.GetElement(1); t.SZ = sHigh.GetElement(0);
            t.XX = squareLow.GetElement(0); t.YY = squareLow.GetElement(1); t.ZZ = squareHigh.GetElement(0);
            t.XY = crossLow.GetElement(0); t.XZ = crossLow.GetElement(1); t.YZ = crossHigh.GetElement(0);
            t.PX = momentumLow.GetElement(0); t.PY = momentumLow.GetElement(1); t.PZ = momentumHigh.GetElement(0);
            t.LX = angularLow.GetElement(0); t.LY = angularLow.GetElement(1); t.LZ = angularHigh.GetElement(0);
        }

        // (a0, b0)
        [System.Runtime.CompilerServices.MethodImpl(System.Runtime.CompilerServices.MethodImplOptions.AggressiveInlining)]
        private static Vector128<double> UnpackLow(Vector128<double> a, Vector128<double> b) =>
            Sse2.IsSupported ? Sse2.UnpackLow(a, b) : AdvSimd.Arm64.ZipLow(a, b);

        // (a1, b1)
        [System.Runtime.CompilerServices.MethodImpl(System.Runtime.CompilerServices.MethodImplOptions.AggressiveInlining)]
        private static Vector128<double> UnpackHigh(Vector128<double> a, Vector128<double> b) =>
            Sse2.IsSupported ? Sse2.UnpackHigh(a, b) : AdvSimd.Arm64.ZipHigh(a, b);

        // (a1, b0)
        [System.Runtime.CompilerServices.MethodImpl(System.Runtime.CompilerServices.MethodImplOptions.AggressiveInlining)]
        private static Vector128<double> Straddle(Vector128<double> a, Vector128<double> b) =>
            Sse2.IsSupported ? Sse2.Shuffle(a, b, 1) : AdvSimd.ExtractVector128(a, b, 1);
#endif

        // Moment of inertia and angular speed about an axis through the pivot,
        // including the turns already asked for.
        private void Spin(int body, Vector3 pivot, Vector3 axis, out float inertia, out float speed)
        {
            Turning t = Totals(body);
            double ax = axis.X, ay = axis.Y, az = axis.Z;
            double px = pivot.X - t.OX, py = pivot.Y - t.OY, pz = pivot.Z - t.OZ;
            double vx = t.PX + t.WY * t.SZ - t.WZ * t.SY + t.Mass * t.CX;
            double vy = t.PY + t.WZ * t.SX - t.WX * t.SZ + t.Mass * t.CY;
            double vz = t.PZ + t.WX * t.SY - t.WY * t.SX + t.Mass * t.CZ;
            double trace = t.XX + t.YY + t.ZZ;
            double lx = t.LX + trace * t.WX - (t.XX * t.WX + t.XY * t.WY + t.XZ * t.WZ) + t.SY * t.CZ - t.SZ * t.CY;
            double ly = t.LY + trace * t.WY - (t.XY * t.WX + t.YY * t.WY + t.YZ * t.WZ) + t.SZ * t.CX - t.SX * t.CZ;
            double lz = t.LZ + trace * t.WZ - (t.XZ * t.WX + t.YZ * t.WY + t.ZZ * t.WZ) + t.SX * t.CY - t.SY * t.CX;

            double aa = ax * ax * t.XX + ay * ay * t.YY + az * az * t.ZZ + 2 * (ax * ay * t.XY + ax * az * t.XZ + ay * az * t.YZ);
            double ap = ax * px + ay * py + az * pz;
            double aS = ax * t.SX + ay * t.SY + az * t.SZ;
            double i2 = trace - 2 * (px * t.SX + py * t.SY + pz * t.SZ) + t.Mass * (px * px + py * py + pz * pz)
                - (aa - 2 * ap * aS + t.Mass * ap * ap);
            double l = ax * (lx - (py * vz - pz * vy)) + ay * (ly - (pz * vx - px * vz)) + az * (lz - (px * vy - py * vx));
            inertia = (float)i2;
            speed = i2 > 0 ? (float)(l / i2) : 0;
        }

        private void Twist(int body, Vector3 pivot, Vector3 axis, float dOmega)
        {
            Turning t = Totals(body);
            double wx = axis.X * dOmega, wy = axis.Y * dOmega, wz = axis.Z * dOmega;
            double px = pivot.X - t.OX, py = pivot.Y - t.OY, pz = pivot.Z - t.OZ;
            double cx = -(wy * pz - wz * py), cy = -(wz * px - wx * pz), cz = -(wx * py - wy * px);
            t.WX += wx; t.WY += wy; t.WZ += wz;
            t.CX += cx; t.CY += cy; t.CZ += cz;
            t.Turned = true;
            // A pivot away from the centre of mass needs a reaction there, taken by the support.
            _ledger.ImpulseSupports.Add(wy * t.SZ - wz * t.SY + t.Mass * cx, wz * t.SX - wx * t.SZ + t.Mass * cy,
                _dim == 3 ? wx * t.SY - wy * t.SX + t.Mass * cz : 0);
        }

        private void ApplyTurns()
        {
            for (int k = 0; k < _driven; k++)
            {
                Turning t = _turning[k];
                if (!t.Turned) continue;
                float wx = (float)t.WX, wy = (float)t.WY, wz = (float)t.WZ;
                foreach (int i in _bodies[t.Body].Particles)
                {
                    if (_body[i] != t.Body || !IsAwake(_state[i])) continue;
                    ref Node n = ref _node[i];
                    float x = (float)(n.X - t.OX), y = (float)(n.Y - t.OY), z = (float)(n.Z - t.OZ);
                    AddVelocity(i, new Vector3(wy * z - wz * y + (float)t.CX, wz * x - wx * z + (float)t.CY, wx * y - wy * x + (float)t.CZ));
                }
            }
            _driven = 0;
        }
    }
}
