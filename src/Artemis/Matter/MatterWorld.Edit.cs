using System;
using Vector3 = System.Numerics.Vector3;

namespace Artemis.Matter
{
    // Tools an editor applies to a running world.
    public sealed partial class MatterWorld
    {
        private bool Within(int i, Vector3 center, float radius)
        {
            if (!Alive(i)) return false;
            if (_dim == 2) center.Z = 0;
            return Vector3.DistanceSquared(Position(i), center) <= radius * radius;
        }

        // Changes a velocity on behalf of the user and books the impulse.
        private void Kick(int i, Vector3 velocity)
        {
            if ((_state[i] & (byte)MatterState.Fixed) != 0 || !Finite(velocity)) return;
            if (_dim == 2) velocity.Z = 0;
            Wake(i);
            ref Node n = ref _node[i];
            double m = _mass[i];
            _ledger.ImpulseUser.Add(m * (velocity.X - n.VX), m * (velocity.Y - n.VY), m * (velocity.Z - n.VZ));
            n.VX = velocity.X; n.VY = velocity.Y; n.VZ = velocity.Z;
            _maxSpeed = Math.Max(_maxSpeed, velocity.Length());
            Dirty(i);
        }

        /// <summary>Wakes every particle, for example after changing gravity.</summary>
        public void WakeAll()
        {
            for (int i = 0; i < _count; i++)
                if (Alive(i)) WakeOne(i);
        }

        private void WakeRadius(Vector3 center, float radius)
        {
            for (int i = 0; i < _count; i++)
                if (Within(i, center, radius)) Wake(i);
        }

        /// <summary>Gives a total impulse (N s) to the particles within a radius, shared by mass.</summary>
        public void ApplyImpulse(Vector3 center, float radius, Vector3 impulse)
        {
            double mass = 0;
            for (int i = 0; i < _count; i++)
                if (Within(i, center, radius) && (_state[i] & (byte)MatterState.Fixed) == 0) mass += _mass[i];
            if (!(mass > 0) || !Finite(impulse)) return;
            Vector3 dv = impulse / (float)mass;
            for (int i = 0; i < _count; i++)
                if (Within(i, center, radius)) Kick(i, Velocity(i) + dv);
        }

        /// <summary>Pushes particles outwards adding about <paramref name="energyJ"/> of kinetic energy.</summary>
        public void ApplyExplosion(Vector3 center, float energyJ, float radius)
        {
            if (!(energyJ > 0) || !(radius > 0)) return;
            double weight = 0;
            for (int i = 0; i < _count; i++)
            {
                if (!Within(i, center, radius) || (_state[i] & (byte)MatterState.Fixed) != 0) continue;
                float w = 1f - 0.8f * Vector3.Distance(Position(i), center) / radius;
                weight += 0.5 * _mass[i] * w * w;
            }
            if (!(weight > 0)) return;
            float speed = (float)Math.Sqrt(energyJ / weight);
            for (int i = 0; i < _count; i++)
            {
                if (!Within(i, center, radius)) continue;
                Vector3 d = Position(i) - center;
                if (_dim == 2) d.Z = 0;
                float r = d.Length();
                if (r > 1e-6f) Kick(i, Velocity(i) + d * (speed * (1f - 0.8f * r / radius) / r));
            }
        }

        /// <summary>Changes the temperature of the particles within a radius by <paramref name="deltaT"/> kelvin.</summary>
        public void Heat(Vector3 center, float radius, float deltaT)
        {
            for (int i = 0; i < _count; i++)
            {
                if (!Within(i, center, radius)) continue;
                Wake(i);
                SetTemperature(i, Math.Max(1f, Math.Min(1e5f, _node[i].T + deltaT)));
                Soften(i);
            }
        }

        /// <summary>Sets the temperature of a body.</summary>
        public void SetBodyTemperature(int id, float kelvin)
        {
            if (!ValidBody(id)) return;
            foreach (int i in _bodies[id].Particles)
            {
                if (_body[i] != id || !Alive(i)) continue;
                Wake(i);
                SetTemperature(i, Math.Max(1f, Math.Min(1e5f, kelvin)));
                Soften(i);
            }
        }

        /// <summary>Sets off the explosive particles of a body.</summary>
        public void Detonate(int bodyId)
        {
            if (!ValidBody(bodyId)) return;
            foreach (int i in _bodies[bodyId].Particles)
                if (_body[i] == bodyId && Alive(i)) Initiate(i, (float)_time);
        }

        /// <summary>Sets off the explosive particles within a radius.</summary>
        public void Detonate(Vector3 center, float radius)
        {
            for (int i = 0; i < _count; i++)
                if (Within(i, center, radius)) Initiate(i, (float)_time);
        }

        /// <summary>Sets off explosives starting at the explosive particle of a body nearest to a point.</summary>
        public void DetonateAt(int bodyId, Vector3 point)
        {
            if (!ValidBody(bodyId)) return;
            int best = -1;
            float distance = float.MaxValue;
            foreach (int i in _bodies[bodyId].Particles)
            {
                if (_body[i] != bodyId || !Alive(i) || !_info[_mx[i]].Explosive) continue;
                float d = Vector3.DistanceSquared(Position(i), point);
                if (d < distance) { distance = d; best = i; }
            }
            if (best >= 0) Initiate(best, (float)_time);
        }

        /// <summary>
        /// Mouse drag: nudges the particles within a radius towards a target. Call it
        /// once per frame; <paramref name="strength"/> is a rate in 1/s, up to about 30.
        /// </summary>
        public void PullTowards(Vector3 center, float radius, Vector3 target, float strength)
        {
            float s = Math.Max(0f, Math.Min(100f, strength));
            Vector3 wanted = (target - center) * s;
            for (int i = 0; i < _count; i++)
                if (Within(i, center, radius)) Kick(i, Vector3.Lerp(Velocity(i), wanted, Math.Min(1f, s / 60f)));
        }

        /// <summary>
        /// Moves a body as a whole: rotates positions and velocities about
        /// <paramref name="pivot"/>, then translates. Bonds, damage, plastic flow and
        /// temperature are kept, and joints to the world move with the body; a pin to
        /// a body that stays put will pull. Overlap with other bodies is not checked.
        /// In 2D only the rotation about Z and the x, y translation apply.
        /// </summary>
        public void TransformBody(int id, System.Numerics.Quaternion rotation, Vector3 pivot, Vector3 translation)
        {
            if (!ValidBody(id) || !Finite(pivot) || !Finite(translation)) return;
            if (!(rotation.LengthSquared() > 1e-12f)) rotation = System.Numerics.Quaternion.Identity;
            double qx = rotation.X, qy = rotation.Y, qz = rotation.Z, qw = rotation.W;
            if (_dim == 2) { qx = qy = 0; translation.Z = 0; pivot.Z = 0; }
            double norm = Math.Sqrt(qx * qx + qy * qy + qz * qz + qw * qw);
            if (!(norm > 1e-6)) { qz = 0; qw = 1; norm = 1; }
            qx /= norm; qy /= norm; qz /= norm; qw /= norm;
            var turn = new System.Numerics.Quaternion((float)qx, (float)qy, (float)qz, (float)qw);
            // Rotation matrix in double, so that bond lengths survive exactly.
            double m00 = 1 - 2 * (qy * qy + qz * qz), m01 = 2 * (qx * qy - qz * qw), m02 = 2 * (qx * qz + qy * qw);
            double m10 = 2 * (qx * qy + qz * qw), m11 = 1 - 2 * (qx * qx + qz * qz), m12 = 2 * (qy * qz - qx * qw);
            double m20 = 2 * (qx * qz - qy * qw), m21 = 2 * (qy * qz + qx * qw), m22 = 1 - 2 * (qx * qx + qy * qy);

            BodyRecord body = _bodies[id];
            Vector3 low = new Vector3(float.MaxValue), high = new Vector3(float.MinValue);
            foreach (int i in body.Particles)
                if (_body[i] == id && Alive(i)) { low = Vector3.Min(low, Position(i)); high = Vector3.Max(high, Position(i)); }
            if (low.X > high.X) return;

            foreach (int i in body.Particles)
            {
                if (_body[i] != id || !Alive(i)) continue;
                ref Node n = ref _node[i];
                double x = n.X - pivot.X, y = n.Y - pivot.Y, z = n.Z - pivot.Z;
                n.X = m00 * x + m01 * y + m02 * z + pivot.X + translation.X;
                n.Y = m10 * x + m11 * y + m12 * z + pivot.Y + translation.Y;
                n.Z = _dim == 3 ? m20 * x + m21 * y + m22 * z + pivot.Z + translation.Z : 0;
                Vector3 before = Velocity(i), after = Vector3.Transform(before, turn);
                n.VX = after.X; n.VY = after.Y; n.VZ = _dim == 3 ? after.Z : 0;
                if ((_state[i] & (byte)MatterState.Fixed) == 0)
                {
                    double mass = _mass[i];
                    _ledger.ImpulseUser.Add(mass * (n.VX - before.X), mass * (n.VY - before.Y), mass * (n.VZ - before.Z));
                }
                _next[i] = n;
                GridUpdate(i);
                Dirty(i);
            }

            Vector3 Moved(Vector3 p) => Vector3.Transform(p - pivot, turn) + pivot + translation;
            foreach (JointData data in _joints)
            {
                bool a = data.A.Body == id, b = data.B.Body == id;
                if (!a && !b) continue;
                foreach (Patch patch in new[] { data.A, data.B })
                {
                    if (patch.Body == id)
                    {
                        patch.Rotation = System.Numerics.Quaternion.Normalize(turn * patch.Rotation);
                        patch.Angle += 2f * (float)Math.Atan2(turn.Z, turn.W);
                    }
                    else if (patch.Body < 0) patch.World = Moved(patch.World);
                }
                // The axis belongs to the frame side (A), or follows B if A is the world.
                if (a || data.A.Body < 0) data.Joint.Axis = _dim == 2 ? data.Joint.Axis : Vector3.Transform(data.Joint.Axis, turn);
                data.Joint.PointA = data.A.Body < 0 ? data.A.World : a ? Moved(data.Joint.PointA) : data.Joint.PointA;
                data.Joint.PointB = data.B.Body < 0 ? data.B.World : b ? Moved(data.Joint.PointB) : data.Joint.PointB;
            }

            // Wake the body, and whatever rested on it or now touches it.
            body.Quiet = 0;
            Vector3 center = (low + high) * 0.5f;
            float radius = (high - low).Length() * 0.5f + 3 * _h;
            WakeRadius(center, radius);
            WakeRadius(Moved(center), radius);
            foreach (int i in body.Particles)
                if (_body[i] == id && Alive(i) && (_state[i] & (byte)MatterState.Fixed) == 0) Wake(i);
            _listDirty = true;
        }

        /// <summary>Anchors or releases a body.</summary>
        public void SetAnchored(int id, bool anchored)
        {
            if (!ValidBody(id)) return;
            _bodies[id].Anchored = anchored;
            foreach (int i in _bodies[id].Particles)
                if (_body[i] == id && Alive(i)) Anchor(i, anchored);
        }

        /// <summary>Anchors or releases the particles within a radius.</summary>
        public void SetAnchored(Vector3 center, float radius, bool anchored)
        {
            if (!Finite(center) || !(radius >= 0)) return;
            // Small areas go through the grid; the margin covers motion since the last grid update.
            float margin = radius + _h;
            int x0 = CellOf(center.X - margin), x1 = CellOf(center.X + margin);
            int y0 = CellOf(center.Y - margin), y1 = CellOf(center.Y + margin);
            int z0 = _dim == 3 ? CellOf(center.Z - margin) : 0, z1 = _dim == 3 ? CellOf(center.Z + margin) : 0;
            if (radius > 8 * _h)
            {
                for (int i = 0; i < _count; i++)
                    if (Within(i, center, radius)) Anchor(i, anchored);
                return;
            }
            for (int z = z0; z <= z1; z++)
                for (int y = y0; y <= y1; y++)
                    for (int x = x0; x <= x1; x++)
                    {
                        long key = Key(x, y, z);
                        for (int i = _head[Hash(x, y, z)]; i >= 0; i = _gridNext[i])
                            if (_cell[i] == key && Within(i, center, radius)) Anchor(i, anchored);
                    }
        }

        private void Anchor(int i, bool anchored)
        {
            if (Held(i))
            {
                // It stays where it is: only what it goes back to when let go changes.
                _detTime[i] = anchored ? HeldFixed : HeldFree;
                return;
            }
            bool now = (_state[i] & (byte)MatterState.Fixed) != 0;
            if (now == anchored) return;
            if (anchored)
            {
                Kick(i, Vector3.Zero);
                SetState(i, (byte)((_state[i] | (byte)MatterState.Fixed) & ~SleepBit));
            }
            else
            {
                _quiet[i] = 0;
                SetState(i, (byte)(_state[i] & ~(byte)(MatterState.Fixed | MatterState.Sleeping)));
                _fresh.Add(i);
            }
        }

        // Kept in place of the time a particle detonates at: matter that is held never starts to.
        private const float HeldFree = -float.MaxValue, HeldFixed = -0.5f * float.MaxValue;

        private bool Held(int i) => _detTime[i] == HeldFree || _detTime[i] == HeldFixed;

        /// <summary>
        /// Holds a body where it is, or lets it go. Held matter does not move and does not detonate, whatever
        /// strikes, heats or blows on it; it can still be broken. Let go, each particle is as free or as
        /// anchored as it was, at rest. Gas and what is already detonating are not held.
        /// </summary>
        public void SetHeld(int id, bool held)
        {
            if (!ValidBody(id)) return;
            foreach (int i in _bodies[id].Particles)
            {
                if (_body[i] != id || !Alive(i) || Held(i) == held) continue;
                bool gas = (_state[i] & GasBit) != 0;
                if (held)
                {
                    if (gas || _detTime[i] != float.MaxValue) continue;
                    bool anchored = (_state[i] & (byte)MatterState.Fixed) != 0;
                    Anchor(i, true);
                    _detTime[i] = anchored ? HeldFixed : HeldFree;
                }
                else
                {
                    bool free = _detTime[i] == HeldFree;
                    _detTime[i] = float.MaxValue;
                    if (free && !gas) Anchor(i, false);
                }
                Dirty(i);
            }
        }

        /// <summary>Whether a body is held, see <see cref="SetHeld"/>.</summary>
        public bool IsHeld(int id)
        {
            if (!ValidBody(id)) return false;
            foreach (int i in _bodies[id].Particles)
                if (_body[i] == id && Alive(i) && (_state[i] & GasBit) == 0) return Held(i);
            return false;
        }

        /// <summary>Gives every free particle of a body the same velocity.</summary>
        public void SetVelocity(int id, Vector3 velocity)
        {
            if (!ValidBody(id)) return;
            foreach (int i in _bodies[id].Particles)
                if (_body[i] == id && Alive(i)) Kick(i, velocity);
        }

        /// <summary>Gives a body a total impulse (N s), shared by mass: all of it changes speed by the same amount.</summary>
        public void Push(int id, Vector3 impulse)
        {
            if (!ValidBody(id) || !Finite(impulse)) return;
            double mass = 0;
            foreach (int i in _bodies[id].Particles)
                if (_body[i] == id && Alive(i) && (_state[i] & (byte)MatterState.Fixed) == 0) mass += _mass[i];
            if (!(mass > 0)) return;
            Vector3 dv = impulse / (float)mass;
            foreach (int i in _bodies[id].Particles)
                if (_body[i] == id && Alive(i)) Kick(i, Velocity(i) + dv);
        }

        /// <summary>
        /// How a body moves as a whole: the velocity of its centre, how fast it turns, and the line along which it is
        /// longest (either way round) with its length. False if it has fewer than two loose particles left.
        /// </summary>
        public bool TryMotion(int id, out MatterMotion motion)
        {
            motion = default;
            if (!ValidBody(id)) return false;
            double mass = 0, x = 0, y = 0, z = 0, u = 0, v = 0, q = 0;
            int count = 0;
            foreach (int i in _bodies[id].Particles)
            {
                if (_body[i] != id || !Alive(i)) continue;
                double m = _mass[i];
                Vector3 p = Position(i), s = Velocity(i);
                count++;
                mass += m;
                x += m * p.X; y += m * p.Y; z += m * p.Z;
                u += m * s.X; v += m * s.Y; q += m * s.Z;
            }
            if (count < 2 || !(mass > 0)) return false;
            var centre = new Vector3((float)(x / mass), (float)(y / mass), (float)(z / mass));
            var velocity = new Vector3((float)(u / mass), (float)(v / mass), (float)(q / mass));
            // Second moments about the centre and angular momentum, per unit of mass.
            float xx = 0, yy = 0, zz = 0, xy = 0, xz = 0, yz = 0;
            Vector3 momentum = Vector3.Zero;
            foreach (int i in _bodies[id].Particles)
            {
                if (_body[i] != id || !Alive(i)) continue;
                float share = (float)(_mass[i] / mass);
                Vector3 r = Position(i) - centre;
                xx += share * r.X * r.X; yy += share * r.Y * r.Y; zz += share * r.Z * r.Z;
                xy += share * r.X * r.Y; xz += share * r.X * r.Z; yz += share * r.Y * r.Z;
                momentum += share * Vector3.Cross(r, Velocity(i) - velocity);
            }
            float size = xx + yy + zz;
            if (!(size > 0)) return false;
            if (_dim == 2)
            {
                float angle = 0.5f * MathF.Atan2(2 * xy, xx - yy);
                float along2 = (xx + yy) / 2 + MathF.Sqrt((xx - yy) * (xx - yy) / 4 + xy * xy);
                motion = new MatterMotion(centre, velocity, new Vector3(0, 0, momentum.Z / size),
                    new Vector3(MathF.Cos(angle), MathF.Sin(angle), 0), MathF.Sqrt(12 * along2));
                return true;
            }
            // The largest axis of the moments, by repeated multiplication.
            Vector3 cx = new Vector3(xx, xy, xz), cy = new Vector3(xy, yy, yz), cz = new Vector3(xz, yz, zz);
            Vector3 axis = xx >= yy && xx >= zz ? cx : yy >= zz ? cy : cz;
            float most = 0;
            for (int k = 0; k < 24; k++)
            {
                axis = Vector3.Normalize(axis);
                Vector3 next = cx * axis.X + cy * axis.Y + cz * axis.Z;
                most = next.Length();
                if (!(most > 0)) return false;
                axis = next;
            }
            // Spin from I w = L with I = size - C; a rod has no moment about itself, hence the little that is added.
            float stiff = size * 1.001f;
            Vector3 ix = new Vector3(stiff - xx, -xy, -xz), iy = new Vector3(-xy, stiff - yy, -yz), iz = new Vector3(-xz, -yz, stiff - zz);
            float determinant = Vector3.Dot(ix, Vector3.Cross(iy, iz));
            Vector3 spin = determinant > 1e-30f ? new Vector3(Vector3.Dot(momentum, Vector3.Cross(iy, iz)), Vector3.Dot(momentum, Vector3.Cross(iz, ix)),
                Vector3.Dot(momentum, Vector3.Cross(ix, iy))) / determinant : Vector3.Zero;
            motion = new MatterMotion(centre, velocity, spin, Vector3.Normalize(axis), MathF.Sqrt(12 * most));
            return true;
        }

        /// <summary>Changes the angular velocity of a body about its centre of mass (rad/s), leaving its momentum as it is.</summary>
        public void Spin(int id, Vector3 change)
        {
            if (!ValidBody(id) || !Finite(change)) return;
            if (_dim == 2) change = new Vector3(0, 0, change.Z);
            double mass = 0, x = 0, y = 0, z = 0;
            foreach (int i in _bodies[id].Particles)
                if (_body[i] == id && Alive(i) && (_state[i] & (byte)MatterState.Fixed) == 0)
                {
                    Vector3 p = Position(i);
                    mass += _mass[i];
                    x += (double)_mass[i] * p.X;
                    y += (double)_mass[i] * p.Y;
                    z += (double)_mass[i] * p.Z;
                }
            if (!(mass > 0)) return;
            var centre = new Vector3((float)(x / mass), (float)(y / mass), (float)(z / mass));
            foreach (int i in _bodies[id].Particles)
                if (_body[i] == id && Alive(i)) Kick(i, Velocity(i) + Vector3.Cross(change, Position(i) - centre));
        }

        /// <summary>Changes the material of the particles within a radius (bonds keep their geometry).</summary>
        public void Paint(Vector3 center, float radius, MatterMaterial material)
        {
            if (material == null) throw new ArgumentNullException(nameof(material));
            int local = Use(material);
            for (int i = 0; i < _count; i++)
                if (Within(i, center, radius)) Paint(i, local);
            _listDirty = true;
        }

        /// <summary>Changes the material of one particle (its bonds stay as they are).</summary>
        public void Paint(int index, MatterMaterial material)
        {
            if (material == null) throw new ArgumentNullException(nameof(material));
            if ((uint)index >= (uint)_count || !Alive(index)) return;
            Paint(index, Use(material));
            _listDirty = true;
        }

        private void Paint(int i, int local)
        {
            if ((_state[i] & GasBit) != 0) return;
            Wake(i);
            MaterialInfo m = _info[local];
            float change = m.Mass - _mass[i];
            if (change > 0) _ledger.MassAdded += change; else _ledger.MassErased -= change;
            _ledger.ImpulseUser.Add((double)change * _node[i].VX, (double)change * _node[i].VY, (double)change * _node[i].VZ);
            _mx[i] = (ushort)local;
            _mat[i] = (ushort)_used[local];
            _mass[i] = m.Mass;
            _invMass[i] = 1f / m.Mass;
            _heatCapacity[i] = m.HeatCapacity;
            byte state = (byte)(_state[i] & ~(byte)(MatterState.Liquid | MatterState.Burning | MatterState.Burnt));
            if (m.Liquid) state |= LiquidBit;
            if (!m.Bonded) Unbond(i);
            SetState(i, state);
            Soften(i);
        }
    }
}
