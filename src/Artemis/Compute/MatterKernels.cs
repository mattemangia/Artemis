namespace Artemis.Compute
{
    /// <summary>
    /// OpenCL C 1.2 of the bonded-particle solver: one substep of MatterWorld.StepChunk and the
    /// contact lists. Single precision only. Every particle writes only its own results, summed
    /// in a fixed order, so a device gives the same bits every run.
    /// </summary>
    internal static class MatterKernels
    {
        public const string Source = @"
#pragma OPENCL FP_CONTRACT OFF

typedef struct {
    float h, c, gx, gy, gz, wx, wy, wz, gLength, air, maxSpeed, thermalScale, maxDiffusion;
    float minX, minY, minZ, maxX, maxY, maxZ, ground, moved2, invCell;
    int n, maxSlots, maxContacts, materials, dim, fullBonds, solid, allowSleep, sleepSteps, sized, anySoft;
    int bucketMask, ignored, tracing;
} Params;

typedef struct {
    float k, damp, limitT, limitC, yield, ultimate, ductility, invCf, rate, softening;
    float contactK, contactDamp, friction, cohesion, conduction, viscous;
} Pair;

typedef struct { float restitution, trigger, notch; int flags; } Info;

#define ALIVE 1
#define FIXED 2
#define SLEEPING 4
#define LIQUID 16
#define SKIP (FIXED | SLEEPING)
/* vel.w carries the material, the state and two flags as an exact small number: integer bits in a
   float would be denormals, which a GPU may flush. */
#define MATERIAL(w) ((int)(w) & 1023)
#define STATE(w) ((int)(w) >> 10)
#define TOGETHER (1 << 8)
#define ARMED (1 << 9)

#define EXPLOSIVE 1
#define METAL 2
#define SHATTERS 4
#define HARD 8
#define CRUMBLES 16
#define CULLET 32

#define BROKE 1
#define KILL 2
#define TRIGGER 4
#define SLEEP 8
#define CHANGED 16

/* Bits of ctl[2]: what the substeps wrote that the host must read back. */
#define CHANGED_BONDS 1
#define CHANGED_IMPACT 2
#define CHANGED_STRIKES 4
#define CHANGED_WAKE 8

#define SCRAPE_SPEED2 64.0f
#define SCRAPE_ROOM 65536

#define SLEEP_SPEED 0.03f
#define STRIKE_SPEED 2.0f
#define STRIKES 4
#define EVER 0x7fffffff

typedef struct {
    float fx, fy, fz, heat, conduction, sx, sy, sz;
    int touching;
} Sum;

/* The contact of particle i with j, which is not one of its bonds. */
/* A fast contact, for the trace it leaves (MatterWorld.Scrape.cs). The order of writing is the device's;
   the host sorts. The batch stops when the room runs short. */
static void scrape(__global float4* scrapes, volatile __global int* ctl, int step, int i, int j, float force, float work,
    float vx, float vy, float vz, float4 pi, float4 pj)
{
    int k = atomic_inc(ctl + 3);
    if (k >= SCRAPE_ROOM / 2) atomic_min(ctl, step);
    if (k >= SCRAPE_ROOM) return;
    scrapes[4 * k] = (float4)((float)step, (float)i, (float)j, force);
    scrapes[4 * k + 1] = (float4)(vx, vy, vz, work);
    scrapes[4 * k + 2] = pi;
    scrapes[4 * k + 3] = pj;
}

static void contact(int i, int j, __global const Params* P, __global const float4* org,
    __global const float4* pos, __global const float4* vel, __global const float4* prm,
    __global const Pair* pairs, __global const Info* info, __global const int4* meta,
    volatile __global int* ctl, __global int4* work, volatile __global int* wake,
    __global float4* impact, __global int4* strikeOn, __global float4* strikeSpeed, __global float4* scrapes,
    float4 oa, float4 pa, float4 va, int sa, float4 ma, int moving, float dt, float invDt, int step, int* strikes, Sum* s)
{
    float4 vb = vel[j];
    int sb = STATE(vb.w);
    if ((sb & ALIVE) == 0) return;
    float4 ob = org[j], pb = pos[j];
    float dx = (ob.x - oa.x) + (pb.x - pa.x), dy = (ob.y - oa.y) + (pb.y - pa.y), dz = (ob.z - oa.z) + (pb.z - pa.z);
    float r2 = dx * dx + dy * dy + dz * dz;
    int mi = MATERIAL(va.w), mj = MATERIAL(vb.w);
    __global const Pair* p = pairs + mi * P->materials + mj;
    int fluid = ((sa | sb) & LIQUID) != 0;
    float h = P->h;
    float4 mb = prm[j];
    float touch = h;
    float sizeA = ma.w, sizeB = mb.w;
    if (P->sized)
    {
        if (sizeA != 0 || sizeB != 0)
        {
            touch = 0.5f * ((sizeA > 0 ? sizeA : h) + (sizeB > 0 ? sizeB : h));
            if (P->dim == 3 && (sizeA == 0 || sizeB == 0)) touch = fmax(touch, 0.76f * h);
        }
        if (P->dim == 3 && (sizeA > 0) != (sizeB > 0))
        {
            float bx = va.x - vb.x, by = va.y - vb.y, bz = va.z - vb.z;
            float squared = bx * bx + by * by + bz * bz;
            if (squared > 900.0f) touch = fmax(touch, h * fmin(0.86f, 0.76f + 0.002f * (sqrt(squared) - 30.0f)));
        }
    }
    float range = touch;
    int soft = 0;
    if (p->cohesion > 0 || p->viscous > 0) { range = 1.25f * touch; soft = 1; }
    if (r2 >= range * range) return;
    int fa = info[mi].flags, fb = info[mj].flags;
    if (P->sized)
    {
        int one = (fa & CULLET) != 0, other = (fb & CULLET) != 0;
        if (one != other && (one ? (fb & CRUMBLES) != 0 || sizeB > 0 : (fa & CRUMBLES) != 0 || sizeA > 0)) return;
        if (sizeA > 0 && sizeB > 0 && meta[i].z == meta[j].z && !one && !other) return;
    }
    float r = sqrt(r2);
    float ux, uy, uz;
    if (r > 1e-6f * h) { float inv = 1.0f / r; ux = dx * inv; uy = dy * inv; uz = dz * inv; }
    else { ux = meta[i].y < meta[j].y ? 1.0f : -1.0f; uy = uz = 0; }
    float rvx = vb.x - va.x, rvy = vb.y - va.y, rvz = vb.z - va.z;
    float vn = rvx * ux + rvy * uy + rvz * uz;
    float push = 0, tx = 0, ty = 0, tz = 0;
    float overlap = touch - r;
    if (overlap > 0)
    {
        float x = overlap / touch;
        float k = p->contactK * fmin(4.0f, 1.0f + 6.0f * x * x);
        if (P->sized && (sizeA > 0 || sizeB > 0)) k = p->contactK * fmin(12.0f, 1.0f + 30.0f * x * x);
        if (-vn > P->c) k *= fmin(64.0f, vn * vn / (P->c * P->c));
        float normal = k * overlap - p->contactDamp * vn;
        if (normal < 0) normal = 0;
        push += normal;
        s->heat += 0.5f * p->contactDamp * vn * vn * dt;

        float ex = rvx - vn * ux, ey = rvy - vn * uy, ez = rvz - vn * uz;
        float slide = sqrt(ex * ex + ey * ey + ez * ez);
        if (slide > 1e-9f && p->friction > 0 && !fluid)
        {
            float viscous = 0.12f * fmin(ma.x, mb.x) * invDt;
            float friction = fmin(p->friction * normal, viscous * slide) / slide;
            tx = friction * ex; ty = friction * ey; tz = friction * ez;
            s->heat += 0.5f * friction * slide * slide * dt;
        }

        int uid = meta[i].y;
        if (P->tracing && vn * vn + slide * slide > SCRAPE_SPEED2 && !fluid && meta[i].z != meta[j].z
            && (uid < meta[j].y || (sb & SKIP) != 0))
            scrape(scrapes, ctl, step, i, j, normal, sqrt(tx * tx + ty * ty + tz * tz) * slide * dt, rvx, rvy, rvz,
                (float4)(pa.x, pa.y, pa.z, va.x * va.x + va.y * va.y + va.z * va.z),
                (float4)(pb.x, pb.y, pb.z, vb.x * vb.x + vb.y * vb.y + vb.z * vb.z));
        if (-vn > 30.0f && uid < meta[j].y && ((uid + step) & 7) == 0 && -vn > impact[i].x)
        {
            int spark = -vn > 150.0f;   /* by which materials, the host decides */
            if (!(impact[i].x > 0)) atomic_or(ctl + 2, CHANGED_IMPACT);
            impact[i] = (float4)(-vn, (float)j, spark ? 1.0f : 0.0f, 0);
        }
        if (P->sized && vn < 0 && sizeA > 0 && sizeB == 0 && (fa & HARD) != 0)
        {
            int crumbles = (fb & CRUMBLES) != 0;
            float blow = crumbles ? sqrt(rvx * rvx + rvy * rvy + rvz * rvz) : -vn;
            if (blow > STRIKE_SPEED && (crumbles || meta[j].x > 0) && *strikes < STRIKES)
            {
                ((__global int*)(strikeOn + i))[*strikes] = j;
                ((__global float*)(strikeSpeed + i))[*strikes] = blow;
                (*strikes)++;
                atomic_or(ctl + 2, CHANGED_STRIKES);
                atomic_min(ctl, step);
            }
        }
        float trigger = info[mi].trigger;
        if (trigger > 0 && -vn > trigger && (sa & ARMED) == 0)
        {
            work[i].y |= TRIGGER;
            atomic_min(ctl, step);
        }
        s->touching = 1;
    }

    if (soft && p->cohesion > 0 && overlap <= 0)
    {
        float t = -overlap / (0.25f * h);
        push -= p->cohesion * 4.0f * t * (1.0f - t);
    }
    if (soft && p->viscous > 0 && fluid)
    {
        float coefficient = fmin(p->viscous * (1.0f - 0.5f * r / range), 0.06f * fmin(ma.x, mb.x) * invDt);
        tx += coefficient * rvx; ty += coefficient * rvy; tz += coefficient * rvz;
    }

    float px = -push * ux + tx, py = -push * uy + ty, pz = -push * uz + tz;
    s->fx += px; s->fy += py; s->fz += pz;
    if (overlap > 0) s->conduction += p->conduction * (pb.w - pa.w);
    if ((sb & SKIP) != 0)
    {
        s->sx += px * dt; s->sy += py * dt; s->sz += pz * dt;
        if (moving && push != 0 && (sb & SLEEPING) != 0) { wake[j] = 1; atomic_or(ctl + 2, CHANGED_WAKE); atomic_min(ctl, step); }
    }
}

static void boundary(int solid, float plane, float limit, float sign, float origin, float* d, float* vn, float* t1, float* t2,
    float friction, float restitution, float arrival, int* outside)
{
    if (!solid)
    {
        if ((origin + *d - plane) * sign < 0) *outside = 1;
        return;
    }
    *d = limit - origin;
    float into = *vn * sign;
    if (into >= 0) return;
    float bounce = arrival * sign < -0.5f ? restitution : 0.0f;
    float impulse = -into * (1 + bounce);
    *vn = -into * bounce * sign;
    float slide = sqrt(*t1 * *t1 + *t2 * *t2);
    if (slide > 0)
    {
        float keep = fmax(0.0f, slide - friction * impulse) / slide;
        *t1 *= keep; *t2 *= keep;
    }
}

__kernel void matter_step(__global const Params* P, __global const float4* org,
    __global const float4* pos, __global const float4* vel, __global float4* posOut, __global float4* velOut,
    __global const float4* prm, __global int4* bonds, __global int4* meta, __global int4* work,
    __global const int* contacts, __global const int* contactCount,
    __global const Pair* pairs, __global const Info* info, __global const float4* ref,
    __global float4* acc, __global float4* impact, __global int4* strikeOn, __global float4* strikeSpeed,
    volatile __global int* wake, volatile __global int* ctl, __global float4* scrapes, int step, float dt)
{
    int i = get_global_id(0);
    int n = P->n;
    if (i >= n) return;
    /* Something in an earlier substep needs the host: the rest of the batch does nothing. */
    if (ctl[0] < step || ctl[1] < step) return;
    float4 va = vel[i];
    int sa = STATE(va.w);
    if ((sa & ALIVE) == 0 || (sa & SKIP) != 0) return;

    float4 pa = pos[i], oa = org[i], ma = prm[i];
    int mi = MATERIAL(va.w);
    float h = P->h, invDt = 1.0f / dt;
    float mass = ma.x, invMass = ma.y;
    int moving = va.x * va.x + va.y * va.y + va.z * va.z > 4 * SLEEP_SPEED * SLEEP_SPEED;
    Sum s = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
    int strikes = 0;

    int4 me = meta[i];
    int slots = me.x;
    int live = 0, brokeNow = 0;
    uint broken = 0;
    int mineAt = me.w < step ? me.w : EVER;
    for (int k = 0; k < slots; k++)
    {
        int at = k * n + i;
        int4 slot = bonds[at];
        float4 b = as_float4(slot);
        int j = slot.x;
        if (j < 0) { broken |= 1u << k; continue; }
        live++;
        float4 ob = org[j], pb = pos[j], vb = vel[j];
        float dx = (ob.x - oa.x) + (pb.x - pa.x), dy = (ob.y - oa.y) + (pb.y - pa.y), dz = (ob.z - oa.z) + (pb.z - pa.z);
        float r2 = dx * dx + dy * dy + dz * dz;
        if (!(r2 > 1e-20f)) continue;
        float r = sqrt(r2);
        float inv = 1.0f / r;
        int mj = MATERIAL(vb.w), sb = STATE(vb.w);
        __global const Pair* p = pairs + mi * P->materials + mj;
        float rest = b.y;
        float extension = r - rest;
        float strength = b.z;
        int cord = strength < 0;
        if (cord) strength = -strength;
        int theirs = meta[j].w;
        int theirAt = theirs < step ? theirs : EVER;
        if (mineAt != EVER || theirAt != EVER)
        {
            int first = mineAt < theirAt || (mineAt == theirAt && i < j);
            __global const Info* cracked = info + (first ? mi : mj);
            // A crack in wood goes round a splinter (MatterWorld.SplinterHolds).
            if ((first ? mineAt : theirAt) >= 0 && !((cracked->flags & 64) && b.z > 3.0f)) strength *= cracked->notch;
        }
        if (P->anySoft) strength *= fmin(oa.w, ob.w);
        float vn = ((vb.x - va.x) * dx + (vb.y - va.y) * dy + (vb.z - va.z) * dz) * inv;
        float force;
        float scaled = strength * rest;
        if (extension < p->limitT * scaled && extension > -p->limitC * scaled && b.w == 0.0f)
            force = p->k * extension;
        else if (cord && extension < 0)
            force = 0;
        else
        {
            /* Bond beyond its elastic limit (MatterWorld.Overload). */
            float newRest = rest, plastic = b.w;
            int broke = 0;
            float strain = extension / rest, rate = fabs(vn) / rest;
            float factor = rate > 1.0f ? strength * (1.0f + p->rate * log(rate)) : strength;
            force = p->k * (r - rest);
            int tension = strain > 0;
            if (p->ductility <= 0.0f)
            {
                if (!tension)
                {
                    if (-strain > p->limitC * factor * p->softening) broke = 1;
                }
                else
                {
                    float onset = p->limitT * strength;
                    float failure = onset * p->softening;
                    float reached = fmax(plastic, strain / (rate > 1.0f ? 1.0f + p->rate * log(rate) : 1.0f));
                    if (reached > onset)
                    {
                        if (reached >= failure) broke = 1;
                        else
                        {
                            plastic = reached;
                            force = force * (onset * (failure - reached) / (reached * (failure - onset)));
                        }
                    }
                }
            }
            else
            {
                float hardening = fmin(1.0f, plastic / p->ductility);
                float yield = (p->yield + (p->ultimate - p->yield) * hardening) * factor;
                float excess = fabs(strain) - (tension ? yield : yield * p->limitC / p->yield);
                if (excess > 0.0f)
                {
                    float grown = rest + (tension ? excess : -excess) * rest;
                    float shortest = 0.7f * h;
                    if (grown < shortest) grown = fmin(rest, shortest);
                    float flow = fabs(grown - rest) / rest;
                    if (flow > 0.0f)
                    {
                        newRest = grown;
                        plastic += tension ? flow : flow * p->invCf * 0.5f;
                        s.heat += 0.45f * p->k * yield * grown * flow * grown;
                        if (plastic > p->ductility * (strength > 1.0f ? strength : 1.0f)) broke = 1;
                    }
                    if (!broke) force = p->k * (r - newRest);
                }
            }
            if (broke)
            {
                bonds[at] = (int4)(~j, as_int(newRest), slot.z, as_int(plastic));
                brokeNow = 1;
                atomic_or(ctl + 2, CHANGED_BONDS);
                if ((sb & SKIP) != 0) { wake[j] = 1; atomic_or(ctl + 2, CHANGED_WAKE); atomic_min(ctl, step); }
                continue;
            }
            if (newRest != b.y || plastic != b.w)
            {
                bonds[at] = (int4)(j, as_int(newRest), slot.z, as_int(plastic));
                if (!(work[i].y & CHANGED)) atomic_or(ctl + 2, CHANGED_BONDS);
                work[i].y |= CHANGED;
                rest = newRest;
            }
        }

        if (extension < -0.2f * rest) force *= fmin(4.0f, 1.0f + 10.0f * (-extension / rest - 0.2f));
        float damping = p->damp * vn;
        if (cord && extension < 0) { force = 0; damping = 0; }
        s.heat += 0.5f * damping * vn * dt;
        force = (force + damping) * inv;
        float px = force * dx, py = force * dy, pz = force * dz;
        s.fx += px; s.fy += py; s.fz += pz;
        s.conduction += p->conduction * (pb.w - pa.w);
        if ((sb & SKIP) != 0)
        {
            s.sx += px * dt; s.sy += py * dt; s.sz += pz * dt;
            if (moving && (sb & SLEEPING) != 0) { wake[j] = 1; atomic_or(ctl + 2, CHANGED_WAKE); atomic_min(ctl, step); }
        }
    }

    s.touching = live > 0;
    /* A bond broken in an earlier substep is a contact until the host adds it to the lists. */
    for (int k = 0; broken != 0; k++, broken >>= 1)
        if (broken & 1)
            contact(i, ~bonds[k * n + i].x, P, org, pos, vel, prm, pairs, info, meta, ctl, work, wake, impact,
                strikeOn, strikeSpeed, scrapes, oa, pa, va, sa, ma, moving, dt, invDt, step, &strikes, &s);
    /* A particle walled in by its bonds has no contacts until one of them breaks, as on the host. */
    int count = contactCount[i];
    if (((__global int*)(work + i))[2] < step)
        for (int k = 0; k < count; k++)
        {
            int j = contacts[k * n + i];
            if (((__global int*)(work + j))[2] < step) contact(i, j, P, org, pos, vel, prm, pairs, info, meta, ctl, work, wake, impact, strikeOn, strikeSpeed, scrapes,
                oa, pa, va, sa, ma, moving, dt, invDt, step, &strikes, &s);
        }

    float dvx = s.fx * invMass * dt, dvy = s.fy * invMass * dt, dvz = s.fz * invMass * dt;
    float dv2 = dvx * dvx + dvy * dvy + dvz * dvz;
    float maxDv = fmax(P->c, P->maxSpeed) * 0.5f;
    float dragX = 0, dragY = 0, dragZ = 0;
    if (dv2 > maxDv * maxDv)
    {
        float cut = maxDv / sqrt(dv2);
        dragX = mass * dvx * (cut - 1); dragY = mass * dvy * (cut - 1); dragZ = mass * dvz * (cut - 1);
        dvx *= cut; dvy *= cut; dvz *= cut;
    }
    float vx = va.x + dvx + P->gx * dt, vy = va.y + dvy + P->gy * dt, vz = va.z + dvz + P->gz * dt;

    float exposed = live >= P->fullBonds || !(P->air > 0) ? 0.0f : 1.0f - live / (float)P->fullBonds;
    float face = h;
    float size = ma.w;
    if (P->sized && size > 0) { face = size; exposed = P->air > 0 ? 1.0f : 0.0f; }
    if (exposed > 0)
    {
        float wx = vx - P->wx, wy = vy - P->wy, wz = vz - P->wz;
        float speed = sqrt(wx * wx + wy * wy + wz * wz);
        float rate = 0.25f * P->air * face * face * exposed * invMass * speed;
        float loss = rate * dt / (1.0f + rate * dt);
        dragX -= mass * wx * loss; dragY -= mass * wy * loss; dragZ -= mass * wz * loss;
        vx -= wx * loss; vy -= wy * loss; vz -= wz * loss;
    }
    if (P->gLength > 0 && s.touching && (sa & LIQUID) == 0 && vx * vx + vy * vy + vz * vz < 0.04f)
    {
        float keep = 1.0f - fmin(0.5f, 5.0f * dt);
        dragX += mass * vx * (keep - 1); dragY += mass * vy * (keep - 1); dragZ += mass * vz * (keep - 1);
        vx *= keep; vy *= keep; vz *= keep;
    }

    float nx = pa.x + vx * dt, ny = pa.y + vy * dt, nz = pa.z + vz * dt;
    float ox = vx, oy = vy, oz = vz;
    float margin = P->sized && size > 0 ? 0.5f * size : 0.5f * h;
    int outside = 0;
    float restitution = info[mi].restitution, mu = P->ground;
    int solid = P->solid;
    float y = oa.y + ny, x = oa.x + nx, z = oa.z + nz;
    if (y < P->minY + margin) boundary(solid & 4, P->minY, P->minY + margin, 1.0f, oa.y, &ny, &vy, &vx, &vz, mu, restitution, va.y, &outside);
    else if (y > P->maxY - margin) boundary(solid & 8, P->maxY, P->maxY - margin, -1.0f, oa.y, &ny, &vy, &vx, &vz, mu, restitution, va.y, &outside);
    if (x < P->minX + margin) boundary(solid & 1, P->minX, P->minX + margin, 1.0f, oa.x, &nx, &vx, &vy, &vz, mu, restitution, va.x, &outside);
    else if (x > P->maxX - margin) boundary(solid & 2, P->maxX, P->maxX - margin, -1.0f, oa.x, &nx, &vx, &vy, &vz, mu, restitution, va.x, &outside);
    if (P->dim == 3)
    {
        if (z < P->minZ + margin) boundary(solid & 16, P->minZ, P->minZ + margin, 1.0f, oa.z, &nz, &vz, &vx, &vy, mu, restitution, va.z, &outside);
        else if (z > P->maxZ - margin) boundary(solid & 32, P->maxZ, P->maxZ - margin, -1.0f, oa.z, &nz, &vz, &vx, &vy, mu, restitution, va.z, &outside);
    }
    else
    {
        nz = pa.z; vz = 0;
    }

    float heat = s.heat, conduction = s.conduction;
    float speed2 = vx * vx + vy * vy + vz * vz;
    x = oa.x + nx; y = oa.y + ny; z = oa.z + nz;
    if (!(speed2 < 1e11f) || !(x * x + y * y + z * z < 1e20f))
    {
        nx = pa.x; ny = pa.y; nz = pa.z;
        vx = vy = vz = 0; speed2 = 0;
        heat = conduction = 0;
        work[i].y |= KILL;
        atomic_min(ctl, step);
    }
    if (outside) { work[i].y |= KILL; atomic_min(ctl, step); }

    /* Skidding fast on the floor. */
    if (P->tracing && vy != oy && ox * ox + oy * oy + oz * oz > SCRAPE_SPEED2 && oa.y + ny < P->minY + h)
        scrape(scrapes, ctl, step, i, -1, mass * fabs(vy - oy) * invDt, fmax(0.0f, 0.5f * mass * (ox * ox + oz * oz - vx * vx - vz * vz)),
            ox, oy, oz, (float4)(nx, ny, nz, 0), (float4)(0, 0, 0, 0));
    float bx = mass * (vx - ox), by = mass * (vy - oy), bz = mass * (vz - oz);
    if (bx != 0 || by != 0 || bz != 0) acc[i] += (float4)(bx, by, bz, 0);
    if (s.sx != 0 || s.sy != 0 || s.sz != 0) acc[n + i] += (float4)(s.sx, s.sy, s.sz, 0);
    if (dragX != 0 || dragY != 0 || dragZ != 0) acc[2 * n + i] += (float4)(dragX, dragY, dragZ, 0);

    float thermal = fmin(dt * P->thermalScale, 0.04f / P->maxDiffusion);
    float temperature = pa.w + heat / ma.z + conduction * thermal;
    if (!(temperature > 1.0f)) temperature = pa.w;
    else if (temperature > 1e5f) temperature = 1e5f;
    posOut[i] = (float4)(nx, ny, nz, temperature);
    velOut[i] = (float4)(vx, vy, vz, va.w);

    /* The first crack through a particle. */
    if (brokeNow)
    {
        work[i].y |= BROKE;
        if (((__global int*)(work + i))[2] == EVER) ((__global int*)(work + i))[2] = step;
        if (me.w == EVER)
        {
            if (info[mi].flags & SHATTERS) atomic_min(ctl, step);
            else if (info[mi].notch < 1.0f) ((__global int*)(meta + i))[3] = step;
        }
    }
    /* The substep would be too long for this speed. */
    float limit = 0.25f * h / dt;
    if (speed2 > limit * limit * 1.0001f) atomic_min(ctl, step);
    float4 at0 = ref[i];
    float mx = nx - at0.x, my = ny - at0.y, mz = nz - at0.z;
    if (mx * mx + my * my + mz * mz > P->moved2) atomic_min(ctl + 1, step);

    if (P->allowSleep)
    {
        float ax = (vx - va.x) * invDt, ay = (vy - va.y) * invDt, az = (vz - va.z) * invDt;
        float quiet = 2.0f * P->gLength + 0.02f * SLEEP_SPEED * invDt;
        if (speed2 < SLEEP_SPEED * SLEEP_SPEED && ax * ax + ay * ay + az * az <= quiet * quiet && (s.touching || !(P->gLength > 0)))
        {
            if (++((__global int*)(work + i))[0] >= P->sleepSteps && (sa & TOGETHER) == 0) work[i].y |= SLEEP;
        }
        else ((__global int*)(work + i))[0] = 0;
    }
}

/* The particles that moving joints hold or turn, for the host to work the joints on, and back. */
__kernel void matter_gather(__global const int* list, __global const float4* pos, __global const float4* vel,
    __global float4* outPos, __global float4* outVel)
{
    int k = get_global_id(0);
    outPos[k] = pos[list[k]];
    outVel[k] = vel[list[k]];
}

__kernel void matter_scatter(__global const int* list, __global const float4* inPos, __global const float4* inVel,
    __global float4* pos, __global float4* vel)
{
    int k = get_global_id(0);
    pos[list[k]] = inPos[k];
    vel[list[k]] = inVel[k];
}

/* Impulses of the particles added up in blocks, each in index order: work item 3 b + c sums
   the c-th kind over block b. */
__kernel void matter_reduce(__global const float4* acc, __global float4* sums, int n)
{
    int g = get_global_id(0);
    int block = g / 3, kind = g % 3;
    float4 sum = (float4)(0, 0, 0, 0);
    for (int i = block * 256; i < min(n, block * 256 + 256); i++) sum += acc[kind * n + i];
    if (block * 256 < n) sums[g] = sum;
}

static int bucketOf(int x, int y, int z, int mask)
{
    return ((x * 73856093) ^ (y * 19349663) ^ (z * 83492791)) & mask;
}

__kernel void matter_cells(__global const Params* P, __global const float4* org, __global const float4* pos,
    __global const float4* vel, volatile __global int* head, __global int* next, __global int4* cell)
{
    int i = get_global_id(0);
    if (i >= P->n || (STATE(vel[i].w) & ALIVE) == 0) return;
    int x = (int)floor((org[i].x + pos[i].x) * P->invCell);
    int y = (int)floor((org[i].y + pos[i].y) * P->invCell);
    int z = P->dim == 3 ? (int)floor((org[i].z + pos[i].z) * P->invCell) : 0;
    cell[i] = (int4)(x, y, z, 0);
    next[i] = atomic_xchg(head + bucketOf(x, y, z, P->bucketMask), i);
}

/* Contact lists of the awake particles, sorted by index so that the order of the chains, which
   depends on scheduling, does not show. */
__kernel void matter_contacts(__global const Params* P, __global const float4* org, __global const float4* pos,
    __global const float4* vel, __global const int4* bonds, __global const int4* meta,
    __global const int* head, __global const int* next, __global const int4* cell,
    __global int* contacts, __global int* contactCount, __global float4* ref, __global const int2* ignored)
{
    int i = get_global_id(0);
    int n = P->n;
    if (i >= n) return;
    int sa = STATE(vel[i].w);
    if ((sa & ALIVE) == 0 || (sa & SKIP) != 0) return;
    ref[i] = pos[i];
    int list[40];
    int found = 0, capacity = P->maxContacts;
    int4 c = cell[i];
    float4 oa = org[i], pa = pos[i];
    float range = P->h + 0.35f * P->h;
    int rz = P->dim == 3 ? 1 : 0;
    int slots = meta[i].x, body = meta[i].z;
    for (int dz = -rz; dz <= rz; dz++)
        for (int dy = -1; dy <= 1; dy++)
            for (int dx = -1; dx <= 1; dx++)
            {
                int x = c.x + dx, y = c.y + dy, z = c.z + dz;
                for (int j = head[bucketOf(x, y, z, P->bucketMask)]; j >= 0; j = next[j])
                {
                    int4 other = cell[j];
                    if (other.x != x || other.y != y || other.z != z || j == i) continue;
                    float4 ob = org[j], pb = pos[j];
                    float ex = (ob.x - oa.x) + (pb.x - pa.x), ey = (ob.y - oa.y) + (pb.y - pa.y), ez = (ob.z - oa.z) + (pb.z - pa.z);
                    if (!(ex * ex + ey * ey + ez * ez < range * range)) continue;
                    if (found == capacity && j > list[capacity - 1]) continue;
                    int bonded = 0;
                    for (int k = 0; k < slots && !bonded; k++)
                    {
                        int partner = bonds[k * n + i].x;
                        bonded = partner == j || partner == ~j;
                    }
                    if (bonded) continue;
                    if (P->ignored > 0)
                    {
                        int a = min(body, meta[j].z), b = max(body, meta[j].z), skip = 0;
                        for (int k = 0; k < P->ignored && !skip; k++) skip = ignored[k].x == a && ignored[k].y == b;
                        if (skip) continue;
                    }
                    int at = found < capacity ? found++ : capacity - 1;
                    while (at > 0 && list[at - 1] > j) { list[at] = list[at - 1]; at--; }
                    list[at] = j;
                }
            }
    for (int k = 0; k < found; k++) contacts[k * n + i] = list[k];
    contactCount[i] = found;
}
";
    }
}
