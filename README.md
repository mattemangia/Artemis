# Artemis Physics Engine

<p align="center">
  <img src="logo.png" alt="Artemis Physics Engine" width="400"/>
</p>

A high-performance, multi-threaded physics engine for C# with GPU acceleration, SIMD optimization, and comprehensive 2D/3D simulation capabilities.

[![.NET](https://img.shields.io/badge/.NET-10.0-blue)](https://dotnet.microsoft.com)
[![License](https://img.shields.io/badge/License-MIT-green)](LICENSE)

---

## Table of Contents

- [Features](#features)
- [Installation](#installation)
- [Quick Start](#quick-start)
- [Core API](#core-api)
  - [Vector Types](#vector-types)
  - [Physics World](#physics-world)
  - [Rigid Bodies](#rigid-bodies)
  - [Collision Shapes](#collision-shapes)
- [Physics2D API](#physics2d-api)
  - [PhysicsWorld2D](#physicsworld2d)
  - [RigidBody2D](#rigidbody2d)
  - [Shapes](#shapes-2d)
  - [Joints & Constraints](#joints--constraints)
  - [Area Effectors](#area-effectors)
- [Particle Systems](#particle-systems)
- [Soft Bodies](#soft-bodies)
  - [Basic Particles](#basic-particles)
  - [Sand Simulation](#sand-simulation)
  - [Fluid Simulation (SPH)](#fluid-simulation-sph)
  - [Particle Collider](#particle-collider-lhc-style)
- [Modifiers](#modifiers)
- [Force Systems](#force-systems)
- [Destruction & Erosion](#destruction--erosion)
- [Ballistics & Trajectories](#ballistics--trajectories)
- [Orbital Mechanics & Propulsion](#orbital-mechanics--propulsion)
- [Collision Detection](#collision-detection)
- [Simulation Tooling](#simulation-tooling)
- [Rendering & Ray Tracing](#rendering--ray-tracing)
- [GPU Acceleration](#gpu-acceleration)
- [Materials](#materials)
- [Nuclear reactors](#nuclear-reactors)
- [Performance Optimization](#performance-optimization)
- [Advanced 2D Systems](#advanced-2d-systems)
- [Advanced Topics](#advanced-topics)
- [Slope Stability](#slope-stability)
- [API Reference](#api-reference)
- [Planetary systems and impacts](#planetary-systems-and-impacts)

- [Planet surfaces](#planet-surfaces)
- [Testing](#testing)
- [Citation](#citation)
- [Author](#author)

---

## Features

- **Multi-threaded Physics** - Parallel collision detection and constraint solving
- **SIMD Optimization** - Structure of Arrays (SoA) layout for vectorized operations
- **GPU Acceleration** - OpenCL backend for the massive particle system (sand, frozen statues, soft bodies)
- **2D & 3D Physics** - Complete engines for both dimensions
- **Particle Systems** - Sand, fluid (SPH), fire, smoke simulations
- **Soft Bodies** - Jelly, rubber and clay-like bodies built from meshes, on CPU or GPU
- **Force Systems** - Uniform gravity, point gravity fields, wind, buoyancy, magnetism, vortex, explosions
- **Continuous Collision Detection** - Prevents tunneling for fast objects
- **Spatial Hashing** - O(n) broad-phase collision detection
- **Cloth Simulation** - Real-time deformable cloth with tearing
- **Destruction & Shattering** - Fracture, shatter events, debris, and erosion
- **Slope Stability** - Terrain stability workflows for geotechnical-style simulations
- **Orbital Mechanics & Propulsion** - N-body orbits, Keplerian motion, spacecraft engines
- **Scientific Accuracy** - Energy tracking, RK4 integration, data export

---

## Installation

### NuGet Package
```bash
dotnet add package Artemis.Physics
```

### Project Reference
```xml
<ItemGroup>
  <ProjectReference Include="path/to/Artemis.csproj" />
</ItemGroup>
```

### Requirements
- .NET 10 SDK (the core library also targets .NET Standard 2.1)
- Optional: an OpenCL 1.2 driver (NVIDIA, AMD or Intel GPU; not used on macOS) for GPU particles

---

## Quick Start

### 3D Physics World

```csharp
using Artemis.Simulation;
using Artemis.Core;
using Artemis.Bodies;
using System.Collections.Generic;

// Create a physics world with Earth gravity
var world = new PhysicsWorld();
world.Gravity = new Vector3D(0, -9.81, 0);

// Create a dynamic sphere
var sphere = RigidBody.CreateSphere(
    position: new Vector3D(0, 10, 0),
    radius: 1.0,
    mass: 5.0
);
world.AddBody(sphere);

// Create a static ground plane
var ground = RigidBody.CreateStaticBox(
    position: new Vector3D(0, 0, 0),
    halfExtents: new Vector3D(50, 0.5, 50)
);
world.AddBody(ground);

// Simulation loop
while (running)
{
    world.Step(1.0 / 60.0); // 60 FPS physics
    Console.WriteLine($"Sphere position: {sphere.Position}");
}
```

### 2D Physics World

```csharp
using Artemis.Physics2D;
using Artemis.Physics2D.Particles;

// Create 2D physics world (no gravity for space simulation)
var world = new PhysicsWorld2D(Vector2D.Zero);
world.UseCCD = true; // Enable continuous collision detection

// Create a dynamic circle
var circle = RigidBody2D.CreateCircle(
    position: new Vector2D(0, 0),
    radius: 1.0,
    density: 1.0
);
world.AddBody(circle);

// Apply initial velocity
circle.Velocity = new Vector2D(10, 5);

// Simulation loop
while (running)
{
    world.Step(1.0 / 60.0);
}
```

---

## Core API

### Vector Types

#### Vector3D
High-precision 3D vector for physics calculations.

```csharp
using Artemis.Core;

// Creation
var v1 = new Vector3D(1, 2, 3);
var v2 = Vector3D.Zero;
var v3 = Vector3D.Up; // (0, 1, 0)

// Properties
double length = v1.Magnitude;
double lengthSq = v1.MagnitudeSquared; // Faster, no sqrt
Vector3D normalized = v1.Normalized;

// Operations
Vector3D sum = v1 + v2;
Vector3D scaled = v1 * 2.0;
double dot = Vector3D.Dot(v1, v2);
Vector3D cross = Vector3D.Cross(v1, v2);
double distance = Vector3D.Distance(v1, v2);

// Interpolation
Vector3D lerped = Vector3D.Lerp(v1, v2, 0.5);
```

#### Vector2D
2D vector for Physics2D module.

```csharp
using Artemis.Physics2D;

var v = new Vector2D(3, 4);
double magnitude = v.Magnitude; // 5.0

// Create from angle
var direction = Vector2D.FromAngle(Math.PI / 4); // 45 degrees
var withLength = Vector2D.FromAngle(Math.PI / 4, 10.0); // length 10

// Properties
double angle = v.Angle; // Radians
Vector2D perpendicular = v.Perpendicular;
```

#### Quaternion
Rotation without gimbal lock.

```csharp
using Artemis.Core;

// From axis-angle
var rotation = Quaternion.FromAxisAngle(Vector3D.Up, Math.PI / 2);

// From Euler angles (in radians)
var euler = Quaternion.FromEuler(pitch: 0, yaw: Math.PI/4, roll: 0);

// Interpolation
var slerped = Quaternion.Slerp(q1, q2, t);

// Apply rotation to vector
Vector3D rotated = rotation * vector;

// Combine rotations
Quaternion combined = q1 * q2;
```

### Physics World

The main 3D simulation container.

```csharp
using Artemis.Simulation;

var world = new PhysicsWorld();

// Configuration
world.Gravity = new Vector3D(0, -9.81, 0);
world.FixedTimeStep = 1.0 / 60.0;
world.MaxSubSteps = 8;
world.UseCCD = true;
world.RestitutionThreshold = 0.5;

// Body management
world.AddBody(body);
world.RemoveBody(body);

// Force management
world.AddForce(gravityForce);

// Spatial queries
var bodiesInRegion = world.GetBodiesInRegion(aabb);
var rayHit = world.RaycastClosest(ray);

// Events
world.OnCollision += (info) => {
    Console.WriteLine($"Collision: {info.BodyA.Id} hit {info.BodyB.Id}");
};

// Simulation
world.Step(deltaTime);

// Properties
double totalTime = world.TotalTime;
long steps = world.StepCount;
var collisions = world.LastCollisions;
```

### Rigid Bodies

```csharp
using Artemis.Bodies;

// Factory methods
var sphere = RigidBody.CreateSphere(position, radius, mass);
var box = RigidBody.CreateBox(position, halfExtents, mass);
var staticBox = RigidBody.CreateStaticBox(position, halfExtents);

// Body types
body.BodyType = BodyType.Dynamic;   // Fully simulated
body.BodyType = BodyType.Static;    // Immovable
body.BodyType = BodyType.Kinematic; // User-controlled

// Properties
body.Position = new Vector3D(0, 10, 0);
body.Velocity = new Vector3D(5, 0, 0);
body.Rotation = Quaternion.Identity;
body.AngularVelocity = new Vector3D(0, 1, 0);
body.Mass = 10.0;
body.LinearDamping = 0.1;
body.AngularDamping = 0.1;

// Apply forces
body.ApplyForce(new Vector3D(0, 100, 0));           // At center of mass
body.ApplyForceAtPoint(force, worldPoint);          // At specific point
body.ApplyImpulse(new Vector3D(0, 50, 0));          // Instant velocity change
body.ApplyTorque(new Vector3D(0, 10, 0));           // Rotational force

// Sleep system
body.CanSleep = true;
if (body.IsSleeping) body.WakeUp();

// Custom data
body.UserData = myGameObject;
```

### Collision Shapes

```csharp
using Artemis.Collision;

// Shape types
public enum CollisionShapeType
{
    Sphere,
    Box,
    Capsule,
    Cylinder,
    Mesh
}

// Collision filtering
body.Filter = new CollisionFilter
{
    Layer = CollisionLayers.Player,
    Mask = CollisionLayers.Enemy | CollisionLayers.Ground,
    Group = 0
};

// Predefined layers
CollisionLayers.Default    // Layer 0
CollisionLayers.Static     // Layer 1
CollisionLayers.Dynamic    // Layer 2
CollisionLayers.Player     // Layer 3
CollisionLayers.Enemy      // Layer 4
CollisionLayers.Projectile // Layer 5
CollisionLayers.Trigger    // Layer 6
```

---

## Physics2D API

### PhysicsWorld2D

Multi-threaded 2D physics with spatial hashing.

```csharp
using Artemis.Physics2D;

// Create world
var world = new PhysicsWorld2D(gravity: new Vector2D(0, -9.81));

// Configuration
world.VelocityIterations = 8;
world.PositionIterations = 3;
world.AllowSleep = true;
world.UseCCD = true;

// Body management
world.AddBody(body);
world.RemoveBody(body);

// Joints
world.AddJoint(revoluteJoint);

// Area effectors
world.AddAreaEffector(windZone);

// Events
world.CollisionBegin += (sender, e) => {
    Console.WriteLine($"Collision started: {e.BodyA.Id} vs {e.BodyB.Id}");
};

world.TriggerEnter += (sender, e) => {
    Console.WriteLine($"Entered trigger zone");
};

// Simulation
world.Step(1.0 / 60.0);

// Queries
var hit = world.RaycastClosest(origin, direction, maxDistance);
var bodies = world.GetBodiesInAABB(aabb);
```

### RigidBody2D

```csharp
using Artemis.Physics2D;

// Creation
var circle = RigidBody2D.CreateCircle(position, radius, density);
var box = RigidBody2D.CreateBox(position, width, height, density);

// Body types
body.BodyType = BodyType2D.Dynamic;
body.BodyType = BodyType2D.Static;
body.BodyType = BodyType2D.Kinematic;

// Properties
body.Position = new Vector2D(10, 20);
body.Velocity = new Vector2D(5, 0);
body.Rotation = Math.PI / 4;        // Radians
body.AngularVelocity = 1.0;         // Radians/second
body.Mass = 10.0;
body.Inertia = 100.0;               // Rotational inertia
body.LinearDamping = 0.1;
body.AngularDamping = 0.1;

// Collision
body.IsBullet = true;               // Use CCD for high-speed
body.CategoryBits = 0x0001;         // Collision layer
body.MaskBits = 0xFFFF;             // Collides with all

// Forces
body.ApplyForce(new Vector2D(100, 0));
body.ApplyForceAtPoint(force, point);
body.ApplyImpulse(impulse);
body.ApplyTorque(10.0);

// User data
body.UserData = myGameObject;
```

### Shapes (2D)

```csharp
using Artemis.Physics2D;

// Circle shape
var circle = new CircleShape(radius: 1.0);

// Box shape
var box = new BoxShape(width: 2.0, height: 1.0);

// Polygon shape
var polygon = new PolygonShape(vertices);

// Capsule shape
var capsule = new CapsuleShape(width: 2.0, height: 4.0);

// Edge shape (static geometry)
var edge = new EdgeShape(start, end);

// Chain shape (connected edges)
var chain = new ChainShape(vertices, isLoop: true);
```

### Joints & Constraints

```csharp
using Artemis.Physics2D;

// Distance Joint - fixed distance between bodies
var distanceJoint = new DistanceJoint2D(bodyA, bodyB, distance: 5.0);
distanceJoint.Stiffness = 1000.0;
distanceJoint.Damping = 10.0;
world.AddJoint(distanceJoint);

// Revolute Joint - rotation around a point (hinge)
var revoluteJoint = new RevoluteJoint2D(bodyA, bodyB, anchor);
revoluteJoint.EnableMotor = true;
revoluteJoint.MotorSpeed = 2.0;
revoluteJoint.MaxMotorTorque = 100.0;
revoluteJoint.EnableLimit = true;
revoluteJoint.LowerAngle = -Math.PI / 4;
revoluteJoint.UpperAngle = Math.PI / 4;
world.AddJoint(revoluteJoint);

// Spring Joint - elastic connection
var springJoint = new SpringJoint2D(bodyA, bodyB, restLength: 3.0);
springJoint.SpringConstant = 500.0;
springJoint.Damping = 5.0;
world.AddJoint(springJoint);

// Rope Joint - maximum distance constraint
var ropeJoint = new RopeJoint2D(bodyA, bodyB, maxLength: 10.0);
world.AddJoint(ropeJoint);

// Weld Joint - fixed relative position
var weldJoint = new WeldJoint2D(bodyA, bodyB, anchor);
world.AddJoint(weldJoint);
```

### Area Effectors

```csharp
using Artemis.Physics2D;

// Radial Force (attraction/repulsion)
var gravityWell = new RadialForceEffector2D(
    center: new Vector2D(0, 0),
    radius: 20.0,
    strength: -100.0,            // Negative = attraction
    falloff: RadialFalloff2D.InverseSquare
);
world.AddAreaEffector(gravityWell);

// Directional Force (wind)
var wind = new DirectionalForceEffector2D(
    position: new Vector2D(0, 0),
    radius: 50.0,
    direction: new Vector2D(1, 0),
    strength: 50.0
);
world.AddAreaEffector(wind);

// Vortex (tornado/whirlpool)
var vortex = new VortexEffector2D(
    center: new Vector2D(0, 0),
    radius: 15.0,
    strength: 30.0,
    clockwise: true
);
world.AddAreaEffector(vortex);

// Magnetic Field (for charged particles)
var magneticField = new MagneticFieldEffector2D(
    center: new Vector2D(0, 0),
    radius: 25.0,
    fieldStrength: 10.0
);
magneticField.IsUniform = false; // Radial variation
world.AddAreaEffector(magneticField);

// Buoyancy (water simulation)
var water = new BuoyancyEffector2D(
    position: new Vector2D(0, -10),
    radius: 100.0,
    surfaceY: 0.0,
    fluidDensity: 1000.0
);
water.Drag = 0.5;
world.AddAreaEffector(water);
```

---

## Particle Systems

### Basic Particles

```csharp
using Artemis.Particles;

// Create particle system
var particles = new ParticleSystem(maxParticles: 10000);

// Configuration
particles.Gravity = new Vector3D(0, -9.81, 0);
particles.Damping = 0.01;
particles.DefaultLifetime = 5.0;
particles.DefaultRadius = 0.1;
particles.UseVerletIntegration = true;
particles.EnableParticleCollisions = true;

// Emit particles
particles.Emit(
    position: new Vector3D(0, 10, 0),
    velocity: new Vector3D(0, 5, 0),
    count: 100,
    mass: 1.0,
    radius: 0.1,
    lifetime: 3.0,
    color: 0xFFFF0000  // ARGB red
);

// Events
particles.OnParticleDeath += (particle) => {
    // Spawn effect, play sound, etc.
};

// Update
particles.Update(deltaTime);

// Access particles
foreach (var p in particles.GetAliveParticles())
{
    Console.WriteLine($"Position: {p.Position}, Lifetime: {p.Lifetime}");
}
```

### Sand Simulation

High-performance granular material simulation with multi-threading and SIMD.

```csharp
using Artemis.Particles;

// Create sand simulation
var bounds = new AABB(
    min: new Vector3D(-50, -50, -50),
    max: new Vector3D(50, 50, 50)
);
var sand = new SandSimulation(bounds, cellSize: 1.0);

// Configuration
sand.Gravity = new Vector3D(0, -9.81, 0);
sand.Friction = 0.5;
sand.Restitution = 0.3;
sand.ParticleRadius = 0.2;
sand.MaxThreads = Environment.ProcessorCount;

// Add particles
sand.AddParticles(
    count: 50000,
    position: new Vector3D(0, 20, 0),
    velocity: Vector3D.Zero,
    radius: 0.2
);

// Simulation loop
sand.Update(deltaTime);

// Get particle data for rendering
var particles = sand.GetParticleList();
foreach (var p in particles)
{
    RenderParticle(p.Position, p.Radius, p.Color);
}

// Cleanup settled particles
sand.ClearSettled();
```

### Mesh to Sand (up to 1M+ grains)

`MassiveParticleSystem` can rebuild a mesh out of grains. The grains start *frozen*:
they hold the shape and cost almost nothing until they are released, after which they
behave like sand (Coulomb friction, heaps with a natural slope) and fall asleep again
once they come to rest.

```csharp
using System.Numerics;
using Artemis.Core;
using Artemis.Particles;

var sand = new MassiveParticleSystem(
    capacity: 1_000_000,
    bounds: new AABB(new Vector3D(-40, 0, -40), new Vector3D(40, 80, 40)))
{
    Friction = 0.5f          // slope of the heaps: about atan(friction)
};

// Any closed mesh: an OBJ file, or one built in code.
var statue = TriangleMesh.LoadObj("statue.obj").Transform(scale: 1f, offset: Vector3.Zero);

// One grain per (2 * radius)^3 of volume. solid: false covers only the surface.
int grains = sand.SpawnFromMesh(statue, particleRadius: 0.05f, out int first);

// Let it go: all at once...
sand.ReleaseAll();
// ...or progressively (from the top down, around a point, by any rule)
sand.ReleaseBeyondPlane(Vector3.UnitY, offset: 12.0f);
sand.ReleaseInRadius(new Vector3(0, 5, 0), radius: 2f);
sand.ReleaseWhere((x, y, z) => x > 0);

// ...or let impacts knock grains loose, and blow it away.
sand.FrozenBreakSpeed = 3f;                                   // m/s
sand.ApplyExplosion(new Vector3(0, 5, 0), force: 20f, radius: 4f);

sand.Update(1f / 60f);       // 4 sub-steps by default
Console.WriteLine($"{sand.ActiveCount} moving, {sand.SleepingCount} asleep, {sand.FrozenCount} frozen");
```

Cost depends on how many grains are *moving*, not on how many exist. On a 4-core
machine a frozen one-million-grain statue costs about 20 ms per frame, and about 0.4 s
per frame while all one million grains are in motion at once; a crumbling front or a
settled heap is in between. Fewer sub-steps (`Update(dt, subSteps: 2)`) halve the cost
at the price of softer piles.

### Objects that Shatter

A mesh can also become a *rigid group*: its particles move together as one solid
object, which breaks into smaller rigid fragments when an impact changes its velocity
by more than its break speed - a glass falling on the floor.

```csharp
var world = new MassiveParticleSystem(200_000,
    new AABB(new Vector3D(-2, 0, -2), new Vector3D(2, 5, 2))) { Friction = 0.4f };

// A drinking glass: outer profile as (radius, height) points, 4 mm walls, 1 m up.
var profile = new List<Vector2> { new(0.025f, 0), new(0.03f, 0.02f), new(0.035f, 0.10f) };
var glass = TriangleMesh.CreateLathe(profile, segments: 48, wallThickness: 0.004f)
    .Transform(1f, new Vector3(0, 1.0f, 0));

// The particle radius must not exceed half the wall thickness.
world.SpawnRigidBodyFromMesh(glass, particleRadius: 0.002f, breakSpeed: 2.0f,
    out int glassId, mass: 0.001f);

world.ShatterFragments = 24;        // pieces per break, smaller near the impact
world.MaxShatterDepth = 2;          // fragments may break again, twice
world.GroupShattered += (id, point, pieces) =>
    Console.WriteLine($"Object {id} broke into {pieces} pieces at {point}");

world.SetGroupVelocity(glassId, linear: new Vector3(0.5f, 0, 0), angular: new Vector3(0, 0, 4));
world.Update(1f / 60f);
```

A fall from height *h* lands at `sqrt(2 g h)` (4.4 m/s from one metre), so a break
speed of 2 m/s survives being put down and breaks when dropped from about 20 cm.
Loose grains, frozen statues and rigid objects all live in the same system and collide
with each other.

### Soft Bodies

A soft body is a mesh rebuilt from particles that are held together by overlapping
clusters (clustered shape matching, as in NVIDIA FleX). Each cluster pulls its
particles back towards its rest shape, so the body squashes, wobbles and bends, keeps
its volume and always springs back. Soft bodies collide with each other, with sand and
with shattering objects, and run on the GPU as well.

```csharp
var world = new MassiveParticleSystem(200_000,
    new AABB(new Vector3D(-5, 0, -5), new Vector3D(5, 10, 5))) { Friction = 0.5f };

var cube = TriangleMesh.CreateBox(new Vector3(-0.5f, 1, -0.5f), new Vector3(0.5f, 2, 0.5f));
world.SpawnSoftBodyFromMesh(cube, particleRadius: 0.05f, out int jelly,
    stiffness: 0.3f,      // 0.05 jelly, 0.3 rubber, 0.9+ nearly rigid
    damping: 0.1f,        // 0 bounces like a rubber ball, 0.5 lands without bouncing
    clusterRadius: 2f);   // cluster size in particle diameters: smaller bends more locally

world.SetSoftBodyVelocity(jelly, linear: new Vector3(1, 0, 0), angular: new Vector3(0, 3, 0));
world.Update(1f / 60f);

Vector3 center = world.GetSoftBodyCenter(jelly);
world.SetSoftBodyStiffness(jelly, 0.02f);   // go limp
world.DissolveSoftBody(jelly);              // or fall apart into loose grains
```

Freeze some particles of a soft body (`SetFrozen`) to pin it: they keep their place and
the rest hangs from them. Particles that die leave the body, which keeps the shape of
what is left; after `Compact()`, pieces too small to hold a shape become loose grains.

Measured on a 1 m cube (1,000 particles) dropped from 1 m:

| Stiffness | Damping | Squashed to | Rebound of the centre | At rest after |
|-----------|---------|-------------|-----------------------|---------------|
| 0.3 | 0 | 63% | 0.93 m | 7.4 s |
| 0.3 | 0.1 | 71% | 0.65 m | 2.4 s |
| 0.3 | 0.5 | 84% | 0.49 m (at rest: 0.48 m) | 0.9 s |
| 0.05 | 0.1 | 41% | 0.40 m | 2.2 s |

Damping acts on deformation only: falling, sliding and spinning are not slowed.
Stiffness is defined per 1/240 s, so it does not depend on the number of sub-steps,
but a tall soft body sags more than a short one (a 1 m jelly cube settles at about 75%
of its height, a rubber one at 96%). Grains much smaller than the soft body's
particles can seep into the gaps between them.

### Sand Sculpture from OBJ + Blow-Away Effects

Use OBJ mesh vertices (from your own loader) to seed sand-like particles, then apply wind and
explosion forces to erode or scatter the sculpture.

```csharp
using Artemis.Core;
using Artemis.Particles;
using Artemis.Modifiers;
using Artemis.Forces;
using System.Collections.Generic;

// Load OBJ vertices with your preferred loader (list of Vector3D points)
List<Vector3D> vertices = LoadObjVertices("sculpture.obj");

var sand = new ParticleSystem(maxParticles: vertices.Count)
{
    DefaultRadius = 0.05,
    DefaultMass = 0.02,
    Damping = 0.01
};

// Seed particles at OBJ vertices
foreach (var v in vertices)
{
    sand.Spawn(position: v, velocity: Vector3D.Zero, color: 0xFFD8C090);
}

// Modifier-driven wind + turbulence
var modifiers = new ModifierSystem();
modifiers.Add(new WindModifier(new Vector3D(1, 0, 0), strength: 12.0)
{
    Turbulence = 0.5,
    GustStrength = 2.0
});
modifiers.Add(new TurbulenceModifier { Strength = 6.0 });

// Force-driven blast (applied through particle system forces)
var blast = new ExplosionForce(
    center: new Vector3D(0, 2, 0),
    force: 2000.0,
    radius: 10.0,
    id: "blast")
{
    Duration = 0.25
};
sand.AddForce(blast);

// Update loop
modifiers.Update(deltaTime);
modifiers.ApplyTo(sand, deltaTime);
blast.Update(deltaTime);
sand.Update(deltaTime);
```

### Fluid Simulation (SPH)

Smoothed Particle Hydrodynamics for realistic fluid behavior.

```csharp
using Artemis.Particles;

// Create fluid simulation
var bounds = new AABB(min, max);
var fluid = new FluidSimulation(bounds, cellSize: 1.0);

// SPH Parameters
fluid.Gravity = new Vector3D(0, -9.81, 0);
fluid.RestDensity = 1000.0;     // Water density (kg/m³)
fluid.GasConstant = 2000.0;     // Pressure stiffness
fluid.Viscosity = 0.001;        // Dynamic viscosity
fluid.SurfaceTension = 0.0728;  // Water surface tension
fluid.SmoothingRadius = 1.5;    // Interaction distance

// A thin jet or a spray is made of particles with almost no neighbours, so the state
// equation gives them a large negative pressure and they tear each other apart (the
// tensile instability). Clamp it at zero and a sparse fluid simply falls, pushing only
// where it piles up. One (the default) is the textbook equation, right for a full tank.
fluid.NegativePressureScale = 0.0;

// Add or remove single particles (index-based, swap-removed)
int i = fluid.AddParticle(position, velocity);
var where = fluid.PositionOf(i);
var speed = fluid.VelocityOf(i);
fluid.RemoveParticle(i);

// Add fluid particles
fluid.AddParticles(
    count: 10000,
    position: new Vector3D(0, 10, 0),
    velocity: Vector3D.Zero
);

// Add colliders (rigid bodies)
fluid.AddCollider(rigidBody);

// Simulation
fluid.Update(deltaTime);

// Access particle data
foreach (var p in fluid.GetParticleList())
{
    Console.WriteLine($"Pos: {p.Position}, Density: {p.Density}, Pressure: {p.Pressure}");
}
```

### Fire & Smoke Simulation

```csharp
using Artemis.Particles;
using Artemis.Core;

// Create a fire simulation with linked smoke
var fire = new FireSimulation(position: new Vector3D(0, 0, 0))
{
    EmissionRate = 200,
    Intensity = 1.0,
    Wind = new Vector3D(1, 0, 0) * 2.0
};

// Attach a smoke simulation (optional)
fire.WithSmoke(new SmokeSimulation());

// Update
fire.Update(deltaTime);
```

### Combustion System

```csharp
using Artemis.Particles;

var combustion = new CombustionSystem();
combustion.RegisterCombustible(body, ignitionTemperature: 500);

combustion.Update(deltaTime);
```

### Particle Collider (LHC-Style)

Scientific particle physics simulation.

```csharp
using Artemis.Physics2D.Particles;

// Particle types
public enum ParticleType
{
    Proton,      // Heavy, +1 charge
    Electron,    // Light, -1 charge
    Positron,    // Antimatter electron
    Neutron,     // Neutral
    Photon,      // Massless
    Higgs,       // Higgs boson
    Quark,       // Fundamental
    Muon,        // Heavy electron
    Neutrino,    // Nearly massless
    Pion         // Composite
}

// Create accelerator
var accelerator = new Accelerator2D(
    center: Vector2D.Zero,
    radius: 27.0,         // Like LHC's 27km
    beamEnergy: 6500.0    // GeV
);

// Inject particle beams
accelerator.InjectBeam1(ParticleType.Proton, count: 100);
accelerator.InjectBeam2(ParticleType.Proton, count: 100);

// Create experiment
var experiment = new CollisionExperiment2D("ARTEMIS", accelerator);

// Setup detectors (ATLAS, CMS style)
foreach (var detector in experiment.Detectors)
{
    Console.WriteLine($"Detector: {detector.Name}, Type: {detector.Type}");
}

// Register with physics world
world.AddAreaEffector(accelerator.GetMagneticField());

// Simulation loop
accelerator.UpdateParticlesParallel(deltaTime);
accelerator.ApplyBeamFocusingParallel(deltaTime);
accelerator.ApplyRFAccelerationParallel(deltaTime, phase);

// Handle collisions
world.CollisionBegin += (sender, e) => {
    if (e.BodyA.UserData is Particle2D p1 && e.BodyB.UserData is Particle2D p2)
    {
        experiment.RecordCollision(p1, p2, collisionPoint);
    }
};

// Get statistics
var (beam1Count, beam2Count, avgEnergy, luminosity) = accelerator.GetStatistics();
Console.WriteLine($"Luminosity: {luminosity:E2} cm⁻²s⁻¹");

// Export data
var exporter = new SimulationDataExporter2D();
exporter.RecordFrame(accelerator.GetAllParticles(), deltaTime);
string csv = exporter.ExportToCSV();
```

---

## Matter: bonded particles

`Artemis.Matter` is a bonded-particle solver for solids, grains, liquids, detonation gas and explosive materials, in 2D (z locked, a slab one spacing deep) and 3D, in SI units.

```csharp
using var world = new MatterWorld(new MatterWorldSettings { Dimensions = 2, Spacing = 0.05f, SoundSpeedLimit = 200 });
int wall = world.AddBody(new BoxShape(2f, 1.5f), MatterMaterials.ById("brick"), new Vector3(0, 0.75f, 0), Quaternion.Identity, Vector3.Zero);
world.AddBody(new SphereShape(0.15f), MatterMaterials.ById("iron"), new Vector3(-3, 1, 0), Quaternion.Identity, new Vector3(30, 0, 0));
world.Advance(1f / 60, 2000);          // returns the time really simulated
ReadOnlySpan<float> x = world.X;       // also Y, Z, VX.., Temperature, Damage, Material, Body, State
```

* **Model.** Hexagonal (2D) or FCC (3D) lattice of central-force bonds: elastic, then plastic flow with hardening, strain-rate strengthening and thermal softening, or brittle fracture with gradual softening where the spacing is coarser than the crack zone (`FractureEnergy`). Unbonded particles collide with friction, cohesion and viscosity. Mixed bonds take the weaker side.
* **Time step.** `0.3 h / SoundSpeedLimit`, shorter when something moves fast. Stiffness is capped to that wave speed and fracture strains are rescaled accordingly.
* **Materials.** Over 100 editable presets (`MatterMaterials`); call `RefreshMaterials()` after editing one in use.
* **Cracks.** `NotchSensitivity` (glass) weakens a particle's remaining bonds after its first break, so cracks run and branch; an unbroken piece is no weaker.
* **Speed.** On x86 with AVX and on Arm64 (NEON, so also Apple silicon), elastic bonds are evaluated four at a time (`UseSimd`); each bond is rounded exactly as in the scalar path. Intact interior particles keep no contact list. One helper thread joins for every 1000 awake particles beyond the first 1000, up to the thread limit. With `Threads = 0` the limit is one thread per core, except on macOS where it is one per performance core: every substep waits for its slowest chunk.
* **Editing.** `TransformBody` rotates and moves a live body with its damage, plastic flow and joints.
* **Phases.** Melting, re-solidification, burning with mass accounting.
* **Joints.** Pins, hinges, springs, torsion springs, motors, ropes; breakable. `SetCollision` turns contacts between two bodies off.
* **Bookkeeping.** `Ledger` records all mass and impulse entering or leaving; `Save`/`Restore` continue bit for bit; results do not depend on the thread count (x86 and Arm64 differ by rounding).
* **Sleeping.** Resting particles and bodies cost almost nothing. Positions are integrated in double precision (the public spans are float), so scenes far from the origin also come to rest.

### Limits

* 2D is a thin slab, not an axisymmetric section.
* Fracture depends on the particle spacing, as in any local-strain lattice model; material numbers are real, but results are not engineering predictions.
* Liquids are soft contact spheres: they flow and float solids. A denser liquid resting on a lighter one overturns because touching particles trade places, a stand-in for eddies too small to resolve, not a fluid-dynamic instability.
* **Structures are far softer than real ones**, because stiffness is capped by `SoundSpeedLimit`: sag under gravity grows with the square of the ratio. At 300 m/s a three-storey house of thin brick posts and pine floors with a concrete roof collapses under its own weight; it stands at about 900. Cost per simulated second grows in proportion; `MatterWorldSettings.SuggestSoundSpeedLimit(height, thinnestMember, span)` gives a starting value.
* Struck glass gives shards and much dust round the hit; a free-standing pane can keep large pieces away from it, and a short drop of a thin pane may leave it whole.
* The gas of a charge of few particles is split in the open into finer jets until they cover every direction; tests check that it reaches what stands around it and that mass, momentum and energy balance. Nothing compares ballistic perforation or blast loads with **measured values**: close to a charge the impulse is lower than in reality.
* There is no rigid-body fast path: intact bodies cost as much as broken ones while awake.

### Benchmarks

```bash
MATTER_BENCH=1 dotnet test tests/Artemis.Tests -c Release --filter FullyQualifiedName~MatterBenchmarks --logger "console;verbosity=detailed"
```

### Nuclear reactors

`Artemis.Nuclear.ReactorPlant` is a small, deterministic teaching model of a thermal reactor: point
kinetics with one delayed-neutron group, moving control rods, pump and coolant flow, void and
fuel-temperature reactivity, xenon poisoning, decay heat, cladding oxidation, hydrogen, fuel
melting and pressure-boundary failure. It has no dependency on `MatterWorld`, so it can be stepped
in a simulation tick or tested on its own.

```csharp
using Artemis.Nuclear;

var reactor = ReactorPlant.Graphite();     // or ReactorPlant.HeavyWater()
reactor.SetPump(0);                        // stop the coolant pump
reactor.Step(12);

Console.WriteLine(reactor.Status.En);      // "exploded · meltdown"
Console.WriteLine(reactor.PeakPowerFraction);
Console.WriteLine(reactor.ReleaseFraction); // part of the fission-product inventory released
```

Both designs have a positive void coefficient, the graphite one more than twice as large, with a
short positive scram transient at low power and rods that take seconds to go in. What saves the
heavy-water design from a lost pump is `Protection`, on by default: it trips fast shutdown absorbers
on high power, pressure or fuel temperature, or low flow. Switch it off to see that design melt, or
switch it on in the graphite one to save it. `Destroy()` ends the reactor when something outside has
broken the core. Both models expose
their live state, and `Clone()` gives an independent copy for save/restore or parallel trials.

This is not an engineering plant simulator: coefficients and time constants (especially xenon and
decay heat) are simplified for interactive use. A test covers steady full power, feedback, SCRAM,
xenon build-up, the graphite loss-of-pump accident and the heavy-water alternative in
`tests/Artemis.Tests/ReactorTests.cs`.

## Modifiers

Modifiers are higher-level systems that combine forces, particles, and bodies, allowing you to layer environmental effects on top of simulation.

```csharp
using Artemis.Modifiers;
using Artemis.Core;

// Create a modifier system
var modifiers = new ModifierSystem();

// Add wind with gusts and turbulence
var wind = new WindModifier(new Vector3D(1, 0, 0), strength: 12.0)
{
    GustStrength = 2.2,
    Turbulence = 0.4
};
modifiers.Add(wind);

// Add a bounded low-gravity zone
var lowG = GravityModifier.LowGravity(new AABB(
    min: new Vector3D(-10, 0, -10),
    max: new Vector3D(10, 10, 10)
));
modifiers.Add(lowG);

// Add a vortex region
modifiers.Add(VortexModifier.Tornado(position: new Vector3D(0, 0, 0)));

// Update + apply each frame
modifiers.Update(deltaTime);
modifiers.ApplyTo(world.Bodies, deltaTime);
modifiers.ApplyTo(particles, deltaTime);
```

### Available Modifiers

- `WindModifier` - gusting wind with turbulence and erosion support
- `GravityModifier` - regional gravity zones with falloff
- `AttractorModifier` - point attraction/repulsion
- `TurbulenceModifier` - noise-driven motion
- `VortexModifier` - swirling vortex/tornado behavior
- `DragModifier` - region-based slowdown (water, mud)
- `ModifierSystem` - apply modifiers to bodies and particles

---

## Force Systems

### Gravity Force

```csharp
using Artemis.Forces;

// Uniform gravity
var gravity = new GravityForce("earth-gravity");
gravity.Gravity = new Vector3D(0, -9.81, 0);
world.AddForce(gravity);

// Presets
var moonGravity = GravityForce.Moon("moon");      // 1.62 m/s²
var marsGravity = GravityForce.Mars("mars");      // 3.72 m/s²
var zeroG = GravityForce.ZeroG("zero");           // 0

// Point gravity (planets, stars)
var planet = new PointGravityForce("planet");
planet.Position = new Vector3D(0, 0, 0);
planet.Mass = 5.972e24;  // Earth mass
planet.GravitationalConstant = 6.67430e-11;
planet.MinDistance = 100.0;  // Prevent singularity
world.AddForce(planet);
```

### Wind Force

```csharp
var wind = new WindForce("wind");
wind.Direction = new Vector3D(1, 0, 0).Normalized;
wind.Strength = 50.0;
wind.Turbulence = 0.3;        // 0-1, adds randomness
wind.GustFrequency = 0.5;     // Gusts per second
wind.GustStrength = 20.0;
wind.DragCoefficient = 0.5;
world.AddForce(wind);

// Update gusts in game loop
wind.UpdateGusts(deltaTime);

// Presets
var breeze = WindForce.Breeze("breeze");
var storm = WindForce.Storm("storm");
```

### Buoyancy Force

```csharp
var water = new BuoyancyForce("water");
water.SurfaceHeight = 0.0;
water.FluidDensity = 1000.0;  // Water
water.FluidDrag = 2.0;
water.CurrentVelocity = new Vector3D(0.5, 0, 0);
world.AddForce(water);

// Presets
var freshWater = BuoyancyForce.FreshWater("lake");
var saltWater = BuoyancyForce.SaltWater("ocean");
var oil = BuoyancyForce.Oil("oil-tank");
```

### Explosion Force

```csharp
var explosion = new ExplosionForce(
    center: new Vector3D(0, 0, 0),
    force: 5000.0,
    radius: 20.0,
    id: "boom");
explosion.UpwardBias = 0.5;     // Ground reflection
explosion.Duration = 0.5;
explosion.FalloffPower = 2.0;   // Inverse square
explosion.ShockwaveSpeed = 50.0;
world.AddForce(explosion);

// Trigger explosion
explosion.Explode(new Vector3D(10, 0, 10));

// Update in game loop
explosion.Update(deltaTime);

// Presets
var grenade = ExplosionForce.Grenade("frag");
var nuclear = ExplosionForce.Nuclear("nuke");
var implosion = ExplosionForce.Implosion("singularity");
```

### Vortex Force

```csharp
var tornado = new VortexForce("tornado");
tornado.Center = new Vector3D(0, 0, 0);
tornado.Axis = Vector3D.Up;
tornado.TangentialStrength = 100.0;  // Rotation
tornado.RadialStrength = -30.0;      // Inward pull
tornado.AxialStrength = 20.0;        // Upward lift
tornado.InnerRadius = 2.0;
tornado.OuterRadius = 20.0;
tornado.Height = 50.0;
world.AddForce(tornado);

// Presets
var whirlpool = VortexForce.Whirlpool("whirlpool");
var dustDevil = VortexForce.DustDevil("dust");
var drain = VortexForce.Drain("drain");
```

### Magnetic Force

```csharp
var magnet = new MagneticForce("electromagnet");
magnet.Position = new Vector3D(0, 5, 0);
magnet.DipoleMoment = 1000.0;
magnet.PoleDirection = Vector3D.Down;
magnet.IsElectromagnet = true;
magnet.Current = 10.0;  // Amperes
world.AddForce(magnet);

// Toggle attraction/repulsion
magnet.IsAttracting = !magnet.IsAttracting;

// Presets
var industrial = MagneticForce.Industrial("crane");
```

### Drag & Linear Drag Force

```csharp
var drag = new DragForce(dragCoefficient: 0.47, crossSectionArea: 0.8);
drag.FluidDensity = 1.225; // air
world.AddForce(drag);

var linearDrag = DragForce.Linear(coefficient: 0.05);
world.AddForce(linearDrag);
```

### Friction Force

```csharp
var friction = new FrictionForce(
    staticCoefficient: 0.8,
    kineticCoefficient: 0.6,
    id: "surface-friction")
{
    SurfaceNormal = Vector3D.Up
};
world.AddForce(friction);
```

### Spring & Bungee Forces

```csharp
var spring = new SpringForce(
    anchor: new Vector3D(0, 10, 0),
    stiffness: 50.0,
    restLength: 5.0,
    damping: 2.0,
    id: "spring");
world.AddForce(spring);

var bungee = new BungeeForce(
    anchor: new Vector3D(0, 10, 0),
    stiffness: 30.0,
    restLength: 8.0,
    id: "bungee");
world.AddForce(bungee);
```

### Force Composition & Interaction Rules

```csharp
var composite = new CompositeForce()
    .Add(new WindForce("wind"))
    .Add(new DragForce())
    .SetDampen<WindForce, DragForce>(factor: 0.7);

world.AddForce(composite);
```

### G-Force Monitoring

```csharp
using Artemis.Forces;

var gForces = new GForceSystem();
gForces.RegisterBody(body);
gForces.OnHighGForce += (b, g, dir) =>
{
    Console.WriteLine($"High G: {g:F1}g");
};

gForces.Update(deltaTime);
```

### Planetary Gravity Systems

```csharp
using Artemis.Forces;
using System.Numerics;

var solarSystem = new PlanetGravitySystem();
solarSystem.AddBody(GravitationalBody.Sun());
solarSystem.AddBody(GravitationalBody.Earth());

// Query field strength
Vector3 gravity = solarSystem.GetGravityAt(new Vector3(0, 7e6f, 0));
```

---

## Destruction & Erosion

Fracturing, shattering, debris generation, and erosion for destructible objects.

```csharp
using Artemis.Core;
using Artemis.Destruction;
using Artemis.Modifiers;

var fracture = new FractureSystem();
fracture.MakeFracturable(body, FractureSystem.Glass());

world.OnCollision += (info) =>
{
    // Example: fracture on strong impacts
    fracture.CheckAndFracture(info, impulse: 250.0);
};
```

The Voronoi, Shatter and Splinter patterns cut the body into its true Voronoi cells: `FractureResult.Shapes[i]` is the exact shape of `Fragments[i]`, relative to the centre of its box.

### Exact Voronoi Cells

`ConvexPolyhedron` is a convex solid that planes can cut; `VoronoiFracturer` breaks one into cells that fill it with no gaps or overlaps and know their neighbours. No physics world is needed, so it also works for pre-fractured models.

```csharp
var wall = ConvexPolyhedron.Box(new Vector3D(-2, 0, -0.1), new Vector3D(2, 3, 0.1));
var random = new Random(7);

// Small pieces where the shot lands, large ones elsewhere.
var seeds = VoronoiFracturer.ImpactSeeds(wall, new Vector3D(0.5, 1.5, 0.1), 40, random.NextDouble, focus: 0.7);

foreach (var cell in VoronoiFracturer.Fracture(wall, seeds))
{
    double mass = 2300 * cell.Shape.Volume;
    foreach (var face in cell.Shape.Faces)
    {
        int neighbour = VoronoiFracturer.NeighbourOf(face); // -1: part of the original surface
        // face.Indices, face.Normal and cell.Shape.Vertices are ready for a mesh.
    }
}
```

`VoronoiField` is the endless version: seeds on a jittered grid, and `CellOf(point)` names the cell of any point. The particle solver lays three of them over each other for `MatterMaterial.BlockSize`, so that stone and concrete break into large blocks, lumps and chips at once, and stretches them along the grain so that wood splits into splinters.

The grain follows the longest side of the shape. A shape made of several boards implements `ITimberShape`: `TimberAt(point)` returns the number of the board there, the direction of its grain and whether it is a framed beam. Bonds between two boards are only as strong as nails, those between two framed beams hold like the wood itself, and a crack goes round the toughest splinters rather than through them.

Pass `stretch` to `Fracture` and `SpreadSeeds` for splinters: `new Vector3D(0.15, 1, 1)` makes the pieces long on X. Only `+ - * /` and square roots are used, so equal seeds give equal bits on every machine.

### Erodible Bodies

```csharp
var erodible = ErodibleBody.CreateBox(
    center: new Vector3D(0, 5, 0),
    halfExtents: new Vector3D(2, 2, 2),
    particleSize: 0.1
);

// Erode using wind modifier
var erosionWind = new WindModifier(new Vector3D(1, 0, 0), strength: 8.0);
erosionWind.ErodibleBodies.Add(erodible);
```

---

## Ballistics & Trajectories

Ballistic prediction and bullet simulation utilities.

```csharp
using Artemis.Simulation;
using System.Numerics;

var ballistics = new BallisticsSystem
{
    UseAdvancedDragModel = true,
    TimeStep = 0.001f
};

var projectile = Projectile.Bullet556();
var env = BallisticEnvironment.Standard();

TrajectoryResult result = ballistics.CalculateTrajectory(
    projectile,
    origin: new Vector3(0, 1.5f, 0),
    direction: Vector3.UnitZ,
    environment: env
);

Console.WriteLine($"Range: {result.TotalDistance}m");
```

---

## Orbital Mechanics & Propulsion

### Orbital Mechanics

```csharp
using Artemis.Forces;
using Artemis.Core;

var orbits = new OrbitalMechanics { UseNBody = true };
orbits.AddBody(new CelestialBody
{
    Name = "Sun",
    Mass = 1.989e30,
    Radius = 6.96e8,
    IsFixed = true
});
orbits.AddBody(new CelestialBody
{
    Name = "Earth",
    Mass = 5.972e24,
    Radius = 6.371e6,
    Position = new Vector3D(1.496e11, 0, 0),
    Velocity = new Vector3D(0, 29_780, 0)
});

orbits.Update(deltaTime);
```

### Propulsion System

```csharp
using Artemis.Forces;

var stage = new PropulsionStage
{
    Engines = { Engine.Merlin1D(), Engine.Merlin1D() },
    Propellants = { Propellant.LiquidOxygen(20000), Propellant.RP1(12000) },
    DryMass = 25600
};
stage.ActivateEngines();

var spacecraft = new Spacecraft
{
    Name = "Falcon"
};
spacecraft.Stages.Add(stage);

var propulsion = new PropulsionSystem();
propulsion.AddSpacecraft(spacecraft);
propulsion.Update(deltaTime);
```

---

## Collision Detection

### Collision Info

```csharp
using Artemis.Collision;

world.OnCollision += (info) => {
    // Bodies involved
    IPhysicsBody bodyA = info.BodyA;
    IPhysicsBody bodyB = info.BodyB;

    // Collision details
    Vector3D normal = info.Normal;           // A to B
    double penetration = info.Penetration;
    Vector3D contactPoint = info.ContactPoint;

    // Example: Apply damage based on impact
    double impactSpeed = (bodyA.Velocity - bodyB.Velocity).Magnitude;
    if (impactSpeed > 10.0)
    {
        ApplyDamage(bodyA, impactSpeed);
    }
};
```

### Contact Manifolds and the Contact Solver

Shapes that touch over an area report several contact points. A box lying on a
face produces up to four points in 3D and two in 2D; this is what lets boxes rest
flat and stack instead of balancing on a single point.

```csharp
world.OnCollision += (info) => {
    for (int i = 0; i < info.ContactCount; i++)
    {
        ManifoldPoint point = info.GetContact(i);
        Vector3D position = point.Position;
        double depth = point.Penetration;
    }
};
```

Both worlds resolve all contacts of a step together with a sequential-impulse
solver (`ContactSolver` in 3D, `ContactSolver2D` in 2D): impulses are accumulated
and clamped per contact, friction follows Coulomb's law, the previous step's
impulses are reused as a starting point (warm starting), and leftover overlap is
removed positionally so it does not add energy.

```csharp
world.SolverIterations = 12;      // velocity iterations: higher = stiffer stacks
world.PositionIterations = 4;     // penetration recovery iterations
world.RestitutionThreshold = 1.0; // approach speed (m/s) below which nothing bounces
world.UseCCD = true;              // stop fast spheres/boxes at their time of impact
```

Collision results are processed in a fixed order, so a simulation gives the same
result on every run regardless of thread scheduling.

### Raycasting

```csharp
using Artemis.Core;

// Single raycast
var ray = new Ray(origin, direction, maxDistance: 100.0);
var hit = world.RaycastClosest(ray);

if (hit.HasHit)
{
    Vector3D point = hit.Point;
    Vector3D normal = hit.Normal;
    double distance = hit.Distance;
    IPhysicsBody body = hit.Body;

    // Apply impulse at hit point
    body.ApplyImpulseAtPoint(normal * 50.0, point);
}

// Multiple hits
var allHits = world.RaycastAll(ray);
foreach (var h in allHits)
{
    Console.WriteLine($"Hit {h.Body.Id} at distance {h.Distance}");
}

// With layer filtering
var filteredHit = world.RaycastClosest(ray, layerMask: CollisionLayers.Enemy);
```

### Trigger Zones

```csharp
using Artemis.Bodies;

// Create trigger
var trigger = TriggerBody.CreateBox(
    position: new Vector3D(0, 0, 0),
    halfExtents: new Vector3D(5, 5, 5)
);
world.AddBody(trigger);

// Events
trigger.OnTriggerEnter += (body) => {
    Console.WriteLine($"{body.Id} entered zone");
    // Activate trap, start cutscene, etc.
};

trigger.OnTriggerStay += (body) => {
    // Apply damage over time
    ApplyDamageOverTime(body, deltaTime);
};

trigger.OnTriggerExit += (body) => {
    Console.WriteLine($"{body.Id} left zone");
};

// Sensor zones (apply forces)
var slowZone = SensorBody.SlowZone(position, size, slowFactor: 0.5);
var windZone = SensorBody.WindZone(position, size, windForce);
var antiGravity = SensorBody.AntiGravityZone(position, size, strength: 20.0);
```

---

## Simulation Tooling

### Simulation Recorder

```csharp
using Artemis.Simulation;

var recorder = new SimulationRecorder();
recorder.StartRecording();

// in your loop:
recorder.RecordFrame(world, deltaTime);

var stats = recorder.GetAllStatistics();
Console.WriteLine($"Tracked bodies: {stats.Count}");
```

### Precomputed Simulation & Monte Carlo

```csharp
var precompute = new PrecomputedSimulation(world)
{
    SubSteps = 4
};

SimulationResult result = precompute.Run(duration: 5.0);
Console.WriteLine($"Frames: {result.TotalFrames}, FPS: {result.FramesPerSecond:F1}");
```

### State Transfer (Save/Restore)

```csharp
using Artemis.Bodies;
using System.Collections.Generic;

var stateTransfer = new StateTransferSystem();
var rigidBodies = new List<RigidBody> { bodyA, bodyB };
var snapshot = stateTransfer.CaptureState(rigidBodies, time: 0.0f, name: "Start");

// Restore later
stateTransfer.ApplyState(snapshot, rigidBodies);
```

### Initial/Final States + Reverse Playback

Capture an initial and final state, flip the final state back to a new initial, and replay:

```csharp
using Artemis.Bodies;
using Artemis.Simulation;
using System.Collections.Generic;

var stateTransfer = new StateTransferSystem();
var rigidBodies = new List<RigidBody> { bodyA, bodyB };

// Capture initial
PhysicsState initial = stateTransfer.CaptureState(rigidBodies, time: 0.0f, name: "Initial");

// ...run simulation...

// Capture final
PhysicsState final = stateTransfer.CaptureState(rigidBodies, time: 10.0f, name: "Final");

// Create a reversed state (final becomes new initial with reversed velocities)
PhysicsState reversed = stateTransfer.FinalToInitial(final, reverseVelocities: true);

// Apply reversed state to restart from the end
stateTransfer.ApplyState(reversed, rigidBodies);
```

---

## Rendering & Ray Tracing

Path-traced rendering of Artemis scenes with BVH acceleration (multi-threaded CPU).

```csharp
using Artemis.Rendering;
using Artemis.Compute;
using System.Numerics;

using var rayTracer = new RayTracingSystem();
rayTracer.Initialize(GpuBackend.Auto);

int matte = rayTracer.AddMaterial(RayTracingMaterial.Diffuse(new Vector3(0.8f, 0.2f, 0.2f)));
rayTracer.AddObject(new TraceableSphere { Center = new Vector3(0, 1, 0), Radius = 1, MaterialIndex = matte });

Vector3[] pixels = rayTracer.TraceImage(
    width: 640,
    height: 360,
    cameraPos: new Vector3(0, 2, -5),
    cameraTarget: Vector3.Zero,
    cameraUp: Vector3.UnitY
);
byte[] image = rayTracer.ToByteArray(pixels);
```

---

## GPU Acceleration

GPU acceleration is available for `MassiveParticleSystem` - loose sand, frozen statues
and soft bodies - through OpenCL 1.2, which covers NVIDIA, AMD and Intel GPUs on
Windows and Linux. It is **not used on Macs**: on an M1 Apple's driver filled buffers with
garbage and a run froze the whole computer, so there the CPU solver (NEON) does the work. The kernels are a port of
the CPU solver, so a scene behaves the same on either path. CUDA, Metal, Vulkan and
DirectCompute are not implemented; NVIDIA GPUs are used through OpenCL.

```csharp
using Artemis.Compute;
using Artemis.Particles;

// What is installed?
foreach (var device in OpenCL.Devices)
    Console.WriteLine(device);   // name, GPU/CPU, vendor, compute units, memory, driver

var particles = new MassiveParticleSystem(capacity: 2_000_000);
particles.UseGPU = true;         // stays false when there is no OpenCL GPU

Console.WriteLine(particles.UseGPU
    ? $"Running on {particles.GpuBackendInfo}"
    : $"Running on the CPU: {particles.GpuError}");
```

How it works:

- The particle state stays on the GPU between updates. It is copied back only when
  you read it (positions for rendering, `GetParticle`, queries) and copied up only after
  you change it (spawning, releasing, explosions).
- **Rigid groups** (objects that shatter) are solved on the CPU: while one exists,
  `Update` runs on the CPU (`LastUpdateUsedGpu` tells which path ran).
- **OpenCL CPU devices** (POCL, the Intel CPU runtime) are ignored unless
  `AllowOpenCLCpuDevice` is set; on a CPU the built-in multi-threaded solver is the
  better choice. They are useful for testing the GPU path on machines without a GPU.
- The other systems (`PhysicsWorld2D`, `SandSimulation`, `FluidSimulation`, the ray
  tracer, `GpuCompute`, `GpuPhysics2D`) run on the CPU. Their `UseGPU` switches are kept
  for compatibility and stay false.

---

## Materials

### Physics Material

```csharp
using Artemis.Materials;

var steel = new PhysicsMaterial("Steel")
{
    Density = 7850.0,                // kg/m³
    Restitution = 0.6,               // Bounciness
    StaticFriction = 0.74,
    DynamicFriction = 0.57,
    YoungsModulus = 200e9,           // 200 GPa
    PoissonRatio = 0.3,
    YieldStrength = 250e6,           // 250 MPa
    UltimateTensileStrength = 400e6
};

body.Material = steel;

// Material presets
body.Material = MaterialPresets.Steel();
body.Material = MaterialPresets.Rubber();
body.Material = MaterialPresets.Wood();
body.Material = MaterialPresets.Ice();
body.Material = MaterialPresets.Glass();
body.Material = MaterialPresets.Concrete();

// Combine materials (for collision response)
var combined = PhysicsMaterial.Combine(materialA, materialB);

// Check fracture
double stress = 500e6; // Pascals
if (steel.WouldFracture(stress))
{
    // Trigger destruction
}
```

---

## Performance Optimization

### Spatial Hashing

```csharp
using Artemis.Simulation;

// Configure spatial hash
var spatialHash = new SpatialHash(cellSize: 2.0);

// Insert bodies
foreach (var body in bodies)
{
    spatialHash.Insert(body);
}

// Query region
var nearby = spatialHash.Query(queryAABB, results);

// Statistics
Console.WriteLine($"Occupied cells: {spatialHash.OccupiedCellCount}");
Console.WriteLine($"Queries: {spatialHash.QueryCount}");
```

### Island Solver

```csharp
using Artemis.Simulation;

// Partition bodies into independent islands for parallel solving
var islandSolver = new IslandSolver(maxBodies: 1000);
islandSolver.BuildIslands(bodies, collisions);

// Solve islands in parallel
Parallel.ForEach(islandSolver.GetIslandsForParallel(), island => {
    SolveIsland(island);
});
```

### Sleeping Bodies

Bodies that touch each other (or are connected by joints, in 2D) form an *island*.
An island is put to sleep once every body in it has been at rest for a while, and
is woken as a whole when something moving touches it or a body is removed from the
world. Sleeping bodies cost nothing to simulate.

```csharp
// Per body
body.CanSleep = true;
if (body.IsSleeping)
{
    body.WakeUp();
}

// 3D worlds (PhysicsWorld)
world.AllowSleeping = true;
world.SleepVelocityThreshold = 0.1;          // m/s
world.SleepAngularVelocityThreshold = 0.25;  // rad/s
world.SleepTimeThreshold = 0.5;              // seconds

// 2D worlds (PhysicsWorld2D)
world2D.AllowSleep = true;
world2D.SleepVelocityThreshold = 0.05;
world2D.SleepAngularVelocityThreshold = 0.1;
```

### Parallel Physics

```csharp
using Artemis.Simulation;

var processor = new ParallelPhysicsProcessor(
    threadCount: 0  // 0 = auto-detect
);

processor.UseSIMD = true;
processor.MinBatchSize = 64;

// Parallel integration
processor.IntegrateBodies(bodies, forces, deltaTime);

// Parallel collision detection
var pairs = processor.DetectCollisionsParallel(bodies);
```

---

## Advanced 2D Systems

```csharp
using Artemis.Physics2D;

// Additional joints
var prismatic = new PrismaticJoint2D(bodyA, bodyB, anchor, axis);
var mouse = new MouseJoint2D(bodyA, target: new Vector2D(5, 5));

// One-way platforms
var oneWay = new OneWayPlatformBehavior2D(new Vector2D(0, 1))
{
    Threshold = 0.2
};

// Spatial partitioning
var grid = new SpatialHashGrid2D(cellSize: 2.0);
var quadTree = new QuadTree2D(new AABB2D(min, max));

// Bulk operations on arrays of bodies (parallel, on the CPU)
using var gpu2d = new GpuPhysics2D();
if (gpu2d.Initialize())
{
    gpu2d.PrepareBuffers(world.Bodies);
    gpu2d.IntegrateVelocitiesGpu(world.Bodies.Count, world.Gravity, 1.0 / 60.0);
    gpu2d.WriteBackBuffers(world.Bodies);
}
```

---

## Advanced Topics

### Cloth Simulation

```csharp
using Artemis.Simulation;

// Create cloth
var cloth = new ClothSimulation(
    width: 20,
    height: 20,
    spacing: 0.5
);

// Material
cloth.Material = ClothMaterial.Cotton();
// Or: Silk(), Denim(), Leather(), Rubber(), Flag()

cloth.Gravity = new Vector3D(0, -9.81, 0);
cloth.AllowTearing = true;

// Pin corners
cloth.PinParticle(0, topLeftPosition);
cloth.PinParticle(19, topRightPosition);

// Simulation
cloth.Step(deltaTime);

// Apply external forces
cloth.ApplyForce(windForce);

// Access particles for rendering
var particles = cloth.GetParticles();
```

### Energy Tracking

```csharp
using Artemis.Physics2D.Particles;

var tracker = new EnergyTracker2D();
tracker.GravityMagnitude = 9.81;

// Track energy each frame
tracker.UpdateEnergy(world.Bodies);

// Get values
double kinetic = tracker.KineticEnergy;
double potential = tracker.PotentialEnergy;
double rotational = tracker.RotationalEnergy;
double total = tracker.TotalEnergy;

// Check conservation
double drift = tracker.GetEnergyDrift();
double driftPercent = tracker.GetEnergyDriftPercentage();

if (driftPercent > 1.0)
{
    Console.WriteLine("Warning: Energy conservation violated!");
}
```

### Data Export

```csharp
using Artemis.Physics2D.Particles;

var exporter = new SimulationDataExporter2D();

// Record frames during simulation
foreach (var frame in simulation)
{
    exporter.RecordFrame(particles, deltaTime);
}

// Export to CSV
string csv = exporter.ExportToCSV();
File.WriteAllText("simulation_data.csv", csv);

// CSV columns:
// Time, ParticleId, Type, PosX, PosY, VelX, VelY, Energy, Momentum, Charge
```

---

## Slope Stability

Use Artemis terrain meshes, material presets, and gravity to evaluate slope stability and
landslide behavior. Combine rigid body terrain blocks with particle-based erosion to explore
failure surfaces, run Monte Carlo parameter sweeps, and visualize runout paths in real time.

```csharp
using Artemis.Simulation;
using System.Numerics;

var slope = new SlopeStabilitySystem();

// Provide terrain height + normal for collision and angle calculations
slope.SetTerrainFunction(
    heightFunc: pos => 12f - 0.4f * pos.X + 0.1f * MathF.Sin(pos.Z),
    normalFunc: pos => Vector3.Normalize(new Vector3(0.4f, 1f, 0f))
);

// Sample slope cells across the hillside
for (int x = 0; x <= 20; x += 5)
{
    var position = new Vector3(x, 0, 0);
    slope.AddCell(new SlopeCell
    {
        Position = position,
        Height = slope.Gravity.Length() * 0.3f,
        Mass = 250f,
        Material = SlopeMaterial.Soil(),
        Normal = Vector3.Normalize(new Vector3(0.4f, 1f, 0f)),
        Saturation = 0.2f
    });
}

// Analyze stability and trigger collapses
slope.AnalyzeAllCells();
foreach (var cell in slope.FindUnstableCells())
{
    slope.TriggerCollapse(cell, fragmentCount: 12);
}

// Step the rockfall simulation
for (int step = 0; step < 240; step++)
{
    slope.Update(deltaTime: 1f / 60f);
}
```

---

## API Reference

### Namespaces

| Namespace | Description |
|-----------|-------------|
| `Artemis.Core` | Math types, constants, transforms |
| `Artemis.Bodies` | Rigid bodies, triggers, sensors |
| `Artemis.Collision` | Detection and resolution |
| `Artemis.Simulation` | Physics worlds, solvers |
| `Artemis.Forces` | Force generators |
| `Artemis.Modifiers` | Environmental modifiers |
| `Artemis.Particles` | Particle systems |
| `Artemis.Physics2D` | 2D physics engine |
| `Artemis.Physics2D.Particles` | 2D particle physics |
| `Artemis.Compute` | OpenCL bindings, SIMD helpers |
| `Artemis.Materials` | Physical materials |
| `Artemis.Destruction` | Fracture, erosion, debris |
| `Artemis.Rendering` | Ray tracing utilities |

### Key Classes

| Class | Purpose |
|-------|---------|
| `PhysicsWorld` | 3D physics simulation |
| `OptimizedPhysicsWorld` | Cache-friendly 3D world |
| `PhysicsWorld2D` | 2D physics simulation |
| `RigidBody` / `RigidBody2D` | Physics objects |
| `Vector3D` / `Vector2D` | Math vectors |
| `Quaternion` | 3D rotations |
| `ParticleSystem` | Basic particles |
| `SandSimulation` | Granular physics |
| `FluidSimulation` | SPH fluids |
| `FireSimulation` / `SmokeSimulation` | Thermal particle effects |
| `CombustionSystem` | Combustible object simulation |
| `MassiveParticleSystem` | 1M+ particle simulation |
| `GpuCompute` | Bulk particle and body operations (CPU, SIMD) |
| `MassiveGpuCompute` | OpenCL backend of `MassiveParticleSystem` |
| `SimdHelpers` | AVX-512/AVX/NEON SIMD utilities |
| `PhysicsMaterial` | Material properties |
| `Accelerator2D` | Particle collider |
| `ModifierSystem` | Environmental modifiers |
| `FractureSystem` | Destruction and debris |
| `ConvexPolyhedron` / `VoronoiFracturer` | Exact convex cuts and Voronoi pieces |
| `RayTracingSystem` | Path-traced rendering |
| `BallisticsSystem` | Trajectory simulation |
| `OrbitalMechanics` | N-body and Kepler orbits |
| `PropulsionSystem` | Spacecraft propulsion |
| `SimulationRecorder` | Frame capture and stats |
| `PrecomputedSimulation` | Offline/Monte Carlo runs |
| `StateTransferSystem` | Save/restore simulation state |

---

## Using Artemis DLL in C# Projects

This section explains how to use the pre-compiled Artemis.dll in your C# projects.

### Adding the DLL Reference

#### Option 1: Direct Reference
```xml
<ItemGroup>
  <Reference Include="Artemis">
    <HintPath>path\to\Artemis.dll</HintPath>
  </Reference>
</ItemGroup>
```

#### Option 2: Using a lib folder
```
YourProject/
├── YourProject.csproj
├── lib/
│   └── Artemis.dll
└── Program.cs
```

```xml
<ItemGroup>
  <Reference Include="Artemis">
    <HintPath>lib\Artemis.dll</HintPath>
  </Reference>
</ItemGroup>
```

### Basic Usage Example

```csharp
using Artemis.Particles;
using Artemis.Core;
using System.Numerics;

class Program
{
    static void Main()
    {
        // Create simulation bounds
        var bounds = new AABB(
            new Vector3D(-100, -100, -100),
            new Vector3D(100, 100, 100)
        );

        // Create massive particle system (1M particles capable)
        var particles = new MassiveParticleSystem(
            capacity: 1_000_000,
            bounds: bounds,
            cellSize: 1.0f
        );

        // Enable GPU acceleration (auto-detects best backend)
        particles.UseGPU = true;
        Console.WriteLine($"Acceleration: {particles.GpuBackendInfo}");

        // Spawn 100,000 particles in a sphere
        particles.SpawnSphere(
            center: new Vector3(0, 50, 0),
            sphereRadius: 20f,
            particleSpacing: 0.5f,
            particleMass: 1.0f,
            particleRadius: 0.2f,
            color: 0xFFFF8800
        );

        Console.WriteLine($"Spawned {particles.AliveCount} particles");

        // Simulation loop
        float deltaTime = 1.0f / 60.0f;
        while (true)
        {
            particles.Update(deltaTime, subSteps: 4);

            // Access particle data for rendering
            ReadOnlySpan<float> posX = particles.PositionsX;
            ReadOnlySpan<float> posY = particles.PositionsY;
            ReadOnlySpan<float> posZ = particles.PositionsZ;
            ReadOnlySpan<uint> colors = particles.Colors;

            // Your rendering code here...
            RenderParticles(posX, posY, posZ, colors);
        }
    }
}
```

### GPU Acceleration

```csharp
var particles = new MassiveParticleSystem();
particles.UseGPU = true;

if (particles.UseGPU)
    Console.WriteLine($"GPU active: {particles.GpuBackendInfo}");
else
    Console.WriteLine($"GPU not available ({particles.GpuError}), using the CPU");
```

See [GPU Acceleration](#gpu-acceleration) for what runs where.

### Platform Requirements

| Platform | Minimum | Recommended |
|----------|---------|-------------|
| Windows | .NET 10.0, x64 | .NET 10.0, AVX2 CPU |
| Linux | .NET 10.0, x64 | .NET 10.0, AVX2 CPU |
| macOS Intel | .NET 10.0, x64 | .NET 10.0, AVX CPU |
| macOS Apple Silicon | .NET 10.0, ARM64 | .NET 10.0, M1/M2/M3 |

### Dependencies

The DLL has minimal dependencies:
- `System.Text.Json` (8.0.5+) - for serialization
- No native dependencies for CPU mode
- OpenCL runtime for GPU mode (usually pre-installed)

---

## Massive Particle System (1M+ Particles)

The `MassiveParticleSystem` class is designed for simulating 1 million+ particles. On the CPU its cost
follows the number of particles that are *moving*: frozen and sleeping particles are nearly free (see
[Mesh to Sand](#mesh-to-sand-up-to-1m-grains) for measured figures). Real-time rates with a million
particles in motion at once need the GPU backend.

### Features

- **Structure of Arrays (SoA)** - Cache-optimized memory layout
- **SIMD Acceleration** - AVX-512, AVX2, SSE, ARM NEON support
- **GPU Compute** - OpenCL backend (NVIDIA, AMD, Intel; Windows and Linux)
- **Counting Sort Spatial Hash** - O(n) collision detection
- **Parallel Processing** - Multi-threaded on all CPU cores

### Performance Benchmarks

Measured on a 4-core Xeon (2.1 GHz, AVX-512), CPU solver, 4 sub-steps per frame:

| Scene | Particles | Time per frame |
|-------|-----------|----------------|
| Frozen statue (idle) | 1,000,000 | ~20 ms |
| Statue released, every grain in motion | 1,000,000 | 0.4 - 0.7 s |
| Sand column collapsing, then asleep | 20,000 | 14 ms, falling to 2 ms |
| Soft body (9,261 clusters) | 64,000 | 53 ms |

The cost follows the number of particles that are *moving*. GPU timings depend on the
card and have not been measured for this release; the OpenCL path was verified for
correctness on a CPU OpenCL runtime (POCL).

### Optimizing for Maximum Performance

```csharp
// Create system with optimal settings
var particles = new MassiveParticleSystem(
    capacity: 1_000_000,
    bounds: new AABB(min, max),
    cellSize: maxParticleRadius * 2.1f  // Optimal cell size
);

// Enable GPU if available
particles.UseGPU = true;

// Configure for maximum throughput
particles.EnableCollisions = true;  // Set false if not needed
particles.Damping = 0.999f;         // Reduce to save computation
particles.Restitution = 0.3f;
particles.Friction = 0.1f;

// Use batch spawning for efficiency
var positions = new List<Vector3>();
for (int i = 0; i < 100000; i++)
{
    positions.Add(RandomPosition());
}
particles.SpawnBatch(positions, mass: 1f, radius: 0.1f);

// Update with optimal substeps (4 is good balance)
particles.Update(deltaTime: 1f/60f, subSteps: 4);

// Periodically compact to remove dead particles
if (particles.AliveCount < particles.Count * 0.8f)
{
    particles.Compact();
}
```

### Direct Data Access for Rendering

For maximum rendering performance, access particle data directly:

```csharp
// Get read-only spans (zero-copy)
ReadOnlySpan<float> posX = particles.PositionsX;
ReadOnlySpan<float> posY = particles.PositionsY;
ReadOnlySpan<float> posZ = particles.PositionsZ;
ReadOnlySpan<float> radii = particles.Radii;
ReadOnlySpan<uint> colors = particles.Colors;
ReadOnlySpan<byte> flags = particles.Flags;

// Example: Copy to GPU vertex buffer
for (int i = 0; i < particles.Count; i++)
{
    if ((flags[i] & 1) != 0)  // Check alive flag
    {
        // Add to render batch
        vertexBuffer[i] = new Vertex(posX[i], posY[i], posZ[i], colors[i]);
    }
}
```

---

## SIMD Capabilities Detection

Check available SIMD features at runtime:

```csharp
using Artemis.Compute;

Console.WriteLine($"SIMD: {SimdHelpers.SimdCapabilities}");
Console.WriteLine($"Optimal Width: {SimdHelpers.OptimalSimdWidth} floats");

// Feature detection
Console.WriteLine($"AVX-512: {SimdHelpers.HasAvx512}");
Console.WriteLine($"AVX2: {SimdHelpers.HasAvx2}");
Console.WriteLine($"AVX: {SimdHelpers.HasAvx}");
Console.WriteLine($"SSE: {SimdHelpers.HasSse}");
Console.WriteLine($"ARM NEON: {SimdHelpers.HasNeon}");
Console.WriteLine($"ARM64: {SimdHelpers.HasArm64AdvSimd}");
```

---

## Apple Silicon (M1/M2/M3) Support

Artemis is fully optimized for Apple Silicon Macs:

- **ARM64 NEON SIMD** - Native 128-bit vector operations
- **FMA Support** - Fused multiply-add for better precision

```csharp
// Apple Silicon detection
if (SimdHelpers.HasNeon && SimdHelpers.HasArm64AdvSimd)
{
    Console.WriteLine("Running on Apple Silicon with NEON optimization");
}

// The simulation automatically uses optimal SIMD
var particles = new MassiveParticleSystem();
Console.WriteLine(particles.GpuBackendInfo);
// Output: "ARM64 NEON (128-bit, 4 floats) - Apple Silicon"
```

---

## Planetary systems and impacts

Namespace `Artemis.Planetary`, SI units, XY = ecliptic, +Z = north.

### N-body system

```csharp
var sys = PlanetaryPresets.SolarSystem(moons: true, asteroids: 20000, kuiper: 2000);
sys.ImpactParticles = 12000;                       // particle budget of a collision
double done = sys.Advance(Kepler.Day, maxSubSteps: 2000);
var earth = sys.Find("earth")!;
earth.SetMass(2 * earth.Mass);                     // radius or density follows earth.Lock
sys.Add(new CelestialBody { Name = "Rogue", Mass = 6e23, Radius = 3.4e6,
    Position = earth.Position + new Vector3D(8e7, 0, 0), Velocity = earth.Velocity - new Vector3D(9000, 0, 0) });
foreach (var e in sys.DrainEvents()) { /* Crater, GiantImpact, RocheDisruption, ClusterSettled, Supernova, ... */ }
foreach (var cluster in sys.Clusters) { /* render cluster.Simulation: Origin + (X, Y, Z) */ }
var snapshot = sys.Save(); sys.Restore(snapshot);
```

* Leapfrog with adaptive step; moons drift on exact Kepler orbits around their primary and receive perturbation kicks.
* Belts, rings and debris are particles (`ParticleX/Y/Z`, `ParticleGroup`, `ParticleMass`): attracted by the
  bodies; massive ones react on every body that pulls them. Massive debris outside the Roche limit collides and
  sticks (`DebrisAccretion`), and lumps above `MoonletMass` become moons.
* Black holes and neutron stars tear bodies apart at the tidal radius and swallow what comes close
  (`CelestialBody.AccretedMass`, already part of their mass).
* Small impactors leave craters (Collins et al. 2005 scaling) and eject particles. Comparable bodies become a
  particle cluster inside the running system, feel the tides of the others and settle back into bodies.
  Bodies inside a Roche limit are turned into particles the same way.
* Mass is never destroyed: `TotalMass()` counts bodies, clusters, particles, `EscapedMass` and `EvaporatedMass`.
* A 0-D climate per body: stellar irradiation, black body cooling, greenhouse, core heat flux, tidal heating,
  boiling, evaporation and `State` factors (Frozen, Temperate, OceansBoiling, AtmosphereStripped, Molten, Vaporising).
* Stars: mass-luminosity-radius-temperature relations, life stages (accelerated by `StellarTimeScale` or set with
  `ChangeStage`), planetary nebula, supernova, engulfment, Roche lobe mass transfer.
* Fast spin flattens a body (`Oblateness`) and sheds its equator beyond `BreakUpPeriod`.
* A detailed surface model attaches to `CelestialBody.SurfaceModel`, reads `Light`, `CoreHeatFlux`,
  `TidalHeating`, gravity and spin, and writes back through `OverrideSurface`.

### Building particles without stalling

Particle bodies are relaxed on a background task as soon as an encounter is predicted (`PreparationHorizon`)
and cached by composition, size and particle count. If the collision arrives first, simulated time is held
(`Advance` returns less than asked, the spheres stay) until they are ready: show `WaitingForPreparation`,
`PreparationProgress` (`Preparing` is true whenever a build runs). While particles are active,
`FrameBudgetMilliseconds` (default 10) makes `Advance` return early; it always takes at least one particle
substep, which costs more than that for large 3D clusters. Set `BlockingPreparation = true` for headless runs
and tests. `PlanetaryImpactSimulation.Prepare(a, b, particles, dimensions)` does the same for a standalone
simulation.

### Particle impacts

```csharp
var (target, impactor) = PlanetaryPresets.Theia(speedFactor: 1.05, angleDegrees: 45);
var sim = PlanetaryImpactSimulation.FromBodies(target, impactor, particleBudget: 20000, dimensions: 3);
sim.Advance(60, maxSubSteps: 4);                   // returns the time really simulated
sim.AddBody(someAsteroid, particles: 200);         // while running
sim.ApplyImpulse(point, radius, impulse);          // also SetPull, Heat, Save/Restore
ImpactOutcome outcome = sim.AnalyzeDebris();
List<CelestialBody> remnants = sim.ToCelestialBodies();
// Rendering spans: X, Y, Z, VX, VY, VZ, Temperature, Density, SmoothingRadius, Layer, Body.
// Colours: PlanetMaterials.Get((PlanetLayer)layer).Color and PlanetMaterials.ThermalColor(kelvin).
```

SPH-like solver: volume based density (no spurious pressure at layer boundaries), Tait equation of state with a
thermal term, artificial viscosity heating, Barnes-Hut self gravity (`BarnesHutTree`, reusable on its own),
hydrostatic initial bodies with iron core, mantle, crust, water/ice, gas and stellar plasma layers.

### Simplifications

* The equation of state is not Tillotson/ANEOS: no phase changes; temperatures after strong shocks are indicative.
* 2D bodies are discs with 3D (1/r^2) gravity.
* Debris particles of the system do not attract each other; their accretion is a statistical collision model.
* Accretion onto black holes has no resolved disc: what passes the capture radius is swallowed.
* The stand-in body of a cluster is driven by its particles: edits of its mass or radius are overwritten.
* Climate, stellar evolution, tides and mass transfer are order of magnitude models.
* Creating a prepared cluster and its first force evaluation still take a few tens of milliseconds in 3D.

## Planet surfaces

`Artemis.Planetary.Surface` models the surface and climate of one planet or moon on a latitude-longitude grid
(default 256x128) and generates random planets. All quantities are SI. It takes plain numbers as input and has no
dependency on the N-body code.

```csharp
using Artemis.Planetary.Surface;

using var earth = new PlanetSurface(6.371e6);
earth.SetHeightMap(samples, 2048, 1024, -9853.3, 6643.3);   // equirectangular, north up, lon -180..180
earth.SetEarthLike();                                        // air, sea level, one Sun at 1 AU

earth.Step(3600);                                            // seconds to millennia per call
earth.ApplyImpact(PlanetSurface.DirectionFromLatLon(0.37, -1.56), 1e24, 7000, 2700);
earth.FillRenderMaps(rgba, heightDelta);                     // R ice, G glow, B vegetation, A cloud
Console.WriteLine(earth.Globals.MeanTemperature);

var planet = PlanetGenerator.Generate(new PlanetGenerationOptions { Seed = 7, Archetype = PlanetArchetype.EarthLike });
using var surface = planet.CreateSurface();
var system = PlanetGenerator.GenerateSystem(seed: 42);       // star, planets, moons
```

### What is simulated
* Energy balance: Stefan-Boltzmann emission, up to 8 stars, day/night from rotation, seasons or annual mean from
  obliquity, heat capacity of ocean, ice, soil and air, implicit horizontal transport (stable for any time step).
* Greenhouse from the partial pressures of CO2, CH4, H2 and water vapour; runaway greenhouse; a steam atmosphere
  limit of 280 W/m2 so magma-era atmospheres can rain out again.
* Ice caps, sea ice, snowball bistability, evaporation and precipitation with water mass conserved, gases freezing
  out in deep cold, thermal and stellar-wind escape shielded by a dynamo field, magma oceans and re-crusting.
* Impacts: Collins et al. (2005) crater scaling, volume-conserving ejecta, melt, thermal pulse, dust veil, wildfire,
  air loss, and tsunamis solved with finite-volume shallow water (local inertial form).
* Volcanism, silicate weathering, simplified plate uplift, vegetation and fire with a closed CO2/O2 budget.
* Editing while running (`AddWater`, `AddGas`, `RaiseTerrain`, `PaintTemperature`, `AddLava`, `AddIce`, `AddDust`,
  `AddBiomass`, `Ignite`, writable field spans, `Environment`), `Save`/`Restore`, and a `Ledger()` of all masses.

### Generator
`PlanetGenerator.Generate` is deterministic for a seed and options, independent of the thread count, seamless and
free of polar pinching. It returns height (m), albedo, optional roughness and emission maps up to 2048x1024, rings,
physical parameters (mass-radius relation, gravity, atmosphere retention, water state) and a name. `GenerateAsync`
takes a `CancellationToken`. `RandomFor(luminosity, distanceAu, seed)` picks a plausible type and
`GenerateSystem(seed)` returns a star with Hill-stable planets and moons as plain data.

### Simplifications
* The radiative transfer is grey; optical depths are calibrated on Venus, Earth and Mars and are not spectral.
* No winds or ocean currents: heat moves by diffusion, rain follows fixed circulation belts and local slopes.
  Water vapour and other gases are global reservoirs.
* A "cell" is about 150 km on Earth. Smaller craters keep their volume but are spread over a cell; use `Craters`
  to draw sharp decals. Lakes settle to the common sea level.
* Shallow water omits momentum advection and Coriolis force, and floors the zonal spacing near the poles. At most
  6 substeps run per call, so with long steps the wave lags simulated time.
* Plates do not move terrain around; they only raise and lower their boundaries.
* Gas giants have no surface: `CreateSurface` models the 1 bar level as if it were one.

## Testing

The `tests/Artemis.Tests` project checks the engine against known physics: free
fall, Coulomb friction distances, inclines, restitution, momentum and energy
conservation, stacking, sleeping, tunnelling, joints and Kepler orbits.

```bash
dotnet test
```

---

## License

MIT License - See [LICENSE](LICENSE) for details.

---

## Citation

APA-style citation for this project:

> Mangiagalli, M. (2024). *Artemis Physics Engine* [Computer software]. Università degli Studi di Urbino.

---

## Author

- Matteo Mangiagalli — Università degli Studi di Urbino
- m.mangiagalli@campus.uniurb.it

---

## Contributing

Contributions welcome! Please read our [CONTRIBUTING.md](CONTRIBUTING.md) guidelines before submitting PRs.

---

*Artemis Physics Engine - High-performance physics for games and simulations*

## 3D model import (`Artemis.Matter.Meshes`)

`MeshImporter` reads OBJ (groups and materials), STL (ASCII and binary), PLY (ASCII and both
binary byte orders) and glTF 2.0 / GLB (node transforms, several meshes, embedded or
neighbouring buffers, base colour). Files are treated as untrusted: every offset and count is
checked, sizes are limited, references outside the model folder are refused and failures raise
`MeshImportException`.

```csharp
ImportedMesh file = MeshImporter.Load("chair.stl");
ImportedMesh model = file.Transformed(file.GuessUnitScale(), file.GuessUpAxis());
var volume = MeshVolume.Build(model, new MeshVolumeSettings { Spacing = 0.02f });
int body = MeshShape.AddBody(world, volume, part => MatterMaterials.ById("oak"),
    new Vector3(0, 1, 0), Quaternion.Identity, default);
```

`MeshVolume` voxelises the model at a third of the particle spacing. The inside test casts rays
along three axes and takes a majority of the winding number and parity, so holes, flipped
faces, overlapping parts and cavities are handled. Each part keeps its own label (and can have
its own material); parts are one bonded body where they touch. Also available: shells of a
given thickness, 2D cross-section or silhouette, and `MeshColors` for vertex, texture and base
colours (image decoding is supplied by the caller).

What is simplified: details smaller than the particle spacing are lost; sheets and walls
thinner than two particles are thickened to two (so they weigh more than the real part, see
`MeshVolume.ThickenedFraction`); a large opening in a single-surface vessel can be judged as
filled; skins and morph targets are read in their rest pose; compressed glTF (Draco,
meshopt) and sparse accessors are refused.

`MeshSampler.FillVolume` and `TriangleMesh.ParseObj` use the same core.
