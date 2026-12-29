# Guiding-Centre Dynamics in 4d

In magnetic confinement fusion devices such as **tokamaks**, charged particles gyrate rapidly
around strong, spatially varying magnetic field lines while their **guiding centre** drifts slowly
across and along the field. Averaging out the fast gyromotion yields a four-dimensional
**non-canonical Hamiltonian / degenerate variational** system conserving the magnetic moment
``\mu`` (as an adiabatic parameter), the total guiding-centre energy ``H``, and—in an axisymmetric
toroidal field—the canonical toroidal angular momentum ``P_\zeta``.

Depending on the ratio of parallel to perpendicular kinetic energy, particles execute either
**passing orbits** (circulating continuously around the torus) or **trapped (banana) orbits**
(reflecting from the strong-field inboard side by the magnetic mirror effect). Because the
guiding-centre Lagrangian is linear in the velocities, the system is a prime benchmark for
degenerate variational and projected symplectic integrators.

## Cartesian Coordinates

```@docs
GeometricProblems.GuidingCenter4d
```

Integrating the default Cartesian problem with `Gauss(2)` traces the poloidal ``(R, x_3)``
projection of a trapped banana orbit in the axisymmetric tokamak equilibrium:

```@example guiding_center_4d
using GeometricIntegrators
using GeometricProblems.GuidingCenter4d
using CairoMakie

ode = odeproblem()
sol = integrate(ode, Gauss(2))

plot_phase_portrait(sol)
```

```@autodocs
Modules = [GeometricProblems.GuidingCenter4d]
Order   = [:constant, :type, :macro, :function]
```

## Boozer Coordinates

```@docs
GeometricProblems.GuidingCenter4dBoozer
```

Integrating the default Boozer-coordinate problem with `Gauss(2)` traces the pseudo-Cartesian
poloidal projection ``(\sqrt{2\psi}\cos\theta, \sqrt{2\psi}\sin\theta)`` of a passing
guiding-centre orbit:

```@example guiding_center_4d_boozer
using GeometricIntegrators
using GeometricProblems.GuidingCenter4dBoozer
using CairoMakie

ode = odeproblem()
sol = integrate(ode, Gauss(2))

plot_phase_portrait(sol)
```

```@autodocs
Modules = [GeometricProblems.GuidingCenter4dBoozer]
Order   = [:constant, :type, :macro, :function]
```
