# Massless Charged Particle

A **massless charged particle** in crossed electric and magnetic fields is the zero-mass
(strong-field) limit ``m \to 0`` of the planar Lorentz force equation
``m \ddot{x} = E(x) + \dot{x} \times B(x)``. In this limit the fast Larmor gyration disappears
and the particle executes pure guiding-centre **``\mathbf{E} \times \mathbf{B}`` drift**,
``\dot{x} = (\mathbf{E} \times \mathbf{B}) / B^2``, moving strictly along equipotential contours
of the electrostatic potential ``\phi(x)``. Because the magnetic field ``B(x)`` is spatially
inhomogeneous, the resulting planar system has a **state-dependent non-canonical symplectic
structure** derived from a degenerate phase-space Lagrangian ``L = A(x) \cdot \dot{x} - \phi(x)``.

## Standard Vector Potential

```@docs
GeometricProblems.MasslessChargedParticle
```

Integrating the default problem with `Gauss(1)` traces the closed ``\mathbf{E} \times \mathbf{B}``
drift contour along a level curve of ``\phi(x)``:

```@example massless_charged_particle
using GeometricIntegrators
using GeometricProblems.MasslessChargedParticle
using CairoMakie

ode = odeproblem()
sol = integrate(ode, Gauss(1))

plot_phase_portrait(sol)
```

```@autodocs
Modules = [GeometricProblems.MasslessChargedParticle]
Order   = [:constant, :type, :macro, :function]
```

## Constraint on the Momentum

The Lagrangian ``L(q, \dot{q}) = \vartheta(q) \cdot \dot{q} - H(q)`` is linear in the velocity, so
the conjugate momentum
```math
p = \frac{\partial L}{\partial \dot{q}} = \vartheta(q)
```
does not depend on the velocity. This is a constraint on ``(q, p)``, and the exact solution
satisfies it at all times, because its momentum is ``\vartheta`` evaluated along ``q``.

A variational Runge–Kutta method imposes ``P_i = \vartheta(Q_i)`` at its internal stages. It
computes the momentum at the end of the step from an update of its own,
```math
p_{n+1} = p_n + h \sum_i b_i \, F_i ,
```
with the forces ``F_i = \partial L / \partial q`` at the stages, and does not enforce
``p_{n+1} = \vartheta(q_{n+1})``. The example integrates the problem over 1000 steps with the
method `VPRKGauss(2)`, which has two stages, and plots ``p - \vartheta(q)``:

```@example massless_constraint
import GeometricProblems.MasslessChargedParticle as mcp
using GeometricProblems.Diagnostics
using GeometricIntegrators
using CairoMakie

prob = mcp.lodeproblem(; timespan = (0.0, 200.0), timestep = 0.2)
sol = integrate(prob, VPRKGauss(2))
plot_constraint_error(sol)
```

A projection enforces the constraint at the end of each step [kraus2017projected](@cite). With
`MidpointProjection`, a Lagrange multiplier perturbs ``(q_n, p_n)`` before the step of the
variational method and corrects ``(q, p)`` after it. The multiplier is an unknown of the same
nonlinear system as the step, and is solved together with it so that
``p_{n+1} = \vartheta(q_{n+1})``:

```@example massless_constraint
projected_sol = integrate(prob, MidpointProjection(VPRKGauss(2)))
plot_constraint_error(projected_sol)
```

The largest absolute entry of ``p - \vartheta(q)`` over each of the two runs is

```@example massless_constraint
function largest_error(sol)
    Δp = compute_momentum_error(sol)
    maximum(maximum(abs, Δp[n]) for n in eachindex(Δp))
end

(unprojected = largest_error(sol), projected = largest_error(projected_sol))
```

In this example the constraint error of the unprojected run is of the order of ``10^{-3}``, and
that of the projected run is at the level of round-off.

## Singular Vector Potential

```@docs
GeometricProblems.MasslessChargedParticleSingular
```

Integrating the singular-gauge formulation with `Gauss(1)` reproduces the identical physical
drift trajectory:

```@example massless_charged_particle_singular
using GeometricIntegrators
using GeometricProblems.MasslessChargedParticleSingular
using CairoMakie

ode = odeproblem()
sol = integrate(ode, Gauss(1))

plot_phase_portrait(sol)
```

```@autodocs
Modules = [GeometricProblems.MasslessChargedParticleSingular]
Order   = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

kraus2017projected
```
