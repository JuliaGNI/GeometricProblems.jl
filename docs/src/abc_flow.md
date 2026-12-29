# ABC Flow

The **Arnold–Beltrami–Childress (ABC) flow** is a three-dimensional, spatially periodic,
steady solution of the incompressible Euler equations for an ideal fluid
[dombre1986chaotic, hairer2006geometric](@cite). It serves as a fundamental model in fluid
mechanics and magnetohydrodynamics for studying **Lagrangian chaos** (chaotic advection of passive
tracers in a laminar, time-independent velocity field) and fast kinematic dynamo action.

## Physics and Equations of Motion

A passive fluid parcel at position ``q = (x, y, z)^\top \in \mathbb{T}^3`` (or ``\mathbb{R}^3``)
moves according to the autonomous velocity field
```math
\begin{aligned}
    \dot{x} &= A \sin(z) + C \cos(y) , \\
    \dot{y} &= B \sin(x) + A \cos(z) , \\
    \dot{z} &= C \sin(y) + B \cos(x) ,
\end{aligned}
```
where ``A, B, C \in \mathbb{R}`` are real amplitude parameters (default ``A = 0.5``, ``B = 1.0``,
``C = 1.0``).

The vector field ``v(x, y, z)`` possesses two key geometric properties:
* **Volume preservation (incompressibility)**: the divergence vanishes identically,
  ``\nabla \cdot v = \partial_x v_1 + \partial_y v_2 + \partial_z v_3 = 0``, so the flow map
  preserves three-dimensional phase-space volume.
* **Beltrami property**: the vorticity aligns everywhere with the velocity,
  ``\nabla \times v = v``, which makes ``v`` an exact stationary solution of the 3D incompressible
  Euler equations with constant Bernoulli head.

Despite being time-independent and analytic, when all three parameters ``A, B, C`` are nonzero
the ABC flow is generally non-integrable: its phase space exhibits a rich coexistence of regular
invariant KAM tori and chaotic regions, so nearby trajectories can diverge exponentially depending
on their initial position. When one parameter vanishes (for example ``A = 0``), the system reduces
to an integrable Hamiltonian flow.

## Example

Integrating the default three-member ensemble `odeensemble()` with
`ImplicitMidpoint()` illustrates how distinct initial conditions trace markedly different
three-dimensional streamlines in the volume-preserving flow:

```@example abc_flow
using GeometricIntegrators: integrate, ImplicitMidpoint
using GeometricProblems.ABCFlow
using CairoMakie

ensemble_solution = integrate(odeensemble(), ImplicitMidpoint())

fig = Figure(size = (720, 520))
ax = Axis3(fig[1, 1]; xlabel = "x", ylabel = "y", zlabel = "z",
    title = "ABC flow streamlines (A = 0.5, B = 1.0, C = 1.0)")
for (i, solution) in enumerate(ensemble_solution)
    lines!(ax, solution.q[:, 1], solution.q[:, 2], solution.q[:, 3];
        label = "trajectory $i")
end
axislegend(ax)
fig
```

## Library Functions

```@docs
GeometricProblems.ABCFlow
```

```@autodocs
Modules = [GeometricProblems.ABCFlow]
Order = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

dombre1986chaotic
hairer2006geometric
```
