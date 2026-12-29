# Perturbed Pendulum

The **perturbed pendulum** adds a bilinear position–momentum coupling ``-q p A(\epsilon, \phi)``
to the Hamiltonian of a simple mathematical pendulum. Physically, the cross term plays the role
of a velocity-dependent gyroscopic / magnetic-like shift in the canonical momentum
(``p = \dot{q} + q A``), tilting the phase-space ellipses while preserving exact Hamiltonian
energy conservation. Numerically, this makes the Hamiltonian **non-separable**
(``H(q, p) \neq T(p) + V(q)``), so explicit partitioned splitting methods such as Störmer–Verlet
do not apply directly and implicit symplectic or non-separable geometric integrators are
required.

## Equations of Motion

```@docs
GeometricProblems.PerturbedPendulum
```

Hamilton's canonical equations of motion read
```math
\dot{q} = \frac{\partial H}{\partial p} = p - q \, A(\epsilon, \phi) , \qquad
\dot{p} = -\frac{\partial H}{\partial q} = -\omega^2 \sin(q) + p \, A(\epsilon, \phi) ,
```
where ``A(\epsilon, \phi) = 0.3\epsilon\sin(2\phi) + 0.7\epsilon\sin(3\phi)``. For
``\epsilon = 0`` (so ``A = 0``), the system reduces to the standard mathematical pendulum with
small-amplitude angular frequency ``\omega``.

## Example

Integrating the non-separable perturbed pendulum with `ImplicitMidpoint()` traces a tilted closed
phase-space orbit and keeps the Hamiltonian error bounded:

```@example perturbed_pendulum
using GeometricProblems.PerturbedPendulum
using GeometricEquations: parameters
using GeometricIntegrators: ImplicitMidpoint, integrate
using GeometricSolutions: compute_invariant_error
using CairoMakie

prob = hodeproblem(; timespan = (0.0, 40.0), timestep = 0.05)
sol = integrate(prob, ImplicitMidpoint())
pars = parameters(prob)
_, ΔH = compute_invariant_error(sol.t, sol.q, sol.p, pars, hamiltonian)

fig = Figure(size = (900, 360))

ax1 = Axis(fig[1, 1]; xlabel = "q", ylabel = "p", title = "Perturbed pendulum phase portrait")
lines!(ax1, [q[1] for q in sol.q], [p[1] for p in sol.p])

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "relative error",
    title = "Energy error ΔH / H₀")
lines!(ax2, collect(sol.t), collect(ΔH))

fig
```

## Library Functions

```@autodocs
Modules = [GeometricProblems.PerturbedPendulum]
Order   = [:constant, :type, :macro, :function]
```
