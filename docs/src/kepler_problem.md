# Kepler Problem

```@docs
GeometricProblems.KeplerProblem
```

## Equations of Motion

In reduced coordinates ``(q, p) \in \mathbb{R}^d \times \mathbb{R}^d`` (``d \ge 2``), the
Hamiltonian
```math
H(q, p) = \frac{\|p\|^2}{2m} - \frac{\mu}{\|q\|}
```
yields the canonical equations
```math
\dot{q} = \frac{p}{m} , \qquad \dot{p} = -\mu \frac{q}{\|q\|^3} .
```
The corresponding regular Lagrangian is
```math
L(q, \dot{q}) = \frac{m}{2}\|\dot{q}\|^2 + \frac{\mu}{\|q\|} .
```

The flow preserves three families of invariants:
* total energy ``H(q, p)``;
* angular momentum ``L(q, p)`` (scalar ``q_1 p_2 - q_2 p_1`` in 2D, vector ``q \times p`` in 3D);
* the Laplace–Runge–Lenz vector
  ``A(q, p) = \frac{1}{m}\bigl(\|p\|^2 q - (q \cdot p)\, p\bigr) - \mu \frac{q}{\|q\|}``.

## Example

Integrating the default eccentric planar ellipse (``e = 0.6``, semi-major axis ``a = 1``,
period ``T = 2\pi``) with the symplectic `ImplicitMidpoint` method shows a closed orbit with
bounded energy oscillation and machine-precision angular-momentum conservation:

```@example kepler
using GeometricProblems.KeplerProblem
using GeometricEquations: invariants, parameters
using GeometricIntegrators: ImplicitMidpoint, integrate
using GeometricSolutions: compute_invariant_error
using CairoMakie

prob = hodeproblem()
sol = integrate(prob, ImplicitMidpoint())
pars = parameters(prob)
_, ΔH = compute_invariant_error(sol.t, sol.q, sol.p, pars, invariants(prob)[:h])
_, ΔL = compute_invariant_error(sol.t, sol.q, sol.p, pars, invariants(prob)[:L])

fig = Figure(size = (900, 360))

ax1 = Axis(fig[1, 1]; xlabel = "q₁", ylabel = "q₂", aspect = DataAspect(),
    title = "Kepler orbit (e = 0.6)")
lines!(ax1, [q[1] for q in sol.q], [q[2] for q in sol.q])
scatter!(ax1, [0.0], [0.0]; color = :black, markersize = 8, label = "focus")
axislegend(ax1)

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "relative error",
    title = "Energy and angular-momentum error")
lines!(ax2, collect(sol.t), collect(ΔH); label = "ΔH / H₀")
lines!(ax2, collect(sol.t), collect(ΔL); label = "ΔL / L₀")
axislegend(ax2)

fig
```

## Library Functions

```@autodocs
Modules = [GeometricProblems.KeplerProblem]
Order   = [:constant, :type, :macro, :function]
```
