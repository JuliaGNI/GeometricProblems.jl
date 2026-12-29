# Hénon–Heiles System

The **Hénon–Heiles system** is a classic two-degree-of-freedom nonlinear Hamiltonian model
introduced by Michel Hénon and Carl Heiles [henon1964applicability](@cite) to study the motion
of a star in an axisymmetric galactic gravitational potential and the existence of a third
integral of motion beyond energy and axial angular momentum. It is one of the foundational
examples of **Hamiltonian chaos**, showing a smooth transition from regular quasi-periodic motion
at low energies to widespread chaos as the energy approaches the escape threshold.

## Equations of Motion

```@docs
GeometricProblems.HenonHeilesPotential
```

Hamilton's canonical equations of motion read
```math
\begin{aligned}
    \dot{q}_1 &= p_1 , & \dot{p}_1 &= -q_1 - 2\lambda q_1 q_2 , \\
    \dot{q}_2 &= p_2 , & \dot{p}_2 &= -q_2 - \lambda \bigl(q_1^2 - q_2^2\bigr) .
\end{aligned}
```
The potential energy ``V(q_1, q_2) = \frac{1}{2}(q_1^2 + q_2^2) + \lambda (q_1^2 q_2 - q_2^3/3)``
reduces for ``\lambda = 0`` to an isotropic harmonic oscillator with no escape threshold; for
``\lambda \neq 0`` it has three-fold rotational symmetry and forms a bounded triangular well around
the origin up to the **escape energy** ``E_c = \frac{1}{6\lambda^2}`` (``E_c = 1/6`` for the
default ``\lambda = 1``), where three saddle points open escape channels to infinity. For ``H \ll E_c`` almost all orbits
lie on regular invariant tori, whereas for ``H \to E_c`` chaotic regions fill most of phase space.

## Example

Integrating the default `hodeproblem()` (energy ``H \approx 0.135 < 1/6``) with
`ImplicitMidpoint()` traces a bounded orbit inside the triangular potential well while keeping
the Hamiltonian error bounded:

```@example henon_heiles
using GeometricProblems.HenonHeilesPotential
using GeometricEquations: parameters
using GeometricIntegrators: ImplicitMidpoint, integrate
using GeometricSolutions: compute_invariant_error
using CairoMakie

prob = hodeproblem(; timespan = (0.0, 100.0), timestep = 0.05)
sol = integrate(prob, ImplicitMidpoint())
pars = parameters(prob)
_, ΔH = compute_invariant_error(sol.t, sol.q, sol.p, pars, hamiltonian)

fig = Figure(size = (900, 360))

ax1 = Axis(fig[1, 1]; xlabel = "q₁", ylabel = "q₂", aspect = DataAspect(),
    title = "Hénon–Heiles orbit")
lines!(ax1, [q[1] for q in sol.q], [q[2] for q in sol.q])

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "relative error",
    title = "Energy error ΔH / H₀")
lines!(ax2, collect(sol.t), collect(ΔH))

fig
```

## Library Functions

```@autodocs
Modules = [GeometricProblems.HenonHeilesPotential]
Order   = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

henon1964applicability
```
