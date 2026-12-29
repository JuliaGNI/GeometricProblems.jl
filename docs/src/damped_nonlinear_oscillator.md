# Damped Nonlinear Oscillator

```@docs
GeometricProblems.DampedNonlinearOscillator
```

## Metriplectic Structure and Thermodynamic Laws

The damped nonlinear oscillator models a nonlinear pendulum coupled to a thermal entropy
reservoir at constant temperature ``T_0 > 0`` in the metriplectic (GENERIC) formalism
[morrison1986paradigm, lee2021machine](@cite). On the three-dimensional state
``z = (q, p, S)^\top``, the total energy and entropy are
```math
H(q, p, S) = \frac{p^2}{2m} - \kappa \cos(q) + T_0 S , \qquad S_{\mathrm{ent}}(q, p, S) = S .
```

The dynamics decomposes into a reversible Poisson part and an irreversible metric part,
```math
\dot{z} = P \nabla H(z) + G(z) \nabla S_{\mathrm{ent}}(z) ,
```
with constant skew-symmetric Poisson matrix
```math
P = \begin{pmatrix} 0 & 1 & 0 \\ -1 & 0 & 0 \\ 0 & 0 & 0 \end{pmatrix}
```
and state-dependent symmetric positive semidefinite rank-1 metric matrix
```math
G(z) = \frac{\gamma}{T_0} w(z) w(z)^\top , \qquad
w(z) = \begin{pmatrix} 0 \\ T_0 \\ -p / m \end{pmatrix} .
```

Because ``P^\top = -P``, ``G(z) = G(z)^\top \succeq 0`` (for ``\gamma \ge 0``, ``T_0 > 0``),
and the two brackets satisfy the exact degeneracy conditions
```math
P \nabla S_{\mathrm{ent}}(z) = 0 , \qquad
G(z) \nabla H(z) = \frac{\gamma}{T_0} w(z) \bigl(T_0 \tfrac{p}{m} - \tfrac{p}{m} T_0\bigr) = 0 ,
```
the time derivatives of ``H`` and ``S_{\mathrm{ent}}`` satisfy the First and Second Laws of
Thermodynamics identically along every solution:
```math
\begin{aligned}
    \frac{\mathrm{d}H}{\mathrm{d}t}
        &= \nabla H^\top P \nabla H + \nabla H^\top G \nabla S_{\mathrm{ent}} = 0 , \\
    \frac{\mathrm{d}S_{\mathrm{ent}}}{\mathrm{d}t}
        &= \nabla S_{\mathrm{ent}}^\top P \nabla H + \nabla S_{\mathrm{ent}}^\top G \nabla S_{\mathrm{ent}}
        = \frac{\gamma}{T_0} \left(\frac{p}{m}\right)^2 \ge 0 .
\end{aligned}
```

## Example

The example below constructs the default [`GeometricProblems.DampedNonlinearOscillator.metriplecticodeproblem`](@ref),
integrates it via `convert(ODEProblem, prob)` with `ImplicitMidpoint()`, and plots the damped
phase spiral ``(q, p)``, total energy error ``\Delta H(t) = H(z(t)) - H(z_0)``, and monotonic
entropy production ``S(t)``:

```@example damped_nonlinear_oscillator
using GeometricProblems.DampedNonlinearOscillator
using GeometricEquations: ODEProblem, parameters
using GeometricIntegrators: ImplicitMidpoint, integrate
using CairoMakie

prob = metriplecticodeproblem()
pars = parameters(prob)
sol = integrate(convert(ODEProblem, prob), ImplicitMidpoint())

t = collect(sol.t)
q = collect([z[1] for z in sol.q])
p = collect([z[2] for z in sol.q])
S = collect([entropy(sol.t[k], sol.q[k], pars) for k in eachindex(sol.t)])
H = collect([hamiltonian(sol.t[k], sol.q[k], pars) for k in eachindex(sol.t)])
ΔH = H .- H[1]

fig = Figure(size = (1000, 340))

ax1 = Axis(fig[1, 1]; xlabel = "q", ylabel = "p", title = "Damped phase spiral")
lines!(ax1, q, p)

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "H(t) - H(0)", title = "Total energy error (First Law)")
lines!(ax2, t, ΔH)

ax3 = Axis(fig[1, 3]; xlabel = "t", ylabel = "S(t)", title = "Entropy growth (Second Law)")
lines!(ax3, t, S)

fig
```

## Library Functions

```@autodocs
Modules = [GeometricProblems.DampedNonlinearOscillator]
Order   = [:constant, :type, :macro, :function]
```

```@bibliography
Pages = []

morrison1986paradigm
lee2021machine
```
