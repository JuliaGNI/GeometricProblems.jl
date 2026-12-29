# Kubo Oscillator

The **Kubo oscillator** is a stochastic harmonic oscillator with multiplicative noise in its
oscillation frequency, originally introduced by Ryogo Kubo [kubo1963stochastic](@cite) to model
magnetic resonance and spectral line broadening of a spin or dipole driven by random frequency
fluctuations. Because the noise multiplies the Hamiltonian vector field in the Stratonovich
sense, every stochastic sample path conserves the deterministic Hamiltonian exactly, making it a
canonical benchmark for stochastic symplectic and variational integrators.

## Equations of Motion

In Stratonovich form, the undamped Kubo oscillator on phase space ``(q, p) \in \mathbb{R}^2`` is
governed by the stochastic Hamiltonian system with drift Hamiltonian
``H(q, p) = \frac{1}{2}(p^2 + q^2)`` and diffusion Hamiltonian
``h(q, p) = \nu H(q, p) = \frac{\nu}{2}(p^2 + q^2)``:
```math
\begin{aligned}
    \mathrm{d}q &= \hphantom{-}p \, \mathrm{d}t + \nu p \circ \mathrm{d}W_t , \\
    \mathrm{d}p &= -q \, \mathrm{d}t - \nu q \circ \mathrm{d}W_t ,
\end{aligned}
```
where ``W_t`` is a one-dimensional Wiener process and ``\nu`` is the noise intensity (default
``0.1``). Because the diffusion is strictly proportional to the drift, the exact solution is a
rotation by the random phase ``\theta(t) = (t - t_0) + \nu (W_t - W_{t_0})``:
```math
q(t) = q_0 \cos\theta(t) + p_0 \sin\theta(t) , \qquad
p(t) = p_0 \cos\theta(t) - q_0 \sin\theta(t) ,
```
so the energy ``H(q(t), p(t)) = \frac{1}{2}(q_0^2 + p_0^2)`` is conserved pathwise along every
realisation.

The module also provides a **damped stochastic Kubo oscillator** (`damped_psdeproblem`,
`damped_spsdeproblem`) with linear damping ``\gamma > 0``:
```math
\begin{aligned}
    \mathrm{d}q &= p \, \mathrm{d}t + \nu p \circ \mathrm{d}W_t , \\
    \mathrm{d}p &= -(q + \gamma p) \, \mathrm{d}t - \nu (q + \gamma p) \circ \mathrm{d}W_t ,
\end{aligned}
```
whose underdamped closed-form trajectory and expected energy ``\mathbb{E}[H(t)]`` are available
via [`GeometricProblems.KuboOscillator.exact_solution`](@ref) and
[`GeometricProblems.KuboOscillator.exact_mean_energy`](@ref).

## Example

Integrating the deterministic drift with `ImplicitMidpoint()` traces the invariant energy circle
in phase space, while evaluating `exact_solution` along a stochastic Brownian path illustrates
phase diffusion on the same circle (preserving energy) and exponential spiral decay when linear
damping is added:

```@example kubo_oscillator
using GeometricProblems.KuboOscillator
using GeometricIntegrators: integrate, ImplicitMidpoint
using CairoMakie

# Deterministic drift integrated with ImplicitMidpoint
sol = integrate(odeproblem(; timespan = (0.0, 2π), timestep = 0.05), ImplicitMidpoint())

# Deterministic vs stochastic exact phase evolution (fixed deterministic increments for reproducibility)
ts = collect(range(0.0, 20.0; length = 401))
dt = ts[2] - ts[1]
W = vcat(0.0, cumsum(sqrt(dt) .* [sin(1.7 * k) + 0.5 * cos(3.1 * k) for k in 1:400]))
pars_undamped = (ν = 0.3,)
pars_damped = (ν = 0.3, γ = 0.1)

q_stoch = [exact_solution_q(ts[k], W[k], 0.5, 0.0, 0.0, pars_undamped) for k in eachindex(ts)]
p_stoch = [exact_solution_p(ts[k], W[k], 0.5, 0.0, 0.0, pars_undamped) for k in eachindex(ts)]
q_damp = [exact_solution_q(ts[k], W[k], 0.5, 0.0, 0.0, pars_damped) for k in eachindex(ts)]
p_damp = [exact_solution_p(ts[k], W[k], 0.5, 0.0, 0.0, pars_damped) for k in eachindex(ts)]

fig = Figure(size = (900, 380))

ax1 = Axis(fig[1, 1]; xlabel = "q", ylabel = "p", aspect = DataAspect(),
    title = "Phase space (undamped & damped)")
lines!(ax1, collect(sol.q[:, 1]), collect(sol.q[:, 2]); linewidth = 2, label = "deterministic ODE")
lines!(ax1, q_damp, p_damp; label = "damped stochastic (γ = 0.1)")
axislegend(ax1; position = :lb)

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "q(t)",
    title = "Position trace: phase diffusion & damping")
lines!(ax2, ts, 0.5 .* cos.(ts); linestyle = :dash, label = "deterministic")
lines!(ax2, ts, q_stoch; label = "undamped stochastic")
lines!(ax2, ts, q_damp; label = "damped stochastic")
axislegend(ax2; position = :rt)

fig
```

## Library Functions

```@docs
GeometricProblems.KuboOscillator
```

```@autodocs
Modules = [GeometricProblems.KuboOscillator]
Order   = [:constant, :type, :macro, :function]
```

## References

```@bibliography
Pages = []

kubo1963stochastic
```
