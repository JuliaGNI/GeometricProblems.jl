# Coupled Harmonic Oscillator

The **coupled harmonic oscillator** models two point masses ``m_1`` and ``m_2`` attached to fixed
walls by linear springs of stiffness ``k_1`` and ``k_2``, and linked to each other by a nonlinear,
state-dependent coupling spring of strength ``k``. Unlike a purely linear two-mass chain, the
coupling stiffness is modulated smoothly by a sigmoid function of the first coordinate ``q_1``,
which breaks normal-mode separability and produces nonlinear energy exchange between the two
oscillators while preserving total mechanical energy.

![Visualization of the coupled harmonic oscillator.](https://juliagni.github.io/GeometricFigures.jl/figures/problems/coupled-harmonic-oscillator/coupled-harmonic-oscillator_light.svg)
![Visualization of the coupled harmonic oscillator.](https://juliagni.github.io/GeometricFigures.jl/figures/problems/coupled-harmonic-oscillator/coupled-harmonic-oscillator_dark.svg)

## Equations of Motion

With displacements ``q = (q_1, q_2)^\top`` and conjugate momenta
``p = (p_1, p_2)^\top = (m_1 \dot{q}_1, m_2 \dot{q}_2)^\top``, the canonical Hamiltonian is
```math
H(q, p) = \frac{p_1^2}{2 m_1} + \frac{p_2^2}{2 m_2}
        + \frac{k_1}{2} q_1^2 + \frac{k_2}{2} q_2^2
        + \frac{k}{2} \sigma(q_1) (q_2 - q_1)^2 ,
```
where ``\sigma(x) = (1 + e^{-x})^{-1}`` is the logistic sigmoid function with derivative
``\sigma'(x) = \sigma(x)(1 - \sigma(x))``. The corresponding regular Lagrangian is
```math
L(q, \dot{q}) = \frac{m_1}{2} \dot{q}_1^2 + \frac{m_2}{2} \dot{q}_2^2
              - \frac{k_1}{2} q_1^2 - \frac{k_2}{2} q_2^2
              - \frac{k}{2} \sigma(q_1) (q_2 - q_1)^2 .
```

Hamilton's canonical equations of motion read
```math
\begin{aligned}
    \dot{q}_1 &= \frac{p_1}{m_1} , &
    \dot{p}_1 &= -k_1 q_1 - \frac{k}{2} \sigma'(q_1) (q_2 - q_1)^2 + k \sigma(q_1) (q_2 - q_1) , \\
    \dot{q}_2 &= \frac{p_2}{m_2} , &
    \dot{p}_2 &= -k_2 q_2 - k \sigma(q_1) (q_2 - q_1) .
\end{aligned}
```
When ``k = 0`` the two masses decouple into independent harmonic oscillators with frequencies
``\sqrt{k_1 / m_1}`` and ``\sqrt{k_2 / m_2}``; as ``k`` increases, the asymmetric coupling
``\sigma(q_1)`` activates strongly for ``q_1 > 0`` and weakens for ``q_1 < 0``, producing rich
anharmonic beating while conserving the total Hamiltonian ``H(q, p)``.

## Example

The example below integrates a parameter ensemble across increasing coupling strengths
``k \in \{0.0, 0.5, 0.75, 1.0, 2.0, 3.0, 4.0\}`` using `ImplicitMidpoint()` and plots the
resulting displacement ``q_1(t)`` for each value of ``k``:

```@example coupled_harmonic_oscillator
using GeometricIntegrators: integrate, ImplicitMidpoint
using GeometricProblems.CoupledHarmonicOscillator: hodeensemble, default_parameters
using CairoMakie

pars = default_parameters()
k_vals = [0.0, 0.5, 0.75, 1.0, 2.0, 3.0, 4.0]
params_collection = [merge(pars, (k = k_val,)) for k_val in k_vals]

ep = hodeensemble(; parameters = params_collection)
ensemble_solution = integrate(ep, ImplicitMidpoint())

t = collect(ensemble_solution.t)

fig = Figure(size = (860, 680))
for (idx, k_val) in enumerate(k_vals)
    ax = Axis(fig[idx, 1]; ylabel = "q₁", title = "k = $k_val", titlesize = 12)
    q₁ = collect(ensemble_solution.s[idx].q[:, 1])
    lines!(ax, t, q₁)
    if idx < length(k_vals)
        hidexdecorations!(ax; grid = false)
    else
        ax.xlabel = "t"
    end
end
fig
```

## Library Functions

```@docs
GeometricProblems.CoupledHarmonicOscillator
```

```@autodocs
Modules = [GeometricProblems.CoupledHarmonicOscillator]
Order   = [:constant, :type, :macro, :function]
```
