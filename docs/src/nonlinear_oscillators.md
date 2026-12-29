# Nonlinear Oscillators

One-dimensional anharmonic oscillators capture the essential physics of nonlinear restoring forces,
interatomic bonding potentials, and amplitude-dependent oscillation frequencies. This page covers
four canonical nonlinear oscillators implemented in `GeometricProblems.jl`:

* **Duffing oscillator**: cubic stiffness nonlinearity modelling buckled beams, stiffening/softening
  springs, and magneto-elastic oscillators (including a damped, harmonically forced variant).
* **Lennard-Jones oscillator**: interatomic pair potential combining short-range Pauli repulsion
  (``q^{-12}``) and long-range van der Waals dispersion attraction (``-q^{-6}``).
* **Mathews–Lakshmanan oscillator**: a non-separable nonlinear oscillator with position-dependent
  effective mass ``(1 + \lambda q^2)^{-1}`` arising in chiral Lagrangian models.
* **Morse oscillator**: an asymmetric anharmonic potential modelling diatomic molecular bond
  vibrations with a finite dissociation energy ``D``.

## Phase-Space Comparison

Integrating the default conservative Hamiltonian problem of each oscillator with the symplectic
`Gauss(2)` method shows their distinct anharmonic phase portraits:

```@example nonlinear_oscillators
using GeometricIntegrators: integrate, Gauss
using CairoMakie

import GeometricProblems.DuffingOscillator as duffing
import GeometricProblems.LennardJonesOscillator as lj
import GeometricProblems.MorseOscillator as morse
import GeometricProblems.MathewsLakshmananOscillator as ml

models = [("Duffing", duffing), ("Lennard-Jones", lj), ("Morse", morse), ("Mathews–Lakshmanan", ml)]

fig = Figure(size = (800, 700))
for (i, (name, m)) in enumerate(models)
    row = (i - 1) ÷ 2 + 1
    col = (i - 1) % 2 + 1
    ax = Axis(fig[row, col]; xlabel = "q", ylabel = "p", title = name)
    sol = integrate(m.hodeproblem(), Gauss(2))
    lines!(ax, sol.q[:, 1], sol.p[:, 1])
end
fig
```

## Duffing Oscillator

The Duffing oscillator models a mass ``m`` subject to a linear stiffness ``\alpha q`` and a cubic
nonlinear restoring force ``\beta q^3``—such as a flexible steel beam buckled between two magnets
or a nonlinear electrical resonator. When ``\alpha > 0, \beta > 0`` the potential is a single
hardening well; when ``\alpha < 0, \beta > 0`` it forms a symmetric double well with two stable
equilibria at ``q = \pm\sqrt{-\alpha / \beta}`` separated by an unstable saddle at ``q = 0``.
Adding linear damping ``\delta`` and harmonic driving ``\gamma \sin(\omega t)`` yields rich
subharmonic and chaotic dynamics.

```@docs
GeometricProblems.DuffingOscillator
```

With linear damping and harmonic forcing, `DuffingOscillator.odeproblem` integrates the
non-conservative double-well Duffing oscillator:

```@example duffing_damped_forced
using GeometricIntegrators: Gauss, integrate
using CairoMakie

import GeometricProblems.DuffingOscillator as duffing

sol = integrate(duffing.odeproblem(; timespan = (0.0, 50.0), timestep = 0.02), Gauss(2))

fig = Figure(size = (800, 350))
ax1 = Axis(fig[1, 1]; xlabel = "q", ylabel = "p", title = "Damped, forced phase portrait")
lines!(ax1, sol.q[:, 1], sol.q[:, 2])

ax2 = Axis(fig[1, 2]; xlabel = "t", ylabel = "state", title = "Time traces")
lines!(ax2, sol.t, sol.q[:, 1]; label = "q(t)")
lines!(ax2, sol.t, sol.q[:, 2]; label = "p(t)")
axislegend(ax2)

fig
```

```@autodocs
Modules = [GeometricProblems.DuffingOscillator]
Order   = [:constant, :type, :macro, :function]
```

## Lennard-Jones Oscillator

The Lennard-Jones oscillator models the relative radial motion of two neutral atoms interacting via
short-range repulsive overlap (``\propto q^{-12}``) and long-range van der Waals attraction
(``\propto -q^{-6}``). The steep repulsive wall at small ``q`` and shallow attractive tail at
large ``q`` produce strongly asymmetric oscillations around the equilibrium separation
``q_{\min} = 2^{1/6}\sigma``, with equation of motion
```math
m \ddot{q} = 24 \varepsilon \left[ 2 \frac{\sigma^{12}}{q^{13}} - \frac{\sigma^6}{q^7} \right] .
```

```@docs
GeometricProblems.LennardJonesOscillator
```

```@autodocs
Modules = [GeometricProblems.LennardJonesOscillator]
Order   = [:constant, :type, :macro, :function]
```

## Mathews–Lakshmanan Oscillator

The Mathews–Lakshmanan oscillator is a one-dimensional analogue of a nonlinear chiral field theory
whose kinetic energy carries a position-dependent effective mass ``(1 + \lambda q^2)^{-1}``.
Because ``H(q, p)`` is non-separable in ``q`` and ``p``, it tests geometric integrators beyond
separable potential systems while admitting exact harmonic-shaped periodic orbits
``q(t) = A \cos(\Omega t + \phi)`` with amplitude-dependent frequency
``\Omega = \omega / \sqrt{1 + \lambda A^2}``.

```@docs
GeometricProblems.MathewsLakshmananOscillator
```

```@autodocs
Modules = [GeometricProblems.MathewsLakshmananOscillator]
Order   = [:constant, :type, :macro, :function]
```

## Morse Oscillator

The Morse oscillator is a standard quantum- and classical-chemistry model for vibrational motion
of a diatomic molecule. Unlike the harmonic oscillator, its asymmetric potential approaches a
finite **dissociation plateau** ``V(q) \to D`` as the bond stretches (``q \to +\infty``) while
rising exponentially under compression (``q \to -\infty``), giving the equation of motion
```math
m \ddot{q} = -2 a D \left(1 - e^{-a(q - r_0)}\right) e^{-a(q - r_0)} .
```

```@docs
GeometricProblems.MorseOscillator
```

```@autodocs
Modules = [GeometricProblems.MorseOscillator]
Order   = [:constant, :type, :macro, :function]
```
