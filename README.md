# GeometricProblems.jl

*Collection of benchmark differential equation problems with geometric structure for
[GeometricIntegrators.jl](https://github.com/JuliaGNI/GeometricIntegrators.jl).*

[![Stable Docs](https://img.shields.io/badge/docs-stable-blue.svg)](https://juliagni.github.io/GeometricProblems.jl/stable)
[![Latest Docs](https://img.shields.io/badge/docs-latest-blue.svg)](https://juliagni.github.io/GeometricProblems.jl/latest)
[![License](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)
[![Build Status](https://github.com/JuliaGNI/GeometricProblems.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaGNI/GeometricProblems.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![codecov](https://codecov.io/gh/JuliaGNI/GeometricProblems.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaGNI/GeometricProblems.jl)
[![DOI](https://zenodo.org/badge/doi/10.5281/zenodo.3740036.svg)](https://doi.org/10.5281/zenodo.3740036)

GeometricProblems.jl provides 46 self-contained ODE, DAE, and SDE test-problem submodules built on
[GeometricEquations.jl](https://github.com/JuliaGNI/GeometricEquations.jl) and
[GeometricSolutions.jl](https://github.com/JuliaGNI/GeometricSolutions.jl) for use with
[GeometricIntegrators.jl](https://github.com/JuliaGNI/GeometricIntegrators.jl). The problems cover
a broad range of geometric structures:

- **Variational structure**: systems derived from regular or degenerate Lagrangians and an action
  principle (`iodeproblem`, `lodeproblem`, `deleproblem_midpoint`, `deleproblem_trapezoidal`).
- **Hamiltonian and Poisson structure**: canonical and non-canonical Hamiltonian systems with
  symplectic or Poisson brackets (`podeproblem`, `hodeproblem`, `poissonodeproblem`).
- **Invariants and constraints**: systems with conserved energy, angular momentum, or Casimirs,
  including differential-algebraic formulations (`daeproblem`, `pdaeproblem`, `hdaeproblem`,
  `idaeproblem`, `ldaeproblem`).
- **Volume preservation**: divergence-free flows such as `ABCFlow`.
- **Stochastic geometric structure**: stochastic differential equations with multiplicative noise
  such as `KuboOscillator` (`sdeproblem`, `psdeproblem`, `spsdeproblem`).

Each problem submodule bundles its problem and ensemble constructors (`odeproblem`, `sodeproblem`,
and the formulations above, together with `*ensemble` variants where applicable) with Hamiltonians,
Lagrangians, invariants, default parameters, and closed-form exact solutions where available.

See the [stable documentation](https://juliagni.github.io/GeometricProblems.jl/stable) or the
[latest documentation](https://juliagni.github.io/GeometricProblems.jl/latest) for mathematical
formulations, diagnostics, and API references.

## Installation

GeometricProblems.jl requires Julia 1.13 or later. Install it from the Julia REPL using `Pkg`:

```julia
using Pkg
Pkg.add("GeometricProblems")
```

## Quick Start

Load a problem submodule, construct a problem with custom initial conditions, parameters, and
timespan, and integrate it with [GeometricIntegrators.jl](https://github.com/JuliaGNI/GeometricIntegrators.jl):

```julia
using GeometricProblems.HarmonicOscillator
using GeometricIntegrators

params = default_parameters()
prob = hodeproblem([0.5], [0.0]; timespan = (0.0, 10.0), timestep = 0.05, parameters = params)
sol = integrate(prob, Gauss(1))
ref = exact_solution(prob)

h0 = hamiltonian(sol.t[0], sol.q[0], sol.p[0], params)
h1 = hamiltonian(sol.t[end], sol.q[end], sol.p[end], params)
```

## Example Problems

- ABC Flow (`ABCFlow`)
- Chaplygin Sleigh (`ChaplyginSleigh`)
- Coupled Harmonic Oscillator (`CoupledHarmonicOscillator`)
- Cylinder Wake (`CylinderWake`)
- Damped Oscillators
  - Damped Linear Oscillator (`DampedLinearOscillator`)
  - Damped Cubic Oscillator (`DampedCubicOscillator`)
  - Damped Nonlinear Oscillator (`DampedNonlinearOscillator`)
- Fermi–Pasta–Ulam Problem (`FermiPastaUlam`)
- Guiding Center Dynamics in 4D (`GuidingCenter4d`, `GuidingCenter4dBoozer`)
- Harmonic Oscillator (`HarmonicOscillator`)
- Heavy Top (`HeavyTop`)
- Hénon–Heiles System (`HenonHeilesPotential`)
- Hopf Normal Form (`HopfNormalForm`)
- Hyperbolic System (`HyperbolicSystem`)
- Inner Solar System (`InnerSolarSystem`)
- Kepler Problem (`KeplerProblem`)
- Kubo Oscillator (`KuboOscillator`)
- Linear Wave Equation (`LinearWave`)
- Lorenz Attractor in 3D (`LorenzAttractor`)
- Lotka–Volterra in 2D (`LotkaVolterra2d`, `LotkaVolterra2dSymmetric`, `LotkaVolterra2dSingular`, `LotkaVolterra2dGauge`)
- Lotka–Volterra in 3D (`LotkaVolterra3d`)
- Lotka–Volterra in 4D (`LotkaVolterra4d`, `LotkaVolterra4dLagrangian`)
- Massless Charged Particle (`MasslessChargedParticle`, `MasslessChargedParticleSingular`)
- Nonlinear Oscillators
  - Duffing Oscillator (`DuffingOscillator`)
  - Lennard-Jones Oscillator (`LennardJonesOscillator`)
  - Mathews–Lakshmanan Oscillator (`MathewsLakshmananOscillator`)
  - Morse Oscillator (`MorseOscillator`)
  - Uncoupled Nonlinear Oscillator (`UncoupledNonlinearOscillator`)
  - Van der Pol Oscillator (`VanDerPolOscillator`)
- Outer Solar System (`OuterSolarSystem`)
- Pendulum
  - Mathematical Pendulum (`Pendulum`)
  - Double Pendulum (`DoublePendulum`)
  - Perturbed Pendulum (`PerturbedPendulum`)
  - Perturbed Pendulum (time-dependent) (`PerturbedPendulumTimeDependent`)
  - Spring Pendulum (`SpringPendulum`)
- Planar Point Vortices (`PointVortices`, `PointVorticesLinear`)
- Rigid Body (`RigidBody`)
- Three-Body Problem (`ThreeBody`)
- Toda Lattice (`TodaLattice`)

### Related Packages

See [ChargedParticleDynamics.jl](https://github.com/JuliaPlasma/ChargedParticleDynamics.jl) for

- Charged Particle Motion in various electromagnetic fields,
- Pauli Particle Dynamics in various electromagnetic fields,
- Guiding Center Dynamics in various magnetic fields,
- Gyrokinetic Dynamics in various magnetic fields.

See [GeometricExamples.jl](https://github.com/JuliaGNI/GeometricExamples.jl) for
example scripts that run these problems with the integrators implemented in
[GeometricIntegrators.jl](https://github.com/JuliaGNI/GeometricIntegrators.jl).

## Diagnostics and Extensions

### Diagnostics and Plotting (Makie)

The `GeometricProblems.Diagnostics` submodule exports generic diagnostic plotting functions for
energy and invariant error/drift, constraint error, Lagrange multipliers, and time-step
convergence:

- `plot_energy_error`, `plot_energy_drift`
- `plot_invariant_error`, `plot_invariant_drift`
- `plot_constraint_error`, `plot_lagrange_multiplier`
- `plot_convergence`, `plot_order`

Loading `Makie` (or a backend such as `CairoMakie`) activates 10 optional package extensions:
`DiagnosticsPlots` for the generic diagnostic functions above, and 9 problem-specific plotting
extensions (`GuidingCenter4dPlots`, `HarmonicOscillatorPlots`, `LorenzAttractorPlots`,
`LotkaVolterra2dPlots`, `LotkaVolterra3dPlots`, `LotkaVolterra4dPlots`,
`MasslessChargedParticlePlots`, `PendulumPlots`, and `PointVorticesPlots`) providing phase
portraits, solution traces, and Hamiltonian visualizations:

```julia
using GeometricProblems.LotkaVolterra2d
using GeometricProblems.Diagnostics
using GeometricIntegrators
using CairoMakie

sol = integrate(odeproblem(), Gauss(1))
plot_energy_error(sol)
```

### Poincaré Invariants

Loading `PoincareInvariants` activates 3 optional package extensions
(`GuidingCenter4dPoincareInvariants`, `LotkaVolterra2dPoincareInvariants`, and
`MasslessChargedParticlePoincareInvariants`). Each extension attaches `poincare_invariant_1st` and
`poincare_invariant_2nd` to the corresponding problem submodules to construct `FirstPI` and
`SecondPI` over their degenerate Lagrangian one- and two-forms.

### Initial-Condition Helpers

Top-level spline-based bump initial-condition helpers `GeometricProblems.compute_initial_condition`
and `GeometricProblems.compute_initial_condition2` construct parameterized initial data for
spatially discretized problems such as `LinearWave` and `TodaLattice`.

## References

If you use GeometricProblems.jl in your work, cite this repository via its Zenodo DOI
([10.5281/zenodo.3740036](https://doi.org/10.5281/zenodo.3740036)) and
[GeometricIntegrators.jl](https://github.com/JuliaGNI/GeometricIntegrators.jl):

```bibtex
@misc{Kraus:2020:GeometricIntegratorsRepo,
  title={GeometricIntegrators.jl: Geometric Numerical Integration in Julia},
  author={Kraus, Michael},
  year={2020},
  howpublished={\url{https://github.com/JuliaGNI/GeometricIntegrators.jl}},
  doi={10.5281/zenodo.3648325}
}
```

## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup and git
hooks.
