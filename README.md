
# GeometricProblems.jl

*Collection of example problems with interesting geometric structure for
[GeometricIntegrators.jl](https://github.com/JuliaGNI/GeometricIntegrators.jl).*

[![Stable Docs](https://img.shields.io/badge/docs-stable-blue.svg)](https://juliagni.github.io/GeometricProblems.jl/stable)
[![Latest Docs](https://img.shields.io/badge/docs-latest-blue.svg)](https://juliagni.github.io/GeometricProblems.jl/latest)
[![License](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)
[![Build Status](https://github.com/JuliaGNI/GeometricProblems.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaGNI/GeometricProblems.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![codecov](https://codecov.io/gh/JuliaGNI/GeometricProblems.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaGNI/GeometricProblems.jl)
[![DOI](https://zenodo.org/badge/doi/10.5281/zenodo.3740036.svg)](https://doi.org/10.5281/zenodo.3740036)


#### Example Problems

- ABC Flow (`ABCFlow`)
- Chaplygin Sleigh (`ChaplyginSleigh`)
- Coupled Harmonic Oscillator (`CoupledHarmonicOscillator`)
- Cylinder Wake (`CylinderWake`)
- Damped Oscillators
  - Damped Linear Oscillator (`DampedLinearOscillator`)
  - Damped Cubic Oscillator (`DampedCubicOscillator`)
  - Damped Nonlinear Oscillator (`DampedNonlinearOscillator`)
- Fermi–Pasta–Ulam Problem (`FermiPastaUlam`)
- Guiding-Centre Dynamics in 4D (`GuidingCenter4d`, `GuidingCenter4dBoozer`)
- Harmonic Oscillator (`HarmonicOscillator`)
- Harper Chain (`HarperChain`)
- Heavy Top (`HeavyTop`)
- Hénon–Heiles System (`HenonHeilesPotential`)
- Hénon–Heiles System with Position-Dependent Mass (`HenonHeilesVariableMass`)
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
  - Nonseparable Oscillator (`NonseparableOscillator`)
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


See [ChargedParticleDynamics.jl](https://github.com/JuliaPlasma/ChargedParticleDynamics.jl) for

- Charged Particle Motion in various electromagnetic Fields,
- Pauli Particle Dynamics in various electromagnetic Fields,
- Guiding Center Dynamics in various magnetic fields,
- Gyrokinetic Dynamics in various magnetic fields.


See [GeometricExamples.jl](https://github.com/JuliaGNI/GeometricExamples.jl) for
example scripts that run these problems with the integrators implemented in
[GeometricIntegrators.jl](https://github.com/JuliaGNI/GeometricIntegrators.jl).


## Development

### Git hooks

Two hooks live in `.githooks`. They are **not active in a fresh clone** — `core.hooksPath` is local
configuration and does not travel with a push — so enable them once per clone:

```sh
git config core.hooksPath .githooks
```

**`pre-commit`** acts on **staged `.jl` files only**, and exits immediately when a commit stages
none, so a documentation- or workflow-only commit is not slowed down by it:

- **JuliaFormatter `--check`**, honouring this repository's own `.JuliaFormatter.toml` — **blocks**
  the commit. Formatting is mechanical and always fixable.
- **`fatou lint`**, when `fatou` is installed — **advisory only**, and deliberately so: its
  `unused-import` rule does not follow `include`, so it flags the load-bearing imports of every
  module file.
- **`using <Package>`**, which catches a syntax error or a broken `include` — **blocks**.

**`pre-push`** runs the full test suite with `--check-bounds=auto`, but **only when pushing to
`main` or `master`**; a topic branch is left to CI. It prints nothing for **10–30 minutes**, which
looks exactly like a network hang and is not one. If you do interrupt it, check for an orphaned
Julia process that the killed hook left behind.

Either hook can be bypassed for a single command with `--no-verify`, for a change you know it does
not apply to:

```sh
git commit --no-verify
git push --no-verify
```

The hooks are generated from one shared copy and are byte-identical across the related
repositories, so edit them there rather than here — a local edit is silently undone by the next
install.
