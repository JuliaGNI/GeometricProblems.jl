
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


See [ChargedParticleDynamics.jl](https://github.com/JuliaPlasma/ChargedParticleDynamics.jl) for

- Charged Particle Motion in various electromagnetic Fields,
- Pauli Particle Dynamics in various electromagnetic Fields,
- Guiding Center Dynamics in various magnetic fields,
- Gyrokinetic Dynamics in various magnetic fields.


See [GeometricExamples.jl](https://github.com/JuliaGNI/GeometricExamples.jl) for
example scripts that run these problems with the integrators implemented in
[GeometricIntegrators.jl](https://github.com/JuliaGNI/GeometricIntegrators.jl).


## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup and git
hooks.
