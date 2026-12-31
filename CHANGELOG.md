# Changelog

All notable changes to GeometricProblems.jl are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Categories: **Bug fixes** = code defects (typos, wrong API calls, crashes, bad indices);
**Model fixes** = corrections to a model's mathematical/physical formulation; **Added**;
**Changed**; **Documentation**; **Tests**; **Repository hygiene**.

> Development notes for the 0.7.0 correctness audit — the original findings report, its
> remediation plan and the execution log — are archived under [`docs/dev/`](docs/dev/).

## [0.11.2] — 2026-12-31

### New Features

- **Add `FermiPastaUlam`, `InnerSolarSystem`, `HeavyTop`, and `ChaplyginSleigh`, complete missing problem docs, and update `README.md`.**
  - `FermiPastaUlam` implements the Hairer–Lubich–Wanner (Ch. I.5.1) stiff harmonic-plus-quartic spring chain of $2m$ particles with `hodeproblem`, `hodeensemble`, `lodeproblem`, and `odeproblem` constructors backed by zero-allocation vector fields, plus `stiff_energy`, `stiff_energies`, `total_stiff_energy`, and `initial_condition`.
  - `InnerSolarSystem` implements the five-body gravitational model of the Sun, Mercury, Venus, Earth–Moon barycenter, and Mars at J2000.0 with `hodeproblem` and `lodeproblem` constructors backed by hand-written zero-allocation vector fields by default, an optional `symbolic = true` EulerLagrange cross-check, and `angular_momentum`.
  - `HeavyTop` implements the $\mathfrak{se}(3)^*$ Lie–Poisson Euler–Poisson equations in body coordinates $(\Pi, \Gamma)$ with `poissonodeproblem`, `odeproblem`, `odeensemble`, `hamiltonian`, Casimirs `casimir_norm` and `casimir_dot`, `∇H!`, and `poisson_action!`.
  - `ChaplyginSleigh` implements the nonholonomic Chaplygin sleigh as a 5D `odeproblem`/`odeensemble` on $(x, y, \theta, v, \omega)$ and constrained Lagrange–d'Alembert `daeproblem` and `pdaeproblem` formulations with `constraint`, `consistent_momenta`, and `consistent_multiplier` (used to derive consistent defaults from `parameters` when initial momenta or multipliers are omitted).
  - Adds documentation pages with runnable CairoMakie examples for all four new problems and `PerturbedPendulum`, replaces the placeholder pages for `HenonHeilesPotential` and `OuterSolarSystem`, syncs `docs/src/index.md` with `docs/make.jl`, and replaces the `README.md` checkbox list with a plain list of all implemented problem modules.

- **Two new problem modules, `SpringPendulum` and `PerturbedPendulumTimeDependent`**, each with a
  Hamiltonian form (`hodeproblem`) and a Lagrangian form (`lodeproblem`), and a page in the manual.
  `SpringPendulum` is a point mass on a spring under gravity, in cartesian coordinates, with the
  parameters `(m, l, g, K)`; its energy is conserved. `PerturbedPendulumTimeDependent` is
  `PerturbedPendulum` with the phase `ϕ + Ω t` in place of the constant `ϕ`, with the parameters
  `(ω, ϵ, ϕ, Ω)`; its energy is not conserved. `PerturbedPendulum` itself does not change. Both
  modules compute in `Float32` when the state, the time, the step and the parameters are `Float32`.

### Changed

- **Expand problem documentation with physics descriptions, governing equations, and runnable CairoMakie examples across 27 manual pages.**
  - Adds missing physics context and governing equations to `abc_flow.md`, `coupled_harmonic_oscillator.md`, `cylinder_wake.md`, `damped_cubic_oscillator.md`, `damped_linear_oscillator.md`, `hopf_normal_form.md`, `hyperbolic_system.md`, `kubo_oscillator.md`, `lorenz_attractor.md`, `lotka_volterra_4d.md`, `point_vortices.md`, `three_body_problem.md`, and `van_der_pol_oscillator.md`, adds missing `@docs` blocks to `lorenz_attractor.md`, `lotka_volterra_4d.md` (including `LotkaVolterra4dLagrangian`), and `point_vortices.md`, and moves `kubo_oscillator.md`'s existing `@docs` block under `## Library Functions`.
  - Enriches physics explanations, explicit equations of motion, and Casimir / invariant formulas in `guiding_center_4d.md`, `henon_heiles.md`, `inner_solar_system.md`, `lotka_volterra_2d.md`, `lotka_volterra_3d.md`, `massless_charged_particle.md`, `nonlinear_oscillators.md`, `outer_solar_system.md`, `perturbed_pendulum.md`, `point_vortices_linear.md`, `rigid_body.md`, `toda_lattice.md`, and `uncoupled_nonlinear_oscillator.md`.
  - Converts hidden `@eval` trajectory plotting blocks to visible `@example` blocks in `coupled_harmonic_oscillator.md`, `guiding_center_4d.md`, `harmonic_oscillator.md`, `lotka_volterra_2d.md`, and `massless_charged_particle.md`, and adds classic literature references to `GeometricProblems.bib`.
  - Removes a spurious `\frac{1}{2}` factor from the `LotkaVolterra4dLagrangian` module docstring so the documented Lagrangian matches `K(x, v, A, B)` and the equations on `lotka_volterra_4d.md`.

## [0.11.1] — 2026-12-29

### New Features

- **Six dissipative and dynamical-system benchmark modules are added**:
  `DampedLinearOscillator`, `CylinderWake`, `HyperbolicSystem`, `DampedCubicOscillator`,
  `VanDerPolOscillator`, and `HopfNormalForm`. Each provides `default_parameters(T)`,
  `odeproblem`, `DEFAULT_TIMESPAN`, `DEFAULT_TIMESTEP`, unit tests, and a documentation page with
  live `CairoMakie` plots. `DampedLinearOscillator` and `HyperbolicSystem` also provide closed-form
  `exact_solution` helpers, and `HopfNormalForm` registers `bifurcation_parameter` as an invariant.
- **`DuffingOscillator` gains `odeproblem` and `default_ode_parameters`** for the linearly damped
  and harmonically forced first-order system (`δ` and `γ` default to zero so passing
  `default_parameters()` recovers the conservative Hamiltonian flow, while `hodeproblem`,
  `lodeproblem`, and their ensembles remain unchanged).
- **`KeplerProblem` and `UncoupledNonlinearOscillator` are added**, with hand-written
  zero-allocation problem constructors (`hodeproblem`, `hodeensemble`, `lodeproblem`, `odeproblem`),
  exact invariants (`hamiltonian`, `angular_momentum`, `angular_momentum_norm`, `runge_lenz`, and
  per-mode energies), tests, and documentation pages with `CairoMakie` plots.
- **`TodaLattice` adds `periodic::Bool = true`** to `potential`, `∇V!`, `hamiltonian`,
  `lagrangian`, `hamiltonian_system`, `lagrangian_system`, `hodeproblem`, `hodeensemble`,
  `lodeproblem`, and `lodeensemble` for open (non-periodic) Toda chains.
- **`PointVorticesLinear` generalises to arbitrary $N \ge 2$ vortices** via
  `parameters = (Γ = ...)` while keeping all 2-vortex defaults backward-compatible, and adds
  `poisson_matrix`, `poissonodeproblem` (`PoissonODEProblem`), and canonical Darboux `hodeproblem`
  ($Q_i = y_i$, $P_i = \Gamma_i x_i$).
- **`DampedNonlinearOscillator` (metriplectic/GENERIC) and `RigidBody` Lie–Poisson formulations
  are added**: `DampedNonlinearOscillator` provides `hamiltonian`, `entropy`, `∇H!`, `∇S!`,
  `poisson_matrix`, `metric_matrix`, `metric_action!`, `metriplecticodeproblem`, and `odeproblem`;
  `RigidBody` adds `hamiltonian`, `casimir`, `∇H!`, `poisson_action!`, and `poissonodeproblem`
  while keeping `odeproblem` and `odeensemble` backward-compatible.

### Changed

- **Compatibility floors raised**: `[compat] GeometricEquations` is raised from `"0.21.9"` to
  `"0.21.11"` (for `PoissonODEProblem` and `MetriplecticODEProblem`), and `[compat] EulerLagrange`
  is raised from `"0.5.2"` to `"0.5.4"` (for compatibility with `Symbolics 7.56.4+`).

## [0.11.0] — 2026-12-26

### Breaking Changes

- **The pre-0.4 Poincaré-invariant names are removed** from the four Lotka-Volterra 2d modules
  (`LotkaVolterra2d`, `LotkaVolterra2dGauge`, `LotkaVolterra2dSingular`,
  `LotkaVolterra2dSymmetric`): `ode_poincare_invariant_1st` and `iode_poincare_invariant_1st`,
  which were exported, and `ode_loop` and `iode_loop`. In 0.10 every call of them threw
  `UndefVarError`, because they called names that PoincareInvariants 0.5 and this package no
  longer define. Use `poincare_invariant_1st(N)` with `PIEnsembleProblem`, `integrate` and
  `compute!` instead.

### Changed

- **Julia 1.13 is required**, from 1.12. On Julia 1.12, Pkg keeps GeometricProblems 0.10.
- **The tests run on GeometricIntegrators 0.21 and GeometricIntegratorsBase 0.8**, and the floors
  follow what 0.21 requires: `julia = "1.13"`, `GeometricEquations = "0.21.9"`,
  `GeometricSolutions = "0.7.4"` and `PoincareInvariants = "0.5.3"` (the first release that
  accepts GeometricSolutions 0.7) in `Project.toml`, and `ForwardDiff = "1.4"` in
  `test/Project.toml`. GeometricIntegratorsBase 0.8 reports a failed nonlinear solve itself, from
  its own module, so the log filter of `test/helpers/integrate_quietly.jl` moves from
  `:SimpleSolvers` to `:GeometricIntegratorsBase`; under 0.8 the old filter matches nothing, so
  every silence assertion would pass vacuously. The positive control in
  `test/three_body_problem.jl` now also checks that each message is the run loop's and that the run
  ends with `MaxIters`, and a second control checks that a warning of another module raised inside
  `integrate` reaches the enclosing logger and is not taken for a solver message. Four
  `ImplicitMidpoint` runs of `LinearWave` warn at round-off under the default `f_abstol`; their
  silence assertions are marked broken (KI-9, JuliaGNI/GeometricIntegratorsBase.jl#88).
- **GeometricSolutions 0.8 is accepted** (`[compat] GeometricSolutions = "0.7.4, 0.8"`, from
  `"0.7.4"`). The one breaking change of 0.8 is that `TimeSeries` loses the type parameter `N`, its
  number of steps. The methods of this package name at most the first parameter, `TimeSeries{T}`,
  so they dispatch as before, and no code changes.
- **The tests and the manual accept GeometricIntegrators 0.22**: `"0.21"` becomes `"0.21, 0.22"` in
  `test/Project.toml` and `docs/Project.toml`, and both environments resolve to 0.22.0. Neither uses
  a method that 0.22 removes or changes in its signature, so no code changes. 0.22 also changes the
  solver options of a projected method that is given some of them; every projected method here runs
  with the default options, which stay the same.

### Documentation

- **The manual builds against GeometricIntegrators 0.21 and GeometricIntegratorsBase 0.8**, the
  releases that the tests run on. `docs/Project.toml` capped them at 0.20 and 0.7, so the manual
  showed the output of an older release; its `julia` bound is now `"1.13"` too. The linear-wave
  example passes `f_abstol = 1e-11`, because its solver residual stalls at round-off above the
  default tolerance. That default is the same in 0.7, which gives no warning, but the run loop of
  0.8 warns (KI-9). Two figures change, both at round-off: the constraint error in
  `docs/src/diagnostics.md` and that of the projected run in
  `docs/src/massless_charged_particle.md`.
- **The massless charged particle page has a section on the constraint `p = ϑ(q)`** of its
  degenerate Lagrangian. It integrates `lodeproblem` over 1000 steps with `VPRKGauss(2)` and with
  `MidpointProjection(VPRKGauss(2))`, plots `p - ϑ(q)` of each run and prints its largest absolute
  entry.

### Tests

- **All fourteen zero-allocation assertions read through `min_allocated` in
  `test/helpers/allocations.jl`**, replacing the single-reading `@allocated` wrappers in
  `test/helpers/guiding_center_4d_checks.jl` (thirteen assertions covering `GuidingCenter4d` and
  `GuidingCenter4dBoozer`) and `test/lotka_volterra_4d.jl` (one assertion evaluated in `Float32`
  and `Float64`). Taking the minimum of five warm readings after one warm-up call filters sporadic
  runtime or cross-thread allocation spikes while keeping zero-overhead function barriers. Positive
  controls verify that the barrier reports real allocations, and unit checks cover warm-up
  exclusion, spike rejection, explicit reading counts and keyword forwarding.
- **`test/quality/explicit_imports.jl`** runs `ExplicitImports.test_explicit_imports` on
  `GeometricProblems` and all thirteen `Makie` and `PoincareInvariants` extensions in the `core`
  group, with named `ignore` lists for non-public upstream symbols. `ExplicitImports = "1.15"` is
  added to `test/Project.toml`.

## [0.10.4] — 2026-12-11

### Added

- **`GuidingCenter4d`: guiding-centre dynamics in an axisymmetric tokamak, in Cartesian
  coordinates**, a degenerate Lagrangian in four dimensions whose one-form is *not* polarised. The
  state is `q = (x₁, x₂, x₃, u)`, the one-form `ϑ = (A + u b, 0)` and the Hamiltonian
  `H = u²/2 + μ|B|`, with the analytic field `B = B₀R₀/R² (-x₂, x₁, 0) + B₀/(qₛR²) (-x₁x₃, -x₂x₃, R(R - R₀))`
  and the vector potential `A = B₀r²/(2qₛR²) (-x₂, x₁, 0) - B₀R₀ ln(R/R₀) e₃`. Only `ϑ₄` vanishes,
  every `bᵢ` and `B*ᵢ` is nonzero, and `det Ω = (B*∥)²`. The energy and the canonical toroidal
  momentum `P_ζ = x₁ϑ₂ - x₂ϑ₁` are exact invariants. The defaults, `B₀ = 20`, `R₀ = 1`, `qₛ = 2`,
  `μ = 0.05` and `q₀ = (1.1, 0.47, 0.15, 0.3)`, give a trapped orbit with four bounce periods in
  `t ∈ [0, 100]`, `R ≥ 1.14` and `B*∥/|B| ∈ [0.98, 1.04]`.
- **`GuidingCenter4dBoozer`: the polarised twin, in Boozer (White–Chance) coordinates**
  `q = (θ, ζ, ψ, ρ∥)`, with `ϑ = (ψ + ρ∥I(ψ), -ψ_p(ψ) + ρ∥g(ψ), 0, 0)`,
  `H = ρ∥²B²/2 + μB` and `B = B₀(1 - ε√(2ψ) cos θ)`. The safety factor is
  `qₛ(ψ) = qₛ₀ + qₛ₁ψ`, the toroidal current `I = I₁ψ` and the poloidal current `g = g₀`, so
  `det Ω = (det Θ_y)²` with `det Θ_y = (1 + ρ∥I₁)g₀ + I₁ψ/qₛ(ψ)`. The energy and `p_ζ = ϑ₂` are
  exact invariants. The defaults, `B₀ = 1`, `ε = 0.1`, `qₛ₀ = 1.5`, `qₛ₁ = 0.5`, `I₁ = 0.1`,
  `g₀ = 1`, `μ = 0.01` and `q₀ = (0.3, 0.2, 2.0, 0.5)`, give a passing orbit with `ψ ∈ [1.60, 2.02]`.
- Both modules provide `odeproblem`, `iodeproblem`, `lodeproblem`, `idaeproblem`,
  `idaeproblem_spark` and `ldaeproblem`, the invariants `(h = hamiltonian, pζ = toroidal_momentum)`,
  `compute_energy_error`, `compute_toroidal_momentum_error` and `compute_momentum_error`, and
  `f_loop`/`f_surface` on a plane where `ω` does not vanish: `(x₁, u)` and `(θ, ψ)`. Their
  in-place functions allocate nothing; the exported `ϑ`, `dϑ`, `dH`, `velocity`, `ω` and `B_star`
  return arrays.
- **Two extensions, `GuidingCenter4dPlots` (Makie) and `GuidingCenter4dPoincareInvariants`
  (PoincareInvariants)**, give both modules `plot_solution`, `plot_phase_portrait` and
  `plot_traces` (the poloidal projection, the four state components, and the relative errors of
  the energy and the toroidal momentum), and `poincare_invariant_1st`/`_2nd` as `FirstPI{DT, 4}`
  and `SecondPI{DT, 4}`.

### Tests

- **`test/guiding_center_4d.jl` and `test/guiding_center_4d_boozer.jl`** check every hand-coded
  derivative (`∂ϑᵢ/∂qⱼ`, `∇H`, `f = ∂L/∂q`, `g`, `ḡ`, `ψ`) against ForwardDiff at `q₀` and along
  the reference orbit, `Ωᵀ = -Ω`, `Ω q̇ = -∇H` and `det Ω > 0`; the field against the
  specification and `∇ × A = B`; the structure that separates the two (one vanishing component and
  no affine pair against the block form `[0 Θ_y; -Θ_yᵀ 0]`); `H` and `P_ζ` to `1e-11` over
  `t ∈ [0, 100]` with `Gauss(4)` at `h = 0.01`; the first Poincaré invariant against an independent
  quadrature, and against the second over the disc the loop bounds (Stokes' theorem); and that each
  problem form reproduces the ODE solution. `VPRKGauss(2)` converges at second order on both
  problems, with error constants more than three orders of magnitude apart. Every in-place
  function of both problems allocates 0 bytes, with a `Float64` and with a ForwardDiff `Dual`
  state, and the in-place vector field and symplectic matrix equal the array-valued `velocity` and
  `ω`.
- `integration/lode_wiring.jl`, `integration/plots.jl` and `integration/poincare_invariants.jl`
  cover the new constructors, plot recipes and extension.
- **`scripts/verify_guiding_center_4d_field.jl`** checks `∇ × A = B`, the closed form of `|B|`,
  `det Ω = (B*∥)²` and `det Ω = (det Θ_y)²` over the parameter domain. Symbolics reduces the first
  two components of `∇ × A - B` and both Boozer identities to zero; the third component, `|B|`
  and `det Ω = (B*∥)²` hold to `1e-15` at random points of the domain.

## [0.10.3] — 2026-12-04

### Bug fixes

- **LotkaVolterra2d's `daeproblem` defaults `λ₀` to the two components of its constraint**, `zeros(eltype(q₀), 2)`. The default was `zero(q₀)`, with the four components of the state `(q, v)`, while `lotka_volterra_2d_ϕ_dae` has two and `lotka_volterra_2d_u_dae` reads only `λ[1:2]`. A projection method then solved for two multipliers that no equation determines: `integrate(daeproblem(), SymmetricProjection(Gauss(1)))` threw `SingularException`. LotkaVolterra2dGauge, LotkaVolterra2dSingular and LotkaVolterra2dSymmetric include the same constructor and get the same fix. The other DAE constructors of the package already match their constraints.

### Changed

- **The `GeometricBase` floor rises from 0.15.0 to 0.15.5** (compat only, no change of behaviour). GeometricIntegrators 0.20, the floor of the test environment, requires GeometricBase 0.15.5, so no lower 0.15.x resolves together with the tests.

### Tests

- **`test/lotka_volterra_2d.jl` checks that the default `λ₀` of `daeproblem` has as many components as `ϕ` writes and keeps the element type of `q₀`, and that `SymmetricProjection(Gauss(1))` integrates it with two multipliers and `ϕ` at round-off at every step.** On the old default the length check fails (4 against 2) and the integration throws `SingularException`. A `@test` compares the integration with the ODE solution of `Gauss(8)`: the relative error is 5.7e-3, under the bound 2e-2.
- **The test environment requires GeometricIntegrators 0.20** (`[compat] GeometricIntegrators = "0.20"` in `test/Project.toml`), the first release whose `SymmetricProjection` and `MidpointProjection` default to `R∞ = 1` on a `DAEProblem`. Earlier releases take `R∞ = −1` from the `Gauss(1)` tableau, and the projection of `LotkaVolterra2d.daeproblem` then stays at its initial state, with a relative error of 0.69 against the ODE solution; the comparison above fails on 0.18.6 and 0.19. The comparison is therefore a `@test`, and KI-7 leaves `KNOWN_ISSUES.md`; relates to JuliaGNI/GeometricIntegrators.jl#293. GeometricIntegrators 0.20 requires GeometricIntegratorsBase 0.7.2, so the test floor of GeometricIntegratorsBase rises from 0.6.9 to 0.7.2. The docs and examples environments accept GeometricIntegrators 0.20 beside their earlier bounds.

## [0.10.2] — 2026-11-20

### Changed

- **LotkaVolterra4d's `ϑ(Θ, t, q)` is `@inline`**, so a stage residual can write the one-form into an `MVector` without a heap allocation. `lotka_volterra_4d_ϑ`, the `ϑ` of the IODE, LODE, IDAE and LDAE problems, forwards `Θ` to `ϑ(Θ, t, q)`; `@inline` at the caller's call site reaches only that forwarding call, and the method behind it was not inlined, so the `MVector` escaped to the heap: 32 B per call in `Float32` and 48 B in `Float64` with `SVector` arguments. A kernel without a device heap, such as KernelAbstractions' `CPU()` backend, then fails on the residual. The values are unchanged. GeometricSolvers' device benchmark runs the implicit-midpoint residual of `iodeproblem()` in such a kernel.

### Tests

- **`test/lotka_volterra_4d.jl` asserts that writing `ϑ` into an `MVector` through `lotka_volterra_4d_ϑ` allocates nothing**, in `Float32` and `Float64`, and that the values equal those of `ϑ(t, q)`. The allocation assertion fails without the `@inline` (32 B and 48 B). The test environment gains StaticArrays, with the floor `1.9.13` (`[compat] StaticArrays = "1.9.13"`), because every SimpleSolvers 0.14.x, which the GeometricIntegrators and GeometricIntegratorsBase floors pull in, requires 1.9.13 or later; no lower StaticArrays resolves at the floors.

## [0.10.1] — 2026-11-14

### Bug fixes

- **The shadow Hamiltonian of `examples/harmonic_oscillator.jl` has the right second-order term.** `_H̃2` was `(k² q² + p²) / 12`, and the second-order term of `H = p²/(2m) + k q²/2` is `(k² q² / m + k p² / m²) / 12`. `_H̃1` gains the factor `1/m` as well. At the default `m = 1` that factor changes nothing. Measured on the example's integrator, the spread of `H̃` along a trajectory falls by a factor 8 when the step halves with the corrected term, and by a factor 4 with the old one, so the old term left an error of the order of the step squared. The script `scripts/verify_symplectic_euler_shadow_hamiltonian.jl` runs the check for `m = 1` and `m = 2.5`, with the opposite sign as a control that fails.

### Changed

- **The examples follow the letters of GeometricIntegrators 0.19.** `examples/Project.toml` bounds `GeometricIntegrators = "0.19"`. GeometricIntegrators 0.19 and GeometricIntegratorsBase 0.7 follow Leimkuhler and Reich, *Simulating Hamiltonian Dynamics* (2004), and exchange the meaning of `SymplecticEulerA` and `SymplecticEulerB`: A evaluates at `(q_{n+1}, p_n)` and B at `(q_n, p_{n+1})`. The shadow Hamiltonian `H̃` in `examples/harmonic_oscillator.jl`, which belonged to the method called B, belongs to A, and the script plots it with the A run. The calls keep their names, so each call now runs the method that the other name ran before. `KNOWN_ISSUES.md` KI-5 states what has run and KI-6 records `examples/pendulum.jl`.
- **The NaNMath floor is 1.1.2** (`[compat] NaNMath = "1.1.2"`, from `"1"`), because no lower 1.x can be installed: the EulerLagrange floor 0.5.2 requires Symbolics 7, which requires SymbolicUtils 4.3.0 or later, and every SymbolicUtils 4.x requires NaNMath 1.1.2 or later. The upper bound stays below 2.0. The CI Downgrade job failed its `forcedeps` check on this entry.
- **The Makie floor of the plot extensions is 0.24** (`[compat] Makie = "0.24"`, from `"0.21, 0.22, 0.23, 0.24"`), because the tests load the extensions with CairoMakie 0.15, and every CairoMakie 0.15.x requires Makie 0.24, so no lower Makie can be resolved with the test project. The CI Downgrade job failed its `forcedeps` check on this entry.
- **GeometricSolutions 0.7 is accepted** (`[compat] GeometricSolutions = "0.6.6, 0.7"`, from `"0.6.6"`). The one breaking change of 0.7, a fifth type parameter `tsType` of `EnsembleSolution`, does not reach this package: its only use, `exact_solution` in `src/harmonic_oscillator.jl`, calls the constructor `EnsembleSolution(probs)` and names no type parameters.

### Tests

- **The test floors of ForwardDiff and GeometricIntegrators are 0.10.36 and 0.18.6** (`test/Project.toml`, from `"0.10, 1"` and `"0.18"`). Symbolics 7, which the EulerLagrange floor 0.5.2 requires, accepts no ForwardDiff 0.10 below 0.10.36, and GeometricIntegrators 0.18.0 to 0.18.5 require GeometricBase 0.14, while the root floor is GeometricBase 0.15. The CI Downgrade job resolves both projects together and failed its `forcedeps` check on these entries.
- **The tests and the docs accept GeometricIntegrators 0.19 and GeometricIntegratorsBase 0.7** (`test/Project.toml` `"0.18.6, 0.19"` and `"0.6.9, 0.7"`, from `"0.18"`, whose floor the entry above raises, and `"0.6.9"`; `docs/Project.toml` `"0.18, 0.19"` and `"0.6.9, 0.7"`, from `"0.18"` and `"0.6.9"`). Only GeometricIntegrators 0.19.1 and GeometricIntegratorsBase 0.7.1 and later accept GeometricSolutions 0.7, so without them the suite cannot run on it; the suite also needs a PoincareInvariants release after 0.5.2, which caps GeometricSolutions at 0.6. Neither the tests nor the docs use a symplectic Euler method, whose letters these releases exchange.

## [0.10.0] — 2026-10-29

### Breaking Changes

- **`LinearWave` states have `N` entries, not `N + 2`.** `hodeproblem(N)`, `lodeproblem(N)` and the ensembles take initial conditions of length `N`, the `N` interior points, and a call with `N + 2` entries no longer fits. Build the initial condition with `LinearWave.initial_condition(μ, N)` on `LinearWave.interior_domain(N)`, in place of `compute_initial_condition2(μ, N + 2)`. The four-argument `hamiltonian` and `lagrangian` read `N = length(q)`, and `potential` and `∇V!` use the new stencil. Solutions differ from earlier releases at the boundary, because the boundary values are now fixed at zero.

### Model fixes

- **`LinearWave` is the homogeneous Dirichlet problem** (breaking). The state is the `N` interior points ``ξ_i = i/(N+1) - 1/2`` only, with ``q_0 = q_{N+1} = 0`` fixed, instead of `N + 2` entries whose two boundary values were advanced freely, so the boundary condition ``q(t, ±1/2) = 0`` the documentation stated was not imposed. The Hamiltonian is now ``\tfrac12 p^Tp - \tfrac{μ^2}{2} q^T D_{ξξ} q`` with the central-difference matrix ``D_{ξξ}`` and the canonical Poisson matrix, which is the full-order model of Buchfink, Glas and Haasdonk (2023). `hodeproblem(N)`, `lodeproblem(N)` and the ensembles take initial conditions of length `N`, the four-argument `hamiltonian`/`lagrangian` read `N = length(q)`, and `potential`/`∇V!` implement the new stencil. In the interior the equations of motion are unchanged.

### Added

- `LinearWave.interior_domain(N)`, the `N` interior grid points, and `LinearWave.initial_condition(μ, N)`, the travelling-pulse initial condition `(q, p)` on them. These replace `compute_initial_condition2(μ, N + 2)` as the default initial condition of the constructors.
- `LorenzAttractor.plot_phase_portrait(sol; nplot, nt, latex)` draws the 3D trajectory of a Lorenz solution and returns a Makie `Figure`. The `LorenzAttractorPlots` extension implements it, loaded with `Makie` like the other problem plots, and it has the signature of `LotkaVolterra3d.plot_phase_portrait`. The manual page of the Lorenz attractor calls it instead of building the figure by hand.

### Tests

- `test/linear_wave.jl` checks the Hamiltonian and force against ``D_{ξξ}``, the interior grid, the travelling-wave solution ``u_0(ξ - μt)`` and energy conservation under `ImplicitMidpoint` at `N = 256`, and an ensemble with one `μ` and one initial condition per sample.

## [0.9.2] — 2026-10-24

### Changed

- **Julia 1.12 is the floor** (`[compat] julia = "1.12"`, from 1.11), in the root, `test/`, `docs/` and `examples/` environments. A patch release, because no API changes: a caller on Julia 1.11 can no longer install this version. The Aqua persistent-tasks check in `test/quality/aqua.jl` no longer sets `tmax = 300`: Aqua 0.8.17 raised the default to 30 s and split the check in two, waiting without a bound for the wrapper's precompilation to load the package and letting `tmax` bound only the exit of that process afterwards — an exit measured at 0.32 s, 0.41 s and 0.48 s over three runs — so the 300 s bounded nothing, and `test/Project.toml` already required Aqua 0.8.18 before this branch.
- `test/nonlinear_oscillators.jl` moves to `test/integration/nonlinear_oscillators.jl`. It tests four source files at the top of `src/` (`duffing_oscillator.jl`, `lennard_jones_oscillator.jl`, `morse_oscillator.jl`, `mathews_lakshmanan_oscillator.jl`) and mirrors no `src/nonlinear_oscillators.jl`; the test convention keeps a test file at the top level of `test/` only where it mirrors `src/<name>.jl`.

### Documentation

- The four TikZ figures of the manual (pendulum, double pendulum, coupled harmonic oscillator, third-degree spline) come from GeometricFigures.jl: each page links the light and the dark SVG at the address that `GeometricFigures.figure_url` returns, and `docs/make.jl` loads the remote theme switch `figures.css` as an asset. The TikZ sources and Makefile in `docs/src/images/`, the `images` target of `docs/Makefile`, the `buildpath` constant of `docs/make.jl` and `docs/src/assets/extra_styles.css` are removed.

### Repository hygiene

- CI uploads coverage from the `Julia 1 - ubuntu-latest` job instead of `Julia min`, and a test job saves the Julia cache only when it succeeds.
- KI-4 is deleted from `KNOWN_ISSUES.md`: GeometricIntegrators 0.18.6 allows GeometricBase 0.15, so the test and docs environments resolve, and the test, Doctests and Documentation jobs pass on `main`.

## [0.9.1] — 2026-10-03

Test suite reorganized to match the environment's unified layout.

### Changed

- The floors rise to Julia 1.11, GeometricBase 0.15.0, EulerLagrange 0.5.2, GeometricEquations 0.21.5 and GeometricSolutions 0.6.6, to GeometricIntegratorsBase 0.6.9 in the test and docs environments, and to GeometricIntegrators 0.18.6 in the examples environment, because GeometricBase 0.15 declares its stubs public and requires Julia 1.11.

### Repository hygiene

- Test files renamed to mirror `src/` structure (`foo_tests.jl` → `foo.jl`, etc.); integration tests moved to `test/integration/`, helpers to `test/helpers/`. Test runner gains named groups: `runtests.jl` runs `["core", "slow"]` by default, with slow containing Lotka-Volterra 4D variants, Euler-Lagrange ensembles, and plotting extensions (each ≈59–86 s, measured locally after a first run). New `test/quality/aqua.jl` runs `Aqua.test_all`; stale-deps check marked `@test_broken` for #116. Aqua added to `test/Project.toml` dependencies; `LinearAlgebra = "1"` added to `[compat]` of `Project.toml`, which Aqua's `deps_compat` asks for.
- The `[compat]` entries for dependencies of the root `Project.toml` are removed from `test/Project.toml` (GeometricEquations, GeometricSolutions, LinearAlgebra, PoincareInvariants) and `docs/Project.toml` (Documenter, GeometricEquations, GeometricSolutions). The root bound is the only bound for a shared dependency; a copy in `test/` or `docs/` can only duplicate or narrow it, and drifts. Test-only and docs-only bounds stay.
- `compute_energy_error` and `compute_angular_momentum_error` return their result directly instead of through an unused local, which clears fatou's `unused-binding` findings in `src/`. The returned value does not change.
- `test/lotka_volterra_2d.jl` and `test/lotka_volterra_3d.jl` drop the unused names that fatou 0.21.0 reports as `unused-binding`. The problem constructions and the energy and Casimir error computations stay; `src/` does not change.

## [0.9.0] — 2026-09-02

The Kubo oscillator gets a real noise process, a damped variant, and exact solutions.

`KuboNoise` is removed. It existed only because `AbstractStochasticProcess` was an empty marker
with no interface, so this module had to invent a type to fill the `noise` field of an `SDE`;
GeometricEquations now provides real process types, and `noisedims(problem)` is what lets a
stochastic integrator size its increment vectors from the problem rather than being told
separately. That removal is the reason this is 0.9.0 rather than a patch release.

The damped variant is the first problem here with genuinely non-zero `f2` and `G2`, so it is the
first that exercises the split half of an SPSDE at all — the undamped problem has both
identically zero, which meant an integrator could drop those terms entirely and every test in
this repository would still pass. One did.

### Changed

- **Breaking:** `KuboOscillator` no longer defines or exports `KuboNoise`. The six problem and
  ensemble builders now pass `WienerProcess(1)` from GeometricEquations instead.

  `KuboNoise` existed only because `AbstractStochasticProcess` was an empty marker with no
  interface: something had to fill the `noise` field of an `SDE`, so this module invented a type
  that said nothing beyond "there is noise here". GeometricEquations now provides real process
  types, and `noisedims(problem)` answers how many Wiener processes drive a problem — which is
  what lets a stochastic integrator size its increment vectors from the problem rather than being
  told separately. Code naming `KuboNoise` should use `WienerProcess(1)`; code that only calls the
  `*problem`/`*ensemble` builders is unaffected.

### Added

- `damped_psdeproblem` and `damped_spsdeproblem`: the damped Kubo oscillator of Kraus &
  Tyranowski, *Variational integrators for stochastic dissipative Hamiltonian systems* §4.1, with
  forcing `F(q,p) = -γp` and `f(q,p) = -νγp`, and the paper's parameters as defaults.

  The undamped `spsdeproblem` has `f2 ≡ 0` and `G2 ≡ 0`, so the split half of the SPSDE
  formulation was never exercised by anything — a stochastic integrator could drop those terms
  entirely and every test here would still pass. The damped variant has genuinely non-zero `f2`
  and `G2`, and the split and unsplit forms describe the same dynamics, so the two must agree on
  a common sample path.

- `exact_solution`, `exact_solution_q`, `exact_solution_p` and `exact_mean_energy` for the Kubo
  oscillator, damped and undamped.

  The diffusion is proportional to the drift, so the solution is the deterministic one evaluated
  at the random time `θ = (t - t₀) + ν(W(t) - W(t₀))`. Given a prescribed noise path this is a
  *pathwise* exact reference, which is what a convergence-order measurement needs — no fine-grid
  reference solution, and no Monte-Carlo error in the reference. `exact_mean_energy` is the
  closed form of `E(H)`, constant without damping and decaying with it.

  Both take `t₀` in the position `HarmonicOscillator`'s `exact_solution_q`/`_p` do, so a problem
  built over a timespan that does not start at zero gets the right reference rather than one
  silently shifted by `t₀`. Both are the *underdamped* solution and throw a `DomainError` outside
  `|γ| < 2`; at `|γ| = 2` the closed form is a `0/0` that would otherwise return `NaN`.

  `scripts/verify_kubo_exact_solution.jl` is the check: the pathwise solution against the
  damped-oscillator ODE by central differences, the initial condition and the role of `t₀`,
  pathwise energy conservation without damping, and `exact_mean_energy` against a quadrature of
  the pathwise energy over the Wiener increment.

- The damped builders carry their own `DEFAULT_DAMPED_TIMESPAN` of `(0.0, 100.0)` with a timestep
  of `0.1`, rather than inheriting the undamped `(0.0, 0.1)`. With the paper's `γ = 0.001` the
  energy decays by 5e-06 relative over `0.1` — a default run of `damped_psdeproblem()` would have
  been numerically indistinguishable from the undamped problem. Over `100.0` the decay is 9.5%.

### Tests

- The damped builders, the exact solutions and the closed-form mean energy are covered: the
  individual `f`, `G`, `f2` and `G2` terms, the agreement of the split and unsplit formulations,
  the `t₀` convention, pathwise energy conservation, the `DomainError` outside `|γ| < 2`, and
  `exact_mean_energy` against a quadrature of the pathwise energy.

### Repository hygiene

- `GeometricEquations` is bound at `0.21.3` rather than `0.21`. `WienerProcess` first appears in
  0.21.3, and an earlier 0.21.x resolves and loads but throws `UndefVarError` the moment a
  `KuboOscillator` builder is called.

## [0.8.3] — 2026-08-11

Poincaré-invariant support for the six degenerate Lagrangian problems — the four Lotka-Volterra 2d
gauges and the two massless charged particles — against the PoincareInvariants 0.5 interface.

The scaffolding for this has been in the repository since 0.1.1 and dead since well before 0.4:
`ode_poincare_invariant_1st` and its three siblings call `PoincareInvariant1st`, a name no released
PoincareInvariants defines, and `lotka_volterra_2d_ode`/`lotka_volterra_2d_iode`, renamed to
`odeproblem`/`iodeproblem` two releases ago. 0.8.2 pinned that state with `@test_throws
UndefVarError` and left the makeover for later; this is the makeover.

Almost nothing had to be derived. Every one- and two-form these invariants need was already here,
and already in exactly the in-place `form(out, t, z, p)` shape PoincareInvariants 0.5 calls —
`lotka_volterra_2d_ϑ(Θ, t, q, params)` and `massless_charged_particle_ω(Ω, t, q, params)` are passed
through unwrapped. What was missing was the geometry to integrate over and two constructors.

### Added
- **`f_surface(s, t)` for the Lotka-Volterra 2d modules**, a rectangular patch concentric with the
  existing `f_loop` and spanning half its semi-axes: `x ∈ 1 ± 0.1`, `y ∈ 1 ± 0.15`. It lies inside
  the loop but is not the region the loop bounds, so its invariant is a different number from the
  loop's. Like `f_loop` it lives in `src/lotka_volterra_2d_equations.jl`, not in the extension — it
  parameterises a surface in phase space and needs nothing optional to do it.
- **`f_loop(s)` and `f_surface(s, t)` for both massless charged particles**, the circle of radius 0.2
  and the concentric square of side 0.2 about the module's own `q₀ = [1.0, 1.0]`, in
  `src/massless_charged_particle_common.jl`. Neither gauge had any loop before, so neither could
  have a first invariant at all.
- **`loop_centre` and `loop_radii`** in both files, so that `f_loop` and `f_surface` are described by
  one set of numbers that cannot drift apart, and so that the tests can build the disc the loop
  bounds from the same constants.
- **`poincare_invariant_1st(N)` and `poincare_invariant_2nd(N)`** on all six modules, building
  `FirstPI{T, 2}(ϑ, N, plan)` and `SecondPI{T, 2}(ω, N, plan)` over the module's *own* forms, with
  docstrings on all six. `D = 2` throughout: these Lagrangians are degenerate, so the loop and the
  surface live in the two-dimensional configuration space alone, with the momentum determined by
  `ϑ(q)` — which is also what `PIEnsembleProblem` seeds each ensemble member with. The keyword `plan`
  defaults to PoincareInvariants' own `DEFAULT_FIRST_PLAN`/`DEFAULT_SECOND_PLAN` rather than naming a
  plan, so that upstream stays free to change them; today those are `FirstFourierPlan` and
  `SecondChebyshevPlan`, the latter sampling at Padua points and rounding `N` up to the next Padua
  number.
- **`MasslessChargedParticlePoincareInvariants`**, a new extension carrying those two constructors
  for the two charged-particle gauges, in the same shape as the Lotka-Volterra one and as the
  `*Plots` extensions.

### Changed
- **`PoincareInvariants` compat narrowed from `"0.4, 0.5"` to `"0.5"`**, in the root project and in
  `test/`. The new constructors need `FirstPI`/`SecondPI`, which only 0.5 defines; the 0.4 half of
  the bound covered the pre-0.4 interface below, which has never worked against a released
  PoincareInvariants, so nothing that ever ran loses support.
- **The pre-0.4 names are documented as superseded rather than pending.** `ode_loop`, `iode_loop`,
  `ode_poincare_invariant_1st` and `iode_poincare_invariant_1st` stay exported and stay dead:
  removing them would be breaking within 0.8, and nothing calls them. Their comments now say what
  replaces them instead of promising a makeover.

### Tests
- `test/poincare_invariants_tests.jl` rewritten around the live interface; 208 assertions, up from
  25. Both extensions are checked to resolve, the constructors to reach all six modules, and each
  invariant to carry its own module's `ϑ` and `ω`, by identity.
- **The second invariant is checked against a closed form, sign included.** For the singular
  Lotka-Volterra gauge `ω₁₂ = 1/q₁q₂`, so over `f_surface` the invariant is
  `-log(1.1/0.9) · log(1.15/0.85)` exactly; the computed value matches to `rtol = 1e-10`. The minus
  is this repo's `Ω = -dϑ` convention, and is what gives the second invariant the same sign as the
  first, as Stokes' theorem demands; asserting the magnitude alone would let an orientation flip in
  either the plan or the two-form through.
- **The two invariants are checked against each other by Stokes' theorem.** `∮ ϑ` over `f_loop` and
  `∫∫ ω` over the disc that loop bounds are the same number, and agree here to a few parts in `10⁶`
  for the Lotka-Volterra gauges and a few in `10⁸` for the massless charged particles. This is the
  sharpest value-level check in the file, because it is the only one that has to hold across both
  invariants, both forms and both plans at once.
- **The invariant error is checked to converge faster than second order.** Advecting the loop of the
  singular gauge with `VPRKGauss(2)` over four steps at `h = 0.02, 0.01, 0.005` gives relative errors
  `5.1e-6`, `6.5e-7`, `8.2e-8` — ratios 7.8 and 7.9, i.e. an observed rate of 3. That rate is
  empirical and is *not* "the order of the method": `order(VPRKGauss(2))` reports 2, while the
  underlying Gauss q-tableau is order 4. Hence the one-sided bound. Note that the error is not zero
  either: a variational integrator preserves the noncanonical `ω(q)` of a degenerate Lagrangian only
  to its own order, because the solution satisfies `p = ϑ(q)` only up to the truncation error.
- **What none of this can catch, and why**, is now recorded at the top of the test file. Within a
  family the gauges differ by a gauge transformation, so their one-forms differ by an exact form,
  whose integral over a closed loop vanishes — substituting another gauge's `ϑ` reproduces both the
  invariant and its convergence rate to nine digits. And `ω = -dϑ` is gauge invariant, so the four
  Lotka-Volterra 2d two-forms are numerically the same function. Form provenance is therefore pinned
  by identity, not by value.
- The full advection path — `PIEnsembleProblem` → `integrate` → `compute!` — now runs in the suite
  for all six problems, on both invariants.

## [0.8.2] — 2026-08-06

Update to GeometricIntegrators 0.17, and with it SimpleSolvers 0.10.1 and
GeometricIntegratorsBase 0.5.1. None of the breaking changes in that line reach this package —
`solversize`/`nullvectorsize` flipping to `(method, problem)` and `default_options` becoming a
required two-argument method affect only code that defines or calls them, and every call site here
uses the positional `integrate(problem, method)` form, which is unchanged. `src/` and `ext/`
contain no GeometricIntegrators or SimpleSolvers code at all. What changed for this package is
numerical and observational, and it invalidated three things the repository had written down.

### Changed
- **Dependency bounds.** `test/`, `docs/` and `examples/` each gained a `[compat]` section; none of
  the three had one, so nothing constrained which GeometricIntegrators they resolved and they had
  drifted apart — `test/` was on 0.16.9, `docs/` on 0.16.7 and `examples/` on 0.16.2 with
  SimpleSolvers 0.8.4. All three now require `GeometricIntegrators = "0.17"` and resolve
  SimpleSolvers 0.10.1 and GeometricIntegratorsBase 0.5.1. As in GeometricIntegrators itself, the
  bound lives where the dependency is resolved rather than in the root project; the root
  `[extras]` block remains inert, since `test/Project.toml` takes precedence over `[targets]`.
- **The default residual tolerance moved, and nothing here noticed.** GeometricIntegratorsBase
  0.5.1 sets `f_abstol = max(8, solversize(method, problem)) * eps(datatype(problem))` —
  size-dependent, 1.8e-15 … ~1.1e-14 — where 0.16.x used a flat `8eps()`. No test threshold needed
  re-tuning: the tightest assertions in the suite retain at least a factor of five. Measured on the
  three-body figure-eight over one period with `Gauss(2)`, the quantities the docstrings quote are
  unmoved — energy error 2.66e-15 (bound 1e-12, docstring "3e-15") and orbit closure 1.28e-7 in `q`
  and 1.97e-7 in `p` (bound 1e-6, docstring "1.3e-7") — and the Hamiltonian/Lagrangian agreement
  sits at 5.4e-17 and 1.03e-16 against a bound of 1e-14.

### Documentation
- **The three-body warning counts are re-measured.** `src/three_body_problem.jl`'s
  `DEFAULT_TIMESTEP` docstring recorded that, over `t ∈ [0, 1]` on the collisional
  `sympnets_initial_condition`, the default Newton method emitted 596, 1346, 390, 321 and 361
  warnings at `Δt = 0.5, 0.05, 0.01, 0.005, 0.001` against 1–2 for the trust-region `DogLeg`; the
  paragraph existed to explain that the trust region was merely quieter about the same failure and
  that the default Newton solver should therefore stay. Under SimpleSolvers 0.10 the counts
  are 5, 9, 4, 4, 4 for Newton and 6, 1, 1, 5, 6 for `DogLeg` — the asymmetry has gone, because
  0.10 caps repeated reports with `maxlog` and stops a stagnating solve after `max_stalls` rather
  than letting it spin to `max_iterations`. The message count now measures how a failure is
  *reported*, not how badly it fails. The paragraph was rewritten around the energy error instead:
  19, 15, 36, 399 and 249 for Newton against 9, 45, 12, 1615 and 2.2e6 for `DogLeg`, with the two
  ending up 0.6, 3.8, 5.0, 50 and 1209 apart in `q`. The conclusion is unchanged — neither solver
  can integrate the collision, so the default Newton solver is kept — but it now rests on a
  quantity that means something.
- **`docs/src/pendulum.md` no longer disables logging.** The `using Logging # hide` /
  `Logging.disable_logging(Logging.Warn) # hide` pair existed to hide the old SimpleSolvers flood
  and suppressed every warning on the page along with it. Removed; the docs build is clean without
  it.

### Tests
- **`integrate_quietly` extracted to `test/integrate_quietly.jl` and applied sixfold.** It was
  defined inline in `eulerlagrange_ensembles_tests.jl` and is the one assertion in these packages
  that asserts SimpleSolvers *silence* rather than suppressing it — which was only worth
  generalising once 0.10 made a converging solve genuinely silent. Before that, a line search built
  its own `Options` and never saw the solver's `verbosity`, so a converged solve reported its
  round-off floor as a warning and which orbits tripped it depended on platform floating-point
  details. It now also guards `three_body_tests.jl`, `toda_lattice_tests.jl`,
  `linear_wave_tests.jl`, `coupled_harmonic_oscillator_tests.jl`, `outer_solar_system_tests.jl` and
  `perturbed_pendulum_tests.jl` — 26 further call sites, all passing.

  It was deliberately *not* applied to the SPARK and VPRK-projection suites
  (`lotka_volterra_2d*`, `lotka_volterra_4d*`, `massless_charged_particle*`, `point_vortices*`) or
  to the unequal-mass three-body runs: some of those tableaux are marginal, and a stagnation
  warning there is information rather than noise.

  The helper filters by originating module (`nameof(l._module) === :SimpleSolvers`) rather than
  using `@test_nowarn`, both to ignore the unrelated `GeometricEquations` single-sample-ensemble
  warning and because SimpleSolvers must stay a transitive-only dependency. Records from every
  other module are re-emitted to the enclosing logger instead of being swallowed with them, so
  applying the helper to a call site does not blind it to unrelated warnings.
- **A positive control keeps the silence assertions from passing vacuously.** Filtering on
  `:SimpleSolvers` makes that symbol load-bearing: were those messages to move module, the filter
  would match nothing and all 33 call sites would keep passing while asserting nothing. Since the
  suite emits zero SimpleSolvers messages, no run of it can tell the two cases apart. The last test
  in `three_body_tests.jl` closes that gap by integrating the collisional
  `sympnets_initial_condition` over ``t \in [0, 1]`` at ``\Delta{}t = 0.5`` — the case
  `DEFAULT_TIMESTEP` documents as unintegrable — and asserting the *same* expression reports
  something. It currently catches four distinct messages (three line-search reports and one
  iteration-limit report), and fails if the filter ever stops matching.
- **The full suite emits zero SimpleSolvers messages** — 972 assertions, no failures, no errors,
  and no warnings from any module at all. For scale, the historical counts recorded below (5453 in
  the Euler-Lagrange ensembles test, 1341 in the three-body test, 2554 in a docs build) were fixed
  by changing the default initial condition away from the collisional grid, not by fixing the
  solver; SimpleSolvers 0.10 now reports stagnation properly rather than flooding, so the two
  effects are no longer confounded.

### Repository hygiene
- **Seven `examples/*.jl` added.** `lotka_volterra_2d.jl`, `lotka_volterra_2d_singular.jl`,
  `lotka_volterra_2d_symmetric.jl`, `lotka_volterra_3d.jl`, `lotka_volterra_4d.jl`,
  `massless_charged_particle_2d.jl` and `point_vortices.jl`. Before this the directory held only
  `pendulum.jl` and `harmonic_oscillator.jl`; scripts for these seven problems existed as untracked
  local files, never committed, and had rotted against GeometricIntegrators years ago — they used
  `set_config(:nls_atol, …)`, `GeometricIntegrators.Integrators.VPRK`, the `getTableau*` factories,
  the `Integrator*` types and `Solution(ode, Δt, nt)` + `integrate!`, and plotted through `Plots`
  with function names that no longer exist. Each was ~420 lines of which roughly four fifths was a
  commented-out tableau menu. Nothing would have caught that in any case: `examples/` is invisible
  to both `runtests.jl` and `docs/make.jl`.

  The committed versions are written in the shape of `examples/pendulum.jl` — the one example that
  had stayed current — as a table of `(name, problem, method)` runs over `integrate(problem,
  method)`, plotted with the Makie extension functions and saved as one PDF per run, next to the
  script via `@__DIR__`. The method/formulation pairings are taken from the corresponding test
  file, so they are known-good. All seven run to completion. `LotkaVolterra2dSingular` and
  `LotkaVolterra2dSymmetric` have no plot extension of their own, so they reuse `LotkaVolterra2d`'s,
  which are generic in the solution and the problem.

  The five scratch variants — `lotka_volterra_2d_{debug,regression,simplified,test}.jl` and
  `harmonic_oscillator_legacy.jl` — remain untracked and broken.
- **The root `Project.toml`'s `[extras]` block is gone.** It listed `ForwardDiff`,
  `GeometricIntegrators`, `GeometricSolutions`, `SafeTestsets` and `Test` but there was no
  `[targets]` section, and `test/Project.toml` takes precedence over `[targets]` anyway, so the
  block did nothing; all five are properly declared in `test/Project.toml`. `PoincareInvariants`
  moved to `[weakdeps]`, which is where an optional dependency belongs in this package — `Makie` is
  already there — with an accompanying `[extensions]` entry (see below). Its compat bound is
  `"0.4, 0.5"`: unlike `[extras]`, a weakdep bound is actually resolved and therefore enforced, and
  bounding to `"0.5"` alone would have excluded 0.4 — the last line on which the extension's bodies
  would in fact run — while admitting only the line on which they cannot. Both are allowed until
  the makeover picks a target. Verified that GeometricProblems and PoincareInvariants 0.5.0
  co-resolve.
- **`Requires` is gone, replaced by a `LotkaVolterra2dPoincareInvariants` extension.** The first
  Poincaré invariant was the package's only use of `Requires`, so dropping the `@require` block
  drops the dependency with it; `ext/LotkaVolterra2dPoincareInvariants.jl` now carries those
  methods, in the same shape as the `*Plots` extensions, and the parent modules gained
  `function ode_poincare_invariant_1st end` / `iode_poincare_invariant_1st end` stubs as the plot
  functions already had.

  **The code is still dead, deliberately.** It calls `PoincareInvariant1st`, removed in
  PoincareInvariants 0.5.0, on `lotka_volterra_2d_ode`/`lotka_volterra_2d_iode`, which are pre-0.7
  constructor names; calling either method throws `UndefVarError`, exactly as it did before the
  move. It is carried over unchanged rather than repaired because the Poincaré-invariant support
  needs a complete makeover and the upstream interface is still being tuned, so 0.5 is not the
  target to write against.

  What the move buys is visibility. `Requires` defers its block to load time, and since nothing in
  the suite or the docs loaded PoincareInvariants, both call paths rotted through at least two
  renames without anything noticing. An extension is precompiled — but only in an environment that
  has its trigger package, so `test/Project.toml` now lists PoincareInvariants purely as that
  trigger, and the new `test/poincare_invariants_tests.jl` asserts that the extension resolves,
  that Pkg attaches it, and that it reaches all four Lotka-Volterra 2d modules. It also pins the
  dead bodies to the `UndefVarError` they currently throw, so a repair has to come past a test. One
  small behavioural consequence of the move: the invariant names are now always defined (as
  functions with no methods) rather than springing into existence when PoincareInvariants is loaded
  — again matching the plot functions.

  The two problem wrappers moved with it: `ode_loop` and `iode_loop` are unexported, are used by
  nothing outside this cluster, and are dead for the same reason as the invariants — they call
  `lotka_volterra_2d_ode`/`lotka_volterra_2d_iode`. `f_loop` and `initial_conditions_loop` stay in
  `src/` instead. They parameterise and sample the loop in phase space, they are the only part of
  the cluster that works, and they need nothing from PoincareInvariants — moving them would have
  made a working function raise a `MethodError` unless an unrelated optional dependency happened to
  be loaded. The extension reads both off the parent module.

  `lotka_volterra_2d_equations.jl` is included into all four Lotka-Volterra 2d modules, so all four
  export these names and the extension defines methods for all four. That is preserved as-is; if
  the makeover decides the invariants belong only on `LotkaVolterra2d`, pruning the other three is
  a separate call.

## [0.8.1] — 2026-07-30

### Added
- **Toda lattice**: hand-written vector fields, completing the three conversions 0.8.0 began with
  `OuterSolarSystem` and `LinearWave`. `hodeproblem`, `lodeproblem`, `hodeensemble` and
  `lodeensemble` no longer generate the equations of motion symbolically by default; they use
  in-place `v`, `f`, `ϑ`, `g` and `ω!` built on a shared `∇V!` kernel. `hamiltonian_system` and
  `lagrangian_system` remain, and `symbolic = true` routes all four constructors through them for
  cross-checking; the two agree exactly on `v`, `f`, `ϑ`, `g` and `ω` and to one ulp on `H` and `L`.

  The lattice is periodic, so with `Eₙ = exp(qₙ - qₙ₊₁)` the gradient is `∂V/∂qⱼ = α (Eⱼ - Eⱼ₋₁)`
  with `E₀ ≡ E_N`. `∇V!` computes the wrap-around term `E_N` — which is also `E₀` — once and up
  front, then makes a single pass carrying `Eⱼ₋₁` in a scalar and writing each output as it goes: no
  allocation, one `exp` per site (which is the whole cost), and one entry, the last, peeled off. It
  is correct for every `N ≥ 1`: at `N = 1` the only neighbour of the only point is itself, so `V` is
  constant and `∇V` vanishes identically — the right answer, and the one the wrap-around is easiest
  to get wrong at. Because no entry of the output is ever read back and `E_N` is taken before the
  first write, the kernel is also correct when its output aliases the state, which the tests assert.

  As with the linear wave the win is in *setup*, and for the same reason: EulerLagrange builds the
  `2N × 2N` Lagrange two-form by symbolically differentiating a dense matrix — 160 k entries at the
  default `Ñ = 200` — so `lagrangian_system(200, …)` takes **73 s** and emits **8.4 MB** of code for
  an `ω` whose first evaluation costs a further **82 s**, all for a two-form no integrator evaluates
  and that `check_methods` skips. Construction grows as `N^2.4` (0.43 s at `N = 32`, 2.6 s at
  `N = 64`, 20 s at `N = 128`, 73 s at `N = 200`) and the generated `ω` as `N^2` (208 k characters at
  `N = 32`, 3.4 M at `N = 128`, 8.4 M at `N = 200`); `hamiltonian_system` stays cheap throughout,
  1.2 s at `N = 200`. The hand-written problems build in a tenth of a millisecond at any size.

  Per call the picture differs from the linear wave, and not in the hand-written code's favour
  everywhere. Both force functions are dominated by the `N` exponentials rather than by arithmetic,
  so the **generated force stays ahead** — by 10% at `N = 8`, 12% at `N = 32`, 8% at `N = 128` and 5%
  at `N = 200` — while the hand-written `H` and `L` are 1.3× faster at `N = 8` rising to 2.0× at
  `N = 128`, and `v`, `ϑ` and `g` change places (generated ~2× ahead at `N = 8`, hand-written ~1.5×
  ahead at `N = 128`). Writing `∇V!` as a single pass rather than filling the output with the `Eₙ` and
  overwriting them buys a further 3–4% at every size, which narrows that gap without closing it.
  There is therefore a real break-even here rather than none at all — it is just never reached: the
  155 s of setup a `symbolic = true` LODE pays at `N = 200` takes **6.9 × 10⁹** force evaluations to
  earn back, some six orders of magnitude beyond a default run. `src/toda_lattice.jl`.
- **Toda lattice**: `lodeproblem` and `lodeensemble` no longer build a second, complete
  `HamiltonianSystem` for the sole purpose of obtaining `v̄ = heqs.v`. The mass matrix is the
  identity, so that function is `v .= p`, which is now written out. This was the last such call site
  in the package; every other LODE already passed a hand-written `v̄`. `src/toda_lattice.jl`.
- `benchmark/toda_lattice.jl`, backing the numbers above, in the shape of `benchmark/linear_wave.jl`:
  agreement, construction and compile cost (one fresh process per lattice size), steady-state
  per-call cost, break-even, and an end-to-end build-plus-integrate comparison.
  `TODA_LATTICE_BENCH_FULL=1` waives the 90 s per-size budget and sweeps to the default `Ñ = 200`.

### Changed
- **Toda lattice**: `hamiltonian` and `lagrangian` gained the four-argument methods `LinearWave`
  gained in 0.8.0, recovering `N = length(q)` (the lattice is periodic, so the state has exactly `N`
  components), and the four constructors likewise assert that the initial condition has `N` of them.
  That assertion also repairs the two-argument `hodeproblem(q₀, p₀)`/`lodeproblem(q₀, p₀)` forms,
  which sized themselves with `length(q₀)` where the ensemble forms correctly used `_length(q₀)`:
  handed a vector of samples they took the *number of samples* for the lattice size. And
  `lodeproblem`/`hodeproblem` passed `parameters` raw to `lagrangian_system`/`hamiltonian_system` in
  one place and `_parameters(parameters)` in another, so a vector of parameter sets reached
  `symbolize` asymmetrically; both now use `_parameters`. `src/toda_lattice.jl`.
- **Linear wave and Toda lattice**: the size assertion now checks **every sample** of an ensemble, not
  just the first. `_nint`/`_length` report on `q₀[begin]`, so `hodeensemble(5, [q5, q7], …)` passed —
  and so did a `p₀` whose samples disagreed with each other. Neither branch then complains: the
  hand-written fields read the size off each state individually, so sample 2 is integrated as a
  lattice of *its own* size, while the generated ones have one size baked in and write only the first
  `N` components of an oversized sample's force, leaving the rest at whatever the buffer held. Measured
  on a `[q5, q7]` ensemble at `t = 0.1`: the hand-written branch reproduces the true 7-site trajectory
  exactly (so the samples are two different physical systems, silently), and the symbolic branch
  departs from it by only `1.5e-6` — small enough to read as round-off, and growing with the window.
  That is the failure mode the assertion was added to prevent, surviving for samples 2…n. Messages now
  name the offending array and sample, `"q₀ sample 2 has 7 components, expected N = 5"`.
  `src/linear_wave.jl`, `src/toda_lattice.jl`.
- **Toda lattice**: removed the unused module-level `const Ω = compute_domain(Ñ, typeof(μ))`. It was
  a plot domain, referenced nowhere in `src/`, `test/`, `docs/` or `benchmark/`, and a module-level
  `Ω` that is *not* the two-form sitting next to the new `ω!` is a trap worth not setting.
  `src/toda_lattice.jl`.

### Documentation
- **Toda lattice**: the page gained the `@autodocs` block every other converted problem page has, so
  that `potential`, `∇V!`, `ω!` and the four constructors are rendered at all. Without it the
  `@ref` links in the module docstring — which *is* rendered, via `@docs` — resolve to nothing, and
  an unresolved `@ref` is a fatal `:cross_references` error, so the docs build terminated before
  rendering. `docs/src/toda_lattice.md`.

### Tests
- **`TodaLattice.lodeproblem` added to `test/lode_wiring_tests.jl`**, as `LinearWave.lodeproblem`
  was in 0.8.0 and for the same reason — that file asks for every new `lodeproblem` to be listed,
  and this one was absent only because constructing it symbolically was too slow. Also a regular
  Lagrangian on `N = 5`. Its default initial momentum is zero, which would leave `l` degenerate, so
  the velocity is offset.
- **`test/toda_lattice_tests.jl`: 16 assertions → 88.** The existing `N = 20` HODE/LODE and ensemble
  agreement block is unchanged. Four testsets added, mirroring `linear_wave_tests.jl`: the two
  default-size constructions with function-identity assertions
  (`functions(prob).f === TodaLattice.toda_lattice_f` and friends, plus
  `initialguess(lode).v === TodaLattice.v̄`), which are the cheapest possible guard that the default
  path never routes through EulerLagrange again; a cross-check at `N = 5` of every generated function
  against its hand-written counterpart, including the `2N × 2N` `ω`; an integration-agreement testset
  against `symbolic = true` under `ImplicitMidpoint`; and a symbolic ensemble construction testset.
  That last one exists because the ensembles are hand-written now, so
  `test/eulerlagrange_ensembles_tests.jl` — which names this file as its `TodaLattice` counterpart —
  would otherwise have lost that coverage entirely — the same trap the linear wave hit in 0.8.0.

  `∇V!` is checked against a central finite difference of `potential`, which shares no code with it,
  at `N = 1, 2, 3, 5, 12, 64`. The periodic wrap-around `E₀ ≡ E_N` is verified by nothing else, and
  `N = 1` and `N = 2` are the sizes at which it collapses — at `N = 1` the only neighbour of the only
  point is itself, so the gradient vanishes identically and the test asserts exactly that. At each of
  those sizes the kernel is also called with its output aliased onto the state, which its single pass
  makes correct and a return to a scratch-space formulation would silently break.

### Repository hygiene
- **Every source file is now NFC-normalized**, and `test/unicode_normalization_tests.jl` keeps it that
  way. Accented identifiers had drifted into both legal spellings: `ū` as U+016B in some files and as
  `u` + U+0304 COMBINING MACRON in others, likewise `ḡ`, `ṗ`, `ñ` and the `é` of *Hénon* in
  `README.md` and `docs/make.jl`. Julia's parser NFC-normalizes identifiers, so the two spellings are
  the same binding and no test of behaviour could ever tell them apart — but they are not the same
  text. `grep ū` typed one way silently finds nothing while the identifier sits plainly on screen, and
  an exact-string edit fails for no visible reason. Files drift between the forms without anyone
  touching a character, since macOS filesystem APIs hand back decomposed text and some editors
  recompose on save.

  Seven files changed, 31 lines in all, folding away 44 combining marks — every line canonically
  equivalent to the one it replaces: `src/harmonic_oscillator.jl`, `src/lotka_volterra_2d_common.jl`,
  `src/lotka_volterra_2d_equations.jl`, `src/lotka_volterra_2d_symmetric.jl`,
  `src/lotka_volterra_4d.jl`, `README.md`, `docs/make.jl`. `src/toda_lattice.jl` was the eighth until
  0.8.0's hand-written Toda vector fields rewrote its `Ñ` lines into NFC as a side effect, which is
  what leaves `Ñ` off the list above.

  The test asserts the normal form of each file rather than any particular character, so there is no
  list of accented identifiers to maintain, and characters with no precomposed form pass untouched —
  `q̇` is `q` + U+0307 and has no single codepoint, so it is already in normal form. `obsolete/` is
  excluded, being kept for reference and not edited.

  `Unicode` is now a declared dependency in `test/Project.toml`, for the third time the same reason
  applies after `Logging` and `LinearAlgebra`: an undeclared stdlib resolves under
  `julia --project=test` but not inside the sandbox `Pkg.test` builds from that file, where it fails
  with *"Package Unicode not found in current path"*. `test/Project.toml`.

### Known follow-ups
- `LotkaVolterra3d` declares only `h` as an invariant, although `casimir` is conserved too;
  declaring it would make `Diagnostics.plot_invariant_error(sol; invariant = :c)` work out of the
  box.
- No documentation navigation pages yet for some models; see `docs/make.jl`.

## [0.8.0] — 2026-07-30

### Model fixes
- **Symplectic two-form `ω` of a regular Lagrangian**: `ω` is now the full ``2n × 2n`` Lagrange
  two-form on `(q, q̇)`, not the ``n × n`` `q`–`q` block. A regular Lagrangian is a second-order
  system of `n` equations, equivalently first order in `2n`; a degenerate one is already first order
  in `n` and keeps its ``n × n`` form. This makes the convention consistent within this package and
  with EulerLagrange, which had generated an identically-zero `ω` (it antisymmetrised `∂L/∂z`, giving
  `d(dL) ≡ 0`) until JuliaGNI/EulerLagrange.jl#24.

  **This supersedes the `ω!` entry under 0.7.4's Bug fixes below**, which recorded `Ω = 0` for the regular
  harmonic oscillator. That was right for the `q`–`q` block but is not the two-form the LODE wants:
  `HarmonicOscillator.ω!` now returns the ``2 × 2`` canonical `[0 -m; m 0]`. `degenerate_ω!` is
  unchanged. `src/harmonic_oscillator.jl`.

- **Three-body default initial condition and window**: the default is now the figure-eight
  choreography over one of its periods, not a member of the collisional `initial_conditions` grid.

  The previous default, `initial_conditions[1]`, **ends in a collision** at `t ≈ 0.08867`, where the
  solution ceases to exist. Successive RK4 refinements resolve a smallest mutual distance of
  `1.95e-3`, `5.39e-4`, `4.78e-5`, `2.93e-6` for `Δt = 1e-4 … 1e-7` — collapsing at a fixed time
  rather than bottoming out — and two RK4 references at `Δt = 1e-6` and `5e-7` disagree by 36 in
  position, so there is no computable trajectory to compare against either. The old default window
  `(0, 5)` at `Δt = 0.5` ran straight through it, committing an energy error of `+35.7` on a total
  energy of `-10.6`; that is where the ~5400 solver warnings of the Euler-Lagrange ensembles test
  came from. Around the collision the nonlinear system of the implicit step has no root the Newton
  iteration can reach, so its line search collapses to `α = eps` and the solver exhausts its
  1000-iteration budget on every step.

  Nothing rescues that configuration short of regularization (Kustaanheimo–Stiefel, Levi-Civita) or
  an adaptive time transformation, neither of which this package provides. Refining the step does not
  resolve a `1/r` singularity; no benign member of the grid exists (all 4096 come within `0.04` of a
  collision within `t ∈ [0, 5]`); and exchanging the nonlinear solver only changes how loudly it
  fails — over `t ∈ [0, 1]` the default Newton method with a backtracking line search emits 596,
  1346, 390, 321, 361 warnings for `Δt = 0.5, 0.05, 0.01, 0.005, 0.001` while the trust-region
  `DogLeg` solver emits 1–2, yet both commit an energy error of 12 to 45 and disagree on where the
  bodies end up. The default Newton solver is therefore kept; on problems that *are* solvable the two
  agree bit for bit, with `DogLeg` about 20% faster.

  `initial_conditions` is unchanged and `initial_conditions[1]` is still available, renamed to
  `sympnets_initial_condition` (see *Changed*). `src/three_body_problem.jl`.

### Added
- **Three-body figure-eight choreography**: `ThreeBody.figure_eight` and
  `ThreeBody.figure_eight_period`, the equal-mass periodic solution of Chenciner & Montgomery,
  *Ann. Math.* 152 (2000) (`chenciner2000remarkable`), newly added to the bibliography. It is now the
  default initial condition, aliased as `initial_condition`, and `DEFAULT_TIMESPAN`/`DEFAULT_TIMESTEP`
  are one of its periods in 400 steps. Unlike every member of `initial_conditions` it has no close
  encounters — the smallest mutual distance over a period is `0.69` — so it can be integrated
  indefinitely: over one period `ImplicitMidpoint` conserves energy to `4.4e-9` and `Gauss(2)` to
  `2.7e-15`, closing the orbit to `1.3e-7`. `src/three_body_problem.jl`.
- **Outer solar system**: hand-written vector fields. `hodeproblem`/`lodeproblem` no longer generate
  the equations of motion symbolically by default; they use in-place `v`, `f`, `ϑ`, `g` and `ω!`
  built on a shared `∇V!` kernel that computes each of the `N(N-1)/2 = 15` pairwise distances once
  per force evaluation. The generated force was 2.7× slower. `hamiltonian_system` and
  `lagrangian_system` remain, and `symbolic = true` routes the problems through them for
  cross-checking; the two agree to one ulp. `src/outer_solar_system.jl`.
- **Linear wave**: hand-written vector fields. `hodeproblem`, `lodeproblem`, `hodeensemble` and
  `lodeensemble` no longer generate the equations of motion symbolically by default; they use
  in-place `v`, `f`, `ϑ`, `g` and `ω!` built on a shared `∇V!` kernel. `hamiltonian_system` and
  `lagrangian_system` remain, and `symbolic = true` routes all four constructors through them for
  cross-checking; the two agree to round-off.

  Writing ``V`` as a sum over the *interior* points counts every interior difference twice, so the
  stencil weights at the two boundary points are `1` rather than `2`. Substituting
  `w_k = 2 - [k=1] - [k=N+1]` into `∂V/∂q_j = c (w_{j-1} d_{j-1} - w_j d_j)` splits the gradient into
  a uniform weight-two stencil plus four scalar boundary corrections, which is how `∇V!` is written:
  branch-free, one write per output, and correct for every `N ≥ 1` without edge cases. The
  alternative of accumulating difference by difference (`dV[i] += a; dV[i-1] -= a`) needs no weight
  bookkeeping either but reads and writes adjacent elements, so it does not vectorize and measured
  ~2× slower than both this kernel and the generated code.

  Unlike the outer solar system, the win here is overwhelmingly in *setup*. EulerLagrange builds the
  ``2n × 2n`` Lagrange two-form by symbolically differentiating a dense matrix — 266 k entries at the
  default `Ñ = 256` — so `lagrangian_system(256, …)` takes **155 s** and emits **14 MB** of code for
  an `ω` whose first evaluation costs a further **147 s**, all for a two-form that no integrator in
  GeometricIntegrators evaluates and that `check_methods` skips. Construction grows as `n^2.5`
  (0.12 s at `n = 18`, 2.8 s at `n = 66`, 20 s at `n = 130`, 155 s at `n = 258`) and the generated `ω`
  as `n^2` (66 k characters at `n = 18`, 3.5 M at `n = 130`, 14.0 M at `n = 258`); `hamiltonian_system`
  stays cheap throughout, 1.9 s at `n = 258`. The hand-written problems build in a tenth of a
  millisecond at any size.

  Per call the hand-written code is the faster one too, at every size that matters: 1.4× for the force
  at `n = 10` rising to 1.9× at `n = 130`, and 6–8× for `H` and `L`, because each writes its output
  once over a vectorizable loop while the generated code is one enormous unrolled expression. So there
  is no break-even — the symbolic route never earns its setup cost back, however long the run. (At
  `n = 10` the generated `v`, `ϑ` and `g` do win, being ten unrolled assignments against a broadcast;
  by `n = 130` they have lost that too.) `src/linear_wave.jl`.
- `benchmark/outer_solar_system.jl` and `benchmark/simplify_evaluation.jl`, backing the two changes
  above with construction time, generated-code size and per-call evaluation cost.
- `benchmark/linear_wave.jl`, backing the linear-wave numbers above, and `benchmark/timing.jl`, the
  shared `SINK`/`percall`/`elapsed` helpers that `simplify_evaluation.jl` used to carry privately.
  (There is no `benchmark/Project.toml`, so BenchmarkTools is not available to these scripts.) The
  construction sweep runs **one fresh process per lattice size**: the cost of a generated function's
  first call is badly order-dependent within a single process — once anything has driven Julia through
  that call path, later first calls come back in nanoseconds — so an in-process sweep reports a 3.5 MB
  `ω` as free to compile. A subprocess per size is what a user actually pays in a fresh session.
- **All symbolically generated problems now pass `nanmath = true`** to
  `LagrangianSystem`/`HamiltonianSystem`/`DegenerateLagrangianSystem` (25 call sites across 13
  modules). The generated code uses the `NaNMath` variants of `log`, `sqrt`, `^` and friends, so an
  inadmissible state returns `NaN` instead of throwing a `DomainError`. Implicit integrators solve a
  nonlinear system per step and can probe states outside a model's domain — a negative population in
  Lotka-Volterra, a non-positive radius in Lennard-Jones or Morse — where an exception aborts the run
  while a `NaN` lets the solver reject the trial step and continue. The keyword is new in
  EulerLagrange 0.5; before that the behaviour was hardcoded off.

### Changed
- **`ThreeBody.initial_condition` is a different configuration**, and the old one is renamed. This is
  a deliberate API change, unlike the two signature repairs below. `initial_condition` now aliases
  `figure_eight`; `initial_conditions[1]`, which it used to alias, is available as
  `sympnets_initial_condition`. Code that called `hodeproblem()`/`lodeproblem()`/`hodeensemble()`/
  `lodeensemble()` with no arguments now integrates the choreography over one period instead of a
  collision orbit over `(0, 5)`, and code that referenced `initial_condition` explicitly gets the
  choreography. To recover the previous behaviour exactly:
  `hodeproblem(sympnets_initial_condition.q, sympnets_initial_condition.p; timespan = (0.0, 5.0), timestep = 0.5)`
  — though the result was never meaningful, for the reasons under *Model fixes*.
  `src/three_body_problem.jl`.

- **Requires EulerLagrange 0.5.** That release stops calling `Symbolics.simplify` on the
  Lagrangian/Hamiltonian by default, which was never a win: measured over all 13 EulerLagrange-based
  problems here (88 generated functions), `simplify = true` was faster **zero** times, slower up to
  15× (`OuterSolarSystem`'s Hamiltonian force), and cost 17.5 s against 0.75 s to build in
  aggregate. Three local workarounds for the old default are therefore gone: the explicit
  `simplify = false` in `src/linear_wave.jl`, the `simplify = N ≤ 10` size heuristic in
  `src/toda_lattice.jl`, and the explicit setting in `src/outer_solar_system.jl`. EulerLagrange 0.5
  also generates code with common subexpression elimination, so results may differ from 0.4 in the
  last bit.

The two entries below alter a public signature, but each one repairs behaviour that never worked
as documented, so they are bug fixes rather than deliberate API changes: nothing could have
depended on the old form doing what it claimed.

- **Linear wave**: `lodeproblem` and `lodeensemble` now pass a velocity initial guess `v̄`
  (`q̇ = p`, the mass matrix being the identity) to `LODEProblem`/`LODEEnsemble`, in the symbolic
  branch as well as the new hand-written one, matching `TodaLattice` and `OuterSolarSystem`. It was
  omitted, so it defaulted to `GeometricEquations._lode_default_v̄`, which returns `nothing` without
  writing anything: the velocity buffer was left untouched and implicit integrators began their Newton
  iteration from a zero velocity instead of the exact one. `hasinitialguess` reported `true`
  regardless, so nothing anywhere complained. Iteration counts drop and results can differ in the
  last few digits. `src/linear_wave.jl`.
- **Linear wave**: `hamiltonian` and `lagrangian` gained the four-argument methods
  `(t, q, p, params)` / `(t, q, q̇, params)` that GeometricEquations requires of a problem's `H` and
  `l` (see `check_methods`); they recover the lattice size from the state, `N = length(q) - 2`. The
  five-argument methods with the trailing `N` are unchanged and are still what the symbolic
  construction uses, since `symbolize` needs the summation bounds to be a plain integer. The four
  constructors now also assert that the initial condition has `N + 2` components: the hand-written
  fields read the size off the state while the symbolic ones bake it in, so a mismatched `N` would
  otherwise mean two different systems depending on `symbolic`. `src/linear_wave.jl`.
### Documentation
- **Three-body problem**: the page now plots the figure-eight choreography instead of
  `hodeproblem(; timestep = .2)`. That call inherited the old default timespan `(0, 5)`, so every
  docs build integrated through the near-collision — 2554 solver warnings and an energy drift of
  `18.4`, with the plot showing three bodies flung apart by a numerical artefact rather than an
  orbit. The choreography builds quietly with a drift of `2.1e-7`. `docs/src/three_body_problem.md`.
- **Linear wave**: the page has a runnable figure again — six snapshots of the travelling pulse over
  the spatial domain, plus a heatmap of `q` over the whole ``(ξ, t)`` plane, which shows the
  one-directional travel that the snapshots only hint at. The pulse keeps its shape and moves at the
  speed `μ = 0.6` set by the initial momentum, from `ξ = -0.30` to `ξ = +0.29` over the default
  window.

  This restores, in CairoMakie, the Plots.jl example that commit `1679378` cut from the page for
  being too slow; it had been sitting unreferenced in `docs/src/linear_wave_plots` (extensionless, so
  Documenter copied it into `build/` as a static asset) and could no longer have run in any case,
  since `Plots` is not in `docs/Project.toml`. With the hand-written vector fields, construction is
  no longer what costs — `hodeproblem(N)` returns in 0.01 ms — but the *integration* still grows as
  ``n^3``, since an implicit step solves a dense `2n`-dimensional nonlinear system: 0.24 s at
  `N = 64`, 2.9 s at `N = 128`, 27.6 s at the default `Ñ = 256`. The figure is visually
  indistinguishable across all three (peak positions agree to better than 0.01), so it uses
  `N = 128`, as `docs/src/initial_condition.md` uses `Ñ = 128` and `docs/src/toda_lattice.md` shrinks
  its window. This is also the first `heatmap` in `docs/src/`. `docs/src/linear_wave.md`.

### Tests
- **`test/linear_wave_tests.jl`: 2 assertions in ~160 s → 56 assertions in ~26 s.** It built the
  default `Ñ = 256` problems and checked only their types; `lodeproblem()` alone was 155 s of symbolic
  construction. Those two constructions are kept, because they are now instantaneous and the
  function-identity assertions added alongside them (`functions(prob).f === LinearWave.linear_wave_f`
  and friends, plus `initialguess(lode).v === LinearWave.v̄`) make them the cheapest possible guard
  that the default path never routes through EulerLagrange again.

  Two testsets added, mirroring `outer_solar_system_tests.jl`: a cross-check at `N = 5` comparing every
  generated function against its hand-written counterpart (`v`, both `f` arities, `ϑ`, both `g`
  arities, `ω`, `H`, `L`, and the four-argument `H`/`L` against the five-argument ones), and an
  integration-agreement testset comparing `hodeproblem`/`lodeproblem` against each other and against
  their `symbolic = true` counterparts under `ImplicitMidpoint`. `∇V!` is checked against a central
  finite difference of `potential`, which shares no code with it, at `N = 1, 2, 3, 5, 12` — the signs
  of its four boundary corrections are verified by nothing else, and `N = 1` is exactly the case a
  peeled-boundary stencil gets wrong, since there the second and second-to-last points coincide.

  `LinearAlgebra` is now a declared dependency in `test/Project.toml`, for the same reason `Logging`
  had to be: the new `Ω ≈ [0 -I; I 0]` assertion needs `I`, and although an undeclared stdlib resolves
  under `julia --project=test` when it is already in the manifest, `Pkg.test` resolves a fresh
  environment in which it is not on the load path — so the suite passed one way and failed the other.
- **`LinearWave.lodeproblem` added to `test/lode_wiring_tests.jl`** as a regular Lagrangian
  (`2n × 2n` two-form), on a `N = 5` lattice. That file asks for every new `lodeproblem` to be listed;
  `LinearWave` was absent only because constructing it symbolically was too slow.
- **`test/eulerlagrange_ensembles_tests.jl` now passes `symbolic = true`** to its three
  `LinearWave` ensemble constructions. Without it that testset would no longer touch EulerLagrange at
  all, which is the one thing the file exists to exercise. A second testset integrates the
  hand-written ensembles at the same lattice size, which is now cheap enough to do.
- **`test/eulerlagrange_ensembles_tests.jl`: 5453 solver warnings → 0, and 4m21s → 55s.** The
  warnings all came from the three-body defaults fixed above. The runtime came from somewhere else
  entirely: 3m12s of the 4m21s was the linear-wave testset, which integrates nothing but generated
  the equations of motion for the default `Ñ = 256` (258 degrees of freedom) three times. It now
  passes `N = 20` to the `N`-first `hodeensemble`/`lodeensemble` methods, the way
  `toda_lattice_tests.jl` already did, covering the same construction plumbing in 1.0s.

  Two gaps closed while in there. Every integration now runs through a helper that fails if the
  nonlinear solver emitted a warning: a stalling implicit solve still returns a solution, so it
  previously passed every assertion — the suite used `@test_nowarn` only on problem *construction*.
  Warnings are attributed by originating module rather than caught with `@test_nowarn`, so that the
  unrelated `GeometricEquations` warning about single-sample ensembles does not trip it and
  SimpleSolvers (an indirect dependency) need not be imported. And the initial-condition ensembles
  now also integrate a `lodeensemble`; that path covered only `hodeensemble`, leaving `p₀_vec` built
  and unused. 75 assertions, up from 39.

  `Logging` is now a declared dependency in `test/Project.toml`. The warning guard needs
  `with_logger`, and although an undeclared stdlib resolves under `julia --project=test` when it is
  already in the manifest, `Pkg.test` resolves a fresh environment in which it is not on the load
  path — so the suite passed one way and failed the other.
- **`test/three_body_tests.jl`: 1341 solver warnings → 0, and real assertions instead of
  `all(isfinite, …)`.** Its `timespan = (0.0, 1.0), timestep = 0.05` pair reached past the collision,
  and the comment claiming that window "keeps the stiff implicit solves well-behaved" had it
  backwards. It now uses the module defaults, i.e. the choreography over one period, which is a
  closed collision-free orbit — so the test can assert what the old default could not support: that
  the trajectory returns to its initial condition after a period (`< 1E-6` in both `q` and `p`, the
  residual being the eight-digit precision of the tabulated constants rather than integrator error),
  that energy is conserved (`< 1E-12`), and that the Hamiltonian and Lagrangian forms agree to
  `< 1E-14` in both `q` and `p`. A sign or factor error anywhere in the vector fields breaks the
  closure outright. 8 assertions, up from 4. The unequal-mass check keeps an explicit short window,
  since unequal masses destroy the choreography.
- **`test/outer_solar_system_tests.jl` is now part of `runtests.jl`**, which the note at the end of
  that file had deferred until the problem stopped taking minutes to construct. It runs in ~12 s and
  gained a second testset checking the hand-written vector fields against the generated ones and
  `∇V!` against an independent body-by-body double sum.
- **`test/lode_wiring_tests.jl`**: each problem now carries whether its Lagrangian is regular, and
  the expected `ω` is sized accordingly (``2n × 2n`` regular, ``n × n`` degenerate). Added an
  `any(!iszero, Ω)` assertion — antisymmetry alone is satisfied vacuously by a zero matrix, which is
  exactly what EulerLagrange used to return.

## [0.7.4] — 2026-07-25

### Bug fixes
- **Lotka-Volterra 2D**: `ldaeproblem` and `ldaeproblem_slrk` passed the symplectic matrix `ω` and
  the Lagrangian `l` to `LDAEProblem` in the wrong positional order, so `functions(prob).ω` *was*
  the Lagrangian and vice versa. 0.7.2 fixed this in `lodeproblem` but not in the two `LDAE`
  constructors. `src/lotka_volterra_2d_equations.jl`.
- **Harmonic oscillator**: `ω!` had no `(Ω, t, q, v, params)` method, so evaluating the symplectic
  matrix of `lodeproblem`, `degenerate_lodeproblem` or `ldaeproblem` raised a `MethodError`; it also
  wrote a 2×2 matrix into the 1×1 one the single-degree-of-freedom forms allocate, and its
  hard-coded value `[0 -1; +1 0]` was neither the mass-aware nor the sign-correct two-form. It is
  now split in two: `ω!` for the regular Lagrangian (`Ω = 0`, since `ϑ = m v` does not depend on
  `q`, and size-agnostic) and `degenerate_ω!` for the degenerate formulation
  (`Ω = [0 m; -m 0]`, so that `Ω v = -∇H` reproduces the degenerate velocity field). Both gained
  the five-argument method. `degenerate_lodeproblem` now also passes `degenerate_lagrangian`
  instead of the regular `lagrangian`, which was dead code. `src/harmonic_oscillator.jl`.
- **Lotka-Volterra 4D**: added the missing `(Ω, t, q, v, params)` method of
  `lotka_volterra_4d_ω`, which `lodeproblem`/`ldaeproblem`/`ldaeproblem_secondary` evaluate.
  `src/lotka_volterra_4d.jl`.
- **Harmonic oscillator**: the energy constraint of the differential-algebraic forms
  (`daeproblem`, `pdaeproblem`, `hdaeproblem`, `idaeproblem`, `ldaeproblem`) referenced the
  *module-level default* initial condition, so `ϕ = H - H₀` did not vanish at `t₀` for any other
  initial data. `H₀` is now captured per problem from the problem's own initial condition.
  `src/harmonic_oscillator.jl`.
- **Harmonic oscillator**: the default initial momentum of `degenerate_iodeproblem` /
  `degenerate_lodeproblem` was built from a mass-free `ϑ`, while the problems' own `ϑ` returns
  `m·q₂` since 0.7.0. The two disagreed by a factor `m`, masked only because the default initial
  condition has zero velocity. `ϑ`/`ϑ₁`/`ϑ₂` now take the parameters, and the default is resolved
  against the parameters actually passed. `src/harmonic_oscillator.jl`.

### Changed
The three entries below alter a public signature, but each one repairs behaviour that never worked
as documented, so they are bug fixes rather than deliberate API changes: nothing could have
depended on the old form doing what it claimed.

- **Linear wave**: the number of interior points `N` was carried in `default_parameters()` but
  **silently ignored** — `hamiltonian`, `lagrangian` and the symbolic system all sized themselves
  from the module constant `Ñ = 256`, so passing a different `N` changed nothing at all. It cannot
  be a system parameter: it fixes the number of degrees of freedom and the summation bounds, so it
  does not survive `symbolize`. Following `TodaLattice`, it is now a leading positional argument of
  `hodeproblem`/`lodeproblem`/`hodeensemble`/`lodeensemble` (defaulting to `Ñ`), `hamiltonian` and
  `lagrangian` take it as a trailing argument, and `default_parameters()` is `(μ = 0.6,)`. The
  two-argument `hodeproblem(q₀, p₀)` form still works and infers `N` from `length(q₀) - 2`.
  `src/linear_wave.jl`.
- **Plotting**: `LotkaVolterra3d.plot_traces` and `LotkaVolterra4d.plot_traces` took the parameter
  tuple as their second argument, while the Lotka-Volterra 2D, massless-charged-particle and
  point-vortex versions took the problem — an inconsistency across five extensions that are
  otherwise identical in shape. All five now take the problem, which lets them read both the `:h`
  invariant and the parameters from it and allows dispatch on the problem type. Call
  `plot_traces(sol, ode)` instead of `plot_traces(sol, parameters(ode))`.
  `ext/LotkaVolterra3dPlots.jl`, `ext/LotkaVolterra4dPlots.jl`.
- **Perturbed pendulum**: the derived perturbation coefficient
  `A = 0.3ϵ sin(2ϕ) + 0.7ϵ sin(3ϕ)` was stored in `default_parameters()` next to `ϵ` and `ϕ`, so
  overriding either silently kept a stale `A` and produced an inconsistent system. It is computed
  from `ϵ` and `ϕ` by the new `perturbation(params)`, which `symbolize` handles, so the symbolic
  Hamiltonian and Lagrangian now track the dependence correctly. `src/perturbed_pendulum.jl`.

### Documentation
- **Outer solar system**: the module described "the five outer planets (Jupiter, Saturn, Uranus,
  Neptune) and Pluto" — four planets and Pluto. Also documented that building the problem is very
  slow, which 0.8.0's hand-written vector fields have since fixed. `src/outer_solar_system.jl`.
- Moved the `plot_*` docstrings of the point-vortex and massless-charged-particle extensions from
  the private `_plot_*` helpers onto the public `Module.plot_*` methods, so that `?` and
  `@autodocs` find them. `ext/PointVorticesPlots.jl`, `ext/MasslessChargedParticlePlots.jl`.
- Noted in `src/kubo_oscillator.jl` why the ensembles assemble `EnsembleProblem` by hand:
  GeometricEquations exports `SDEEnsemble`/`PSDEEnsemble`/`SPSDEEnsemble` only as type aliases,
  without the convenience constructors that `ODEEnsemble` and friends have.
- Restructured this changelog into released versions with a migration guide (below).

### Tests
- **`test/lode_wiring_tests.jl`** (new, wired into `runtests.jl`): asserts for *every*
  `lodeproblem`/`ldaeproblem` in the package that `functions(prob).ω` accepts the velocity slot the
  LODE/LDAE evaluate it with and yields an antisymmetric matrix of the right size, and that
  `functions(prob).l` is a finite scalar-valued Lagrangian. No integrator in GeometricIntegrators
  evaluates `ω`, and `check_methods` skips it, so both an `ω`/`l` swap and a missing five-argument
  method are otherwise completely silent — this is the direct regression test for the three `ω`
  bugs above.
- **Harmonic oscillator**: added a non-unit-mass testset (exact solution in both the velocity and
  momentum conventions, degenerate `ϑ`/`p₀` consistency, `Ω = [0 m; -m 0]`, `Ω v = -∇H`) and a
  DAE-energy-constraint testset (`ϕ(t₀) = 0` for a non-default initial condition across all five
  DAE forms). `test/harmonic_oscillator_tests.jl`.
- **`test/default_timespan_timestep_tests.jl`**: completed the module list, which was missing the
  seven modules added after the #83/#82 fix (`HenonHeilesPotential`, `OuterSolarSystem`,
  `PerturbedPendulum`, `MasslessChargedParticleSingular` and the three `LotkaVolterra2d` gauge
  variants) — precisely the newest code the guard was meant to cover.
- Explained the Lotka-Volterra 3D tolerance relaxation of 0.7.0 in place.
  `test/lotka_volterra_3d_tests.jl`.

### Repository hygiene
- Archived the 0.7.0 audit working files (`bugs.md`, `plan.md`, `memory.md`) under `docs/dev/`,
  with a `README.md` explaining what they are. They were agent working logs sitting in the package
  root and shipping in the released tarball.

## [0.7.3] — 2026-07-25

### Added
- **Generic invariant diagnostics**: `Diagnostics.plot_invariant_error` and
  `Diagnostics.plot_invariant_drift` plot the relative error (and its per-interval drift) of *any*
  invariant a problem carries, selected by its key in `invariants(problem)` (`:h` by default) or
  by passing the invariant function itself. `plot_energy_error`/`plot_energy_drift` are now the
  `:h` special case of these and keep their previous behaviour and axis labels.
  Motivated by problems with more than one conserved quantity — the point vortices below, and the
  guiding-centre toroidal momentum in `ChargedParticleDynamics` — which previously each needed
  their own bespoke plotting code. `src/diagnostics.jl`, `ext/DiagnosticsPlots.jl`.
- **Convergence diagnostics**: `Diagnostics.plot_convergence(h, ε; order)` (log-log error over
  time step, with an optional reference slope of the expected order) and
  `Diagnostics.plot_order(h, p)` (observed order over time step). `src/diagnostics.jl`,
  `ext/DiagnosticsPlots.jl`.
- **Point vortices**: added a `PointVorticesPlots` Makie extension providing
  `plot_phase_portrait`, `plot_solution` and `plot_traces` for both `PointVortices` and
  `PointVorticesLinear`, mirroring `MasslessChargedParticlePlots`. Both modules' problems now also
  declare their invariants, `invariants=(h=hamiltonian, p=angular_momentum)`, which they were
  missing entirely, so that the generic diagnostics above work on them; `angular_momentum` gained
  the four-argument `(t, q, p, params)` method the implicit formulations evaluate it with.
  `ext/PointVorticesPlots.jl`, `src/point_vortices.jl`, `src/point_vortices_linear.jl`.

### Tests
- Smoke tests for the new diagnostics and point-vortex plots, and documentation examples of
  `plot_invariant_error` on the point vortices' second invariant. `test/plots_tests.jl`,
  `docs/src/diagnostics.md`.

## [0.7.2] — 2026-07-24

### Bug fixes
- **Lotka-Volterra 2D**: `lodeproblem` passed `lagrangian` and `lotka_volterra_2d_ω` to
  `LODEProblem` in the wrong positional order. (The same bug in `ldaeproblem`/`ldaeproblem_slrk`
  was missed; it is fixed under *Unreleased* above.) `src/lotka_volterra_2d_equations.jl`.

### Added
- **Massless charged particle**: added `lodeproblem` and `ldaeproblem` to both
  `MasslessChargedParticle` and `MasslessChargedParticleSingular`, completing the variational
  formulations. This required the two previously missing ingredients, both derived from what the
  modules already provide: the degenerate Lagrangian `lagrangian(t, q, v, params) = ϑ⋅v − H` and
  the symplectic two-form `ω`, assembled from the per-gauge derivatives `dϑᵢdxⱼ` with the
  convention `Ωᵢⱼ = ∂ϑᵢ/∂qⱼ − ∂ϑⱼ/∂qᵢ` shared with Lotka-Volterra 2D/4D and the point vortices
  (`Ω = [0 −B; +B 0]` for both gauges, so `Ω v = −∇H`). `ω` is exported in an allocating form
  `ω(t, q, params)` mirroring `ϑ`, alongside the in-place callback
  `massless_charged_particle_ω`. Also added the `ū`/`ḡ` projection callbacks and the eight-argument
  `ψ` method that `LDAEProblem` requires, and renamed the existing `ψ` arguments to
  `(ψ, t, q, p, q̇, ṗ, params)` to match the interface it implements.
  `src/massless_charged_particle_common.jl`, `src/massless_charged_particle.jl`,
  `src/massless_charged_particle_singular.jl`.

### Tests
- **Massless charged particle two-form and Lagrangian forms**: added testsets to
  `test/massless_charged_particle_tests.jl` and `test/massless_charged_particle_singular_tests.jl`
  that compare `ω` against `ForwardDiff.jacobian` of `ϑ` (validating both the assembly and the
  hand-coded `dϑᵢdxⱼ`), check antisymmetry, `Ω₁₂ = −B`, `Ω v = −∇H`, gauge invariance of `Ω` across
  the two modules, and `∂L/∂v = ϑ`; and that integrate `lodeproblem` with
  `MidpointProjection(VPRKGauss(2))` and `ldaeproblem` with `SLRKLobattoIIIE(2)` against the
  `Gauss(8)` ODE reference. Since no integrator in GeometricIntegrators evaluates `ω` and
  `check_methods` skips it, the tests also assert the positional wiring via `functions(prob).ω` /
  `.l`. (Generalised to the whole package under *Unreleased*.)

## [0.7.1] — 2026-07-24

### Added
- **`MasslessChargedParticleSingular`**: the massless charged particle in a gauge whose vector
  potential has a single non-vanishing component (`A₂ = 0`), as required by the degenerate
  variational integrator (DVI) method. Same magnetic and electric fields, and hence the same
  dynamics, as `MasslessChargedParticle`; the shared equations moved to the new
  `src/massless_charged_particle_common.jl`, included by both modules.
  `src/massless_charged_particle_singular.jl`.
- **`HenonHeilesPotential`**: the Hénon-Heiles system as an EulerLagrange-generated
  `hodeproblem`/`lodeproblem`. `src/henon_heiles_potential.jl`.
- **`OuterSolarSystem`**: gravitational N-body model of the Sun, the four outer planets and Pluto
  (18 degrees of freedom), with initial data and constants from Hairer, Lubich & Wanner,
  *Geometric Numerical Integration*, Chapter I.2.4. `src/outer_solar_system.jl`.
- **`PerturbedPendulum`**: a mathematical pendulum with a non-separable perturbation.
  `src/perturbed_pendulum.jl`.

### Bug fixes
- Pinned plot time-axis limits to the downsampled time range, and fixed the Lotka-Volterra 2D and
  massless-charged-particle invariant-error helpers. Added `xlims` to the harmonic-oscillator and
  pendulum traces.

### Changed
- Requires GeometricSolutions v0.6.5.

## [0.7.0] — 2026-07-13

The bulk of this release is a correctness audit of every model in the package, together with a
migration of all plotting from Plots.jl/`RecipesBase` recipes to Makie package extensions and a
standardisation of the problem-construction interface. The audit's findings report, remediation
plan and execution log are archived under [`docs/dev/`](docs/dev/); the bug IDs (`B*`/`C*`) and
plan IDs (`P*`) below refer to them.

### ⚠️ Migration guide

| Before | After |
| --- | --- |
| `default_parameters` (a constant) | `default_parameters()` (a function; `default_parameters(T)` for a given float type) |
| `MyProblem.timespan`, `MyProblem.timestep` (constants) | `MyProblem.DEFAULT_TIMESPAN`, `MyProblem.DEFAULT_TIMESTEP` |
| `odeproblem(Float32)`, `hodeproblem(q₀, p₀, Float32)` | `odeproblem(Float32.(x₀); parameters = default_parameters(Float32))` |
| `Pendulum.hamiltonian(t, q, p)` | `Pendulum.hamiltonian(t, q, p, params)` |
| `LorenzAttractor.lorenz_attractor_ode()` | `LorenzAttractor.odeproblem()` |
| `KuboOscillator.kubo_oscillator_sde_1()` / `_2()` | `KuboOscillator.sdeproblem()` |
| `KuboOscillator.kubo_oscillator_sde_3()` | `KuboOscillator.sdeensemble()` |
| `kubo_oscillator_psde_*` / `_spsde_*` | `psdeproblem`/`psdeensemble`, `spsdeproblem`/`spsdeensemble` |
| `KuboOscillator` `SDEProblem(m, n, v, B, …)` | `SDEProblem(v, B, KuboNoise(), …)` (noise-object API) |
| `PointVortices.ϑ1` … `ϑ4` | `ϑ₁` … `ϑ₄` (likewise `PointVorticesLinear`) |
| `PointVortices.idoeproblem_dg` | `PointVortices.iodeproblem_dg` (the export was always spelled this way) |
| `LotkaVolterra3d` parameters `A1, A2, A3, B1, B2, B3` | `A₁, A₂, A₃, B₁, B₂, B₃` |
| `hamiltonian_iode`, `hamiltonian_pode` | `hamiltonian` (now has the `(t, q, p, params)` method) |
| `@userplot` recipes (`PlotEnergyError`, `Plot_Lotka_Volterra_2d`, …) | `plot_energy_error`, `plot_phase_portrait`, … returning a Makie `Figure` |

`LotkaVolterra3d`'s vector field and Hamiltonian changed sign convention in the `b`-terms (see
*Model fixes*), so its `reference_solution` and any stored results change accordingly.

### Bug fixes
- **Lotka-Volterra 2D** (B10/P10): `lotka_volterra_2d_v_dae` now reads the velocities from
  `q[3]`/`q[4]` instead of its own uninitialised output `v[3]`/`v[4]`.
  `src/lotka_volterra_2d_common.jl`.
- **Lotka-Volterra 3D/4D plots** (B11/P11): the plot recipes' `compute_energy_error` now resolves
  `hamiltonian` (imported from the sibling model module) instead of raising `UndefVarError`.
  (These recipe files were subsequently replaced by the Makie extensions, below.)
- **Bump initial condition** (B12/P12): the vector method of `∂s` now calls `∂s` (was `s`), so it
  returns derivatives rather than values. `src/bump_initial_condition.jl`.
- **Lorenz attractor** (B13/P12): removed the export of the never-defined `plot_lorenz_attractor`.
  `src/lorenz_attractor.jl`.
- **Harmonic oscillator** (B1/P6): fixed the `hamitlonian` typo in `oscillator_pdae_ϕ` and made the
  constraint energy-relative (`H − H₀`), so the `pdae`/`hdae`/`idae`/`ldae` constraints no longer
  raise `UndefVarError`. `src/harmonic_oscillator.jl`.
- **Three-body problem** (B4/P3): repaired `lodeproblem`, which referenced undefined
  `θ₀`/`p₀`/`θ̇` and used `lagrangian_variables(2)`; now uses the module ICs and
  `lagrangian_variables(6)`. `src/three_body_problem.jl`.
- **Massless charged particle** (B6/P4): fixed the argument order in the (dead) `ψ` constraint
  (`g₁(v,t,q,…)`). `src/massless_charged_particle.jl`.
- **Massless charged particle**: added `hamiltonian(t, q, p, params)`, which both massless modules
  were missing. All their implicit problems declare `invariants=(h=hamiltonian,)`, but
  GeometricEquations evaluates that invariant with an additional momentum/velocity slot, so
  e.g. `compute_invariant_error(t, q, p, params, invariants(iodeproblem())[:h])` raised
  `MethodError: no method matching hamiltonian(::Float64, ::Vector, ::Vector, ::NamedTuple)`.
  Mirrors the existing shim in Lotka-Volterra 2D/4D and the harmonic oscillator.
  `src/massless_charged_particle_common.jl`.
- **Linear wave** (B7/P5): `lodeproblem` now calls `LODEProblem` (was a lowercase self-call →
  `MethodError`). `src/linear_wave.jl`.
- **`timespan`/`timestep` shadowing** (#83, #82): PR #81 had renamed the module-level default
  constants `tspan`/`tstep` to `timespan`/`timestep`, shadowing the `GeometricBase.timespan` /
  `GeometricBase.timestep` functions inside every problem module. Renamed to
  `DEFAULT_TIMESPAN`/`DEFAULT_TIMESTEP`.

### Model fixes
- **Coupled harmonic oscillator** (B2/P1): corrected the Lagrangian kinetic term
  `q̇²/(2m)` → `m·q̇²/2`, so the `LODE` and `HODE` describe the same system (previously differed by
  a factor `m²`). `src/coupled_harmonic_oscillator.jl`.
- **Three-body problem** (B3/P2): added the missing body-1↔body-3 gravitational interaction to the
  potential `V` (was only pairs (1,2) and (2,3)). `src/three_body_problem.jl`.
- **Three-body problem**: fixed the Lagrangian kinetic term — it reused the momentum-form
  `T(q̇)=q̇²/(2m)` instead of `m·q̇²/2`, so the LODE and HODE disagreed for non-unit masses (the same
  class of bug as the coupled oscillator); also added a `v̄` momentum→velocity map to the
  `lodeproblem`. `src/three_body_problem.jl`.
- **Massless charged particle** (B5/P4): flipped the sign-reversed `odeproblem` vector field (and
  the documented Hamiltonian-form matrix) so the ODE agrees with the variational IODE/IDAE forms;
  the one-form `ϑ = A` is retained as authoritative. The corrected field is the physical
  **E**×**B** drift `v = (E₂/B, −E₁/B)`; the previous one was the time-reversed flow.
  `src/massless_charged_particle.jl`.
- **Harmonic oscillator** (C1/P7): threaded the mass `m` consistently through every equation form
  (ODE, PODE/HODE, SODE, IODE/LODE, degenerate IODE/LODE, DAE/PDAE constraint terms) and the
  exact/reference solution. Previously `m` was silently fixed to 1 in the dynamics while the
  Hamiltonian, Lagrangian, energy invariant and DELE derivatives already carried it, so the forms
  agreed only at `m = 1`. `src/harmonic_oscillator.jl`.
- **Lotka-Volterra 3D** (C2/P8): adopted the documented Hamiltonian `H = a·q + b·ln q` (the code
  used `− b·ln q`); flipped the `b`-term signs in the vector field `v₁,v₂,v₃` accordingly, so the
  integrated equations match the documentation (verified `v = P∇H`). `src/lotka_volterra_3d.jl`.
- **Lotka-Volterra 2D (gauge)** (B9/P9): implemented the documented gauge one-form (added the
  `d(q₁q₂)` terms `+q₂`/`+q₁` to `ϑ` and the corresponding `+1` in `dϑ₁dx₂`/`dϑ₂dx₁`); the module
  is now a genuinely distinct, gauge-equivalent variational integrator rather than a copy of the
  symmetric variant. `src/lotka_volterra_2d_gauge.jl`.

### Added
- **Plotting → CairoMakie extensions** (⚠️ breaking): migrated the remaining package plot recipes
  from Plots.jl/`RecipesBase` to Makie extensions, matching the pattern already used for the
  harmonic oscillator and pendulum. There is now one extension per problem plus a shared diagnostics
  extension, each activated when a Makie backend (e.g. `CairoMakie`) is loaded:
  - `DiagnosticsPlots` — generic diagnostics `plot_energy_error`, `plot_energy_drift`,
    `plot_constraint_error`, `plot_lagrange_multiplier` (stubs live in the new `Diagnostics` module,
    `src/diagnostics.jl`, replacing `src/plot_recipes.jl`).
  - `LotkaVolterra2dPlots` — `plot_solution`, `plot_phase_portrait`, `plot_traces`.
  - `LotkaVolterra3dPlots` / `LotkaVolterra4dPlots` — `plot_phase_portrait`, `plot_traces`.
  - `MasslessChargedParticlePlots` — `plot_solution`, `plot_phase_portrait`, `plot_traces`.

  The old `@userplot` names (`PlotEnergyError`, `Plot_Lotka_Volterra_2d`, …) are replaced by the
  snake_case functions above, which now build and return a Makie `Figure` instead of a Plots object.
  The massless-particle module's former energy/momentum-error recipes are dropped in favour of the
  generic `Diagnostics` ones.
- **Harmonic-oscillator / pendulum plotting helpers**: extended the `HarmonicOscillatorPlots` and
  `PendulumPlots` extensions with `plot_phase_portrait(sol)`, `plot_traces(sol)`, and
  `plot_hamiltonian(; …)` (energy-landscape contour), alongside the existing animation-frame
  `plot_solution`. `plot_phase_portrait(sol)` is now a uniform single-argument function across all
  problem extensions. `ext/{HarmonicOscillatorPlots,PendulumPlots}.jl`.
- **Nonlinear oscillators** (B15/P13): implemented the previously empty stub modules
  **Duffing**, **Lennard-Jones**, **Morse**, and **Mathews-Lakshmanan** oscillators. Each provides
  `hamiltonian`, `lagrangian`, and EulerLagrange-generated `hodeproblem`/`lodeproblem` constructors,
  with documentation of the standard textbook forms.
  `src/{duffing,lennard_jones,morse,mathews_lakshmanan}_oscillator.jl`.
- **EulerLagrange ensembles** (#64): `hodeensemble`/`lodeensemble` for the remaining
  EulerLagrange-based problems (double pendulum, three-body, linear wave and the four nonlinear
  oscillators), accepting either a vector of initial conditions or a vector of parameter sets.

### Changed
- **Standardised problem interface**: every problem module now exposes `DEFAULT_TIMESPAN`,
  `DEFAULT_TIMESTEP` and a `default_parameters(::Type{T} = Float64)` function, and every
  `hamiltonian`/`lagrangian` method takes `params`. The `::Type{T}` positional constructor
  overloads of `HarmonicOscillator` and `Pendulum` and the parameter-free `Pendulum.hamiltonian`
  convenience methods are gone; see the migration guide above.

### Documentation
- **Coupled harmonic oscillator** (B2/P1): fixed docstring Hamiltonian kinetic term `q` → `p`.
- **Massless charged particle** (B5/P4): corrected the Hamiltonian-form matrix in the docstring.
- **Three-body problem**: documented the previously omitted `m₃` and `G` parameters.
- **Lotka-Volterra 4D (Lagrangian)** (C4/P12): removed the stray `b₅ log q⁵` term from the
  docstring Hamiltonian (the system has four components). `src/lotka_volterra_4d_lagrangian.jl`.
- **Linear wave** (C3/P12): reconciled the documented discrete Hamiltonian `H_h` with the
  implemented one (unweighted kinetic term, `μ²/(4Δξ²)` potential), clarified that the two boundary
  points are dynamical coordinates, and fixed LaTeX/grammar typos (`\Delta_xi`, "spaces points",
  "an completely-integrable"). `docs/src/linear_wave.md`.
- **Documentation figures now use the extensions**: the phase-portrait / trajectory figures on the
  Lotka-Volterra 2D/3D/4D, massless-charged-particle, harmonic-oscillator and pendulum pages, the
  two Hamiltonian energy-landscape figures, and the pendulum time-trace figure now call the
  extension plotting functions instead of hand-rolling CairoMakie. `diagnostics.md` gained worked
  examples of `Diagnostics.plot_energy_error` and `plot_constraint_error`.
- **harmonic_oscillator.md**: wrote the previously empty "Lagrangian Formulation" and "Dynamics"
  sections (the latter with a CairoMakie phase-space simulation of the default problem).
- **rigid_body.md**: explained that all trajectories lie on the Casimir sphere $\lVert x \rVert^2$,
  so the example's `[sin θ, 0, cos θ]` initial conditions (vs. the module's `[cos θ, 0, sin θ]`)
  merely pick different orientations on that sphere — not a discrepancy.
- **Default-case simulation plots**: added CairoMakie simulations of the default problem to the
  docs of the double pendulum, Lorenz attractor, Lotka-Volterra 3D/4D, point vortices, Toda
  lattice, and the four nonlinear oscillators.
- **New navigation pages**: added documentation pages (with docstrings and a CairoMakie plot) for
  the Kubo oscillator and the linear point-vortices model, and registered them in `docs/make.jl`.
- **Doc pages** (P14): filled the empty module docstrings for the Lorenz attractor and
  Lotka-Volterra 4D model, expanded the Point Vortices docstring, and added content to the
  previously-empty pages for the Kepler problem, Hénon-Heiles system, inner/outer solar system, and
  diagnostics (marked *not yet implemented* where no backing model exists).

### Tests
- **Plotting extensions**: added `test/plots_tests.jl` (wired into `test/runtests.jl`) — smoke
  tests that each migrated plot function builds a Makie `Figure` for a short integrated solution,
  covering the `Diagnostics`, Lotka-Volterra 2D/3D/4D, and massless-charged-particle plots. Added
  `CairoMakie` to `test/Project.toml`. Plots were previously untested.
- Added tests (P15): nonlinear oscillators and three-body problem (HODE↔LODE trajectory
  agreement), massless charged particle (`Ω·v = −∇H`, i.e. ODE ↔ variational sign consistency —
  the direct regression for B5), and linear wave (constructor regression for B7).
  `test/{nonlinear_oscillators,three_body,massless_charged_particle,linear_wave}_tests.jl`.
- **Kubo oscillator**: migrated the SDE/PSDE/SPSDE constructors to the GeometricEquations
  noise-object API (added a `KuboNoise <: AbstractStochasticProcess` marker; the old
  `SDEProblem(m, n, v, B, …)` positional form is gone). The single-IC variants build problems and
  the multi-IC variants build ensembles. The Kubo test is **re-enabled** and rewritten to the new
  API (it now checks the drift/diffusion terms directly).
  `src/kubo_oscillator.jl`, `test/kubo_oscillator_tests.jl`, `test/runtests.jl`.
- Re-calibrated the Lotka-Volterra 3D test tolerances to the corrected dynamics (P8), and refreshed
  the stale `reference_solution`. `test/lotka_volterra_3d_tests.jl`.
- Added regression tests for the `timespan`/`timestep` shadowing (#83, #82) and for the
  EulerLagrange ensembles (#64). `test/default_timespan_timestep_tests.jl`,
  `test/eulerlagrange_ensembles_tests.jl`.

### Repository hygiene
- **Dropped plotting-only dependencies**: with the recipes gone, `RecipesBase`, `Measures`, and
  `LaTeXStrings` were removed from `[deps]`/`[compat]` (they were used only by the deleted plot
  files). Deleted `src/plot_recipes.jl` and
  `src/{lotka_volterra_2d,lotka_volterra_3d,lotka_volterra_4d,massless_charged_particle}_plots.jl`,
  and removed their `include`s from `src/GeometricProblems.jl`. Registered the five new extensions in
  `Project.toml`. `docs/src/lotka_volterra_2d.md`'s stale `@autodocs` on the removed
  `LotkaVolterra2dPlots` module now resolves through the problem module (docstrings live on the
  extended functions).
- **Docs plotting → CairoMakie**: migrated all documentation plotting from Plots.jl and GLMakie.jl
  to CairoMakie.jl, and dropped `Plots` and `GLMakie` from `docs/Project.toml`.
- **`.gitignore`** (P17): added `*-prev.jl` backups and the `notebooks/`, `obsolete/`,
  `prototyping/` and `references/` scratch directories (none of which were tracked). No files were
  deleted.
- **Lotka-Volterra 3D (Lagrangian)** (B14/P16): quarantined the unregistered, broken
  `src/lotka_volterra_3d_lagrangian.jl` — renamed its module `LotkaVolterra3d` →
  `LotkaVolterra3dLagrangian` to remove the name collision with the registered module, and added a
  warning docstring. It remains unregistered (a 3-D Lotka-Volterra admits no non-degenerate
  Lagrangian); not deleted.

[Unreleased]: https://github.com/JuliaGNI/GeometricProblems.jl/compare/v0.11.0...HEAD
[0.11.0]: https://github.com/JuliaGNI/GeometricProblems.jl/compare/v0.10.4...v0.11.0
[0.9.0]: https://github.com/JuliaGNI/GeometricProblems.jl/compare/v0.8.3...v0.9.0
[0.8.1]: https://github.com/JuliaGNI/GeometricProblems.jl/compare/v0.8.0...v0.8.1
[0.8.0]: https://github.com/JuliaGNI/GeometricProblems.jl/compare/v0.7.4...v0.8.0
[0.7.4]: https://github.com/JuliaGNI/GeometricProblems.jl/compare/v0.7.3...v0.7.4
[0.7.3]: https://github.com/JuliaGNI/GeometricProblems.jl/compare/v0.7.2...v0.7.3
[0.7.2]: https://github.com/JuliaGNI/GeometricProblems.jl/compare/v0.7.1...v0.7.2
[0.7.1]: https://github.com/JuliaGNI/GeometricProblems.jl/compare/v0.7.0...v0.7.1
[0.7.0]: https://github.com/JuliaGNI/GeometricProblems.jl/compare/v0.6.25...v0.7.0
