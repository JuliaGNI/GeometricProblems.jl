# Known issues

Defects found during review and recorded, not fixed.

## KI-1 · Comments outside `test/` name test files that were renamed

- **Kind:** docs (stale comment)
- **Evidence:** the test files were renamed in the unified test layout. These lines still name
  the old names: `benchmark/linear_wave.jl:373`, `examples/point_vortices.jl:8`,
  `examples/massless_charged_particle_2d.jl:8`, `examples/lotka_volterra_2d.jl:10`,
  `examples/lotka_volterra_4d.jl:8`. Comments under `src/` name them too:
  `src/toda_lattice.jl:94`, `src/linear_wave.jl:93`, `src/lotka_volterra_2d_equations.jl:36`
  and `:59`, `src/massless_charged_particle_common.jl:23` and `:40`.
  `grep -rn '_tests\.jl' src benchmark examples` lists them.
- **Fix:** change each name to the new path under `test/`.

## KI-2 · The Euler-Lagrange ensemble tests only check that the members differ

- **Kind:** weak test
- **Evidence:** `test/integration/eulerlagrange_ensembles.jl` asserts only that the ensemble has
  two members whose solutions differ. `mutate.jl` mutants on the Duffing Hamiltonian
  (`src/duffing_oscillator.jl:43`, `β * q[1]^4 / 4` → `/ 3`) and Lagrangian (`:48`, the same
  change) both SURVIVED.
- **Fix:** compare each ensemble member with the matching single problem, or with a reference
  value.

## KI-5 · Seven of the nine examples have no recorded run against the bounds of the examples environment

- **Kind:** not verified
- **Evidence:** `examples/Project.toml` bounds `GeometricIntegrators = "0.19"` and resolves with
  GeometricIntegrators 0.19.0. `examples/harmonic_oscillator.jl` runs to the end and writes its five
  figures. `examples/pendulum.jl` fails (KI-6). The other seven were written for
  GeometricIntegrators 0.17 and SimpleSolvers 0.10, and no run against these bounds is recorded.
  The environment resolves SimpleSolvers 0.14 through GeometricIntegrators: 0.11 removes
  `Backtracking`'s `α₀`, 0.12 stops line-search warnings inside `solver_step!`, and 0.13 changes
  the default linear solver for LAPACK element types. No example calls SimpleSolvers directly, so
  only the last change can reach them, through the implicit integrators. CI runs no example.
- **Fix:** run each of the seven examples, and fix what fails in a later pull request.

## KI-6 · `examples/pendulum.jl` calls `hamiltonian` without the parameters

- **Kind:** defect
- **Evidence:** `examples/pendulum.jl:18` and `:27` call `hamiltonian.(t, q, p)`. The method in
  `src/pendulum.jl` takes `(t, q, p, params)`, so the script stops with
  `MethodError: no method matching hamiltonian(::Float64, ::Float64, ::Float64)` at line 58, in the
  first section, before any symplectic Euler call. `examples/harmonic_oscillator.jl` passes
  `Ref(params)`.
- **Fix:** pass `default_parameters()` as `harmonic_oscillator.jl` does, and run the script.

## KI-8 · The time-axis plots throw when `nplot` leaves a single sample

- **Kind:** defect
- **Evidence:** the plot extensions call `xlims!(ax, ts[begin], ts[end])` on the downsampled times,
  and Makie rejects equal limits. With a stride beyond the last step, `plot_solution(sol, ode;
  nplot = 100)` on a 5-step solution stops with `Can't set x limits to the same value 0.0.` for
  `MasslessChargedParticle`, `LotkaVolterra2d` and `PointVortices`.
  `ext/DiagnosticsPlots.jl`, `ext/LotkaVolterra3dPlots.jl`, `ext/LotkaVolterra4dPlots.jl`,
  `ext/HarmonicOscillatorPlots.jl:204` and `ext/PendulumPlots.jl:180` have the same call and are
  not probed. `ext/GuidingCenter4dPlots.jl` skips the call for a single sample
  (`_time_limits!`).
- **Fix:** skip the call when `ts[begin] == ts[end]`, as `_time_limits!` does, with a test per
  extension.

## KI-9 · Four linear-wave runs warn at round-off under GeometricIntegratorsBase 0.8's default `f_abstol`

- **Kind:** upstream
- **Evidence:** the `HODEProblem` and `HODEEnsemble` runs of `LinearWave` with
  `ImplicitMidpoint()` reach the round-off floor of their residual above the default
  `f_abstol = max(8, solversize(method, problem)) * eps(T)` of GeometricIntegratorsBase 0.8, so
  GeometricSolvers reports their steps as failed and the run loop warns. With GeometricIntegrators
  0.21.0 and GeometricIntegratorsBase 0.8.1, through `integrate_capturing_messages`:
  `hodeproblem(256; timespan = (0.0, 0.25), timestep = 1 / 400)` in `test/linear_wave.jl` gives
  `MAXITERS` after 100 iterations at residual norms 7.9e-13 to 1.48e-11; the `hodeensemble` of
  three `μ` in the same file gives `STALLED` after 2 iterations at 7.1e-15; the two
  `hodeensemble`s in `test/integration/eulerlagrange_ensembles.jl` give `STALLED` after 2
  iterations at 9.9e-15 to 6.5e-14. The `lodeensemble` of the same parameters stays silent. The
  four silence assertions pass `broken = true` to `integrate_quietly` and are reported `Broken`.
  The example of `docs/src/linear_wave.md`, `hodeproblem(128)`, warns in the same way at the
  default and passes `f_abstol = 1e-11` instead.
  The default `f_abstol` against a problem's round-off floor is
  JuliaGNI/GeometricIntegratorsBase.jl#88.
- **Fix:** once GeometricIntegratorsBase's default tolerance accepts these steps, the four
  assertions error as an Unexpected Pass; remove `broken = true` from them, and `f_abstol` from
  the example.
