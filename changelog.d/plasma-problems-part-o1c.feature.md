- **Two new problem modules, `SpringPendulum` and `PerturbedPendulumTimeDependent`**, each with a
  Hamiltonian form (`hodeproblem`) and a Lagrangian form (`lodeproblem`), and a page in the manual.
  `SpringPendulum` is a point mass on a spring under gravity, in cartesian coordinates, with the
  parameters `(m, l, g, K)`; its energy is conserved. `PerturbedPendulumTimeDependent` is
  `PerturbedPendulum` with the phase `ϕ + Ω t` in place of the constant `ϕ`, with the parameters
  `(ω, ϵ, ϕ, Ω)`; its energy is not conserved. `PerturbedPendulum` itself does not change. Both
  modules compute in `Float32` when the state, the time, the step and the parameters are `Float32`.
