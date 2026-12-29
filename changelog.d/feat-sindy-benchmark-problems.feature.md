- **Six dissipative and dynamical-system benchmark modules are added**:
  `DampedLinearOscillator`, `CylinderWake`, `HyperbolicSystem`, `DampedCubicOscillator`,
  `VanDerPolOscillator`, and `HopfNormalForm`. Each module provides `default_parameters(T)` and
  `odeproblem` with module-level `DEFAULT_TIMESPAN` and `DEFAULT_TIMESTEP` constants;
  `DampedLinearOscillator` and `HyperbolicSystem` also provide closed-form `exact_solution`
  helpers (including the resonant case ``\lambda = 2\mu`` for `HyperbolicSystem`), and
  `HopfNormalForm` registers `bifurcation_parameter` as an invariant for the conserved parameter
  state component ``\mu``.
- **`DuffingOscillator` gains `odeproblem` and `default_ode_parameters`** for the linearly damped
  and harmonically forced first-order system
  ``\dot{q} = p / m``, ``\dot{p} = -\alpha q - \beta q^3 - \delta p + \gamma \sin(\omega t)``.
  Missing damping and forcing parameters default to zero, so passing `default_parameters()`
  recovers the conservative Hamiltonian flow, while `hodeproblem`, `lodeproblem`, and their
  ensembles remain unchanged.
