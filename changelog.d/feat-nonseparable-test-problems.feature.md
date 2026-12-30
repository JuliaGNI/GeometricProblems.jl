- **Three nonseparable Hamiltonian test problems are added**: `NonseparableOscillator`, the
  one-degree-of-freedom example of Tao (2016) with `odeproblem`, `hodeproblem` and `lodeproblem`;
  `HenonHeilesVariableMass`, the Hénon–Heiles potential with a position-dependent inverse mass,
  with the same three problems; and `HarperChain`, a periodic chain of triangular-lattice Harper
  oscillators with `odeproblem`, `hodeproblem` and an `sodeproblem` whose three pieces have exact
  explicit flows. Explicit splittings for separable Hamiltonians do not apply to any of them, so
  they test implicit, extended-phase-space and nilpotent-splitting integrators.
