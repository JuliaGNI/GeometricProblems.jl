module LotkaVolterra2dPoincareInvariants

using PoincareInvariants

import GeometricProblems.LotkaVolterra2d
import GeometricProblems.LotkaVolterra2dGauge
import GeometricProblems.LotkaVolterra2dSingular
import GeometricProblems.LotkaVolterra2dSymmetric

# `lotka_volterra_2d_equations.jl` is included into all four Lotka-Volterra 2d modules, so all four
# declare these names and all four need methods here. The bodies are identical up to the module
# they resolve their equations in, hence the loop.
#
# `poincare_invariant_1st`/`poincare_invariant_2nd` are the live interface. They build the
# invariants of PoincareInvariants 0.5 over the module's own one- and two-form: both are already
# in-place with the `form(out, t, z, p)` argument order the package calls, so they are passed
# through unwrapped. `D = 2`: these are *degenerate* Lagrangian systems, whose loop and surface
# live in the two-dimensional configuration space alone, with the momentum determined by ϑ(q).
#
# The point count `N` is the number of phase space samples. The `plan` keywords default to
# PoincareInvariants' own defaults rather than naming a plan, so that upstream stays free to change
# them: currently `FirstFourierPlan`, which takes any number of points and wants a periodic
# parameterisation (which `f_loop` is), and `SecondChebyshevPlan`, which samples at Padua points and
# rounds `N` up to the next Padua number.
#
# `f_loop`, `f_surface` and `initial_conditions_loop` stay in `src/`, since they need nothing from
# this package.
for M in (:LotkaVolterra2d, :LotkaVolterra2dGauge, :LotkaVolterra2dSingular, :LotkaVolterra2dSymmetric)
    @eval begin
        function $M.poincare_invariant_1st(N; DT = Float64, plan = PoincareInvariants.DEFAULT_FIRST_PLAN)
            FirstPI{DT, 2}($M.lotka_volterra_2d_ϑ, N, plan)
        end

        function $M.poincare_invariant_2nd(N; DT = Float64, plan = PoincareInvariants.DEFAULT_SECOND_PLAN)
            SecondPI{DT, 2}($M.lotka_volterra_2d_ω, N, plan)
        end
    end
end

end
