module GuidingCenter4dPoincareInvariants

using PoincareInvariants

import GeometricProblems.GuidingCenter4d
import GeometricProblems.GuidingCenter4dBoozer

# `guiding_center_4d_common.jl` is included into both guiding-centre modules, so both declare these
# names and both need methods here. The one- and two-form are in-place with the
# `form(out, t, z, p)` argument order PoincareInvariants 0.5 calls, so they are passed through
# unwrapped. `D = 4`: the Lagrangian is degenerate, so the loop and the surface live in the
# four-dimensional state space, with the momentum determined by ϑ(q). The `plan` keywords default
# to PoincareInvariants' own defaults, as in `MasslessChargedParticlePoincareInvariants`.
for M in (:GuidingCenter4d, :GuidingCenter4dBoozer)
    @eval begin
        function $M.poincare_invariant_1st(N; DT = Float64, plan = PoincareInvariants.DEFAULT_FIRST_PLAN)
            FirstPI{DT, 4}($M.guiding_center_ϑ, N, plan)
        end

        function $M.poincare_invariant_2nd(N; DT = Float64, plan = PoincareInvariants.DEFAULT_SECOND_PLAN)
            SecondPI{DT, 4}($M.guiding_center_ω, N, plan)
        end
    end
end

end
