using GeometricIntegrators: integrate
using Logging: Warn, current_logger, with_logger, handle_message, min_enabled_level,
               shouldlog
using Test

# Integrate, and assert that the nonlinear solver stayed quiet.
#
# An implicit step whose nonlinear solve does not converge still returns a solution rather than
# throwing — `ThreeBody.sympnets_initial_condition` is such a case, since it ends in a collision —
# so on its own it fails no assertion while filling the log with warnings. Asserting silence turns
# that into a test failure.
#
# GeometricIntegratorsBase's run loop reports each failed step itself, as a warning from its own
# module: "GeometricSolvers returned <code> at timestep n=…" for a `MAXITERS`, `STALLED` or
# `LINESEARCH_FAILED` step, the failed-step message for a `NONFINITE` or `SINGULAR` step, and a
# message for a NaN in the solution; its Hermite extrapolation of the initial guess warns from the
# same module. The filter catches every record of that module at `Warn` and above.
#
# Warnings are attributed by originating module rather than caught with `@test_nowarn`, so that
# the unrelated `GeometricEquations` warning about single-sample ensembles is ignored. The module
# is a direct test dependency for its `[compat]` bound, but it is not imported here, so the
# `:GeometricIntegratorsBase` symbol is load-bearing: should those messages move to another module,
# this filter would match nothing and every assertion built on it would pass vacuously rather than
# failing. The positive control in `three_body_problem.jl` keeps that from going unnoticed — it
# integrates a case known to complain and asserts the filter still catches it.

const SOLVER_LOG_MODULE = :GeometricIntegratorsBase

# Integrate while capturing the log, and return the distinct messages of `SOLVER_LOG_MODULE`
# alongside the solution. Records from every other module are forwarded to the enclosing logger
# rather than swallowed, so that unrelated warnings stay visible and stay catchable by an enclosing
# `@test_nowarn` or `@test_logs`.
function integrate_capturing_messages(problem, method)
    logger = TestLogger(min_level = Warn)
    solution = with_logger(() -> integrate(problem, method), logger)

    outer = current_logger()
    for l in logger.logs
        nameof(l._module) === SOLVER_LOG_MODULE && continue
        min_enabled_level(outer) <= l.level || continue
        shouldlog(outer, l.level, l._module, l.group, l.id) || continue
        handle_message(outer, l.level, l.message, l._module, l.group, l.id, l.file, l.line;
            l.kwargs...)
    end

    unique(l.message for l in logger.logs if nameof(l._module) === SOLVER_LOG_MODULE),
    solution
end

"Distinct messages of the run loop's module emitted while integrating `problem` with `method`."
function solver_messages(problem, method)
    first(integrate_capturing_messages(problem, method))
end

# `broken = true` marks a run that is known to warn: the assertion is then reported `Broken`, and
# errors as an Unexpected Pass once the run is silent.
function integrate_quietly(problem, method; broken = false)
    messages, solution = integrate_capturing_messages(problem, method)
    # Assert on the distinct messages rather than their count, so that a failure reports what the
    # solver actually complained about.
    @test isempty(messages) broken = broken # issue of the broken call sites: GeometricIntegratorsBase.jl#88
    solution
end
