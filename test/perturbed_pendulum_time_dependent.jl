using ForwardDiff
using GeometricEquations: NullInvariants, functions, initialguess, invariants
using GeometricEquations: timespan, timestep
using GeometricIntegrators
using GeometricProblems.PerturbedPendulumTimeDependent
using GeometricSolutions
using Test

import GeometricProblems.PerturbedPendulum as pp
import GeometricProblems.PerturbedPendulumTimeDependent as ppt

# The model, written down independently of the module: every expected value below comes from here.
function A(t, P)
    φ = P.ϕ + P.Ω * t
    P.ϵ * (3 * sin(2 * φ) + 7 * sin(3 * φ)) / 10
end
L(t, q, v, P) = v^2 / 2 + P.ω^2 * cos(q) + A(t, P) * q * v + A(t, P)^2 * q^2 / 2
H(t, q, p, P) = p^2 / 2 - P.ω^2 * cos(q) - A(t, P) * q * p

# Each parameter has a value of its own, and none is 1.
const PARAMETERS = (ω = 0.7, ϵ = 0.4, ϕ = 0.2, Ω = 1.3)

# About 45 eps: a few eps for each side, and the cancellation in p - A q.
const RTOL = 1e-14
agree(a, b) = isapprox(a, b; rtol = RTOL)

# The value that an in-place function of the problem writes.
function evaluate(f!, t, x, y, P)
    out = [NaN]
    f!(out, t, [x], [y], P)
    only(out)
end

@testset "$(rpad("Perturbed Pendulum (time-dependent)",80))" begin
    @testset "defaults" begin
        @test default_parameters() === (ω = 0.5, ϵ = 0.5, ϕ = π / 3, Ω = 1.0)
        @test ppt.q₀ == [0.5]
        @test ppt.p₀ == [0.0]
        @test ppt.DEFAULT_TIMESPAN == (0.0, 10.0)
        @test ppt.DEFAULT_TIMESTEP == 0.1
        @test invariants(hodeproblem()) isa NullInvariants
        @test invariants(lodeproblem()) isa NullInvariants
    end

    @testset "closed formulas" begin
        P = PARAMETERS
        hode = functions(hodeproblem(; parameters = P))
        lode = functions(lodeproblem(; parameters = P))
        v̄ = initialguess(lodeproblem(; parameters = P)).v

        for (t, q, v) in ((0.7, 0.6, 0.3), (2.9, -1.1, 0.8))
            p = ForwardDiff.derivative(v -> L(t, q, v, P), v)

            @test agree(evaluate(lode.ϑ, t, q, v, P), p)
            @test agree(evaluate(lode.f, t, q, v, P), ForwardDiff.derivative(q -> L(t, q, v, P), q))
            @test agree(evaluate(hode.v, t, q, p, P), v)
            @test agree(evaluate(hode.f, t, q, p, P), -ForwardDiff.derivative(q -> H(t, q, p, P), q))
            @test agree(evaluate(v̄, t, q, p, P), v)

            @test agree(lagrangian(t, [q], [v], P), L(t, q, v, P))
            @test agree(lode.l(t, [q], [v], P), L(t, q, v, P))
            @test agree(hamiltonian(t, [q], [p], P), H(t, q, p, P))
            @test agree(hode.h(t, [q], [p], P), H(t, q, p, P))
            @test agree(hamiltonian(t, [q], [p], P), p * v - lagrangian(t, [q], [v], P))
        end
    end

    # The solver reaches round-off, where it can report `MAXITERS` or `STALLED` for a solution that
    # is exact to these bounds, so the runs of this file use `integrate`, not `integrate_quietly`.
    @testset "same trajectory" begin
        hode_sol = integrate(hodeproblem(), Gauss(4))
        lode_sol = integrate(lodeproblem(), Gauss(4))

        @test relative_maximum_error(hode_sol.q, lode_sol.q) < 1e-11
        @test relative_maximum_error(hode_sol.p, lode_sol.p) < 1e-11

        # The energy changes, because the Hamiltonian depends on the time.
        energies = [H(hode_sol.t[n], hode_sol.q[n][1], hode_sol.p[n][1], default_parameters())
                    for n in eachindex(hode_sol.t)]
        @test maximum(energies) - minimum(energies) > 0.05
    end

    @testset "time and phase" begin
        # A start at t = 2 is a start at t = 0 with the phase ϕ + 2Ω.
        shifted = merge(PARAMETERS, (ϕ = PARAMETERS.ϕ + 2 * PARAMETERS.Ω,))
        for problem in (hodeproblem, lodeproblem)
            late = integrate(problem(; timespan = (2.0, 7.0), parameters = PARAMETERS), Gauss(4))
            early = integrate(problem(; timespan = (0.0, 5.0), parameters = shifted), Gauss(4))
            @test relative_maximum_error(late.q, early.q) < 1e-11
        end
        @test agree(hamiltonian(2.0, [0.6], [0.3], PARAMETERS), hamiltonian(0.0, [0.6], [0.3], shifted))

        # Without rotation of the phase the problem is `PerturbedPendulum`.
        constant = merge(default_parameters(), (Ω = 0.0,))
        for form in (:hodeproblem, :lodeproblem)
            sol = integrate(getproperty(ppt, form)(; parameters = constant), Gauss(4))
            ref = integrate(getproperty(pp, form)(), Gauss(4))
            @test relative_maximum_error(sol.q, ref.q) < 1e-11
            @test relative_maximum_error(sol.p, ref.p) < 1e-11
        end
    end

    @testset "non-finite data" begin
        P = default_parameters()
        for problem in (hodeproblem, lodeproblem)
            f = functions(problem()).f
            for x in (NaN, Inf, -Inf)
                @test isnan(evaluate(f, 0.7, x, 0.3, P))
                @test isnan(evaluate(f, x, 0.6, 0.3, P))
            end
            @test evaluate(f, 0.7, 0.0, 0.0, P) == 0
        end
    end

    @testset "missing parameter $name" for name in (:ω, :ϵ, :ϕ, :Ω)
        P = NamedTuple(k => x for (k, x) in pairs(default_parameters()) if k != name)
        @test_throws "has no field `$name`" hodeproblem(; parameters = P)
        @test_throws "has no field `$name`" lodeproblem(; parameters = P)
    end

    @testset "element type" begin
        P = default_parameters(Float32)
        @test P === (ω = 0.5f0, ϵ = 0.5f0, ϕ = Float32(π) / 3, Ω = 1.0f0)
        @test default_parameters(BigFloat).ϕ == BigFloat(π) / 3

        t, q, p = 0.7f0, Float32[0.5], Float32[0.1]
        kwargs = (timespan = (0.0f0, 1.0f0), timestep = 0.1f0, parameters = P)
        hode = hodeproblem(q, p; kwargs...)
        lode = lodeproblem(q, p; kwargs...)
        @test hamiltonian(t, q, p, P) isa Float32
        @test lagrangian(t, q, p, P) isa Float32
        @test functions(hode).h(t, q, p, P) isa Float32
        @test functions(lode).l(t, q, p, P) isa Float32

        hsol, lsol = map((hode, lode)) do problem
            @test timespan(problem) === kwargs.timespan
            @test timestep(problem) === kwargs.timestep
            sol = integrate(problem, Gauss(2))
            @test sol.q[0] == q
            @test sol.p[0] == p
            @test eltype(sol.q[end]) == Float32
            @test eltype(sol.p[end]) == Float32
            @test all(isfinite, sol.q[end])
            @test all(isfinite, sol.p[end])
            @test sol.q[end] != q
            @test sol.p[end] != p
            sol
        end
        @test relative_maximum_error(hsol.q, lsol.q) < 1.0f-5
        @test relative_maximum_error(hsol.p, lsol.p) < 1.0f-5
    end
end
