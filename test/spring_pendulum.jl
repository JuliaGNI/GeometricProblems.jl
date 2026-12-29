using ForwardDiff
using GeometricEquations: NullInvariants, functions, initialguess, invariants
using GeometricEquations: timespan, timestep
using GeometricIntegrators
using GeometricProblems.SpringPendulum
using GeometricSolutions
using Test

import GeometricProblems.SpringPendulum as sp

# The model, written down independently of the module: every expected value below comes from here.
potential(q, P) = P.K * (sqrt(q[1]^2 + q[2]^2) - P.l)^2 / 2 + P.m * P.g * q[2]
L(q, v, P) = P.m * (v[1]^2 + v[2]^2) / 2 - potential(q, P)
H(q, p, P) = (p[1]^2 + p[2]^2) / (2 * P.m) + potential(q, P)

# Each parameter has a value of its own, and none is 1.
const PARAMETERS = (m = 2.0, l = 1.5, g = 3.0, K = 50.0)

# About 45 eps: a few eps for each side, and the cancellation in r - l. Vectors are compared in the
# norm, because the spring and gravity can cancel in one component of the force.
const RTOL = 1e-14
agree(a, b) = isapprox(a, b; rtol = RTOL)

# The value that an in-place function of the problem writes.
function evaluate(f!, t, x, y, P)
    out = fill(eltype(x)(NaN), length(x))
    f!(out, t, x, y, P)
    out
end

# The force of both forms at rest.
function forces(q::Vector{T}, P) where {T}
    map((hodeproblem, lodeproblem)) do problem
        evaluate(functions(problem(; parameters = P)).f, zero(T), q, zero(q), P)
    end
end

@testset "$(rpad("Spring Pendulum",80))" begin
    @testset "defaults" begin
        @test default_parameters() === (m = 1.0, l = 1.0, g = 1.0, K = 1000.0)
        @test sp.q₀ == [1.05, 0.0]
        @test sp.p₀ == [0.0, 0.0]
        @test sp.DEFAULT_TIMESPAN == (0.0, 6.0)
        @test sp.DEFAULT_TIMESTEP == 0.01
        @test invariants(hodeproblem()) isa NullInvariants
        @test invariants(lodeproblem()) isa NullInvariants
    end

    @testset "closed formulas" begin
        P = PARAMETERS
        hode = functions(hodeproblem(; parameters = P))
        lode = functions(lodeproblem(; parameters = P))
        v̄ = initialguess(lodeproblem(; parameters = P)).v

        for (t, q, v) in ((0.7, [0.6, 0.9], [0.3, -0.2]), (1.9, [-1.1, 0.4], [-0.5, 0.8]))
            p = ForwardDiff.gradient(v -> L(q, v, P), v)

            @test agree(evaluate(lode.ϑ, t, q, v, P), p)
            @test agree(evaluate(lode.f, t, q, v, P), ForwardDiff.gradient(q -> L(q, v, P), q))
            @test agree(evaluate(hode.v, t, q, p, P), v)
            @test agree(evaluate(hode.f, t, q, p, P), -ForwardDiff.gradient(q -> H(q, p, P), q))
            @test agree(evaluate(v̄, t, q, p, P), v)

            @test agree(lagrangian(t, q, v, P), L(q, v, P))
            @test agree(lode.l(t, q, v, P), L(q, v, P))
            @test agree(hamiltonian(t, q, p, P), H(q, p, P))
            @test agree(hode.h(t, q, p, P), H(q, p, P))
            pv = p[1] * v[1] + p[2] * v[2]
            @test agree(hamiltonian(t, q, p, P), pv - lagrangian(t, q, v, P))
        end
    end

    # The solver reaches round-off, where it can report `MAXITERS` or `STALLED` for a solution that
    # is exact to these bounds, so the runs of this file use `integrate`, not `integrate_quietly`.
    @testset "same trajectory" begin
        hode_sol = integrate(hodeproblem(), Gauss(4))
        lode_sol = integrate(lodeproblem(), Gauss(4))

        @test relative_maximum_error(hode_sol.q, lode_sol.q) < 1e-11
        @test relative_maximum_error(hode_sol.p, lode_sol.p) < 1e-10

        # At rest, with the spring stretched by 0.05: the energy is K 0.05² / 2.
        for sol in (hode_sol, lode_sol)
            @test maximum(abs(H(sol.q[n], sol.p[n], default_parameters()) - 1.25)
            for n in eachindex(sol.t)) < 1e-11
        end
    end

    # On the vertical axis below the pivot the spring is a harmonic oscillator about -(l + m g / K)
    # with the frequency √(K / m) = 5.
    @testset "vertical motion" begin
        for problem in (hodeproblem, lodeproblem)
            sol = integrate(
                problem([0.0, -1.42], [0.0, 0.0]; timestep = 0.05, parameters = PARAMETERS),
                Gauss(4))
            @test maximum(abs(sol.q[n][1]) for n in eachindex(sol.t)) < 1e-10
            @test maximum(abs(sol.q[n][2] - (-1.62 + 0.2 * cos(5 * sol.t[n])))
            for n in eachindex(sol.t)) < 1e-10
        end
    end

    @testset "length of the spring" begin
        scales = (Float64 => (1e-200, 1e-8, 3.0, 1e8, 1e150),
            Float32 => (1.0f-30, 1.0f-8, 3.0f0, 1.0f8, 1.0f17))
        @testset "$T, ρ = $ρ, K = $K" for (T, ρs) in scales, ρ in ρs, K in (1000, 0)
            q = T[0.6, 0.8] * ρ
            r = hypot(big(q[1]), big(q[2]))
            expected = -K * (r - 1) * big.(q) / r - [0, 1]
            for F in forces(q, (m = one(T), l = one(T), g = one(T), K = T(K)))
                @test eltype(F) == T
                @test all(isapprox.(F, expected; rtol = 8eps(T)))
            end
        end

        @testset "energy without the spring, $T" for (T, ρ) in (
            Float64 => 1e200, Float32 => 1.0f30)
            P = (m = one(T), l = one(T), g = one(T), K = zero(T))
            q, p = T[ρ, 0], T[3, 4]
            # The kinetic energy is all that is left.
            @test hamiltonian(zero(T), q, p, P) === T(12.5)
            @test lagrangian(zero(T), q, p, P) === T(12.5)
        end
    end

    @testset "singular and non-finite states" begin
        P = default_parameters()
        for q in ([0.0, 0.0], [NaN, 0.0], [0.0, NaN], [Inf, 0.0], [0.0, -Inf])
            for F in forces(q, P)
                @test all(isnan, F)
            end
        end
        @test hamiltonian(0.0, [0.0, 0.0], [0.0, 0.0], P) == 500
        @test lagrangian(0.0, [0.0, 0.0], [0.0, 0.0], P) == -500
    end

    @testset "missing parameter $name" for name in (:m, :l, :g, :K)
        P = NamedTuple(k => x for (k, x) in pairs(default_parameters()) if k != name)
        @test_throws "has no field `$name`" hodeproblem(; parameters = P)
        @test_throws "has no field `$name`" lodeproblem(; parameters = P)
    end

    @testset "element type" begin
        P = default_parameters(Float32)
        @test P === (m = 1.0f0, l = 1.0f0, g = 1.0f0, K = 1000.0f0)

        t, q, p = 0.7f0, Float32[1.05, 0.1], Float32[0.3, -0.2]
        kwargs = (timespan = (0.0f0, 0.1f0), timestep = 0.01f0, parameters = P)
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
