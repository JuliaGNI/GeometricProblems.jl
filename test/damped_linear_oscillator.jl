using ForwardDiff
using GeometricEquations: functions, timespan
using GeometricIntegrators: Gauss, ImplicitMidpoint, integrate
using GeometricProblems.DampedLinearOscillator
using GeometricSolutions: relative_maximum_error
using Test

@testset "$(rpad("Damped Linear Oscillator", 80))" begin
    @testset "Default parameters" begin
        for T in (Float32, Float64)
            p = default_parameters(T)
            @test p == (α = T(-0.1), ω = T(2.0))
            @test p.α isa T
            @test p.ω isa T
        end
        @test default_parameters() == default_parameters(Float64)
    end

    @testset "Vector field" begin
        for T in (Float32, Float64)
            params = (α = T(-0.25), ω = T(1.7))
            x = T[1.3, -0.7]
            prob = odeproblem(x; parameters = params)
            v = similar(x)
            functions(prob).v(v, zero(T), x, params)
            @test eltype(v) == T
            @test isapprox(v[1], params.α * x[1] + params.ω * x[2]; rtol = 8 * eps(T))
            @test isapprox(v[2], -params.ω * x[1] + params.α * x[2]; rtol = 8 * eps(T))
        end
    end

    @testset "Exact solution" begin
        for T in (Float32, Float64)
            params = (α = T(-0.25), ω = T(1.7))
            q0 = T[1.3, -0.7]
            t0 = T(0.4)
            @test exact_solution(t0, q0, params; t₀ = t0) == q0
            sol_t = exact_solution(T(1.5), q0, params; t₀ = t0)
            @test eltype(sol_t) == T

            t_eval = T(1.9)
            u = exact_solution(t_eval, q0, params; t₀ = t0)
            du_dt = ForwardDiff.derivative(t -> exact_solution(t, q0, params; t₀ = t0), t_eval)
            v = similar(u)
            functions(odeproblem(q0; parameters = params)).v(v, t_eval, u, params)
            @test isapprox(du_dt[1], v[1]; rtol = 8 * eps(T))
            @test isapprox(du_dt[2], v[2]; rtol = 8 * eps(T))
        end
    end

    @testset "Integration" begin
        prob = odeproblem()
        sol_g2 = integrate(prob, Gauss(2))
        ref_end = exact_solution(timespan(prob)[end], prob.ics.q, prob.parameters;
            t₀ = timespan(prob)[begin])
        @test sol_g2.q[end] != sol_g2.q[begin]
        @test isapprox(sol_g2.q[end][1], ref_end[1]; atol = 1e-8)
        @test isapprox(sol_g2.q[end][2], ref_end[2]; atol = 1e-8)
        @test relative_maximum_error(sol_g2.q[end], ref_end) < 1e-7

        sol_im = integrate(prob, ImplicitMidpoint())
        @test relative_maximum_error(sol_im.q[end], ref_end) < 2e-3
    end
end
