using ForwardDiff
using GeometricEquations: functions, timespan
using GeometricIntegrators: Gauss, ImplicitMidpoint, integrate
using GeometricProblems.HyperbolicSystem
using GeometricSolutions: relative_maximum_error
using Test

@testset "$(rpad("Hyperbolic System", 80))" begin
    @testset "Default parameters" begin
        for T in (Float32, Float64)
            p = default_parameters(T)
            @test p == (μ = T(-0.05), λ = T(-1.0))
            @test p.μ isa T
            @test p.λ isa T
        end
        @test default_parameters() == default_parameters(Float64)
    end

    @testset "Vector field" begin
        for T in (Float32, Float64)
            params = (μ = T(-0.3), λ = T(-1.7))
            x = T[1.3, -0.7]
            prob = odeproblem(x; parameters = params)
            v = similar(x)
            functions(prob).v(v, zero(T), x, params)
            @test eltype(v) == T
            @test isapprox(v[1], params.μ * x[1]; rtol = 8 * eps(T))
            @test isapprox(v[2], params.λ * (x[2] - x[1]^2); rtol = 8 * eps(T))
        end
    end

    @testset "Exact solution" begin
        for T in (Float32, Float64)
            q0 = T[1.3, -0.7]
            t0 = T(0.4)
            t_eval = T(2.1)
            param_cases = (
                (μ = T(-0.3), λ = T(-1.7)),                # non-resonant, |Δ*τ| >= 1
                (μ = T(-0.4), λ = T(-0.8)),                # exact resonance λ == 2μ
                (μ = T(-0.4), λ = T(-0.8) + T(1e-4))       # near-resonance, 0 < |Δ*τ| < 1
            )
            for params in param_cases
                @test exact_solution(t0, q0, params; t₀ = t0) == q0
                u = exact_solution(t_eval, q0, params; t₀ = t0)
                @test eltype(u) == T
                du_dt = ForwardDiff.derivative(
                    t -> exact_solution(t, q0, params; t₀ = t0), t_eval)
                v = similar(u)
                functions(odeproblem(q0; parameters = params)).v(v, t_eval, u, params)
                @test isapprox(du_dt[1], v[1]; rtol = 8 * eps(T))
                @test isapprox(du_dt[2], v[2];
                    atol = 16 * eps(T) * abs(params.λ) * (abs(u[2]) + u[1]^2))
            end
        end
    end

    @testset "Integration" begin
        prob = odeproblem()
        sol_g2 = integrate(prob, Gauss(2))
        ref_end = exact_solution(timespan(prob)[end], prob.ics.q, prob.parameters;
            t₀ = timespan(prob)[begin])
        @test sol_g2.q[end] != sol_g2.q[begin]
        @test isapprox(sol_g2.q[end][1], ref_end[1]; atol = 1e-11)
        @test isapprox(sol_g2.q[end][2], ref_end[2]; atol = 1e-11)
        @test relative_maximum_error(sol_g2.q[end], ref_end) < 1e-10

        sol_im = integrate(prob, ImplicitMidpoint())
        @test relative_maximum_error(sol_im.q[end], ref_end) < 1e-4

        # Resonant parameter case λ == 2μ.
        res_params = (μ = -0.3, λ = -0.6)
        prob_res = odeproblem([1.2, 0.5]; timespan = (0.0, 5.0), timestep = 0.01,
            parameters = res_params)
        sol_res = integrate(prob_res, Gauss(2))
        ref_res = exact_solution(timespan(prob_res)[end], prob_res.ics.q, res_params)
        @test isapprox(sol_res.q[end][1], ref_res[1]; atol = 1e-11)
        @test isapprox(sol_res.q[end][2], ref_res[2]; atol = 1e-11)
    end
end
