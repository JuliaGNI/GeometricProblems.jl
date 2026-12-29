using GeometricEquations: functions, timespan
using GeometricIntegrators: Gauss, ImplicitMidpoint, integrate
using GeometricProblems.CylinderWake
using GeometricSolutions: relative_maximum_error
using Test

@testset "$(rpad("Cylinder Wake", 80))" begin
    @testset "Default parameters" begin
        for T in (Float32, Float64)
            p = default_parameters(T)
            @test p == (μ = T(0.1), ω = T(1.0), A = T(-0.1), λ = T(1.0))
            @test p.μ isa T
            @test p.ω isa T
            @test p.A isa T
            @test p.λ isa T
        end
        @test default_parameters() == default_parameters(Float64)
    end

    @testset "Vector field" begin
        for T in (Float32, Float64)
            params = (μ = T(0.3), ω = T(1.7), A = T(-0.2), λ = T(2.5))
            x = T[0.7, -0.4, 0.9]
            prob = odeproblem(x; parameters = params)
            v = similar(x)
            functions(prob).v(v, zero(T), x, params)
            @test eltype(v) == T
            @test isapprox(
                v[1], params.μ * x[1] - params.ω * x[2] + params.A * x[1] * x[3];
                rtol = 8 * eps(T))
            @test isapprox(
                v[2], params.ω * x[1] + params.μ * x[2] + params.A * x[2] * x[3];
                rtol = 8 * eps(T))
            @test isapprox(v[3], -params.λ * (x[3] - x[1]^2 - x[2]^2); rtol = 8 * eps(T))

            v_eq = similar(x)
            functions(prob).v(v_eq, zero(T), zeros(T, 3), params)
            @test v_eq == zeros(T, 3)
        end
    end

    @testset "Exact limit cycle" begin
        params = (μ = 0.3, ω = 1.7, A = -0.2, λ = 2.5)
        z_star = -params.μ / params.A
        r_star = sqrt(z_star)
        q0 = [r_star, 0.0, z_star]
        prob = odeproblem(q0; timespan = (0.0, 5.0), timestep = 0.01, parameters = params)
        sol = integrate(prob, Gauss(2))
        t_end = timespan(prob)[end]
        exact_end = [r_star * cos(params.ω * t_end), r_star * sin(params.ω * t_end), z_star]
        @test isapprox(sol.q[end][1], exact_end[1]; atol = 1e-8)
        @test isapprox(sol.q[end][2], exact_end[2]; atol = 1e-8)
        @test isapprox(sol.q[end][3], exact_end[3]; atol = 1e-9)
    end

    @testset "Slow manifold and default integration" begin
        prob = odeproblem()
        sol_g2 = integrate(prob, Gauss(2))
        @test sol_g2.q[end] != sol_g2.q[begin]
        x_end, y_end, z_end = sol_g2.q[end]
        r_end = hypot(x_end, y_end)
        # Approaches the limit cycle r* = sqrt(-μ/A) = 1 and slow manifold z = x^2 + y^2 = 1.
        @test isapprox(r_end, 1.0; atol = 1e-2)
        @test isapprox(z_end, 1.0; atol = 1e-2)
        @test abs(z_end - (x_end^2 + y_end^2)) < 1e-2

        sol_im = integrate(prob, ImplicitMidpoint())
        @test relative_maximum_error(sol_im.q[end], sol_g2.q[end]) < 2e-2
    end
end
