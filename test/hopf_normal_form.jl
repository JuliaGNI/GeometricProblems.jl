using GeometricEquations: functions, invariants, timespan
using GeometricIntegrators: Gauss, ImplicitMidpoint, integrate
using GeometricProblems.HopfNormalForm
using GeometricSolutions: relative_maximum_error
using Test

function hopf_exact(t, q0, params)
    (; ω, A) = params
    x0, y0, μ0 = q0
    r0 = hypot(x0, y0)
    θ = atan(y0, x0) + ω * t
    if iszero(μ0)
        r = r0 / sqrt(1 + 2 * A * r0^2 * t)
    else
        r = r0 * exp(μ0 * t) / sqrt(1 + (A / μ0) * r0^2 * expm1(2 * μ0 * t))
    end
    [r * cos(θ), r * sin(θ), μ0]
end

@testset "$(rpad("Hopf Normal Form", 80))" begin
    @testset "Default parameters" begin
        for T in (Float32, Float64)
            p = default_parameters(T)
            @test p == (ω = T(-1.0), A = T(1.0))
            @test p.ω isa T
            @test p.A isa T
        end
        @test default_parameters() == default_parameters(Float64)
    end

    @testset "Vector field" begin
        for T in (Float32, Float64)
            params = (ω = T(-1.7), A = T(1.3))
            z = T[0.6, -0.4, 0.7]
            prob = odeproblem(z; parameters = params)
            v = similar(z)
            functions(prob).v(v, zero(T), z, params)
            r2 = z[1]^2 + z[2]^2
            @test eltype(v) == T
            @test isapprox(v[1], z[3] * z[1] - params.ω * z[2] - params.A * z[1] * r2;
                rtol = 8 * eps(T))
            @test isapprox(v[2], params.ω * z[1] + z[3] * z[2] - params.A * z[2] * r2;
                rtol = 8 * eps(T))
            @test iszero(v[3])
        end
    end

    @testset "Exact radial and phase evolution across regimes" begin
        params = (ω = -1.7, A = 1.3)
        for q0 in ([0.4, -0.3, 0.8], [0.4, -0.3, 0.0], [0.4, -0.3, -0.5])
            prob = odeproblem(q0; timespan = (0.0, 6.0), timestep = 0.01, parameters = params)
            sol = integrate(prob, Gauss(2))
            ref_end = hopf_exact(timespan(prob)[end], q0, params)
            @test isapprox(sol.q[end][1], ref_end[1]; atol = 1e-8)
            @test isapprox(sol.q[end][2], ref_end[2]; atol = 1e-8)
            @test all(μ -> μ == q0[3], sol.q[:, 3])
        end
    end

    @testset "Invariant and default integration" begin
        prob = odeproblem()
        @test haskey(invariants(prob), :μ)
        @test invariants(prob).μ(0.0, prob.ics.q, prob.parameters) == prob.ics.q[3]

        sol_g2 = integrate(prob, Gauss(2))
        ref_end = hopf_exact(timespan(prob)[end], prob.ics.q, prob.parameters)
        @test sol_g2.q[end] != sol_g2.q[begin]
        @test isapprox(sol_g2.q[end][1], ref_end[1]; atol = 1e-8)
        @test isapprox(sol_g2.q[end][2], ref_end[2]; atol = 1e-8)
        @test all(μ -> μ == prob.ics.q[3], sol_g2.q[:, 3])
        # Approaches the supercritical limit cycle radius r* = sqrt(μ/A) = sqrt(0.5).
        @test isapprox(hypot(sol_g2.q[end][1], sol_g2.q[end][2]), sqrt(0.5); atol = 1e-4)

        sol_im = integrate(prob, ImplicitMidpoint())
        @test relative_maximum_error(sol_im.q[end], ref_end) < 2e-3
    end
end
