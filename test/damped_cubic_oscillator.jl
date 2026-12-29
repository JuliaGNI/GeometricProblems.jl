using GeometricEquations: functions, timespan
using GeometricIntegrators: Gauss, ImplicitMidpoint, integrate
using GeometricProblems.DampedCubicOscillator
using GeometricSolutions: relative_maximum_error
using Test

@testset "$(rpad("Damped Cubic Oscillator", 80))" begin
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
            @test isapprox(v[1], params.α * x[1]^3 + params.ω * x[2]^3; rtol = 8 * eps(T))
            @test isapprox(v[2], -params.ω * x[1]^3 + params.α * x[2]^3; rtol = 8 * eps(T))
        end
    end

    @testset "Conservative and uncoupled limits" begin
        # For α = 0, V(x, y) = (x^4 + y^4) / 4 is an exact invariant.
        V(q) = (q[1]^4 + q[2]^4) / 4
        prob_cons = odeproblem([1.2, -0.7]; timespan = (0.0, 2.0), timestep = 0.01,
            parameters = (α = 0.0, ω = 1.7))
        sol_cons = integrate(prob_cons, Gauss(2))
        V0 = V(sol_cons.q[begin])
        @test isapprox(V(sol_cons.q[end]), V0; rtol = 1e-8)

        # For ω = 0, the components decouple into Bernoulli ODEs with closed-form solution.
        α = -0.3
        q0 = [1.2, -0.7]
        prob_dec = odeproblem(q0; timespan = (0.0, 4.0), timestep = 0.01,
            parameters = (α = α, ω = 0.0))
        sol_dec = integrate(prob_dec, Gauss(2))
        t_end = timespan(prob_dec)[end]
        exact_end = [q0[1] / sqrt(1 - 2 * α * q0[1]^2 * t_end),
            q0[2] / sqrt(1 - 2 * α * q0[2]^2 * t_end)]
        @test isapprox(sol_dec.q[end][1], exact_end[1]; atol = 1e-10)
        @test isapprox(sol_dec.q[end][2], exact_end[2]; atol = 1e-10)
    end

    @testset "Default integration" begin
        V(q) = (q[1]^4 + q[2]^4) / 4
        prob = odeproblem()
        sol_g2 = integrate(prob, Gauss(2))
        sol_ref = integrate(prob, Gauss(4))
        @test sol_g2.q[end] != sol_g2.q[begin]
        @test V(sol_g2.q[end]) < V(sol_g2.q[begin])
        @test relative_maximum_error(sol_g2.q[end], sol_ref.q[end]) < 1e-6

        sol_im = integrate(prob, ImplicitMidpoint())
        @test relative_maximum_error(sol_im.q[end], sol_ref.q[end]) < 2e-2
    end
end
