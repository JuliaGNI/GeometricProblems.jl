using GeometricEquations: functions, timespan
using GeometricIntegrators: Gauss, ImplicitMidpoint, integrate
using GeometricProblems.VanDerPolOscillator
using GeometricSolutions: relative_maximum_error
using Test

@testset "$(rpad("Van der Pol Oscillator", 80))" begin
    @testset "Default parameters" begin
        for T in (Float32, Float64)
            p = default_parameters(T)
            @test p == (μ = T(2.0),)
            @test p.μ isa T
        end
        @test default_parameters() == default_parameters(Float64)
    end

    @testset "Vector field" begin
        for T in (Float32, Float64)
            params = (μ = T(1.7),)
            x = T[1.3, -0.7]
            prob = odeproblem(x; parameters = params)
            v = similar(x)
            functions(prob).v(v, zero(T), x, params)
            @test eltype(v) == T
            @test isapprox(v[1], x[2]; rtol = 8 * eps(T))
            @test isapprox(v[2], -x[1] + params.μ * (one(T) - x[1]^2) * x[2]; rtol = 8 *
                                                                                     eps(T))

            v_eq = similar(x)
            functions(prob).v(v_eq, zero(T), zeros(T, 2), params)
            @test v_eq == zeros(T, 2)
        end
    end

    @testset "Harmonic limit (μ = 0)" begin
        q0 = [1.3, -0.7]
        prob = odeproblem(q0; timespan = (0.0, 5.0), timestep = 0.01, parameters = (μ = 0.0,))
        sol = integrate(prob, Gauss(2))
        t_end = timespan(prob)[end]
        exact_end = [q0[1] * cos(t_end) + q0[2] * sin(t_end),
            -q0[1] * sin(t_end) + q0[2] * cos(t_end)]
        @test isapprox(sol.q[end][1], exact_end[1]; atol = 1e-10)
        @test isapprox(sol.q[end][2], exact_end[2]; atol = 1e-10)
    end

    @testset "Limit cycle and default integration" begin
        prob = odeproblem()
        sol_g2 = integrate(prob, Gauss(2))
        sol_ref = integrate(prob, Gauss(4))
        @test sol_g2.q[end] != sol_g2.q[begin]
        @test relative_maximum_error(sol_g2.q[end], sol_ref.q[end]) < 1e-7

        sol_im = integrate(prob, ImplicitMidpoint())
        @test relative_maximum_error(sol_im.q[end], sol_ref.q[end]) < 5e-3

        # Trajectories from inside and outside converge to the same limit-cycle amplitude (~2).
        sol_in = integrate(odeproblem([0.2, 0.0]; timespan = (0.0, 25.0)), Gauss(2))
        sol_out = integrate(odeproblem([3.0, 0.0]; timespan = (0.0, 25.0)), Gauss(2))
        amp_in = maximum(abs, sol_in.q[:, 1][(end - 1000):end])
        amp_out = maximum(abs, sol_out.q[:, 1][(end - 1000):end])
        @test isapprox(amp_in, amp_out; rtol = 1e-4)
        @test isapprox(amp_in, 2.02; rtol = 1e-2)
    end
end
