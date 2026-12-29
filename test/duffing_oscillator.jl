using GeometricEquations: functions
using GeometricIntegrators: Gauss, ImplicitMidpoint, integrate
using GeometricProblems.DuffingOscillator
using GeometricSolutions: relative_maximum_error
using Test

@testset "$(rpad("Duffing Oscillator", 80))" begin
    @testset "Default parameters" begin
        for T in (Float32, Float64)
            p_cons = DuffingOscillator.default_parameters(T)
            @test p_cons == (m = T(1.0), α = T(1.0), β = T(1.0))
            @test p_cons.m isa T && p_cons.α isa T && p_cons.β isa T

            p_ode = default_ode_parameters(T)
            @test p_ode == (m = T(1.0), α = T(-1.0), β = T(1.0),
                δ = T(0.2), γ = T(0.3), ω = T(1.0))
            @test all(x -> x isa T, values(p_ode))
        end
        @test default_ode_parameters() == default_ode_parameters(Float64)
    end

    @testset "ODE vector field" begin
        for T in (Float32, Float64)
            t = T(0.6)
            x = T[1.2, -0.7]

            # Damped and harmonically forced parameters.
            params = (m = T(1.5), α = T(-0.8), β = T(1.3),
                δ = T(0.25), γ = T(0.4), ω = T(1.7))
            prob = odeproblem(x; parameters = params)
            v = similar(x)
            functions(prob).v(v, t, x, params)
            @test eltype(v) == T
            @test isapprox(v[1], x[2] / params.m; rtol = 8 * eps(T))
            @test isapprox(v[2],
                -params.α * x[1] - params.β * x[1]^3 - params.δ * x[2] +
                params.γ * sin(params.ω * t);
                rtol = 8 * eps(T))

            # Conservative 3-field parameters (missing δ, γ, ω default to zero).
            p_cons = (m = T(1.5), α = T(-0.8), β = T(1.3))
            prob_cons = odeproblem(x; parameters = p_cons)
            v_cons = similar(x)
            functions(prob_cons).v(v_cons, t, x, p_cons)
            @test eltype(v_cons) == T
            @test isapprox(v_cons[1], x[2] / p_cons.m; rtol = 8 * eps(T))
            @test isapprox(v_cons[2], -p_cons.α * x[1] - p_cons.β * x[1]^3; rtol = 8 *
                                                                                   eps(T))

            # Partial parameters (damped, unforced).
            p_damp = (m = T(1.5), α = T(-0.8), β = T(1.3), δ = T(0.25))
            v_damp = similar(x)
            functions(odeproblem(x; parameters = p_damp)).v(v_damp, t, x, p_damp)
            @test eltype(v_damp) == T
            @test isapprox(v_damp[2],
                -p_damp.α * x[1] - p_damp.β * x[1]^3 - p_damp.δ * x[2];
                rtol = 8 * eps(T))
        end

        @test_throws r"^AssertionError: length\(q₀\) == 2$" odeproblem([1.0])
        @test_throws r"^AssertionError: length\(q₀\) == 2$" odeproblem([1.0, 0.0, 0.0])
    end

    @testset "Conservative limit matches hodeproblem" begin
        params = (m = 1.5, α = 0.8, β = 1.3)
        q0 = [1.2]
        p0 = [-0.7]
        tspan = (0.0, 5.0)
        tstep = 0.02

        hsol = integrate(
            hodeproblem(q0, p0; timespan = tspan, timestep = tstep,
                parameters = params), Gauss(2))
        osol = integrate(
            odeproblem([q0[1], p0[1]]; timespan = tspan, timestep = tstep,
                parameters = params),
            Gauss(2))

        @test relative_maximum_error(osol.q[:, 1], hsol.q[:, 1]) < 1e-13
        @test relative_maximum_error(osol.q[:, 2], hsol.p[:, 1]) < 1e-13

        # Also verify passing default_parameters() directly.
        hsol_def = integrate(hodeproblem(; timespan = tspan, timestep = tstep), Gauss(2))
        osol_def = integrate(
            odeproblem(; timespan = tspan, timestep = tstep,
                parameters = DuffingOscillator.default_parameters()),
            Gauss(2))
        @test relative_maximum_error(osol_def.q[:, 1], hsol_def.q[:, 1]) < 1e-13
        @test relative_maximum_error(osol_def.q[:, 2], hsol_def.p[:, 1]) < 1e-13
    end

    @testset "Damped energy decay and forced integration" begin
        # Damped unforced: energy strictly decreases.
        p_damp = (m = 1.0, α = -1.0, β = 1.0, δ = 0.3, γ = 0.0, ω = 0.0)
        sol_damp = integrate(
            odeproblem([1.5, 0.2]; timespan = (0.0, 10.0), timestep = 0.02,
                parameters = p_damp),
            Gauss(2))
        H0 = hamiltonian(0.0, [sol_damp.q[begin][1]], [sol_damp.q[begin][2]], p_damp)
        Hend = hamiltonian(10.0, [sol_damp.q[end][1]], [sol_damp.q[end][2]], p_damp)
        @test Hend < H0

        # Default damped, harmonically forced problem.
        prob = odeproblem(; timespan = (0.0, 20.0), timestep = 0.02)
        sol_g2 = integrate(prob, Gauss(2))
        sol_ref = integrate(prob, Gauss(4))
        @test sol_g2.q[end] != sol_g2.q[begin]
        @test relative_maximum_error(sol_g2.q[end], sol_ref.q[end]) < 1e-7

        sol_im = integrate(prob, ImplicitMidpoint())
        @test relative_maximum_error(sol_im.q[end], sol_ref.q[end]) < 5e-3
    end
end
