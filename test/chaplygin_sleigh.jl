using GeometricEquations: DAEProblem, ODEEnsemble, ODEProblem, PDAEProblem,
                          functions, invariants, parameters
using GeometricIntegrators: Gauss, ImplicitMidpoint, MidpointProjection,
                            SymmetricProjection, integrate
using GeometricProblems.ChaplyginSleigh
using GeometricSolutions: compute_invariant_error
using LinearAlgebra: dot, norm
using Test

include("helpers/allocations.jl")

const CS = ChaplyginSleigh

@test_nowarn odeproblem()
@test_nowarn odeensemble()
@test_nowarn daeproblem()
@test_nowarn pdaeproblem()

@testset "$(rpad("Chaplygin Sleigh: energies, constraints & kernels", 80))" begin
    params = (m = 1.7, I = 0.9, a = 1.3)
    θ, v, ω = 0.4, -0.7, 1.2
    q = [0.5, -0.3, θ]
    p = consistent_momenta(θ, v, ω, params)
    λ = [consistent_multiplier(v, ω, params)]
    z5 = [q[1], q[2], θ, v, ω]
    z6 = vcat(q, p)

    # Consistent momenta satisfy the no-slip constraint and match the reduced kinetic energy.
    @test constraint(0.0, q, p, params) ≈ 0.0 atol = 16eps()
    @test constraint(0.0, z6, params) ≈ 0.0 atol = 16eps()
    @test hamiltonian(0.0, z5, params) ≈ hamiltonian(0.0, q, p, params) rtol = 8eps()
    @test hamiltonian(0.0, z6, params) ≈ hamiltonian(0.0, q, p, params) rtol = 8eps()

    # PDAE callbacks satisfy virtual-work orthogonality: v ⋅ g == λ * ϕ == 0 on constraint manifold.
    v3 = zeros(3)
    f3 = zeros(3)
    u3 = zeros(3)
    g3 = zeros(3)
    ϕ1 = zeros(1)
    CS.chaplygin_sleigh_pdae_v(v3, 0.0, q, p, params)
    CS.chaplygin_sleigh_pdae_f(f3, 0.0, q, p, params)
    CS.chaplygin_sleigh_pdae_u(u3, 0.0, q, p, λ, params)
    CS.chaplygin_sleigh_pdae_g(g3, 0.0, q, p, λ, params)
    CS.chaplygin_sleigh_pdae_ϕ(ϕ1, 0.0, q, p, params)
    @test f3 == zeros(3)
    @test u3 == zeros(3)
    @test abs(ϕ1[1]) ≤ 16eps()
    @test abs(dot(v3, g3)) ≤ 16eps()

    # Non-zero constraint test: v ⋅ g == λ₁ * ϕ identically even off the constraint manifold.
    p_off = [1.1, -0.8, 0.6]
    CS.chaplygin_sleigh_pdae_v(v3, 0.0, q, p_off, params)
    CS.chaplygin_sleigh_pdae_g(g3, 0.0, q, p_off, λ, params)
    CS.chaplygin_sleigh_pdae_ϕ(ϕ1, 0.0, q, p_off, params)
    @test dot(v3, g3) ≈ λ[1] * ϕ1[1] rtol = 8eps()

    # DAE callbacks match PDAE callbacks.
    v6 = zeros(6)
    u6 = zeros(6)
    CS.chaplygin_sleigh_dae_v(v6, 0.0, z6, params)
    CS.chaplygin_sleigh_dae_u(u6, 0.0, z6, λ, params)
    CS.chaplygin_sleigh_pdae_v(v3, 0.0, q, p, params)
    CS.chaplygin_sleigh_pdae_g(g3, 0.0, q, p, λ, params)
    @test v6[1:3] ≈ v3 rtol = 8eps()
    @test v6[4:6] == zeros(3)
    @test u6[1:3] == zeros(3)
    @test u6[4:6] ≈ g3 rtol = 8eps()

    # Reduced ODE energy derivative vanishes identically: dH/dt == 0.
    dz5 = zeros(5)
    CS.chaplygin_sleigh_ode_v(dz5, 0.0, z5, params)
    dH_dt = params.m * v * dz5[4] + (params.I + params.m * params.a^2) * ω * dz5[5]
    @test abs(dH_dt) ≤ 16eps()

    # Aliasing safety for ODE vector field.
    z5_alias = copy(z5)
    CS.chaplygin_sleigh_ode_v(z5_alias, 0.0, z5_alias, params)
    @test z5_alias ≈ dz5 rtol = 8eps()

    # Zero allocations for hot kernels (with positive control).
    @test min_allocated(hamiltonian, 0.0, z5, params) == 0
    @test min_allocated(hamiltonian, 0.0, z6, params) == 0
    @test min_allocated(hamiltonian, 0.0, q, p, params) == 0
    @test min_allocated(constraint, 0.0, q, p, params) == 0
    @test min_allocated(constraint, 0.0, z6, params) == 0
    @test min_allocated(CS.chaplygin_sleigh_ode_v, dz5, 0.0, z5, params) == 0
    @test min_allocated(CS.chaplygin_sleigh_pdae_v, v3, 0.0, q, p, params) == 0
    @test min_allocated(CS.chaplygin_sleigh_pdae_g, g3, 0.0, q, p, λ, params) == 0
    @test min_allocated(CS.chaplygin_sleigh_pdae_ϕ, ϕ1, 0.0, q, p, params) == 0
    @test min_allocated(CS.chaplygin_sleigh_dae_v, v6, 0.0, z6, params) == 0
    @test min_allocated(CS.chaplygin_sleigh_dae_u, u6, 0.0, z6, λ, params) == 0
    @test min_allocated(CS.chaplygin_sleigh_dae_ϕ, ϕ1, 0.0, z6, params) == 0
    @test min_allocated(collect, z5) > 0

    # Float32 precision preservation.
    p32 = default_parameters(Float32)
    z5_32 = Float32.(z5)
    q32 = Float32.(q)
    pp32 = consistent_momenta(Float32(θ), Float32(v), Float32(ω), p32)
    @test eltype(pp32) === Float32
    @test consistent_multiplier(Float32(v), Float32(ω), p32) isa Float32
    @test hamiltonian(0.0f0, z5_32, p32) isa Float32
    @test hamiltonian(0.0f0, q32, pp32, p32) isa Float32
    @test constraint(0.0f0, q32, pp32, p32) isa Float32
end

@testset "$(rpad("Chaplygin Sleigh: ODE, DAE & PDAE integration", 80))" begin
    params = (m = 1.4, I = 0.8, a = 1.2)
    θ₀, v₀, ω₀ = 0.2, -0.6, 1.1
    z₀_ode = [0.0, 0.0, θ₀, v₀, ω₀]
    q₀ = [0.0, 0.0, θ₀]
    p₀ = consistent_momenta(θ₀, v₀, ω₀, params)
    λ₀ = [consistent_multiplier(v₀, ω₀, params)]
    z₀_dae = vcat(q₀, p₀)

    oprob = odeproblem(z₀_ode; timespan = (0.0, 8.0), timestep = 0.01, parameters = params)
    dprob = daeproblem(
        z₀_dae, λ₀; timespan = (0.0, 4.0), timestep = 0.01, parameters = params)
    pprob = pdaeproblem(
        q₀, p₀, λ₀; timespan = (0.0, 4.0), timestep = 0.01, parameters = params)
    eprob = odeensemble([CS.z₀, CS.z₁, CS.z₂];
        timespan = (0.0, 2.0), timestep = 0.02, parameters = params)

    @test oprob isa ODEProblem
    @test dprob isa DAEProblem
    @test pprob isa PDAEProblem
    @test eprob isa ODEEnsemble
    @test keys(invariants(oprob)) == (:h,)
    @test keys(invariants(dprob)) == (:h,)
    @test keys(invariants(pprob)) == (:h,)

    # Integrate 5D ODE: energy is conserved and sleigh converges to straight-line forward motion.
    sol_ode = integrate(oprob, Gauss(2))
    @test sol_ode.q[end] != z₀_ode

    _, ΔH = compute_invariant_error(sol_ode.t, sol_ode.q, params, invariants(oprob)[:h])
    @test maximum(abs, ΔH) < 1e-11

    v_inf = sqrt(2 * hamiltonian(0.0, z₀_ode, params) / params.m)
    @test abs(sol_ode.q[end][4] - v_inf) < 1e-3
    @test abs(sol_ode.q[end][5]) < 0.05

    # Integrate 6D DAE with projection methods and compare against 5D ODE.
    oprob4 = odeproblem(z₀_ode; timespan = (0.0, 4.0), timestep = 0.01, parameters = params)
    sol_ode4 = integrate(oprob4, Gauss(2))
    sol_sym = integrate(dprob, SymmetricProjection(Gauss(2)))
    sol_mid = integrate(dprob, MidpointProjection(Gauss(2)))

    err_sym = maximum(
        norm(sol_sym.q[k][1:3] .- sol_ode4.q[k][1:3]) for k in eachindex(sol_ode4.t))
    err_mid = maximum(
        norm(sol_mid.q[k][1:3] .- sol_ode4.q[k][1:3]) for k in eachindex(sol_ode4.t))
    @test err_sym < 1e-3
    @test err_mid < 1e-4

    # No-slip constraint holds to round-off at every step of the DAE projection.
    maxϕ_sym = maximum(abs(constraint(sol_sym.t[k], sol_sym.q[k], params))
    for k in eachindex(sol_sym.t))
    maxϕ_mid = maximum(abs(constraint(sol_mid.t[k], sol_mid.q[k], params))
    for k in eachindex(sol_mid.t))
    @test maxϕ_sym < 1e-13
    @test maxϕ_mid < 1e-13

    # Verify PDAEProblem callbacks agree with DAEProblem at initial state.
    fns_p = functions(pprob)
    v_p = zeros(3)
    g_p = zeros(3)
    ϕ_p = zeros(1)
    fns_p.v(v_p, 0.0, q₀, p₀, params)
    fns_p.g(g_p, 0.0, q₀, p₀, λ₀, params)
    fns_p.ϕ(ϕ_p, 0.0, q₀, p₀, params)
    @test abs(ϕ_p[1]) < 1e-14
    @test abs(dot(v_p, g_p)) < 1e-14

    # Default initial state in daeproblem and pdaeproblem adapts to custom parameters
    # (including when I != a * m) and custom heading q₀[3].
    custom_params = (m = 1.0, I = 1.0, a = 2.0)
    dprob_custom = daeproblem(;
        timespan = (0.0, 0.5), timestep = 0.01, parameters = custom_params)
    pprob_custom = pdaeproblem(; parameters = custom_params)
    pprob_heading = pdaeproblem([0.1, -0.2, 0.4]; parameters = custom_params)

    @test abs(constraint(0.0, dprob_custom.ics.q, custom_params)) < 1e-14
    @test dprob_custom.ics.λ ≈ [consistent_multiplier(-0.5, 1.0, custom_params)] rtol = 8eps()
    @test abs(constraint(0.0, pprob_custom.ics.q, pprob_custom.ics.p, custom_params)) <
          1e-14
    @test pprob_custom.ics.λ ≈ [consistent_multiplier(-0.5, 1.0, custom_params)] rtol = 8eps()
    @test abs(constraint(0.0, pprob_heading.ics.q, pprob_heading.ics.p, custom_params)) <
          1e-14

    sol_custom = integrate(dprob_custom, SymmetricProjection(Gauss(2)))
    _, ΔH_custom = compute_invariant_error(
        sol_custom.t, sol_custom.q, custom_params, invariants(dprob_custom)[:h])
    @test maximum(abs, ΔH_custom) < 1e-10
end

@testset "$(rpad("Chaplygin Sleigh: argument validation", 80))" begin
    pars = default_parameters()
    @test_throws r"^ArgumentError: odeproblem requires a length-5 state vector z₀" odeproblem(
        zeros(3))
    @test_throws r"^ArgumentError: odeensemble requires length-5 state vectors" odeensemble(
        [zeros(3)])
    @test_throws r"^ArgumentError: odeensemble requires at least one parameter set" odeensemble(
        CS.z₀; parameters = NamedTuple[])
    @test_throws r"^ArgumentError: daeproblem requires a length-6 state vector z₀" daeproblem(
        zeros(5), [0.0])
    @test_throws r"^ArgumentError: daeproblem requires a length-1 multiplier vector λ₀" daeproblem(
        zeros(6), [0.0, 0.0])
    @test_throws r"^ArgumentError: pdaeproblem requires a length-3 configuration vector q₀" pdaeproblem(
        zeros(2), zeros(3), [0.0])
    @test_throws r"^ArgumentError: pdaeproblem requires a length-3 momentum vector p₀" pdaeproblem(
        zeros(3), zeros(2), [0.0])
    @test_throws r"^ArgumentError: pdaeproblem requires a length-1 multiplier vector λ₀" pdaeproblem(
        zeros(3), zeros(3), [0.0, 0.0])
    @test_throws r"^ArgumentError: mass m must be finite and positive" odeproblem(;
        parameters = (m = 0.0, I = 1.0, a = 1.0))
    @test_throws r"^ArgumentError: moment of inertia I must be finite and positive" pdaeproblem(;
        parameters = (m = 1.0, I = -1.0, a = 1.0))
    @test_throws r"^ArgumentError: center-of-mass offset a must be finite" daeproblem(;
        parameters = (m = 1.0, I = 1.0, a = NaN))
    @test_throws r"^ArgumentError: hamiltonian requires a state vector of length 5 or 6" hamiltonian(
        0.0, zeros(4), pars)
end
