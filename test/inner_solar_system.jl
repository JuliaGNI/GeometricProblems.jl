using GeometricEquations: HODEProblem, LODEProblem, functions, invariants, parameters
using GeometricIntegrators: ImplicitMidpoint, integrate, relative_maximum_error
using GeometricProblems.InnerSolarSystem
using GeometricSolutions: compute_invariant_error
using LinearAlgebra: norm
using Test

include("helpers/allocations.jl")
include("helpers/integrate_quietly.jl")

const ISS = InnerSolarSystem

@testset "$(rpad("Inner Solar System: integration & symbolic cross-check", 80))" begin
    hode = @test_nowarn hodeproblem(; timespan = (0.0, 10.0))
    lode = @test_nowarn lodeproblem(; timespan = (0.0, 10.0))

    @test hode isa HODEProblem
    @test lode isa LODEProblem
    @test keys(invariants(hode)) == (:h,)
    @test keys(invariants(lode)) == (:h,)

    hode_sol = integrate_quietly(hode, ImplicitMidpoint())
    lode_sol = integrate_quietly(lode, ImplicitMidpoint())

    @test hode_sol.q[end] != ISS.q₀
    @test relative_maximum_error(hode_sol.q, lode_sol.q) < 1e-12
    @test relative_maximum_error(hode_sol.p, lode_sol.p) < 1e-11

    hode_sym = @test_nowarn hodeproblem(; timespan = (0.0, 10.0), symbolic = true)
    lode_sym = @test_nowarn lodeproblem(; timespan = (0.0, 10.0), symbolic = true)

    hode_sym_sol = integrate_quietly(hode_sym, ImplicitMidpoint())
    lode_sym_sol = integrate_quietly(lode_sym, ImplicitMidpoint())

    @test relative_maximum_error(hode_sol.q, hode_sym_sol.q) < 1e-12
    @test relative_maximum_error(hode_sol.p, hode_sym_sol.p) < 1e-11
    @test relative_maximum_error(lode_sol.q, lode_sym_sol.q) < 1e-12
    @test relative_maximum_error(lode_sol.p, lode_sym_sol.p) < 1e-11

    # Barycentric initial conditions: center of mass and total linear momentum vanish.
    pars = default_parameters()
    Q0 = reshape(ISS.q₀, ISS.N_DIM, ISS.N_BODIES)
    P0 = reshape(ISS.p₀, ISS.N_DIM, ISS.N_BODIES)
    q_com = [sum(pars.m[i] * Q0[k, i] for i in 1:ISS.N_BODIES) for k in 1:3] / sum(pars.m)
    p_tot = [sum(P0[k, i] for i in 1:ISS.N_BODIES) for k in 1:3]
    @test norm(q_com) < 1e-14
    @test norm(p_tot) < 1e-14

    # Full-year integration conserves energy and angular momentum.
    prob_yr = hodeproblem(; timespan = (0.0, 365.25), timestep = 0.5)
    sol_yr = integrate_quietly(prob_yr, ImplicitMidpoint())
    _, ΔH = compute_invariant_error(
        sol_yr.t, sol_yr.q, sol_yr.p, pars, invariants(prob_yr)[:h])
    @test maximum(abs, ΔH) < 1e-4

    L₀ = angular_momentum(0.0, sol_yr.q[0], sol_yr.p[0], pars)
    ΔL = maximum(
        norm(angular_momentum(sol_yr.t[k], sol_yr.q[k], sol_yr.p[k], pars) .- L₀) /
        norm(L₀)
    for k in eachindex(sol_yr.t)
    )
    @test ΔL < 1e-10
end

@testset "$(rpad("Inner Solar System: hand-written matches generated & allocations", 80))" begin
    params = (G = 1.7e-4, m = [1.2, 2.5e-7, 3.1e-6, 4.2e-6, 5.3e-7])
    D = ISS.STATE_DIM

    q = copy(ISS.q₀)
    p = copy(ISS.p₀)
    v = [p[ISS.N_DIM * i - 2 + k] / params.m[i] for i in 1:ISS.N_BODIES for k in 0:2]

    hamiltonian_functions = functions(ISS.hamiltonian_system(params))
    lagrangian_functions = functions(ISS.lagrangian_system(params))

    generated = zeros(D)
    handwritten = zeros(D)

    hamiltonian_functions.v(generated, 0.0, q, p, params)
    ISS.inner_solar_system_v(handwritten, 0.0, q, p, params)
    @test generated ≈ handwritten rtol = 8eps()

    hamiltonian_functions.f(generated, 0.0, q, p, params)
    ISS.inner_solar_system_f(handwritten, 0.0, q, p, params)
    @test generated ≈ handwritten rtol = 8eps()
    @test any(!iszero, handwritten)

    lagrangian_functions.f(generated, 0.0, q, v, params)
    ISS.inner_solar_system_f(handwritten, 0.0, q, v, params)
    @test generated ≈ handwritten rtol = 8eps()

    lagrangian_functions.ϑ(generated, 0.0, q, v, params)
    ISS.inner_solar_system_ϑ(handwritten, 0.0, q, v, params)
    @test generated ≈ handwritten rtol = 8eps()
    @test any(!iszero, handwritten)

    λ = collect(1.0:D)
    lagrangian_functions.g(generated, 0.0, q, v, λ, params)
    ISS.inner_solar_system_g(handwritten, 0.0, q, v, λ, params)
    @test generated ≈ handwritten rtol = 8eps()
    @test any(!iszero, handwritten)

    @test lagrangian_functions.L(0.0, q, v, params) ≈ lagrangian(0.0, q, v, params) rtol = 8eps()
    @test hamiltonian_functions.H(0.0, q, p, params) ≈ hamiltonian(0.0, q, p, params) rtol = 8eps()

    # Cross-check ∇V! against an independent body-by-body double sum.
    function reference_∇V!(dV, q_in, pars)
        fill!(dV, 0.0)
        for i in 1:ISS.N_BODIES, j in 1:ISS.N_BODIES

            i == j && continue
            Δ = [q_in[ISS.N_DIM * i - 2 + k] - q_in[ISS.N_DIM * j - 2 + k] for k in 0:2]
            r = sqrt(sum(abs2, Δ))
            for k in 0:2
                dV[ISS.N_DIM * i - 2 + k] += pars.G * pars.m[i] * pars.m[j] * Δ[k + 1] / r^3
            end
        end
        nothing
    end

    reference = zeros(D)
    ISS.∇V!(handwritten, q, params)
    reference_∇V!(reference, q, params)
    @test handwritten ≈ reference rtol = 8eps()

    # Two-form matches EulerLagrange and canonical [0 -M; M 0].
    Ω = ones(2D, 2D)
    ISS.ω!(Ω, 0.0, q, v, params)
    @test Ω ≈ -transpose(Ω)
    @test any(!iszero, Ω)

    generated_ω = zeros(2D, 2D)
    lagrangian_functions.ω(generated_ω, 0.0, q, v, params)
    @test generated_ω ≈ Ω

    # Zero allocations for hot kernels (with positive control).
    @test min_allocated(ISS.inner_solar_system_v, handwritten, 0.0, q, p, params) == 0
    @test min_allocated(ISS.inner_solar_system_f, handwritten, 0.0, q, p, params) == 0
    @test min_allocated(ISS.inner_solar_system_ϑ, handwritten, 0.0, q, v, params) == 0
    @test min_allocated(ISS.inner_solar_system_g, handwritten, 0.0, q, λ, params) == 0
    @test min_allocated(ISS.inner_solar_system_g, handwritten, 0.0, q, v, λ, params) == 0
    @test min_allocated(ISS.∇V!, handwritten, q, params) == 0
    @test min_allocated(ISS.ω!, Ω, 0.0, q, v, params) == 0
    @test min_allocated(hamiltonian, 0.0, q, p, params) == 0
    @test min_allocated(lagrangian, 0.0, q, v, params) == 0
    @test min_allocated(collect, q) > 0

    # Float32 precision preservation.
    p32 = default_parameters(Float32)
    q32 = Float32.(ISS.q₀)
    pp32 = Float32.(ISS.p₀)
    @test hamiltonian(0.0f0, q32, pp32, p32) isa Float32
    @test lagrangian(0.0f0, q32, pp32, p32) isa Float32
    @test eltype(angular_momentum(0.0f0, q32, pp32, p32)) === Float32
end

@testset "$(rpad("Inner Solar System: argument validation", 80))" begin
    @test_throws r"^ArgumentError: hodeproblem requires a vector of length 15" hodeproblem(
        zeros(12), zeros(12))
    @test_throws r"^ArgumentError: lodeproblem requires a vector of length 15" lodeproblem(
        zeros(15), zeros(9))
    @test_throws r"^ArgumentError: gravitational constant G must be finite and positive" hodeproblem(;
        parameters = (G = 0.0, m = default_parameters().m))
    @test_throws r"^ArgumentError: mass vector m must have length 5" hodeproblem(;
        parameters = (G = ISS.G, m = [1.0, 1e-6]))
    @test_throws r"^ArgumentError: all body masses in m must be finite and positive" hodeproblem(;
        parameters = (G = ISS.G, m = [1.0, -1e-6, 1e-6, 1e-6, 1e-6]))
    @test_throws r"^ArgumentError: ω! requires a \(30, 30\) matrix Ω" ISS.ω!(
        zeros(10, 10), 0.0, ISS.q₀, default_parameters())
end
