using GeometricEquations: ODEEnsemble, ODEProblem, PoissonODEProblem, functions,
                          hashamiltonian, haspoisson, hasvectorfield, invariants,
                          isconstantbracket
using GeometricIntegrators: Gauss, ImplicitMidpoint, integrate, relative_maximum_error
using GeometricProblems.HeavyTop
using GeometricSolutions: compute_invariant_error
using LinearAlgebra: dot, norm
using Test

include("helpers/allocations.jl")

const HT = HeavyTop

@test_nowarn odeproblem()
@test_nowarn odeensemble()
@test_nowarn poissonodeproblem()

@testset "$(rpad("Heavy Top: Hamiltonian, Casimirs & se(3)* Lie-Poisson bracket", 80))" begin
    params = (
        I₁ = 2.7, I₂ = 1.3, I₃ = 0.8, m = 1.4, g = 9.81, χ₁ = 0.2, χ₂ = -0.3, χ₃ = 0.9)
    z = [0.6, -0.5, 1.4, 0.3, -0.4, sqrt(1.0 - 0.3^2 - 0.4^2)]

    @test hamiltonian(0.0, z, params) ≈
          (z[1]^2 / params.I₁ + z[2]^2 / params.I₂ + z[3]^2 / params.I₃) / 2 +
          params.m * params.g * (params.χ₁ * z[4] + params.χ₂ * z[5] + params.χ₃ * z[6]) rtol = 8eps()
    @test casimir_norm(0.0, z, params) ≈ (z[4]^2 + z[5]^2 + z[6]^2) / 2 rtol = 8eps()
    @test casimir_dot(0.0, z, params) ≈
          z[1] * z[4] + z[2] * z[5] + z[3] * z[6] rtol = 8eps()

    # Check ∇H! against central finite differences.
    gH = zeros(6)
    ∇H!(gH, 0.0, z, params)
    δ = 1e-6
    gH_fd = zeros(6)
    for k in 1:6
        zp = copy(z)
        zp[k] += δ
        zm = copy(z)
        zm[k] -= δ
        gH_fd[k] = (hamiltonian(0.0, zp, params) - hamiltonian(0.0, zm, params)) / (2δ)
    end
    @test gH ≈ gH_fd rtol=1e-7 atol=1e-9

    # Skew-symmetry of se(3)* Lie-Poisson bracket: u ⋅ (P(z) w) == -(w ⋅ (P(z) u)).
    u = [0.3, -1.1, 0.8, 0.5, -0.2, 0.7]
    w = [-0.9, 0.4, 1.2, -0.6, 0.9, -0.3]
    Pw = zeros(6)
    Pu = zeros(6)
    poisson_action!(Pw, 0.0, z, w, params)
    poisson_action!(Pu, 0.0, z, u, params)
    @test dot(u, Pw) ≈ -dot(w, Pu) rtol = 8eps()

    # Casimir annihilation: ∇C₁ = (0, Γ) and ∇C₂ = (Γ, Π).
    grad_c1 = [0.0, 0.0, 0.0, z[4], z[5], z[6]]
    grad_c2 = [z[4], z[5], z[6], z[1], z[2], z[3]]
    Pc1 = zeros(6)
    Pc2 = zeros(6)
    poisson_action!(Pc1, 0.0, z, grad_c1, params)
    poisson_action!(Pc2, 0.0, z, grad_c2, params)
    @test norm(Pc1) ≤ 8eps()
    @test norm(Pc2) ≤ 8eps()

    # Callback consistency: P(z) * ∇H(z) == heavy_top_v(z).
    v_poisson = zeros(6)
    v_direct = zeros(6)
    poisson_action!(v_poisson, 0.0, z, gH, params)
    HT.heavy_top_v(v_direct, 0.0, z, params)
    @test v_poisson ≈ v_direct rtol = 8eps()
    @test dot(gH, v_direct) ≈ 0.0 atol = 16eps() * norm(gH) * norm(v_direct)
    @test dot(grad_c1, v_direct) ≈ 0.0 atol = 16eps() * norm(grad_c1) * norm(v_direct)
    @test dot(grad_c2, v_direct) ≈ 0.0 atol = 16eps() * norm(grad_c2) * norm(v_direct)

    # Aliasing safety for in-place kernels.
    z_alias = copy(z)
    ∇H!(z_alias, 0.0, z_alias, params)
    @test z_alias ≈ gH rtol = 8eps()

    z_alias = copy(z)
    HT.heavy_top_v(z_alias, 0.0, z_alias, params)
    @test z_alias ≈ v_direct rtol = 8eps()

    w_alias = copy(w)
    poisson_action!(w_alias, 0.0, z, w_alias, params)
    @test w_alias ≈ Pw rtol = 8eps()

    z_alias = copy(z)
    poisson_action!(z_alias, 0.0, z_alias, w, params)
    @test z_alias ≈ Pw rtol = 8eps()

    # Zero allocations for hot kernels (with positive control).
    @test min_allocated(hamiltonian, 0.0, z, params) == 0
    @test min_allocated(casimir_norm, 0.0, z, params) == 0
    @test min_allocated(casimir_dot, 0.0, z, params) == 0
    @test min_allocated(∇H!, gH, 0.0, z, params) == 0
    @test min_allocated(poisson_action!, Pw, 0.0, z, w, params) == 0
    @test min_allocated(HT.heavy_top_v, v_direct, 0.0, z, params) == 0
    @test min_allocated(collect, z) > 0

    # Float32 precision preservation.
    p32 = HT.default_parameters(Float32)
    z32 = Float32.(z)
    @test hamiltonian(0.0f0, z32, p32) isa Float32
    @test casimir_norm(0.0f0, z32, p32) isa Float32
    @test casimir_dot(0.0f0, z32, p32) isa Float32
end

@testset "$(rpad("Heavy Top: PoissonODEProblem & invariant conservation", 80))" begin
    params = (I₁ = 2.4, I₂ = 1.2, I₃ = 0.7, m = 1.3, g = 2.5, χ₁ = 0.1, χ₂ = -0.2, χ₃ = 0.8)
    z₀ = [0.4, -0.3, 1.8, sin(0.6), 0.0, cos(0.6)]
    tspan = (0.0, 20.0)
    dt = 0.05

    pprob = poissonodeproblem(z₀; timespan = tspan, timestep = dt, parameters = params)
    oprob = odeproblem(z₀; timespan = tspan, timestep = dt, parameters = params)
    eprob = odeensemble([HT.q₀, HT.q₁, HT.q₂];
        timespan = (0.0, 5.0), timestep = dt, parameters = params)
    params2 = merge(params, (g = 1.5,))
    params3 = merge(params, (g = 3.5,))
    eprob_sweep = odeensemble([HT.q₀, HT.q₁, HT.q₂];
        timespan = (0.0, 5.0), timestep = dt, parameters = [params, params2, params3])
    eprob_single_ic = odeensemble(HT.q₀;
        timespan = (0.0, 5.0), timestep = dt, parameters = [params, params2, params3])

    @test pprob isa PoissonODEProblem
    @test oprob isa ODEProblem
    @test eprob isa ODEEnsemble
    @test eprob_sweep isa ODEEnsemble
    @test length(eprob_sweep) == 3
    @test eprob_single_ic isa ODEEnsemble
    @test length(eprob_single_ic) == 3
    @test isconstantbracket(pprob) === false
    @test haspoisson(pprob) === true
    @test hashamiltonian(pprob) === true
    @test hasvectorfield(pprob) === true
    @test keys(invariants(pprob)) == (:h, :c₁, :c₂)
    @test keys(invariants(oprob)) == (:h, :c₁, :c₂)

    # Integrate convert(ODEProblem, pprob) and odeproblem with ImplicitMidpoint.
    psol = integrate(convert(ODEProblem, pprob), ImplicitMidpoint())
    osol = integrate(oprob, ImplicitMidpoint())

    @test psol.q[end] != z₀
    @test relative_maximum_error(psol.q, osol.q) < 1e-13

    # H (quadratic + linear) and both quadratic Casimirs C₁, C₂ are conserved to machine precision.
    _, ΔH = compute_invariant_error(psol.t, psol.q, params, invariants(pprob)[:h])
    _, ΔC₁ = compute_invariant_error(psol.t, psol.q, params, invariants(pprob)[:c₁])
    _, ΔC₂ = compute_invariant_error(psol.t, psol.q, params, invariants(pprob)[:c₂])
    @test maximum(abs, ΔH) < 1e-12
    @test maximum(abs, ΔC₁) < 1e-12
    @test maximum(abs, ΔC₂) < 1e-12

    # Gauss(2) also conserves all three invariants to round-off.
    psol_g2 = integrate(convert(ODEProblem, pprob), Gauss(2))
    _, ΔH_g2 = compute_invariant_error(psol_g2.t, psol_g2.q, params, invariants(pprob)[:h])
    _, ΔC₁_g2 = compute_invariant_error(psol_g2.t, psol_g2.q, params, invariants(pprob)[:c₁])
    _, ΔC₂_g2 = compute_invariant_error(psol_g2.t, psol_g2.q, params, invariants(pprob)[:c₂])
    @test maximum(abs, ΔH_g2) < 1e-12
    @test maximum(abs, ΔC₁_g2) < 1e-12
    @test maximum(abs, ΔC₂_g2) < 1e-12

    # Free rigid-body limit (g = 0): matches RigidBody angular momentum dynamics.
    pars_free = merge(params, (g = 0.0,))
    sol_free = integrate(
        odeproblem(z₀; timespan = (0.0, 5.0), timestep = dt, parameters = pars_free),
        ImplicitMidpoint())
    # Angular momentum norm ‖Π‖² is also conserved when g = 0.
    Π0_sq = sum(abs2, sol_free.q[0][1:3])
    @test maximum(abs(sum(abs2, sol_free.q[k][1:3]) - Π0_sq)
    for k in eachindex(sol_free.t)) <
          1e-12
end

@testset "$(rpad("Heavy Top: argument validation", 80))" begin
    pars = default_parameters()
    z6 = copy(HT.q₀)

    @test_throws r"^ArgumentError: poissonodeproblem requires a length-6 state vector q₀" poissonodeproblem(
        zeros(3))
    @test_throws r"^ArgumentError: odeproblem requires a length-6 state vector q₀" odeproblem(
        zeros(5))
    @test_throws r"^ArgumentError: odeensemble requires length-6 state vectors" odeensemble(
        [zeros(3)])
    @test_throws r"^ArgumentError: odeensemble requires length-6 state vectors" odeensemble(
        Vector{Float64}[])
    @test_throws r"^ArgumentError: odeensemble requires at least one parameter set" odeensemble(
        HT.q₀; parameters = NamedTuple[])
    @test_throws r"^ArgumentError: principal moment of inertia I₁ must be finite and positive" poissonodeproblem(;
        parameters = merge(pars, (I₁ = 0.0,)))
    @test_throws r"^ArgumentError: principal moment of inertia I₂ must be finite and positive" odeproblem(;
        parameters = merge(pars, (I₂ = -1.0,)))
    @test_throws r"^ArgumentError: principal moment of inertia I₃ must be finite and positive" poissonodeproblem(;
        parameters = merge(pars, (I₃ = Inf,)))
    @test_throws r"^ArgumentError: mass m must be finite and positive" poissonodeproblem(;
        parameters = merge(pars, (m = 0.0,)))
    @test_throws r"^ArgumentError: gravitational acceleration g must be finite" odeproblem(;
        parameters = merge(pars, (g = NaN,)))
    @test_throws r"^ArgumentError: center-of-mass coordinates" odeproblem(;
        parameters = merge(pars, (χ₂ = Inf,)))

    @test_throws r"^ArgumentError: hamiltonian requires a vector of length 6" hamiltonian(
        0.0, zeros(3), pars)
    @test_throws r"^ArgumentError: casimir_norm requires a vector of length 6" casimir_norm(
        0.0, zeros(3), pars)
    @test_throws r"^ArgumentError: casimir_dot requires a vector of length 6" casimir_dot(
        0.0, zeros(3), pars)
    @test_throws r"^ArgumentError: ∇H! requires a vector of length 6" ∇H!(
        zeros(3), 0.0, z6, pars)
    @test_throws r"^ArgumentError: poisson_action! requires a vector of length 6" poisson_action!(
        zeros(3), 0.0, z6, z6, pars)
    @test_throws r"^ArgumentError: heavy_top_v requires a vector of length 6" HT.heavy_top_v(
        zeros(6), 0.0, zeros(3), pars)
end
