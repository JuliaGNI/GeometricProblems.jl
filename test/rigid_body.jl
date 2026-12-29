using GeometricEquations: ODEEnsemble, ODEProblem, PoissonODEProblem, functions,
                          hashamiltonian, haspoisson, hasvectorfield, invariants,
                          isconstantbracket
using GeometricIntegrators: Gauss, ImplicitMidpoint, integrate, relative_maximum_error
using GeometricProblems.RigidBody
using GeometricSolutions: compute_invariant_error
using LinearAlgebra: dot, norm
using Test

include("helpers/allocations.jl")

const RB = RigidBody

@test_nowarn odeproblem()
@test_nowarn odeensemble()
@test_nowarn poissonodeproblem()

@testset "$(rpad("Rigid Body: Hamiltonian, Casimir & Lie-Poisson bracket", 80))" begin
    params = (I₁ = 2.7, I₂ = 1.3, I₃ = 0.8)
    q = [0.6, -0.5, 0.7]

    @test hamiltonian(0.0, q, params) ≈
          (q[1]^2 / params.I₁ + q[2]^2 / params.I₂ + q[3]^2 / params.I₃) / 2 rtol = 8eps()
    @test casimir(0.0, q, params) ≈ (q[1]^2 + q[2]^2 + q[3]^2) / 2 rtol = 8eps()

    # Check ∇H! against central finite differences.
    gH = zeros(3)
    ∇H!(gH, 0.0, q, params)
    δ = 1e-6
    gH_fd = zeros(3)
    for k in 1:3
        qp = copy(q)
        qp[k] += δ
        qm = copy(q)
        qm[k] -= δ
        gH_fd[k] = (hamiltonian(0.0, qp, params) - hamiltonian(0.0, qm, params)) / (2δ)
    end
    @test gH ≈ gH_fd rtol=1e-7 atol=1e-9

    # Lie-Poisson bracket skew-symmetry: u ⋅ (P(q) v) == -(v ⋅ (P(q) u)).
    u = [0.3, -1.1, 0.8]
    w = [-0.9, 0.4, 1.2]
    Pw = zeros(3)
    Pu = zeros(3)
    poisson_action!(Pw, 0.0, q, w, params)
    poisson_action!(Pu, 0.0, q, u, params)
    @test dot(u, Pw) ≈ -dot(w, Pu) rtol = 8eps()

    # Casimir annihilation: ∇C(q) = q, and P(q) * ∇C(q) = q × q == 0 identically.
    Pc = zeros(3)
    poisson_action!(Pc, 0.0, q, q, params)
    @test Pc == zeros(3)

    # Callback consistency: P(q) * ∇H(q) == rigid_body_v(q).
    v_poisson = zeros(3)
    v_direct = zeros(3)
    poisson_action!(v_poisson, 0.0, q, gH, params)
    RB.rigid_body_v(v_direct, 0.0, q, params)
    @test v_poisson ≈ v_direct rtol = 8eps()
    @test dot(gH, v_direct) ≈ 0.0 atol = 8eps() * norm(gH) * norm(v_direct)
    @test dot(q, v_direct) ≈ 0.0 atol = 8eps() * norm(q) * norm(v_direct)

    # Aliasing safety for in-place kernels.
    q_alias = copy(q)
    ∇H!(q_alias, 0.0, q_alias, params)
    @test q_alias ≈ gH rtol = 8eps()

    q_alias = copy(q)
    RB.rigid_body_v(q_alias, 0.0, q_alias, params)
    @test q_alias ≈ v_direct rtol = 8eps()

    w_alias = copy(w)
    poisson_action!(w_alias, 0.0, q, w_alias, params)
    @test w_alias ≈ Pw rtol = 8eps()

    q_alias = copy(q)
    poisson_action!(q_alias, 0.0, q_alias, w, params)
    @test q_alias ≈ Pw rtol = 8eps()

    # Zero allocations for hot kernels (with positive control).
    @test min_allocated(hamiltonian, 0.0, q, params) == 0
    @test min_allocated(casimir, 0.0, q, params) == 0
    @test min_allocated(∇H!, gH, 0.0, q, params) == 0
    @test min_allocated(poisson_action!, Pw, 0.0, q, w, params) == 0
    @test min_allocated(RB.rigid_body_v, v_direct, 0.0, q, params) == 0
    @test min_allocated(collect, q) > 0

    # Float32 precision preservation.
    p32 = RB.default_parameters(Float32)
    q32 = Float32[0.6, -0.5, 0.7]
    @test hamiltonian(0.0f0, q32, p32) isa Float32
    @test casimir(0.0f0, q32, p32) isa Float32
end

@testset "$(rpad("Rigid Body: PoissonODEProblem & invariant conservation", 80))" begin
    params = (I₁ = 2.4, I₂ = 1.2, I₃ = 0.7)
    q₀ = [0.6, 0.3, sqrt(1.0 - 0.6^2 - 0.3^2)]
    tspan = (0.0, 20.0)
    dt = 0.05

    pprob = poissonodeproblem(q₀; timespan = tspan, timestep = dt, parameters = params)
    oprob = odeproblem(q₀; timespan = tspan, timestep = dt, parameters = params)
    eprob = odeensemble([RB.q₀, RB.q₁, RB.q₂];
        timespan = (0.0, 5.0), timestep = dt, parameters = params)
    params2 = (I₁ = 2.6, I₂ = 1.4, I₃ = 0.8)
    params3 = (I₁ = 2.9, I₂ = 1.6, I₃ = 0.9)
    eprob_sweep = odeensemble([RB.q₀, RB.q₁, RB.q₂];
        timespan = (0.0, 5.0), timestep = dt, parameters = [params, params2, params3])
    eprob_single_ic = odeensemble(RB.q₀;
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
    @test keys(invariants(pprob)) == (:h, :c)
    @test keys(invariants(oprob)) == (:h, :c)

    # Check problem callback consistency.
    fns = functions(pprob)
    gH = zeros(3)
    vp = zeros(3)
    vv = zeros(3)
    fns.∇H(gH, 0.0, q₀, params)
    fns.poisson(vp, 0.0, q₀, gH, params)
    fns.v(vv, 0.0, q₀, params)
    @test vp ≈ vv rtol = 8eps()

    # Integrate convert(ODEProblem, pprob) and odeproblem with ImplicitMidpoint.
    psol = integrate(convert(ODEProblem, pprob), ImplicitMidpoint())
    osol = integrate(oprob, ImplicitMidpoint())

    @test psol.q[end] != q₀
    @test relative_maximum_error(psol.q, osol.q) < 1e-13

    # Both H and C are quadratic invariants, so ImplicitMidpoint conserves them to round-off.
    _, ΔH = compute_invariant_error(psol.t, psol.q, params, invariants(pprob)[:h])
    _, ΔC = compute_invariant_error(psol.t, psol.q, params, invariants(pprob)[:c])
    @test maximum(abs, ΔH) < 1e-12
    @test maximum(abs, ΔC) < 1e-12

    # Higher-order Gauss(2) also conserves both quadratic invariants to round-off.
    psol_g2 = integrate(convert(ODEProblem, pprob), Gauss(2))
    _, ΔH_g2 = compute_invariant_error(psol_g2.t, psol_g2.q, params, invariants(pprob)[:h])
    _, ΔC_g2 = compute_invariant_error(psol_g2.t, psol_g2.q, params, invariants(pprob)[:c])
    @test maximum(abs, ΔH_g2) < 1e-12
    @test maximum(abs, ΔC_g2) < 1e-12
end

@testset "$(rpad("Rigid Body: argument validation", 80))" begin
    pars = RB.default_parameters()
    q3 = [1.0, 0.0, 0.0]

    @test_throws r"^ArgumentError: poissonodeproblem requires a length-3 state vector q₀" poissonodeproblem([
        1.0, 0.0])
    @test_throws r"^ArgumentError: odeproblem requires a length-3 state vector q₀" odeproblem([
        1.0, 0.0, 0.0, 0.0])
    @test_throws r"^ArgumentError: odeensemble requires length-3 state vectors" odeensemble([
        [1.0, 0.0]])
    @test_throws r"^ArgumentError: odeensemble requires length-3 state vectors" odeensemble(
        [1.0, 0.0]; parameters = [pars, pars])
    @test_throws r"^ArgumentError: odeensemble requires length-3 state vectors" odeensemble(
        Vector{Float64}[])
    @test_throws r"^ArgumentError: odeensemble requires at least one parameter set" odeensemble(
        RB.q₀; parameters = NamedTuple[])
    @test_throws r"^ArgumentError: principal moment of inertia I₁ must be finite and positive" odeensemble(
        [RB.q₀, RB.q₁]; parameters = [pars, (I₁ = 0.0, I₂ = 1.0, I₃ = 1.0)])
    @test_throws r"^ArgumentError: principal moment of inertia I₁ must be finite and positive" poissonodeproblem(;
        parameters = (I₁ = 0.0, I₂ = 1.0, I₃ = 2.0))
    @test_throws r"^ArgumentError: principal moment of inertia I₂ must be finite and positive" odeproblem(;
        parameters = (I₁ = 2.0, I₂ = -1.0, I₃ = 0.5))
    @test_throws r"^ArgumentError: principal moment of inertia I₃ must be finite and positive" poissonodeproblem(;
        parameters = (I₁ = 2.0, I₂ = 1.0, I₃ = NaN))

    @test_throws r"^ArgumentError: hamiltonian requires a vector of length 3" hamiltonian(
        0.0, [1.0, 2.0], pars)
    @test_throws r"^ArgumentError: casimir requires a vector of length 3" casimir(
        0.0, [1.0, 2.0], pars)
    @test_throws r"^ArgumentError: ∇H! requires a vector of length 3" ∇H!(
        zeros(2), 0.0, q3, pars)
    @test_throws r"^ArgumentError: poisson_action! requires a vector of length 3" poisson_action!(
        zeros(2), 0.0, q3, q3, pars)
    @test_throws r"^ArgumentError: rigid_body_v requires a vector of length 3" RB.rigid_body_v(
        zeros(3), 0.0, zeros(2), pars)
end
