using GeometricEquations: MetriplecticODEProblem, ODEProblem, functions, hasentropy,
                          hashamiltonian, hasmetric, haspoisson, hasvectorfield,
                          initialstate, invariants, isconstantbracket, isconstantmetric,
                          parameters
using GeometricIntegrators: Gauss, ImplicitMidpoint, integrate, relative_maximum_error
using GeometricProblems.DampedNonlinearOscillator
using LinearAlgebra: dot, eigvals, norm
using Test

include("helpers/allocations.jl")

const DNO = DampedNonlinearOscillator

@testset "$(rpad("Damped Nonlinear Oscillator: potentials, gradients & brackets", 80))" begin
    params = (m = 1.7, κ = 2.3, T₀ = 1.4, γ = 0.08)
    z = [0.9, -0.6, 0.25]

    @test hamiltonian(0.0, z, params) ≈
          z[2]^2 / (2 * params.m) - params.κ * cos(z[1]) + params.T₀ * z[3] rtol = 8eps()
    @test entropy(0.0, z, params) ≈ z[3] rtol = 8eps()

    # Check ∇H! and ∇S! against central finite differences.
    gH = zeros(3)
    gS = zeros(3)
    ∇H!(gH, 0.0, z, params)
    ∇S!(gS, 0.0, z, params)

    δ = 1e-6
    gH_fd = zeros(3)
    gS_fd = zeros(3)
    for k in 1:3
        zp = copy(z)
        zp[k] += δ
        zm = copy(z)
        zm[k] -= δ
        gH_fd[k] = (hamiltonian(0.0, zp, params) - hamiltonian(0.0, zm, params)) / (2δ)
        gS_fd[k] = (entropy(0.0, zp, params) - entropy(0.0, zm, params)) / (2δ)
    end
    @test gH ≈ gH_fd rtol=1e-7 atol=1e-9
    @test gS ≈ gS_fd rtol=1e-7 atol=1e-9
    @test gS == [0.0, 0.0, 1.0]

    # Poisson matrix: skew-symmetric and exact degeneracy P * ∇S = 0.
    P = poisson_matrix()
    @test size(P) == (3, 3)
    @test P == -transpose(P)
    @test P * gS == zeros(3)

    # Metric matrix: symmetric, positive semidefinite, rank-1, and exact degeneracy G * ∇H = 0.
    G = metric_matrix(z, params)
    @test size(G) == (3, 3)
    @test G == metric_matrix(0.0, z, params)
    @test G == metric_matrix(z, (m = params.m, T₀ = params.T₀, γ = params.γ))
    @test G == transpose(G)
    evals = eigvals(G)
    @test minimum(evals) >= -1e-14
    @test evals[1] ≈ 0.0 atol = 1e-14
    @test evals[2] ≈ 0.0 atol = 1e-14
    @test evals[3] ≈ (params.γ / params.T₀) * (params.T₀^2 + (z[2] / params.m)^2) rtol = 8eps()
    @test norm(G * gH) <= 8eps() * norm(G) * norm(gH)

    # Matrix-free metric_action! matches G * g on general vector and annihilates ∇H identically.
    g_arb = [0.4, -1.3, 0.7]
    out_arb = zeros(3)
    metric_action!(out_arb, 0.0, z, g_arb, params)
    @test out_arb ≈ G * g_arb rtol = 8eps()

    out_deg = zeros(3)
    metric_action!(out_deg, 0.0, z, gH, params)
    @test out_deg == zeros(3)

    # Callback consistency: P * ∇H + G * ∇S == v.
    v_direct = zeros(3)
    DNO.damped_nonlinear_oscillator_v(v_direct, 0.0, z, params)
    out_metric = zeros(3)
    metric_action!(out_metric, 0.0, z, gS, params)
    v_from_brackets = P * gH + out_metric
    @test v_direct ≈ v_from_brackets rtol = 8eps()
    @test dot(gH, v_direct) ≈ 0.0 atol = 8eps() * norm(gH) * norm(v_direct)
    @test dot(gS, v_direct) > 0.0

    # Aliasing safety for in-place kernels.
    z_alias = copy(z)
    ∇H!(z_alias, 0.0, z_alias, params)
    @test z_alias ≈ gH rtol = 8eps()

    z_alias = copy(z)
    DNO.damped_nonlinear_oscillator_v(z_alias, 0.0, z_alias, params)
    @test z_alias ≈ v_direct rtol = 8eps()

    g_alias = copy(g_arb)
    metric_action!(g_alias, 0.0, z, g_alias, params)
    @test g_alias ≈ out_arb rtol = 8eps()

    z_alias = copy(z)
    metric_action!(z_alias, 0.0, z_alias, g_arb, params)
    @test z_alias ≈ out_arb rtol = 8eps()

    # Zero allocations for hot kernels (with positive control).
    @test min_allocated(hamiltonian, 0.0, z, params) == 0
    @test min_allocated(entropy, 0.0, z, params) == 0
    @test min_allocated(∇H!, gH, 0.0, z, params) == 0
    @test min_allocated(∇S!, gS, 0.0, z, params) == 0
    @test min_allocated(metric_action!, out_arb, 0.0, z, g_arb, params) == 0
    @test min_allocated(DNO.damped_nonlinear_oscillator_v, v_direct, 0.0, z, params) == 0
    @test min_allocated(collect, z) > 0

    # Float32 and Float64 precision preservation.
    p32 = default_parameters(Float32)
    p64 = default_parameters(Float64)
    @test all(x -> x isa Float32, values(p32))
    @test all(x -> x isa Float64, values(p64))
    z32 = Float32[0.9, -0.6, 0.25]
    @test hamiltonian(0.0f0, z32, p32) isa Float32
    @test entropy(0.0f0, z32, p32) isa Float32
    @test eltype(poisson_matrix(Float32)) === Float32
    @test eltype(metric_matrix(z32, p32)) === Float32
    mprob32 = metriplecticodeproblem(z32;
        timespan = (0.0f0, 1.0f0), timestep = 0.02f0, parameters = p32)
    @test mprob32 isa MetriplecticODEProblem
end

@testset "$(rpad("Damped Nonlinear Oscillator: MetriplecticODEProblem & thermodynamics", 80))" begin
    params = (m = 1.3, κ = 2.7, T₀ = 1.2, γ = 0.06)
    z₀ = [1.1, 0.3, 0.0]
    tspan = (0.0, 10.0)
    dt = 0.02

    mprob = metriplecticodeproblem(z₀; timespan = tspan, timestep = dt, parameters = params)
    oprob = odeproblem(z₀; timespan = tspan, timestep = dt, parameters = params)

    @test mprob isa MetriplecticODEProblem
    @test oprob isa ODEProblem
    @test isconstantbracket(mprob) === true
    @test isconstantmetric(mprob) === false
    @test haspoisson(mprob) === true
    @test hasmetric(mprob) === true
    @test hasentropy(mprob) === true
    @test hashamiltonian(mprob) === true
    @test hasvectorfield(mprob) === true
    @test keys(invariants(mprob)) == (:h,)
    @test keys(invariants(oprob)) == (:h,)

    # metric_matrix accepts TimeVariable and StateVariable from GeometricEquations.
    st = initialstate(mprob)
    @test !(st.time isa Real)
    @test metric_matrix(st.time, st.q, params) == metric_matrix(z₀, params)

    # Callback consistency through GeometricEquations.functions(mprob).
    fns = functions(mprob)
    gH = zeros(3)
    gS = zeros(3)
    vp = zeros(3)
    vm = zeros(3)
    v_m = zeros(3)
    fns.∇H(gH, 0.0, z₀, params)
    fns.∇S(gS, 0.0, z₀, params)
    fns.poisson(vp, 0.0, z₀, gH, params)
    fns.metric(vm, 0.0, z₀, gS, params)
    fns.v(v_m, 0.0, z₀, params)
    @test vp .+ vm ≈ v_m rtol = 8eps()

    # Exact degeneracy through problem callbacks.
    deg_p = zeros(3)
    deg_g = zeros(3)
    fns.poisson(deg_p, 0.0, z₀, gS, params)
    fns.metric(deg_g, 0.0, z₀, gH, params)
    @test deg_p == zeros(3)
    @test deg_g == zeros(3)

    # Integration via ImplicitMidpoint on convert(ODEProblem, mprob) and odeproblem.
    msol = integrate(convert(ODEProblem, mprob), ImplicitMidpoint())
    osol = integrate(oprob, ImplicitMidpoint())

    @test msol.q[end] != z₀
    @test relative_maximum_error(msol.q, osol.q) < 1e-13

    # First Law: total energy conserved to high accuracy.
    H_vals = [hamiltonian(msol.t[k], msol.q[k], params) for k in eachindex(msol.t)]
    @test maximum(abs.(H_vals .- H_vals[begin])) < 1e-4

    # Second Law: entropy monotonically non-decreasing and strictly grows.
    S_vals = [entropy(msol.t[k], msol.q[k], params) for k in eachindex(msol.t)]
    @test all(S_vals[k + 1] >= S_vals[k] - 1e-14
    for k in firstindex(S_vals):(lastindex(S_vals) - 1))
    @test S_vals[end] > S_vals[begin] + 0.05

    # Higher-order Gauss(2) achieves even tighter energy conservation.
    msol_g2 = integrate(convert(ODEProblem, mprob), Gauss(2))
    H_g2 = [hamiltonian(msol_g2.t[k], msol_g2.q[k], params) for k in eachindex(msol_g2.t)]
    @test maximum(abs.(H_g2 .- H_g2[begin])) < 1e-7

    # Undamped limit γ = 0: entropy stays identically constant.
    params_undamped = (m = 1.3, κ = 2.7, T₀ = 1.2, γ = 0.0)
    mprob0 = metriplecticodeproblem(z₀;
        timespan = (0.0, 2.0), timestep = dt, parameters = params_undamped)
    msol0 = integrate(convert(ODEProblem, mprob0), ImplicitMidpoint())
    S_vals0 = [entropy(msol0.t[k], msol0.q[k], params_undamped) for k in eachindex(msol0.t)]
    @test maximum(abs.(S_vals0 .- S_vals0[begin])) <= 1e-14

    # Default zero-argument constructors.
    @test metriplecticodeproblem() isa MetriplecticODEProblem
    @test odeproblem() isa ODEProblem
end

@testset "$(rpad("Damped Nonlinear Oscillator: argument validation", 80))" begin
    pars = default_parameters()
    z3 = [1.0, 0.0, 0.0]

    @test_throws r"^ArgumentError: metriplecticodeproblem requires a length-3 state vector q₀" metriplecticodeproblem([
        1.0, 0.0])
    @test_throws r"^ArgumentError: odeproblem requires a length-3 state vector q₀" odeproblem([
        1.0, 0.0, 0.0, 0.0])
    @test_throws r"^ArgumentError: mass m must be finite and positive" metriplecticodeproblem(;
        parameters = (m = 0.0, κ = 3.0, T₀ = 1.0, γ = 0.04))
    @test_throws r"^ArgumentError: mass m must be finite and positive" odeproblem(;
        parameters = (m = -1.0, κ = 3.0, T₀ = 1.0, γ = 0.04))
    @test_throws r"^ArgumentError: potential strength κ must be finite" metriplecticodeproblem(;
        parameters = (m = 1.0, κ = NaN, T₀ = 1.0, γ = 0.04))
    @test_throws r"^ArgumentError: temperature T₀ must be finite and positive" metriplecticodeproblem(;
        parameters = (m = 1.0, κ = 3.0, T₀ = 0.0, γ = 0.04))
    @test_throws r"^ArgumentError: temperature T₀ must be finite and positive" metric_matrix(
        z3, (m = 1.0, T₀ = -1.0, γ = 0.04))
    @test_throws r"^ArgumentError: damping coefficient γ must be finite and nonnegative" metriplecticodeproblem(;
        parameters = (m = 1.0, κ = 3.0, T₀ = 1.0, γ = -0.01))
    @test_throws r"^ArgumentError: damping coefficient γ must be finite and nonnegative" odeproblem(;
        parameters = (m = 1.0, κ = 3.0, T₀ = 1.0, γ = Inf))

    @test_throws r"^ArgumentError: hamiltonian requires a vector of length 3" hamiltonian(
        0.0, [1.0, 2.0], pars)
    @test_throws r"^ArgumentError: entropy requires a vector of length 3" entropy(
        0.0, [1.0, 2.0], pars)
    @test_throws r"^ArgumentError: ∇H! requires a vector of length 3" ∇H!(
        zeros(2), 0.0, z3, pars)
    @test_throws r"^ArgumentError: ∇S! requires a vector of length 3" ∇S!(
        zeros(3), 0.0, zeros(2), pars)
    @test_throws r"^ArgumentError: metric_matrix requires a vector of length 3" metric_matrix(
        zeros(2), pars)
    @test_throws r"^ArgumentError: metric_action! requires a vector of length 3" metric_action!(
        zeros(2), 0.0, z3, z3, pars)
    @test_throws r"^ArgumentError: damped_nonlinear_oscillator_v requires a vector of length 3" DNO.damped_nonlinear_oscillator_v(
        zeros(3), 0.0, zeros(2), pars)
end
