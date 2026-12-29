using GeometricEquations: HODEEnsemble, HODEProblem, LODEProblem, ODEProblem,
                          functions, invariants, parameters
using GeometricIntegrators: Gauss, ImplicitMidpoint, integrate, relative_maximum_error
using GeometricProblems.KeplerProblem
using GeometricSolutions: compute_invariant_error
using LinearAlgebra: cross, norm
using Test

include("helpers/allocations.jl")
include("helpers/integrate_quietly.jl")

const KP = KeplerProblem

@testset "$(rpad("Kepler Problem: invariants & initial conditions", 80))" begin
    params = KP.default_parameters()

    # Default 2D eccentric ellipse: e = 0.6, a = 1, perihelion at (0.4, 0), p = (0, 2).
    @test KP.q₀ ≈ [0.4, 0.0] rtol = 8eps()
    @test KP.p₀ ≈ [0.0, 2.0] rtol = 8eps()
    @test hamiltonian(0.0, KP.q₀, KP.p₀, params) ≈ -0.5 rtol = 8eps()
    @test hamiltonian(0.0, KP.z₀, params) ≈ -0.5 rtol = 8eps()
    @test angular_momentum(0.0, KP.q₀, KP.p₀, params) ≈ 0.8 rtol = 8eps()
    @test angular_momentum(0.0, KP.z₀, params) ≈ 0.8 rtol = 8eps()
    @test angular_momentum_norm(0.0, KP.q₀, KP.p₀, params) ≈ 0.8 rtol = 8eps()
    @test angular_momentum_norm(0.0, KP.z₀, params) ≈ 0.8 rtol = 8eps()
    @test runge_lenz(0.0, KP.q₀, KP.p₀, params) ≈ [0.6, 0.0] rtol = 8eps()
    @test runge_lenz(0.0, KP.z₀, params) ≈ [0.6, 0.0] rtol = 8eps()

    # Non-unit parameters in 2D and 3D: compare runge_lenz against (p × L) / m - μ q / ‖q‖.
    p_nonunit = (m = 1.7, μ = 2.3)
    q3 = [0.5, -0.3, 0.4]
    p3 = [0.2, 1.4, -0.6]
    z3 = vcat(q3, p3)
    L3 = angular_momentum(0.0, q3, p3, p_nonunit)
    @test L3 ≈ cross(q3, p3) rtol = 8eps()
    @test angular_momentum(0.0, z3, p_nonunit) ≈ L3 rtol = 8eps()
    @test angular_momentum_norm(0.0, q3, p3, p_nonunit) ≈ norm(L3) rtol = 8eps()
    @test angular_momentum_norm(0.0, z3, p_nonunit) ≈ norm(L3) rtol = 8eps()
    A3_ref = cross(p3, L3) / p_nonunit.m - p_nonunit.μ * q3 / norm(q3)
    @test runge_lenz(0.0, q3, p3, p_nonunit) ≈ A3_ref rtol = 8eps()
    @test runge_lenz(0.0, z3, p_nonunit) ≈ A3_ref rtol = 8eps()

    # Float32 type preservation across all observables.
    p32 = KP.default_parameters(Float32)
    q32 = Float32[0.4, 0.1]
    pp32 = Float32[-0.2, 1.9]
    z32 = vcat(q32, pp32)
    @test hamiltonian(0.0f0, q32, pp32, p32) isa Float32
    @test hamiltonian(0.0f0, z32, p32) isa Float32
    @test lagrangian(0.0f0, q32, pp32, p32) isa Float32
    @test angular_momentum(0.0f0, q32, pp32, p32) isa Float32
    @test angular_momentum_norm(0.0f0, q32, pp32, p32) isa Float32
    @test eltype(runge_lenz(0.0f0, q32, pp32, p32)) === Float32
end

@testset "$(rpad("Kepler Problem: vector fields, finite differences & allocations", 80))" begin
    params = (m = 1.7, μ = 2.3)
    δ = 1e-6

    for (q, p) in (([0.7, -0.4], [0.3, 1.5]), ([0.5, -0.3, 0.4], [0.2, 1.4, -0.6]))
        d = length(q)
        v_out = zeros(d)
        f_out = zeros(d)
        KP.kepler_v(v_out, 0.0, q, p, params)
        KP.kepler_f(f_out, 0.0, q, p, params)

        v_fd = zeros(d)
        f_fd = zeros(d)
        for i in 1:d
            ep = zeros(d)
            ep[i] = δ
            v_fd[i] = (hamiltonian(0.0, q, p .+ ep, params) -
                       hamiltonian(0.0, q, p .- ep, params)) / (2δ)
            f_fd[i] = -(hamiltonian(0.0, q .+ ep, p, params) -
                        hamiltonian(0.0, q .- ep, p, params)) / (2δ)
        end
        @test v_out ≈ v_fd rtol = 1e-7
        @test f_out ≈ f_fd rtol = 1e-7

        # Stacked ODE vector field agrees with (v, f) and is aliasing-safe.
        z = vcat(q, p)
        vz = zeros(2d)
        KP.kepler_ode_v(vz, 0.0, z, params)
        @test vz[1:d] ≈ v_out rtol = 8eps()
        @test vz[(d + 1):(2d)] ≈ f_out rtol = 8eps()

        z_alias = copy(z)
        KP.kepler_ode_v(z_alias, 0.0, z_alias, params)
        @test z_alias ≈ vz rtol = 8eps()

        q_alias = copy(q)
        KP.kepler_f(q_alias, 0.0, q_alias, p, params)
        @test q_alias ≈ f_out rtol = 8eps()

        # Zero allocations for hot kernels (with positive control).
        Ω = zeros(2d, 2d)
        @test min_allocated(KP.kepler_v, v_out, 0.0, q, p, params) == 0
        @test min_allocated(KP.kepler_f, f_out, 0.0, q, p, params) == 0
        @test min_allocated(KP.kepler_ode_v, vz, 0.0, z, params) == 0
        @test min_allocated(KP.kepler_ϑ, v_out, 0.0, q, p, params) == 0
        @test min_allocated(KP.kepler_g, v_out, 0.0, q, p, params) == 0
        @test min_allocated(KP.kepler_ω!, Ω, 0.0, q, params) == 0
        @test min_allocated(hamiltonian, 0.0, q, p, params) == 0
        @test min_allocated(lagrangian, 0.0, q, p, params) == 0
        @test min_allocated(angular_momentum_norm, 0.0, q, p, params) == 0
        @test min_allocated(collect, q) > 0
    end
end

@testset "$(rpad("Kepler Problem: 2D integration, period & conservation", 80))" begin
    # Integrate one full orbital period T = 2π with high-order symplectic Gauss(4).
    tspan = (0.0, 2π)
    dt = 2π / 200

    hprob = hodeproblem(; timespan = tspan, timestep = dt)
    lprob = lodeproblem(; timespan = tspan, timestep = dt)
    oprob = odeproblem(; timespan = tspan, timestep = dt)

    @test hprob isa HODEProblem
    @test lprob isa LODEProblem
    @test oprob isa ODEProblem
    @test keys(invariants(hprob)) == (:h, :L)
    @test keys(invariants(lprob)) == (:h, :L)
    @test keys(invariants(oprob)) == (:h, :L)

    hsol = integrate_quietly(hprob, Gauss(4))
    lsol = integrate_quietly(lprob, Gauss(4))
    osol = integrate_quietly(oprob, Gauss(4))

    # Return to perihelion after one period T = 2π.
    @test hsol.q[end] ≈ KP.q₀ atol = 1e-8
    @test hsol.p[end] ≈ KP.p₀ atol = 1e-8

    # All three formulations agree.
    @test relative_maximum_error(hsol.q, lsol.q) < 1e-12
    @test relative_maximum_error(hsol.p, lsol.p) < 1e-12
    @test maximum(norm(osol.q[k][1:2] .- hsol.q[k]) for k in eachindex(hsol.t)) < 1e-12
    @test maximum(norm(osol.q[k][3:4] .- hsol.p[k]) for k in eachindex(hsol.t)) < 1e-12

    # Scalar invariant errors via GeometricSolutions.compute_invariant_error.
    pars = parameters(hprob)
    _, Δh = compute_invariant_error(hsol.t, hsol.q, hsol.p, pars, invariants(hprob)[:h])
    _, ΔL = compute_invariant_error(hsol.t, hsol.q, hsol.p, pars, invariants(hprob)[:L])
    @test maximum(abs, Δh) < 1e-10
    @test maximum(abs, ΔL) < 1e-12

    _, Δh_ode = compute_invariant_error(osol.t, osol.q, pars, invariants(oprob)[:h])
    _, ΔL_ode = compute_invariant_error(osol.t, osol.q, pars, invariants(oprob)[:L])
    @test maximum(abs, Δh_ode) < 1e-10
    @test maximum(abs, ΔL_ode) < 1e-12

    # Laplace–Runge–Lenz vector conservation.
    A₀ = runge_lenz(0.0, KP.q₀, KP.p₀, pars)
    max_ΔA = maximum(
        norm(runge_lenz(hsol.t[k], hsol.q[k], hsol.p[k], pars) .- A₀)
    for k in eachindex(hsol.t)
    )
    @test max_ΔA < 1e-10
end

@testset "$(rpad("Kepler Problem: 3D, 4D & ensemble", 80))" begin
    params = (m = 1.3, μ = 1.8)
    q3 = [0.6, 0.2, -0.3]
    p3 = [-0.3, 1.4, 0.6]
    z3 = vcat(q3, p3)
    tspan = (0.0, 2.0)
    dt = 0.02

    hprob3 = hodeproblem(q3, p3; timespan = tspan, timestep = dt, parameters = params)
    lprob3 = lodeproblem(q3, p3; timespan = tspan, timestep = dt, parameters = params)
    oprob3 = odeproblem(z3; timespan = tspan, timestep = dt, parameters = params)

    @test keys(invariants(hprob3)) == (:h, :L)
    @test invariants(hprob3)[:L] === KP.angular_momentum_norm

    hsol3 = integrate_quietly(hprob3, Gauss(2))
    lsol3 = integrate_quietly(lprob3, Gauss(2))
    osol3 = integrate_quietly(oprob3, Gauss(2))

    @test relative_maximum_error(hsol3.q, lsol3.q) < 1e-12
    @test maximum(norm(osol3.q[k][1:3] .- hsol3.q[k]) for k in eachindex(hsol3.t)) < 1e-12

    # Scalar invariant errors work in 3D too.
    _, Δh3 = compute_invariant_error(
        hsol3.t, hsol3.q, hsol3.p, params, invariants(hprob3)[:h])
    _, ΔL3 = compute_invariant_error(
        hsol3.t, hsol3.q, hsol3.p, params, invariants(hprob3)[:L])
    @test maximum(abs, Δh3) < 1e-5
    @test maximum(abs, ΔL3) < 1e-12  # Gauss(2) preserves quadratic angular momentum!

    # All 3 components of angular momentum L = q × p are conserved to round-off by Gauss(2).
    L₀ = angular_momentum(0.0, q3, p3, params)
    max_ΔL_vec = maximum(
        norm(angular_momentum(hsol3.t[k], hsol3.q[k], hsol3.p[k], params) .- L₀)
    for k in eachindex(hsol3.t)
    )
    @test max_ΔL_vec < 1e-12

    # Higher dimension d = 4 works with scalar energy invariant.
    q4 = [0.6, 0.2, -0.3, 0.1]
    p4 = [-0.2, 1.3, 0.4, -0.5]
    hprob4 = hodeproblem(q4, p4; timespan = (0.0, 0.5), timestep = 0.05)
    @test keys(invariants(hprob4)) == (:h,)
    hsol4 = integrate_quietly(hprob4, ImplicitMidpoint())
    @test hsol4.q[end] != q4

    # Ensemble construction and integration.
    q_vec = [KP.q₀, [0.5, 0.0]]
    p_vec = [KP.p₀, [0.0, 1.8]]
    ens = hodeensemble(q_vec, p_vec; timespan = (0.0, 0.5), timestep = 0.05)
    @test ens isa HODEEnsemble
    esol = integrate_quietly(ens, ImplicitMidpoint())
    @test length(esol) == 2
    @test esol[1].q[end] != esol[2].q[end]
end

@testset "$(rpad("Kepler Problem: argument validation", 80))" begin
    @test_throws r"^ArgumentError: hodeproblem requires equal-length vectors" hodeproblem([1.0], [0.0])
    @test_throws r"^ArgumentError: hodeproblem requires equal-length vectors" hodeproblem(
        [1.0, 0.0], [0.0, 1.0, 0.0])
    @test_throws r"^ArgumentError: lodeproblem requires equal-length vectors" lodeproblem([1.0], [0.0])
    @test_throws r"^ArgumentError: odeproblem requires an even-length state vector" odeproblem([
        1.0, 0.0, 0.0])
    @test_throws r"^ArgumentError: odeproblem requires an even-length state vector" odeproblem([
        1.0, 0.0])
    @test_throws r"^ArgumentError: angular_momentum is defined for d = 2 or d = 3" angular_momentum(
        0.0, ones(4), ones(4), KP.default_parameters())
    @test_throws r"^ArgumentError: q₀ sample 2 has length 3, expected 2" hodeensemble(
        [[0.4, 0.0], [0.4, 0.0, 0.0]], [[0.0, 2.0], [0.0, 2.0]])
    @test_throws r"^ArgumentError: hodeensemble requires at least one q₀ sample" hodeensemble(
        Vector{Vector{Float64}}(), Vector{Vector{Float64}}())
    @test_throws r"^ArgumentError: hodeensemble requires at least one p₀ sample" hodeensemble(
        KP.q₀, Vector{Vector{Float64}}())
    @test_throws r"^ArgumentError: kepler_ω! requires a \(4, 4\) matrix Ω" KP.kepler_ω!(
        zeros(3, 3), 0.0, [0.4, 0.0], KP.default_parameters())
    @test_throws r"^ArgumentError: kepler_ode_v requires equal-length even state/output vectors" KP.kepler_ode_v(
        zeros(3), 0.0, zeros(4), KP.default_parameters())
    @test_throws r"^ArgumentError: kepler_ode_v requires equal-length even state/output vectors" KP.kepler_ode_v(
        zeros(3), 0.0, zeros(3), KP.default_parameters())
    @test_throws r"^ArgumentError: kepler_ode_v requires equal-length even state/output vectors" KP.kepler_ode_v(
        zeros(2), 0.0, zeros(2), KP.default_parameters())
end
