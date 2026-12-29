using GeometricEquations: HODEProblem, ODEProblem, invariants, parameters
using GeometricIntegrators: Gauss, ImplicitMidpoint, integrate, relative_maximum_error
using GeometricProblems.UncoupledNonlinearOscillator
using GeometricSolutions: compute_invariant_error
using LinearAlgebra: norm
using Test

include("helpers/allocations.jl")
include("helpers/integrate_quietly.jl")

const UNO = UncoupledNonlinearOscillator

@testset "$(rpad("Uncoupled Nonlinear Oscillator: Hamiltonian & derivatives", 80))" begin
    params = (ω₁ = 1.7, ω₂ = 0.6)
    q = [1.1, -0.4]
    p = [0.5, -0.9]
    z = vcat(q, p)

    H₁ = hamiltonian₁(0.0, q, p, params)
    H₂ = hamiltonian₂(0.0, q, p, params)
    H = hamiltonian(0.0, q, p, params)

    @test H₁ ≈ 0.5 * p[1]^2 + params.ω₁ * cos(q[1]) rtol = 8eps()
    @test H₂ ≈ 0.5 * p[2]^2 + params.ω₂ * cos(q[2]) rtol = 8eps()
    @test H ≈ H₁ + H₂ rtol = 8eps()
    @test hamiltonian₁(0.0, z, params) ≈ H₁ rtol = 8eps()
    @test hamiltonian₂(0.0, z, params) ≈ H₂ rtol = 8eps()
    @test hamiltonian(0.0, z, params) ≈ H rtol = 8eps()

    # Check vector fields against central finite differences of H (catches sign errors in +ωᵢ sin(qᵢ)).
    δ = 1e-6
    v_out = zeros(2)
    f_out = zeros(2)
    UNO.oscillator_v(v_out, 0.0, q, p, params)
    UNO.oscillator_f(f_out, 0.0, q, p, params)

    v_fd = zeros(2)
    f_fd = zeros(2)
    for i in 1:2
        e = zeros(2)
        e[i] = δ
        v_fd[i] = (hamiltonian(0.0, q, p .+ e, params) -
                   hamiltonian(0.0, q, p .- e, params)) / (2δ)
        f_fd[i] = -(hamiltonian(0.0, q .+ e, p, params) -
                    hamiltonian(0.0, q .- e, p, params)) / (2δ)
    end
    @test v_out ≈ v_fd rtol = 1e-7
    @test f_out ≈ f_fd rtol = 1e-7
    @test f_out ≈ [params.ω₁ * sin(q[1]), params.ω₂ * sin(q[2])] rtol = 8eps()

    # Stacked ODE vector field agrees with (v, f) and is aliasing-safe.
    vz = zeros(4)
    UNO.oscillator_ode_v(vz, 0.0, z, params)
    @test vz[1:2] ≈ v_out rtol = 8eps()
    @test vz[3:4] ≈ f_out rtol = 8eps()

    z_alias = copy(z)
    UNO.oscillator_ode_v(z_alias, 0.0, z_alias, params)
    @test z_alias ≈ vz rtol = 8eps()

    # Zero allocations (with positive control).
    @test min_allocated(UNO.oscillator_v, v_out, 0.0, q, p, params) == 0
    @test min_allocated(UNO.oscillator_f, f_out, 0.0, q, p, params) == 0
    @test min_allocated(UNO.oscillator_ode_v, vz, 0.0, z, params) == 0
    @test min_allocated(hamiltonian, 0.0, q, p, params) == 0
    @test min_allocated(hamiltonian₁, 0.0, q, p, params) == 0
    @test min_allocated(hamiltonian₂, 0.0, q, p, params) == 0
    @test min_allocated(collect, q) > 0

    # Float32 precision preservation.
    p32 = UNO.default_parameters(Float32)
    q32 = Float32[1.0, 0.5]
    pp32 = Float32[0.1, -0.2]
    z32 = vcat(q32, pp32)
    @test hamiltonian(0.0f0, q32, pp32, p32) isa Float32
    @test hamiltonian(0.0f0, z32, p32) isa Float32
    @test hamiltonian₁(0.0f0, q32, pp32, p32) isa Float32
    @test hamiltonian₂(0.0f0, q32, pp32, p32) isa Float32
end

@testset "$(rpad("Uncoupled Nonlinear Oscillator: integration & invariants", 80))" begin
    params = (ω₁ = 1.4, ω₂ = 0.8)
    tspan = (0.0, 5.0)
    dt = 0.02

    hprob = hodeproblem(; timespan = tspan, timestep = dt, parameters = params)
    oprob = odeproblem(; timespan = tspan, timestep = dt, parameters = params)

    @test hprob isa HODEProblem
    @test oprob isa ODEProblem
    @test keys(invariants(hprob)) == (:h, :h₁, :h₂)
    @test keys(invariants(oprob)) == (:h, :h₁, :h₂)

    hsol = integrate_quietly(hprob, Gauss(2))
    osol = integrate_quietly(oprob, Gauss(2))

    # State actually evolves from initial conditions.
    @test hsol.q[end] != UNO.q₀
    @test hsol.p[end] != UNO.p₀

    # HODE and ODE formulations agree to round-off.
    @test maximum(norm(osol.q[k][1:2] .- hsol.q[k]) for k in eachindex(hsol.t)) < 1e-12
    @test maximum(norm(osol.q[k][3:4] .- hsol.p[k]) for k in eachindex(hsol.t)) < 1e-12

    # Total energy H and both mode energies H₁, H₂ are conserved.
    for key in (:h, :h₁, :h₂)
        _, Δ = compute_invariant_error(
            hsol.t, hsol.q, hsol.p, params, invariants(hprob)[key])
        @test maximum(abs, Δ) < 1e-8
        _, Δ_ode = compute_invariant_error(osol.t, osol.q, params, invariants(oprob)[key])
        @test maximum(abs, Δ_ode) < 1e-8
    end

    # Uncoupling check: changing mode 2 (ω₂ and q₂, p₂) leaves mode 1 trajectory unchanged.
    params_alt = (ω₁ = 1.4, ω₂ = 2.9)
    hprob_alt = hodeproblem([UNO.q₀[1], 1.7], [UNO.p₀[1], -0.6];
        timespan = tspan, timestep = dt, parameters = params_alt)
    hsol_alt = integrate_quietly(hprob_alt, ImplicitMidpoint())
    hsol_im = integrate_quietly(hprob, ImplicitMidpoint())

    @test maximum(abs(hsol_alt.q[k][1] - hsol_im.q[k][1]) for k in eachindex(hsol_im.t)) <
          1e-12
    @test maximum(abs(hsol_alt.p[k][1] - hsol_im.p[k][1]) for k in eachindex(hsol_im.t)) <
          1e-12
    @test abs(hsol_alt.q[end][2] - hsol_im.q[end][2]) > 0.1
end

@testset "$(rpad("Uncoupled Nonlinear Oscillator: argument validation", 80))" begin
    @test_throws r"^ArgumentError: hodeproblem requires length-2 vectors" hodeproblem([1.0], [0.0])
    @test_throws r"^ArgumentError: hodeproblem requires length-2 vectors" hodeproblem(
        [
            1.0, 0.5], [0.0])
    @test_throws r"^ArgumentError: odeproblem requires a length-4 state vector" odeproblem([
        1.0, 0.5])
    @test_throws r"^ArgumentError: oscillator_v requires a vector of length 2" UNO.oscillator_v(
        zeros(1), 0.0, zeros(2), zeros(2), UNO.default_parameters())
    @test_throws r"^ArgumentError: oscillator_v requires a vector of length 2" UNO.oscillator_v(
        zeros(2), 0.0, zeros(2), zeros(3), UNO.default_parameters())
    @test_throws r"^ArgumentError: oscillator_f requires a vector of length 2" UNO.oscillator_f(
        zeros(3), 0.0, zeros(2), zeros(2), UNO.default_parameters())
    @test_throws r"^ArgumentError: oscillator_f requires a vector of length 2" UNO.oscillator_f(
        zeros(2), 0.0, zeros(1), zeros(2), UNO.default_parameters())
    @test_throws r"^ArgumentError: oscillator_ode_v requires a vector of length 4" UNO.oscillator_ode_v(
        zeros(2), 0.0, zeros(4), UNO.default_parameters())
    @test_throws r"^ArgumentError: oscillator_ode_v requires a vector of length 4" UNO.oscillator_ode_v(
        zeros(4), 0.0, zeros(2), UNO.default_parameters())
end
