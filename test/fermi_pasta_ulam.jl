using ForwardDiff
using GeometricEquations: HODEEnsemble, HODEProblem, LODEProblem, ODEProblem,
                          functions, invariants, parameters
using GeometricIntegrators: Gauss, ImplicitMidpoint, integrate, relative_maximum_error
using GeometricProblems.FermiPastaUlam
using GeometricSolutions: compute_invariant_error
using LinearAlgebra: norm
using Test

include("helpers/allocations.jl")
include("helpers/integrate_quietly.jl")

const FPU = FermiPastaUlam

@testset "$(rpad("Fermi-Pasta-Ulam: potential, gradient & energies", 80))" begin
    params = (ω = 37.5,)

    for m in (1, 3, 5)
        q, p = initial_condition(m, params.ω)
        @test length(q) == 2m
        @test length(p) == 2m
        @test q[1] == 1.0
        @test q[m + 1] ≈ 1.0 / params.ω rtol = 8eps()
        @test p[1] == 1.0
        @test p[m + 1] == 1.0

        # Non-trivial state with every component nonzero.
        q_test = [0.3 * i * (-1)^i for i in 1:(2m)]
        p_test = [0.25 * (i + 1) * (-1)^(i + 1) for i in 1:(2m)]
        z_test = vcat(q_test, p_test)

        # Hand-written ∇V! matches ForwardDiff.gradient of potential.
        dV = zeros(2m)
        FPU.∇V!(dV, q_test, params)
        dV_ad = ForwardDiff.gradient(x -> potential(x, params), q_test)
        @test dV ≈ dV_ad rtol = 8eps()

        # Stacked and split Hamiltonian & stiff energies agree.
        @test hamiltonian(0.0, q_test, p_test, params) ≈
              hamiltonian(0.0, z_test, params) rtol = 8eps()
        @test hamiltonian(0.0, q_test, p_test, params) +
              lagrangian(0.0, q_test, p_test, params) ≈ sum(abs2, p_test) rtol = 8eps()

        Es = stiff_energies(0.0, q_test, p_test, params)
        @test length(Es) == m
        @test Es ≈ stiff_energies(0.0, z_test, params) rtol = 8eps()
        for i in 1:m
            @test stiff_energy(0.0, q_test, p_test, params, i) ≈ Es[i] rtol = 8eps()
            @test stiff_energy(0.0, z_test, params, i) ≈ Es[i] rtol = 8eps()
        end
        @test total_stiff_energy(0.0, q_test, p_test, params) ≈ sum(Es) rtol = 8eps()
        @test total_stiff_energy(0.0, z_test, params) ≈ sum(Es) rtol = 8eps()

        # Stacked ODE vector field matches split (v, f).
        v_out = zeros(2m)
        f_out = zeros(2m)
        vz_out = zeros(4m)
        FPU.fpu_v(v_out, 0.0, q_test, p_test, params)
        FPU.fpu_f(f_out, 0.0, q_test, p_test, params)
        FPU.fpu_ode_v(vz_out, 0.0, z_test, params)
        @test vz_out[1:(2m)] ≈ v_out rtol = 8eps()
        @test vz_out[(2m + 1):(4m)] ≈ f_out rtol = 8eps()

        # Symplectic two-form matches canonical [0 -I; I 0] in both 4-arg and 5-arg forms.
        n = 2m
        Ω_expected = zeros(2n, 2n)
        for i in 1:n
            Ω_expected[i, n + i] = -1.0
            Ω_expected[n + i, i] = 1.0
        end
        Ω4 = ones(2n, 2n)
        Ω5 = ones(2n, 2n)
        FPU.fpu_ω!(Ω4, 0.0, q_test, params)
        FPU.fpu_ω!(Ω5, 0.0, q_test, p_test, params)
        @test Ω4 == Ω_expected
        @test Ω5 == Ω_expected
    end

    # Zero allocations for hot kernels (with positive control).
    q6 = [0.7, -0.4, 0.3, 0.02, -0.015, 0.03]
    p6 = [0.8, 0.2, -0.5, 0.9, -0.3, 0.4]
    z12 = vcat(q6, p6)
    buf6 = zeros(6)
    buf12 = zeros(12)
    Ω12 = zeros(12, 12)
    @test min_allocated(potential, q6, params) == 0
    @test min_allocated(hamiltonian, 0.0, q6, p6, params) == 0
    @test min_allocated(lagrangian, 0.0, q6, p6, params) == 0
    @test min_allocated(stiff_energy, 0.0, q6, p6, params, 2) == 0
    @test min_allocated(total_stiff_energy, 0.0, q6, p6, params) == 0
    @test min_allocated(FPU.∇V!, buf6, q6, params) == 0
    @test min_allocated(FPU.fpu_v, buf6, 0.0, q6, p6, params) == 0
    @test min_allocated(FPU.fpu_f, buf6, 0.0, q6, p6, params) == 0
    @test min_allocated(FPU.fpu_ϑ, buf6, 0.0, q6, p6, params) == 0
    @test min_allocated(FPU.fpu_g, buf6, 0.0, q6, p6, params) == 0
    @test min_allocated(FPU.fpu_ω!, Ω12, 0.0, q6, params) == 0
    @test min_allocated(FPU.fpu_ode_v, buf12, 0.0, z12, params) == 0
    @test min_allocated(collect, q6) > 0

    # Float32 precision preservation.
    p32 = FPU.default_parameters(Float32)
    q32, pp32 = initial_condition(3, 50.0f0; T = Float32)
    z32 = vcat(q32, pp32)
    @test potential(q32, p32) isa Float32
    @test hamiltonian(0.0f0, q32, pp32, p32) isa Float32
    @test hamiltonian(0.0f0, z32, p32) isa Float32
    @test lagrangian(0.0f0, q32, pp32, p32) isa Float32
    @test stiff_energy(0.0f0, q32, pp32, p32, 1) isa Float32
    @test total_stiff_energy(0.0f0, q32, pp32, p32) isa Float32
    @test eltype(stiff_energies(0.0f0, q32, pp32, p32)) === Float32
end

@testset "$(rpad("Fermi-Pasta-Ulam: formulations, energy & adiabatic invariant", 80))" begin
    # Compare HODE, LODE, and ODE over a short window.
    hprob = hodeproblem(; timespan = (0.0, 2.0), timestep = 0.005)
    lprob = lodeproblem(; timespan = (0.0, 2.0), timestep = 0.005)
    oprob = odeproblem(; timespan = (0.0, 2.0), timestep = 0.005)

    @test hprob isa HODEProblem
    @test lprob isa LODEProblem
    @test oprob isa ODEProblem
    @test keys(invariants(hprob)) == (:h,)
    @test keys(invariants(lprob)) == (:h,)
    @test keys(invariants(oprob)) == (:h,)

    hsol = integrate_quietly(hprob, ImplicitMidpoint())
    lsol = integrate_quietly(lprob, ImplicitMidpoint())
    osol = integrate_quietly(oprob, ImplicitMidpoint())

    @test hsol.q[end] != FPU.q₀
    @test relative_maximum_error(hsol.q, lsol.q) < 1e-12
    @test relative_maximum_error(hsol.p, lsol.p) < 1e-12
    @test maximum(norm(osol.q[k][1:6] .- hsol.q[k]) for k in eachindex(hsol.t)) < 1e-12
    @test maximum(norm(osol.q[k][7:12] .- hsol.p[k]) for k in eachindex(hsol.t)) < 1e-12

    # Longer HLW integration: total energy bounded, individual stiff springs exchange energy,
    # while total stiff energy I stays nearly conserved (adiabatic invariant).
    prob_long = hodeproblem(; timespan = (0.0, 100.0), timestep = 0.01)
    sol_long = integrate_quietly(prob_long, ImplicitMidpoint())
    pars = parameters(prob_long)

    _, ΔH = compute_invariant_error(
        sol_long.t, sol_long.q, sol_long.p, pars, invariants(prob_long)[:h])
    @test maximum(abs, ΔH) < 1e-3

    I1 = [stiff_energy(sol_long.t[k], sol_long.q[k], sol_long.p[k], pars, 1)
          for k in eachindex(sol_long.t)]
    I2 = [stiff_energy(sol_long.t[k], sol_long.q[k], sol_long.p[k], pars, 2)
          for k in eachindex(sol_long.t)]
    Itot = [total_stiff_energy(sol_long.t[k], sol_long.q[k], sol_long.p[k], pars)
            for k in eachindex(sol_long.t)]

    # Spring 1 loses significant energy into spring 2 while total I stays close to I(0) = 1.
    @test maximum(I2) > 0.25
    @test minimum(I1) < 0.65
    @test maximum(abs.(Itot .- Itot[1])) < 0.1

    # Ensemble constructor over parameter sweep and multiple ICs.
    q_a, p_a = initial_condition(2, 20.0)
    q_b, p_b = initial_condition(2, 30.0)
    ens = hodeensemble([q_a, q_b], [p_a, p_b];
        timespan = (0.0, 1.0), timestep = 0.01, parameters = [(ω = 20.0,), (ω = 30.0,)])
    @test ens isa HODEEnsemble
    @test length(ens) == 2
    ens_single = hodeensemble(q_a, p_a;
        timespan = (0.0, 1.0), timestep = 0.01, parameters = [(ω = 20.0,), (ω = 30.0,)])
    @test ens_single isa HODEEnsemble
    @test length(ens_single) == 2
end

@testset "$(rpad("Fermi-Pasta-Ulam: argument validation", 80))" begin
    pars = default_parameters()
    @test_throws r"^ArgumentError: number of stiff springs m must be >= 1" initial_condition(0)
    @test_throws r"^ArgumentError: stiff frequency ω must be finite and positive" initial_condition(
        3, 0.0)
    @test_throws r"^ArgumentError: hodeproblem requires equal even-length vectors" hodeproblem(
        [1.0, 2.0, 3.0], [1.0, 2.0, 3.0])
    @test_throws r"^ArgumentError: hodeproblem requires equal even-length vectors" hodeproblem(
        [1.0, 2.0], [1.0, 2.0, 3.0, 4.0])
    @test_throws r"^ArgumentError: lodeproblem requires equal even-length vectors" lodeproblem(
        Float64[], Float64[])
    @test_throws r"^ArgumentError: odeproblem requires a state vector of length divisible by 4" odeproblem(
        zeros(6))
    @test_throws r"^ArgumentError: stiff frequency ω must be finite and positive" hodeproblem(;
        parameters = (ω = -10.0,))
    @test_throws r"^ArgumentError: stiff frequency ω must be finite and positive" odeproblem(;
        parameters = (ω = NaN,))
    @test_throws r"^ArgumentError: stiff spring index i must satisfy 1 <= i <= 3" stiff_energy(
        0.0, FPU.q₀, FPU.p₀, pars, 4)
    @test_throws r"^ArgumentError: hodeensemble requires at least one q₀ sample" hodeensemble(
        Vector{Float64}[], Vector{Float64}[])
    @test_throws r"^ArgumentError: hodeensemble requires at least one parameter set" hodeensemble(
        FPU.q₀, FPU.p₀; parameters = NamedTuple[])
    @test_throws r"^ArgumentError: fpu_ω! requires a \(12, 12\) matrix Ω" FPU.fpu_ω!(
        zeros(4, 4), 0.0, FPU.q₀, pars)
end
