using Test
using GeometricEquations: HODEProblem, ODEProblem, PoissonODEProblem,
                          functions, haspoisson, hasvectorfield, invariants,
                          isconstantbracket, parameters
using GeometricIntegrators
using GeometricProblems.PointVorticesLinear
using GeometricSolutions
using LinearAlgebra: norm

include("helpers/allocations.jl")

const PVL = PointVorticesLinear

@testset "$(rpad("Point Vortices (linear)", 80))" begin
    ode = odeproblem()
    iode = iodeproblem()
    ref = integrate(ode, Gauss(8))

    sol = integrate(ode, Gauss(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-9

    sol = integrate(iode, Gauss(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-9

    # the formal (phase-space) Lagrangian LODE reproduces the ODE dynamics
    lode = lodeproblem_formal_lagrangian()
    sol = integrate(lode, MidpointProjection(VPRKGauss(2)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-8
end

@testset "$(rpad("Point Vortices (linear): Poisson matrix & guards", 80))" begin
    Γ = [2.5, -1.5, 0.8]
    P = poisson_matrix(Γ)
    @test size(P) == (6, 6)
    @test P == -transpose(P)
    for i in 1:3
        @test P[2i - 1, 2i] ≈ -inv(Γ[i]) rtol = 8eps()
        @test P[2i, 2i - 1] ≈ +inv(Γ[i]) rtol = 8eps()
    end
    @test count(!iszero, P) == 6

    @test_throws r"^ArgumentError: point-vortex system requires at least 2 vortices" poisson_matrix([1.0])
    @test_throws r"^ArgumentError: circulation Γ\[2\] must be finite and nonzero" poisson_matrix([
        1.0, 0.0])
    @test_throws r"^ArgumentError: circulation Γ\[1\] must be finite and nonzero" poisson_matrix([
        NaN, 1.0])
    @test_throws r"^ArgumentError: circulation Γ\[2\] must be finite and nonzero" poisson_matrix([
        1.0, Inf])

    @test_throws r"^ArgumentError: initial state q₀ has length 4, expected 6" poissonodeproblem(
        zeros(4); parameters = (Γ = [1.0, 1.0, 1.0],))
    @test_throws r"^ArgumentError: initial state q₀ has length 6, expected 4" odeproblem(zeros(6))
    @test_throws r"^ArgumentError: Darboux initial states" hodeproblem(
        zeros(2), zeros(2); parameters = (Γ = [1.0, 1.0, 1.0],))
    @test_throws r"^ArgumentError: hamiltonian requires a vector of length 4 for 2 vortices" hamiltonian(
        0.0, zeros(2), PVL.default_parameters())
    @test_throws r"^ArgumentError: angular_momentum requires a vector of length 6 for 3 vortices" angular_momentum(
        0.0, zeros(4), (Γ = [1.0, 1.0, 1.0],))
    @test_throws r"^ArgumentError: dH requires a vector of length 4 for 2 vortices" PVL.dH(
        zeros(4), 0.0, zeros(2), PVL.default_parameters())
    @test_throws r"^ArgumentError: point_vortices_v requires a vector of length 4 for 2 vortices" PVL.point_vortices_v(
        zeros(2), 0.0, zeros(4), PVL.default_parameters())

    # Implicit/formal-Lagrangian constructors only support the default 2-vortex setup.
    @test_throws r"^ArgumentError: iodeproblem only supports the default 2-vortex configuration" iodeproblem(
        PVL.q₀; parameters = (Γ = [1.0, 2.0],))
    @test_throws r"^ArgumentError: iodeproblem_dg only supports the default 2-vortex configuration" iodeproblem_dg(
        PVL.q₀; parameters = (Γ = [1.0, 2.0],))
    @test_throws r"^ArgumentError: lodeproblem_formal_lagrangian only supports the default 2-vortex configuration" lodeproblem_formal_lagrangian(
        PVL.q₀; parameters = (Γ = [1.0, 2.0],))
    @test_throws r"^ArgumentError: lagrangian only supports the default 2-vortex configuration" PVL.lagrangian(
        0.0, PVL.q₀, zeros(4), (Γ = [1.0, 2.0],))
    @test_throws r"^ArgumentError: iodeproblem requires a length-4 initial state q₀" iodeproblem(zeros(6))
    @test_throws r"^ArgumentError: iodeproblem requires a length-4 initial state q₀" iodeproblem(zeros(2))
    @test_throws r"^ArgumentError: iodeproblem requires a length-4 initial momentum p₀" iodeproblem(
        PVL.q₀, zeros(6))
    @test_throws r"^ArgumentError: iodeproblem_dg requires a length-4 initial state q₀" iodeproblem_dg(zeros(6))
    @test_throws r"^ArgumentError: lodeproblem_formal_lagrangian requires a length-4 initial state q₀" lodeproblem_formal_lagrangian(zeros(6))
    @test_throws r"^ArgumentError: lodeproblem_formal_lagrangian requires a length-4 initial momentum p₀" lodeproblem_formal_lagrangian(
        PVL.q₀, zeros(2))
    @test_throws r"^ArgumentError: lagrangian requires a vector of length 4 for 2 vortices" PVL.lagrangian(
        0.0, zeros(2), zeros(4), PVL.default_parameters())
    @test_throws r"^ArgumentError: lagrangian requires a vector of length 4 for 2 vortices" PVL.lagrangian(
        0.0, PVL.q₀, zeros(2), PVL.default_parameters())
    @test min_allocated(PVL.lagrangian, 0.0, PVL.q₀, zeros(4), PVL.default_parameters()) ==
          0
end

@testset "$(rpad("Point Vortices (linear): Poisson & Darboux HODE equivalence", 80))" begin
    # Test both the default 2-vortex setup and general 3-vortex setups (equal and mixed-sign Γ).
    cases = (
        ("default 2-vortex", PVL.q₀, PVL.default_parameters(), (PVL.γ₁, PVL.γ₂)),
        ("3-vortex equal Γ",
            [1.0, 0.0, -0.5, sqrt(3) / 2, -0.5, -sqrt(3) / 2],
            (Γ = [1.0, 1.0, 1.0],),
            [1.0, 1.0, 1.0]),
        ("3-vortex mixed-sign Γ",
            [0.8, 0.2, -0.6, 0.5, 0.1, -0.9],
            (Γ = [2.0, -1.5, 1.2],),
            [2.0, -1.5, 1.2])
    )

    for (label, z₀, pars, Γ) in cases
        @testset "$label" begin
            N = length(Γ)
            Q₀ = [z₀[2i] for i in 1:N]
            P₀ = [Γ[i] * z₀[2i - 1] for i in 1:N]

            tspan = (0.0, 2.0)
            dt = 0.01

            oprob = odeproblem(z₀; timespan = tspan, timestep = dt, parameters = pars)
            pprob = poissonodeproblem(z₀; timespan = tspan, timestep = dt, parameters = pars)
            hprob = hodeproblem(Q₀, P₀; timespan = tspan, timestep = dt, parameters = pars)

            @test oprob isa ODEProblem
            @test pprob isa PoissonODEProblem
            @test hprob isa HODEProblem
            @test isconstantbracket(pprob) === true
            @test haspoisson(pprob) === true
            @test hasvectorfield(pprob) === true

            # Check ∇H against central finite differences and v = P * ∇H.
            g = zeros(2N)
            PVL.dH(g, 0.0, z₀, pars)
            δ = 1e-6
            g_fd = zeros(2N)
            for k in 1:(2N)
                zp = copy(z₀)
                zp[k] += δ
                zm = copy(z₀)
                zm[k] -= δ
                g_fd[k] = (hamiltonian(0.0, zp, pars) - hamiltonian(0.0, zm, pars)) / (2δ)
            end
            @test g ≈ g_fd rtol=1e-6 atol=1e-8

            v_ode = zeros(2N)
            v_poisson_action = zeros(2N)
            v_poisson = zeros(2N)
            functions(oprob).v(v_ode, 0.0, z₀, pars)
            functions(pprob).poisson(v_poisson_action, 0.0, z₀, g, pars)
            functions(pprob).v(v_poisson, 0.0, z₀, pars)

            @test v_ode ≈ v_poisson rtol = 8eps()
            @test v_ode ≈ v_poisson_action rtol = 8eps()

            # Darboux vector fields match ODE vector field: dQᵢ/dt = dyᵢ/dt, dPᵢ/dt = Γᵢ dxᵢ/dt.
            v_can = zeros(N)
            f_can = zeros(N)
            functions(hprob).v(v_can, 0.0, Q₀, P₀, pars)
            functions(hprob).f(f_can, 0.0, Q₀, P₀, pars)
            for i in 1:N
                @test v_can[i] ≈ v_ode[2i] rtol = 8eps()
                @test f_can[i] ≈ Γ[i] * v_ode[2i - 1] rtol = 8eps()
            end

            # Canonical Hamiltonian and angular momentum match physical ones.
            @test invariants(hprob)[:h](0.0, Q₀, P₀, pars) ≈ hamiltonian(0.0, z₀, pars) rtol = 8eps()
            @test invariants(hprob)[:p](0.0, Q₀, P₀, pars) ≈ angular_momentum(0.0, z₀, pars) rtol = 8eps()

            # Zero allocations for hot kernels (with positive control).
            @test min_allocated(PVL.dH, g, 0.0, z₀, pars) == 0
            @test min_allocated(PVL.point_vortices_v, v_ode, 0.0, z₀, pars) == 0
            @test min_allocated(PVL.canonical_v, v_can, 0.0, Q₀, P₀, pars) == 0
            @test min_allocated(PVL.canonical_f, f_can, 0.0, Q₀, P₀, pars) == 0
            @test min_allocated(collect, z₀) > 0

            # Integrate ODE, PoissonODE (converted to ODEProblem), and Darboux HODE.
            osol = integrate(oprob, Gauss(2))
            psol = integrate(convert(ODEProblem, pprob), Gauss(2))
            hsol = integrate(hprob, Gauss(2))

            @test osol.q[end] != z₀
            @test relative_maximum_error(osol.q, psol.q) < 1e-13

            # Compare Darboux trajectory (Q, P) back to physical coordinates (x, y).
            max_coord_err = 0.0
            for k in eachindex(osol.t)
                for i in 1:N
                    x_can = hsol.p[k][i] / Γ[i]
                    y_can = hsol.q[k][i]
                    max_coord_err = max(
                        max_coord_err,
                        abs(x_can - osol.q[k][2i - 1]),
                        abs(y_can - osol.q[k][2i])
                    )
                end
            end
            @test max_coord_err < 1e-9

            # Energy and angular momentum conservation across all three formulations.
            # When H(0) == 0 (the default 2-vortex unit-separation state has log(1) == 0),
            # relative error divides by zero, so assert absolute error instead.
            H_p, ΔH_p = compute_invariant_error(psol.t, psol.q, pars, invariants(pprob)[:h])
            _, ΔI_p = compute_invariant_error(psol.t, psol.q, pars, invariants(pprob)[:p])
            if iszero(H_p[0])
                @test maximum(h -> abs(h - H_p[0]), H_p) < 1e-12
            else
                @test maximum(abs, ΔH_p) < 1e-8
            end
            @test maximum(abs, ΔI_p) < 1e-12

            H_h, ΔH_h = compute_invariant_error(
                hsol.t, hsol.q, hsol.p, pars, invariants(hprob)[:h])
            _, ΔI_h = compute_invariant_error(
                hsol.t, hsol.q, hsol.p, pars, invariants(hprob)[:p])
            if iszero(H_h[0])
                @test maximum(h -> abs(h - H_h[0]), H_h) < 1e-12
            else
                @test maximum(abs, ΔH_h) < 1e-8
            end
            @test maximum(abs, ΔI_h) < 1e-12
        end
    end

    # Default zero-argument constructors work without arguments.
    @test poissonodeproblem() isa PoissonODEProblem
    @test hodeproblem() isa HODEProblem

    # Narrow integer circulations must not overflow when forming Γᵢ * Γⱼ.
    @testset "Narrow-integer circulation promotion" begin
        z_int = [0.0, 2.0, 0.0, 0.0]
        Q_int = [z_int[2], z_int[4]]
        P_int = [16.0 * z_int[1], 16.0 * z_int[3]]
        pars_i8 = (Γ = Int8[16, 16],)
        pars_f64 = (Γ = [16.0, 16.0],)

        @test hamiltonian(0.0, z_int, pars_i8) ≈ hamiltonian(0.0, z_int, pars_f64) rtol = 8eps()
        @test !iszero(hamiltonian(0.0, z_int, pars_i8))
        @test PVL.canonical_hamiltonian(0.0, Q_int, P_int, pars_i8) ≈
              PVL.canonical_hamiltonian(0.0, Q_int, P_int, pars_f64) rtol = 8eps()

        g_i8, g_f64 = zeros(4), zeros(4)
        PVL.dH(g_i8, 0.0, z_int, pars_i8)
        PVL.dH(g_f64, 0.0, z_int, pars_f64)
        @test g_i8 ≈ g_f64 rtol = 8eps()
        @test norm(g_i8) > 0

        v_i8, v_f64 = zeros(4), zeros(4)
        PVL.point_vortices_v(v_i8, 0.0, z_int, pars_i8)
        PVL.point_vortices_v(v_f64, 0.0, z_int, pars_f64)
        @test v_i8 ≈ v_f64 rtol = 8eps()

        vc_i8, vc_f64 = zeros(2), zeros(2)
        fc_i8, fc_f64 = zeros(2), zeros(2)
        PVL.canonical_v(vc_i8, 0.0, Q_int, P_int, pars_i8)
        PVL.canonical_v(vc_f64, 0.0, Q_int, P_int, pars_f64)
        PVL.canonical_f(fc_i8, 0.0, Q_int, P_int, pars_i8)
        PVL.canonical_f(fc_f64, 0.0, Q_int, P_int, pars_f64)
        @test vc_i8 ≈ vc_f64 rtol = 8eps()
        @test fc_i8 ≈ fc_f64 rtol = 8eps()
        @test norm(fc_i8) > 0
    end

    # `poissonodeproblem` snapshots and freezes `parameters.Γ` so the constant matrix `P`
    # and the circulation-dependent callbacks stay consistent if the caller mutates `Γ`.
    @testset "Frozen circulations in poissonodeproblem" begin
        Γ_mut = [2.0, 3.0]
        z_test = [1.0, 0.0, 0.0, 0.0]
        pprob = poissonodeproblem(
            z_test; timespan = (0.0, 0.1), timestep = 0.01, parameters = (Γ = Γ_mut,))
        Γ_mut[1] = 4.0

        stored = parameters(pprob)
        @test stored.Γ == [2.0, 3.0]
        @test_throws r"^CanonicalIndexError: setindex! not defined for " stored.Γ[1] = 4.0

        g = zeros(4)
        v_direct = zeros(4)
        v_bracket = zeros(4)
        PVL.dH(g, 0.0, z_test, stored)
        functions(pprob).v(v_direct, 0.0, z_test, stored)
        functions(pprob).poisson(v_bracket, 0.0, z_test, g, stored)
        @test v_direct ≈ v_bracket rtol = 8eps()
        @test min_allocated(PVL.dH, g, 0.0, z_test, stored) == 0
        @test min_allocated(PVL.point_vortices_v, v_direct, 0.0, z_test, stored) == 0
    end
end
