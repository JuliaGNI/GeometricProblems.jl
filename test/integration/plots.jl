using Test
using CairoMakie
using GeometricIntegrators
using GeometricIntegrators.SPARK
using GeometricSolutions
using GeometricEquations: invariants, parameters

import GeometricProblems.Diagnostics as diag
import GeometricProblems.HarmonicOscillator as ho
import GeometricProblems.Pendulum as pend
import GeometricProblems.LorenzAttractor as lorenz
import GeometricProblems.LotkaVolterra2d as lv2
import GeometricProblems.LotkaVolterra3d as lv3
import GeometricProblems.LotkaVolterra4d as lv4
import GeometricProblems.GuidingCenter4d as gc4
import GeometricProblems.GuidingCenter4dBoozer as gc4b
import GeometricProblems.MasslessChargedParticle as mcp
import GeometricProblems.PointVortices as pv
import GeometricProblems.PointVorticesLinear as pvl

# Loading CairoMakie activates the `Makie` weakdep, and with it all `*Plots`
# extensions. These are smoke tests: each plot function must build and return a
# Makie `Figure` without error.

@testset "$(rpad("Plotting extensions",80))" begin
    @testset "Diagnostics + Lotka-Volterra 2d" begin
        ode = lv2.odeproblem()
        idae = lv2.idaeproblem()

        sol = integrate(ode, Gauss(2))
        dsol = integrate(idae, TableauVSPARKGLRKpMidpoint(2))

        # problem-specific plots
        @test lv2.plot_phase_portrait(sol) isa Figure
        @test lv2.plot_solution(sol, ode) isa Figure
        @test lv2.plot_traces(sol, ode) isa Figure

        # generic diagnostics
        _, ΔH = compute_invariant_error(sol.t, sol.q, parameters(ode), invariants(ode)[:h])
        @test diag.plot_energy_error(sol) isa Figure
        @test diag.plot_energy_error(sol.t, ΔH) isa Figure
        # `compute_drift` is not available in the pinned GeometricSolutions, so the
        # pointwise error series ΔH stands in as a (time, values) pair here — this
        # only smoke-tests that a Figure is built, not the drift semantics.
        @test diag.plot_energy_drift(sol.t, ΔH) isa Figure
        @test diag.plot_constraint_error(dsol) isa Figure
        @test diag.plot_lagrange_multiplier(dsol) isa Figure
    end

    # `plot_traces` takes the problem (not its parameters) in every extension, so that it can pull
    # both the `:h` invariant and the parameters from it and dispatch on the problem type.
    @testset "Lotka-Volterra 3d" begin
        ode = lv3.odeproblem()
        sol = integrate(ode, Gauss(2))
        @test lv3.plot_phase_portrait(sol) isa Figure
        @test lv3.plot_traces(sol, ode) isa Figure
    end

    @testset "Lorenz attractor" begin
        sol = integrate(lorenz.odeproblem(), Gauss(2))
        @test lorenz.plot_phase_portrait(sol) isa Figure
        @test lorenz.plot_phase_portrait(sol; nplot = 10, nt = 500, latex = false) isa
              Figure
    end

    @testset "Lotka-Volterra 4d" begin
        ode = lv4.odeproblem()
        sol = integrate(ode, Gauss(2))
        @test lv4.plot_phase_portrait(sol) isa Figure
        @test lv4.plot_traces(sol, ode) isa Figure
    end

    @testset "Massless charged particle" begin
        ode = mcp.odeproblem()
        sol = integrate(ode, Gauss(2))
        @test mcp.plot_phase_portrait(sol) isa Figure
        @test mcp.plot_solution(sol, ode) isa Figure
        @test mcp.plot_traces(sol, ode) isa Figure
    end

    # The poloidal projection, computed here and not taken from the extension: (R, x₃) in
    # Cartesian coordinates, (√(2ψ) cos θ, √(2ψ) sin θ) in Boozer coordinates.
    poloidal(M, q) = M === gc4 ? (hypot(q[1], q[2]), q[3]) :
                     (sqrt(2q[3]) * cos(q[1]), sqrt(2q[3]) * sin(q[1]))
    line_points(ax) = only(ax.scene.plots)[1][]
    axes_of(fig) = filter(c -> c isa Axis, fig.content)

    @testset "Guiding centre 4d ($(nameof(M)))" for M in (gc4, gc4b)
        ode = M.odeproblem()
        sol = integrate(ode, Gauss(2))
        idx = 0:10:500

        @test M.plot_phase_portrait(sol) isa Figure
        @test M.plot_solution(sol, ode) isa Figure

        # `nplot` and `nt` select the samples 0:10:500 of every line.
        fig = M.plot_phase_portrait(sol; nplot = 10, nt = 500, latex = false)
        pts = line_points(only(axes_of(fig)))
        @test length(pts) == length(idx)
        for (pt, k) in zip(pts, idx)
            @test collect(pt) ≈ collect(poloidal(M, sol.q[k])) rtol = 8eps()
        end

        fig = M.plot_traces(sol, ode; nplot = 10, nt = 500, latex = false)
        axs = axes_of(fig)
        @test length(axs) == 6
        for (i, ax) in enumerate(axs[1:4])
            pts = line_points(ax)
            @test first.(pts) == [sol.t[k] for k in idx]
            @test last.(pts) == [sol.q[k][i] for k in idx]
        end
        @test all(length(line_points(ax)) == length(idx) for ax in axs[5:6])

        # A stride beyond the last step leaves the single sample t = 0, which Makie cannot fit
        # its time axis to.
        for plot in (M.plot_solution, M.plot_traces)
            fig = plot(sol, ode; nplot = ntime(sol) + 1)
            @test all(length(line_points(ax)) == 1 for ax in axes_of(fig))
        end
    end

    @testset "Point vortices" begin
        for (name, mod) in (("deformed", pv), ("linear", pvl))
            @testset "$(name)" begin
                ode = mod.odeproblem()
                sol = integrate(ode, Gauss(2))

                @test mod.plot_phase_portrait(sol) isa Figure
                @test mod.plot_solution(sol, ode) isa Figure
                @test mod.plot_traces(sol, ode) isa Figure

                # The point-vortex problems carry a second invariant, the angular
                # momentum `:p`, which is what the generic diagnostics are for.
                @test diag.plot_energy_error(sol) isa Figure
                @test diag.plot_invariant_error(sol) isa Figure
                @test diag.plot_invariant_error(sol; invariant = :p) isa Figure
                @test diag.plot_invariant_drift(sol; invariant = :p) isa Figure
                @test diag.plot_invariant_error(sol; invariant = mod.angular_momentum) isa
                      Figure
            end
        end
        @testset "linear 3-vortex" begin
            Γ3 = [2.0, -1.0, 1.5]
            z3 = [0.8, 0.0, -0.5, 0.6, -0.2, -0.7]
            ode3 = pvl.odeproblem(
                z3; timespan = (0.0, 0.2), timestep = 0.02, parameters = (Γ = Γ3,))
            sol3 = integrate(ode3, Gauss(2))

            fig_pp = pvl.plot_phase_portrait(sol3)
            @test fig_pp isa Figure
            @test length(only(axes_of(fig_pp)).scene.plots) == 3

            fig_sol = pvl.plot_solution(sol3, ode3)
            @test fig_sol isa Figure
            @test length(axes_of(fig_sol)[1].scene.plots) == 3

            fig_tr = pvl.plot_traces(sol3, ode3)
            @test fig_tr isa Figure
            @test length(axes_of(fig_tr)) == 7
            @test pvl.plot_traces(sol3, ode3; latex = false) isa Figure
        end
    end

    @testset "Convergence" begin
        h = [0.1, 0.05, 0.025, 0.0125]
        ε = h .^ 2

        @test diag.plot_convergence(h, ε) isa Figure
        @test diag.plot_convergence(h, ε; order = 2) isa Figure
        # A method that is exact for the diagnostic gives a vanishing error everywhere,
        # which has to yield an (empty) figure rather than a degenerate log axis.
        @test diag.plot_convergence(h, zero(h); order = 2) isa Figure
        @test diag.plot_order(h, fill(2.0, length(h))) isa Figure
    end

    @testset "Harmonic oscillator" begin
        sol = integrate(ho.hodeproblem(; timespan = (0.0, 10.0), timestep = 0.1), Gauss(2))
        @test ho.plot_phase_portrait(sol) isa Figure
        @test ho.plot_traces(sol) isa Figure
        @test ho.plot_hamiltonian() isa Figure
    end

    @testset "Pendulum" begin
        sol = integrate(
            pend.hodeproblem([1.0], [0.0]; timespan = (0.0, 10.0), timestep = 0.1),
            ImplicitMidpoint())
        @test pend.plot_phase_portrait(sol) isa Figure
        @test pend.plot_traces(sol) isa Figure
        @test pend.plot_hamiltonian() isa Figure

        t = collect(range(0, 10, 101))
        q = sin.(t)
        p = cos.(t)
        h = [pend.hamiltonian(0, q[k], p[k], pend.default_parameters())
             for k in eachindex(t)]
        h[5] = NaN
        h[6] = Inf
        h_nan = fill(NaN, length(t))
        labels = (t = "t", q = "q", p = "p", h = "H")
        hmod = (a, b) -> b^2 / 2 + cos(a)
        q_width = Dict{Bool, Float64}()
        for (phase_space, hm, hh) in Iterators.product(
            (true, false), (nothing, hmod), (h, h_nan))
            args = hm === nothing ? () : (hm,)
            fig = pend.plot_solution(50, t, q, p, hh, labels, args...; phase_space)
            axes = filter(x -> x isa Axis, fig.content)
            @test length(axes) == (phase_space ? 4 : 3)
            ax_h = only(filter(ax -> ax.ylabel[] == "H(t)", axes))
            @test all(isfinite, ax_h.limits[][2])
            hh === h_nan && @test ax_h.limits[][2] == (-1.0, 5.0)
            ax_q = only(filter(ax -> ax.ylabel[] == "q(t)", axes))
            q_width[phase_space] = ax_q.scene.viewport[].widths[1]
        end
        # Without the phase-space portrait the traces take its columns.
        @test q_width[false] > 1.5 * q_width[true]
    end
end
