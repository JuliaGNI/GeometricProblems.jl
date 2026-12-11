module GuidingCenter4dPlots

using Makie
using GeometricEquations: parameters
# Import GeometricSolutions symbols explicitly: `using Makie` also exports names
# such as `TimeSeries`, which would otherwise clash with GeometricSolutions.
using GeometricSolutions: ntime, compute_invariant_error

import GeometricProblems.GuidingCenter4d
import GeometricProblems.GuidingCenter4dBoozer

# Downsampled integer time indices 0:nplot:nt (nt = :auto → all stored steps).
_indices(sol, nplot, nt) = 0:nplot:(nt === :auto ? ntime(sol) : min(nt, ntime(sol)))

# The poloidal projection: (R, x₃) in Cartesian coordinates, and the pseudo-Cartesian
# (√(2ψ) cos θ, √(2ψ) sin θ) in Boozer coordinates.
function _poloidal(M, q)
    M === GuidingCenter4d ? (hypot(q[1], q[2]), q[3]) :
    (sqrt(2q[3]) * cos(q[1]), sqrt(2q[3]) * sin(q[1]))
end

function _poloidal_labels(M, latex)
    if M === GuidingCenter4d
        latex ? (L"R", L"x_3") : ("R", "x₃")
    else
        latex ? (L"\sqrt{2\psi} \cos\theta", L"\sqrt{2\psi} \sin\theta") :
        ("√(2ψ) cos θ", "√(2ψ) sin θ")
    end
end

function _trace_labels(M, latex)
    if M === GuidingCenter4d
        latex ? (L"x_1", L"x_2", L"x_3", L"u") : ("x₁", "x₂", "x₃", "u")
    else
        latex ? (L"\theta", L"\zeta", L"\psi", L"\rho_\parallel") : ("θ", "ζ", "ψ", "ρ∥")
    end
end

function _relative_error(sol, equ, invariant)
    compute_invariant_error(sol.t, sol.q, parameters(equ), invariant)[2]
end

function _poloidal_axis!(M, pos, sol, idx, latex)
    xlabel, ylabel = _poloidal_labels(M, latex)
    ax = Axis(pos; aspect = DataAspect(), xlabel = xlabel, ylabel = ylabel)
    points = [_poloidal(M, sol.q[k]) for k in idx]
    lines!(ax, first.(points), last.(points))
    ax
end

# Fit the time axis to the samples. A single sample (`nplot` beyond the last step) keeps
# Makie's automatic limits, because Makie rejects equal limits.
_time_limits!(ax, ts) = ts[begin] < ts[end] && xlims!(ax, ts[begin], ts[end])

function _error_axis!(pos, ts, errors, idx, label, latex)
    ax = Axis(pos; xlabel = latex ? L"t" : "t", ylabel = label)
    lines!(ax, ts, [errors[k] for k in idx])
    _time_limits!(ax, ts)
    ax
end

function _plot_phase_portrait(M, sol; nplot = 1, nt = :auto, latex = true)
    fig = Figure(size = (400, 400))
    _poloidal_axis!(M, fig[1, 1], sol, _indices(sol, nplot, nt), latex)
    fig
end

function _plot_solution(M, sol, equ; nplot = 1, nt = :auto, latex = true)
    idx = _indices(sol, nplot, nt)
    ts = [sol.t[k] for k in idx]
    ΔH = _relative_error(sol, equ, M.hamiltonian)
    ΔP = _relative_error(sol, equ, M.toroidal_momentum)

    fig = Figure(size = (1200, 350))
    _poloidal_axis!(M, fig[1, 1], sol, idx, latex)
    _error_axis!(fig[1, 2], ts, ΔH, idx,
        latex ? L"[H(t) - H(0)] / H(0)" : "[H(t) - H(0)] / H(0)", latex)
    _error_axis!(fig[1, 3], ts, ΔP, idx,
        latex ? L"[P_\zeta(t) - P_\zeta(0)] / P_\zeta(0)" : "[Pζ(t) - Pζ(0)] / Pζ(0)", latex)
    fig
end

function _plot_traces(M, sol, equ; nplot = 1, nt = :auto, latex = true)
    idx = _indices(sol, nplot, nt)
    ts = [sol.t[k] for k in idx]
    ΔH = _relative_error(sol, equ, M.hamiltonian)
    ΔP = _relative_error(sol, equ, M.toroidal_momentum)

    fig = Figure(size = (800, 900))
    for (i, label) in enumerate(_trace_labels(M, latex))
        ax = Axis(fig[i, 1]; ylabel = label, xticklabelsvisible = false)
        lines!(ax, ts, [sol.q[k][i] for k in idx])
        _time_limits!(ax, ts)
    end
    _error_axis!(fig[5, 1], ts, ΔH, idx, latex ? L"\Delta H / H" : "ΔH / H", latex)
    _error_axis!(
        fig[6, 1], ts, ΔP, idx, latex ? L"\Delta P_\zeta / P_\zeta" : "ΔPζ / Pζ", latex)
    fig
end

for M in (:GuidingCenter4d, :GuidingCenter4dBoozer)
    @eval begin
        @doc """
            plot_phase_portrait(sol; nplot, nt, latex)

        Plot the poloidal projection of a guiding-centre orbit. Returns a Makie `Figure`.

        # Keyword arguments
        - `nplot = 1`: plot every `nplot`-th time step
        - `nt = :auto`: last time step to plot
        - `latex = true`: use LaTeX axis labels
        """
        $M.plot_phase_portrait(sol; kwargs...) = _plot_phase_portrait($M, sol; kwargs...)

        @doc """
            plot_solution(sol, equ; nplot, nt, latex)

        Plot the poloidal projection of a guiding-centre orbit next to the relative errors of the
        energy and of the toroidal momentum. Returns a Makie `Figure`.
        """
        $M.plot_solution(sol, equ; kwargs...) = _plot_solution($M, sol, equ; kwargs...)

        @doc """
            plot_traces(sol, equ; nplot, nt, latex)

        Plot the time traces of the four state components of a guiding-centre orbit, followed by
        the relative errors of the energy and of the toroidal momentum. Returns a Makie `Figure`.
        """
        $M.plot_traces(sol, equ; kwargs...) = _plot_traces($M, sol, equ; kwargs...)
    end
end

end
