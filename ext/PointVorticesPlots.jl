module PointVorticesPlots

using Makie
using GeometricEquations: invariants, parameters
# Import GeometricSolutions symbols explicitly: `using Makie` also exports names
# such as `TimeSeries`, which would otherwise clash with GeometricSolutions.
using GeometricSolutions: ntime, compute_invariant_error

import GeometricProblems.PointVortices
import GeometricProblems.PointVorticesLinear

# Downsampled integer time indices 0:nplot:nt (nt = :auto → all stored steps).
_indices(sol, nplot, nt) = 0:nplot:(nt === :auto ? ntime(sol) : min(nt, ntime(sol)))

function _energy_error(sol, equ)
    compute_invariant_error(sol.t, sol.q, parameters(equ), invariants(equ)[:h])[2]
end

# All vortices live in the same plane, so a state (x₁, y₁, …, xₙ, yₙ) has 2N components.
# `_nvortices(sol)` validates the state length and returns N; `_vortex(sol, idx, k)` returns
# the x/y coordinate pair of vortex `k`.
function _nvortices(sol)
    nstate = length(sol.q[firstindex(sol.q)])
    (iseven(nstate) && nstate >= 4) ||
        throw(ArgumentError("expected an even point-vortex state length >= 4, got $nstate"))
    return nstate ÷ 2
end

function _vortex(sol, idx, k)
    i = 2k - 1
    ([sol.q[j][i] for j in idx], [sol.q[j][i + 1] for j in idx])
end

# The plot functions depend only on the solution `sol`, the equation `equ` (for the `:h`
# invariant) and the keyword arguments, so the same implementations serve the deformed
# `PointVortices` model and the linearised `PointVorticesLinear` one.

function _plot_phase_portrait(sol; nplot = 1, nt = :auto, latex = true)
    nvortices = _nvortices(sol)
    idx = _indices(sol, nplot, nt)
    fig = Figure(size = (400, 400))
    ax = Axis(fig[1, 1];
        aspect = 1,
        xlabel = latex ? L"x" : "x",
        ylabel = latex ? L"y" : "y"
    )
    for k in 1:nvortices
        x, y = _vortex(sol, idx, k)
        lines!(ax, x, y; label = latex ? L"\gamma_{%$k}" : "γ" * string(k))
    end
    axislegend(ax)
    return fig
end

function _plot_solution(sol, equ; nplot = 1, nt = :auto, latex = true)
    nvortices = _nvortices(sol)
    idx = _indices(sol, nplot, nt)
    ts = [sol.t[j] for j in idx]
    ΔH = _energy_error(sol, equ)

    fig = Figure(size = (800, 300))

    ax_phase = Axis(fig[1, 1];
        aspect = 1,
        xlabel = latex ? L"x" : "x",
        ylabel = latex ? L"y" : "y"
    )
    for k in 1:nvortices
        x, y = _vortex(sol, idx, k)
        lines!(ax_phase, x, y)
    end

    ax_energy = Axis(fig[1, 2];
        xlabel = latex ? L"t" : "t",
        ylabel = latex ? L"[H(t) - H(0)] / H(0)" : "[H(t) - H(0)] / H(0)"
    )
    lines!(ax_energy, ts, [ΔH[j] for j in idx])
    xlims!(ax_energy, ts[begin], ts[end])

    return fig
end

function _plot_traces(sol, equ; nplot = 1, nt = :auto, latex = true)
    nvortices = _nvortices(sol)
    nstate = 2 * nvortices
    idx = _indices(sol, nplot, nt)
    ts = [sol.t[j] for j in idx]
    ΔH = _energy_error(sol, equ)

    fig = Figure(size = (800, 200 * (nstate + 1)))
    for i in 1:nstate
        k = (i + 1) ÷ 2
        ylabel = if latex
            isodd(i) ? L"x_{%$k}" : L"y_{%$k}"
        else
            (isodd(i) ? "x" : "y") * string(k)
        end
        ax = Axis(fig[i, 1]; ylabel = ylabel, xticklabelsvisible = false)
        lines!(ax, ts, [sol.q[j][i] for j in idx])
        xlims!(ax, ts[begin], ts[end])
    end
    ax_energy = Axis(fig[nstate + 1, 1];
        xlabel = latex ? L"t" : "t",
        ylabel = latex ? L"[H(t) - H(0)] / H(0)" : "[H(t) - H(0)] / H(0)"
    )
    lines!(ax_energy, ts, [ΔH[j] for j in idx])
    xlims!(ax_energy, ts[begin], ts[end])
    return fig
end

# Attach the generic implementations to both problems' plot-function stubs.
@doc """
    plot_phase_portrait(sol; nplot, nt, latex)

Plot the trajectories of both point vortices in the `x`–`y` plane. Returns a Makie
`Figure`.

# Arguments
- `sol <: GeometricSolution`

# Keyword arguments
- `nplot = 1`: plot every `nplot`-th time step
- `nt = :auto`: last time step to plot
- `latex = true`: use LaTeX axis labels
"""
PointVortices.plot_phase_portrait(sol; kwargs...) = _plot_phase_portrait(sol; kwargs...)
@doc """
    plot_solution(sol, equ; nplot, nt, latex)

Plot the trajectories of both point vortices next to the relative energy error of the
solution. Returns a Makie `Figure`.
"""
PointVortices.plot_solution(sol, equ; kwargs...) = _plot_solution(sol, equ; kwargs...)
@doc """
    plot_traces(sol, equ; nplot, nt, latex)

Plot the time traces of the four state components together with the relative energy error,
stacked vertically. Returns a Makie `Figure`.
"""
PointVortices.plot_traces(sol, equ; kwargs...) = _plot_traces(sol, equ; kwargs...)

# The same implementations, and hence the same documentation as above.
function PointVorticesLinear.plot_phase_portrait(sol; kwargs...)
    _plot_phase_portrait(sol; kwargs...)
end
PointVorticesLinear.plot_solution(sol, equ; kwargs...) = _plot_solution(sol, equ; kwargs...)
PointVorticesLinear.plot_traces(sol, equ; kwargs...) = _plot_traces(sol, equ; kwargs...)

end
