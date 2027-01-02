module PendulumPlots

using Makie
using GeometricSolutions: ntime
import GeometricProblems.Pendulum

_indices(sol, nplot, nt) = 0:nplot:(nt === :auto ? ntime(sol) : min(nt, ntime(sol)))

"""
    plot_pendulum(t, q[, fig, axfig])

Plot a pendulum visualization at angle `q`. When called with only `t` and `q`,
creates a new standalone figure. When `fig` and `axfig` are provided the pendulum
is embedded into an existing figure at position `axfig`.

# Arguments
- `t`: current time (unused, kept for interface compatibility)
- `q`: current angle of the pendulum (rad; q=0 is inverted, q=π is hanging)
- `fig`: existing `Figure` to embed into (optional)
- `axfig`: grid position within `fig` for the 2D axis (optional)
"""
function Pendulum.plot_pendulum(
        t, q,
        fig = Figure(size = (200, 200), backgroundcolor = :transparent),
        axfig = fig[1, 1])
    ax = Axis(
        axfig;
        aspect = 1,
        limits = (-1.5, 1.5, -1.5, 1.5)
    )
    hidedecorations!(ax)
    hidespines!(ax)

    pivot = Point2f(0, 0)
    bob = Point2f(sin(q), cos(q))

    # Horizontal support bar
    lines!(ax, [-0.3, 0.3], [0.0, 0.0]; color = :darkgray, linewidth = 4)
    # Rod
    lines!(ax, [pivot, bob]; color = :black, linewidth = 2)
    # Pivot
    scatter!(ax, [pivot]; markersize = 10, color = :darkgray)
    # Bob
    scatter!(ax, [bob]; markersize = 25, color = :steelblue)

    return fig
end

"""
    plot_solution(i, t, q, p, h, labels[, hmod]; trange, phase_space)

Plot a snapshot of the pendulum solution at time index `i`. The figure contains
a time trace of the angle, a time trace of the energy, a phase-space portrait
with Hamiltonian level sets (unless `phase_space = false`), and a pendulum cartoon.

# Arguments
- `i`: time index of the current frame (used for slicing `t[begin:i]`, etc.)
- `t`, `q`, `p`, `h`: time, angle, momentum, and energy arrays
- `labels`: named tuple `(t, q, p, h)` of axis label strings
- `hmod`: optional modified-Hamiltonian function `(q, p) -> value`

# Keyword arguments
- `trange = 100.0`: width of the sliding time window
- `phase_space = true`: when `false`, omit the phase-space portrait (useful when
  the trajectory is reconstructed via a symplectic autoencoder and the angular
  Hamiltonian level sets are not meaningful)
"""
function Pendulum.plot_solution(
        i, t, q, p, h, labels, hmod = nothing;
        trange = 100.0,
        phase_space = true)
    tlims = [
        max(0.0, t[i] - trange),
        t[end] < trange ? t[end] : max(t[i], trange)
    ]

    # Filter out non-finite values (NaN/Inf from diverged predictions) before
    # computing limits; fall back to a sensible range if nothing is finite.
    h_finite = filter(isfinite, h)
    hmin = isempty(h_finite) ? -1.0 : floor(min(0.0, minimum(h_finite)))
    hlim = isempty(h_finite) ? 5.0 : ceil(max(1.0, min(5.0, maximum(h_finite))))

    fig = Figure(size = (1000, 400), figure_padding = 5, fontsize = 24)

    # Time traces span columns 1:3 at aspect 3 when phase space is shown, and fill
    # columns 1:5 otherwise.
    trace_cols = phase_space ? (1:3) : (1:5)
    trace_aspect = phase_space ? 3 : nothing

    ax_solution = Axis(
        fig[1, trace_cols];
        aspect = trace_aspect,
        ylabel = "$(labels.q)($(labels.t))",
        xticklabelsvisible = false
    )
    xlims!(ax_solution, tlims...)
    lines!(ax_solution, t[begin:i], q[begin:i]; linewidth = 2)

    ax_hamiltonian = Axis(
        fig[2, trace_cols];
        aspect = trace_aspect,
        xlabel = "$(labels.t)",
        ylabel = "$(labels.h)($(labels.t))"
    )
    xlims!(ax_hamiltonian, tlims...)
    ylims!(ax_hamiltonian, hmin, hlim)
    lines!(ax_hamiltonian, t[begin:i], h[begin:i];
        linewidth = 2, label = "$(labels.h)($(labels.t))")

    if hmod !== nothing
        hmodt = hmod.(q, p)
        lines!(ax_hamiltonian, t[begin:i], hmodt[begin:i]; linewidth = 2, label = "H̄(t)")
        axislegend(ax_hamiltonian; position = :lt, orientation = :horizontal)
    end

    if phase_space
        nq = 600
        np = 600
        qs = range(0.0, 2π, nq)
        ps = range(-3.0, 3.0, np)
        params = Pendulum.default_parameters()
        hs = [Pendulum.hamiltonian(0, _q, _p, params) for _q in qs, _p in ps]

        if hmod !== nothing
            hmods = [hmod(_q, _p) for _q in qs, _p in ps]
        end

        # Levels covering the full range; -1.1 is below the global minimum (-1) so the
        # entire domain is filled. The separatrix H = 1 separates libration from rotation.
        levels = vcat([-1.1], collect(-0.9:0.3:0.9), [1.0, 2.0, 6.0])

        ax_phasespace = Axis(
            fig[1:2, 4:5];
            aspect = 1,
            xlabel = "$(labels.q)",
            ylabel = "$(labels.p)",
            xticks = ([0, π, 2π], ["0", "π", "2π"])
        )
        contourf!(ax_phasespace, qs, ps, hs; levels)
        if hmod !== nothing
            contour!(ax_phasespace, qs, ps, hmods; levels, color = :black, linewidth = 2)
        end
        # Highlight the separatrix
        contour!(ax_phasespace, qs, ps, hs; levels = [1.0], color = :white, linewidth = 2)
        xlims!(ax_phasespace, 0.0, 2π)
        ylims!(ax_phasespace, -3.0, 3.0)

        q_plot = mod.(q[begin:i], 2π)
        lines!(ax_phasespace, q_plot, p[begin:i]; color = :red, linewidth = 2)
    end

    Pendulum.plot_pendulum(t[i], q[i], fig, fig[1:2, 6])

    return fig
end

"""
    plot_phase_portrait(sol; nplot, nt)

Plot the `θ`–`p` phase-space trajectory of a pendulum solution (requires a
partitioned/Hamiltonian solution with a momentum `sol.p`). Returns a Makie
`Figure`.

# Keyword arguments
- `nplot = 1`: plot every `nplot`-th time step
- `nt = :auto`: last time step to plot
"""
function Pendulum.plot_phase_portrait(sol; nplot = 1, nt = :auto)
    idx = _indices(sol, nplot, nt)
    fig = Figure(size = (600, 500))
    ax = Axis(fig[1, 1]; xlabel = "θ", ylabel = "p")
    lines!(ax, [sol.q[k][1] for k in idx], [sol.p[k][1] for k in idx])
    return fig
end

"""
    plot_traces(sol; nplot, nt)

Plot the time traces of the angle `θ(t)` and momentum `p(t)` of a pendulum
solution. Returns a Makie `Figure`.

# Keyword arguments
- `nplot = 1`: plot every `nplot`-th time step
- `nt = :auto`: last time step to plot
"""
function Pendulum.plot_traces(sol; nplot = 1, nt = :auto)
    idx = _indices(sol, nplot, nt)
    ts = [sol.t[k] for k in idx]
    fig = Figure(size = (800, 400))
    ax = Axis(fig[1, 1]; xlabel = "t", ylabel = "θ, p")
    lines!(ax, ts, [sol.q[k][1] for k in idx]; label = "θ")
    lines!(ax, ts, [sol.p[k][1] for k in idx]; label = "p")
    axislegend(ax)
    xlims!(ax, ts[begin], ts[end])
    return fig
end

"""
    plot_hamiltonian(; params, qlims, plims, n, levels)

Plot the pendulum Hamiltonian `H(θ, p)` as a filled contour over a `θ`–`p` grid,
showing the characteristic separatrix between libration and rotation. Returns a
Makie `Figure`.

# Keyword arguments
- `params`: Hamiltonian parameters (default: `Pendulum.default_parameters()`)
- `qlims = (-2π, 2π)`, `plims = (-3, 3)`: grid extent
- `n = 200`: grid resolution per axis
- `levels = 20`: contour levels
"""
function Pendulum.plot_hamiltonian(;
        params = Pendulum.default_parameters(),
        qlims = (-2π, 2π), plims = (-3, 3), n = 200, levels = 20)
    qs = range(qlims...; length = n)
    ps = range(plims...; length = n)
    hs = [Pendulum.hamiltonian(0, q, p, params) for q in qs, p in ps]

    fig = Figure(size = (700, 400), figure_padding = 5, fontsize = 20)
    ax = Axis(fig[1, 1]; xlabel = "θ", ylabel = "p")
    co = contourf!(ax, qs, ps, hs; levels = levels)
    Colorbar(fig[1, 2], co)
    return fig
end

end
