# Included into GuidingCenter4d and GuidingCenter4dBoozer. The including module defines the one-form
# `ϑ(t, q, params)`, its Jacobian `dϑ(t, q, params)` with `J[i, j] = ∂ϑᵢ/∂qⱼ`, the Hamiltonian
# `hamiltonian(t, q, params)` and its gradient `dH(t, q, params)`, the toroidal momentum
# `toroidal_momentum(t, q, params)`, and the solution `velocity(t, q, params)` of Ω q̇ = -∇H.

function ϑ(t, q::AbstractVector, params::NamedTuple, k::Int)
    1 ≤ k ≤ 4 || throw(BoundsError(ϑ, k))
    ϑ(t, q, params)[k]
end

# The symplectic matrix. Convention (shared with MasslessChargedParticle and LotkaVolterra2d):
# Ωᵢⱼ = ∂ϑᵢ/∂qⱼ - ∂ϑⱼ/∂qᵢ, i.e. Ω = -dϑ, so that the Euler-Lagrange equations of L = ϑ⋅v - H
# read Ω v = -∇H.
function ω(t, q, params)
    J = dϑ(t, q, params)
    J .- transpose(J)
end

# The invariants depend only on q; these methods cover the iode/lode/idae/ldae contexts, where an
# invariant is evaluated with an additional velocity (or momentum) slot.
hamiltonian(t, q, p, params) = hamiltonian(t, q, params)
toroidal_momentum(t, q, p, params) = toroidal_momentum(t, q, params)

const INVARIANTS = (h = hamiltonian, pζ = toroidal_momentum)

# The Lagrangian L = ϑ(q)⋅v - H(q). It is linear in v and hence degenerate (∂²L/∂v² = 0).
lagrangian(t, q, v, params) = sum(ϑ(t, q, params) .* v) - hamiltonian(t, q, params)

function guiding_center_v(v, t, q, params)
    v .= velocity(t, q, params)
    nothing
end

guiding_center_v(v, t, q, p, params) = guiding_center_v(v, t, q, params)

function guiding_center_ϑ(Θ, t, q, params)
    Θ .= ϑ(t, q, params)
    nothing
end

guiding_center_ϑ(Θ, t, q, v, params) = guiding_center_ϑ(Θ, t, q, params)

function guiding_center_ω(Ω, t, q, params)
    Ω .= ω(t, q, params)
    nothing
end

# LODE/LDAE evaluate the symplectic matrix with an extra velocity slot; ω depends only on q.
guiding_center_ω(Ω, t, q, v, params) = guiding_center_ω(Ω, t, q, params)

# f = ∂L/∂q = ∇ϑᵀ v - ∇H, the columns of ∇ϑ contracted with v.
function guiding_center_f(f, t, q, v, params)
    f .= transpose(dϑ(t, q, params)) * v .- dH(t, q, params)
    nothing
end

function guiding_center_f̄(f, t, q, v, params)
    f .= .-dH(t, q, params)
    nothing
end

function guiding_center_g(g, t, q, v, params)
    g .= transpose(dϑ(t, q, params)) * v
    nothing
end

guiding_center_g(g, t, q, p, v, params) = guiding_center_g(g, t, q, v, params)
# IDAE evaluates the constraint force g with the multiplier λ (mirrors MasslessChargedParticle).
guiding_center_g(g, t, q, v, p, λ, params) = guiding_center_g(g, t, q, λ, params)

# The secondary projection force of the LDAE. In contrast to g, which contracts the columns of
# ∇ϑ, ḡ contracts its rows.
function guiding_center_ḡ(g, t, q, λ, params)
    g .= dϑ(t, q, params) * λ
    nothing
end

guiding_center_ḡ(g, t, q, p, λ, params) = guiding_center_ḡ(g, t, q, λ, params)
guiding_center_ḡ(g, t, q, v, p, λ, params) = guiding_center_ḡ(g, t, q, λ, params)

function guiding_center_u(u, t, q, v, params)
    u .= v
    nothing
end

guiding_center_u(u, t, q, p, v, params) = guiding_center_u(u, t, q, v, params)
# IDAE projects along the multiplier λ (u .= λ).
guiding_center_u(u, t, q, v, p, λ, params) = guiding_center_u(u, t, q, λ, params)

# The secondary projection of the LDAE, again along the multiplier λ.
function guiding_center_ū(u, t, q, λ, params)
    u .= λ
    nothing
end

guiding_center_ū(u, t, q, p, λ, params) = guiding_center_ū(u, t, q, λ, params)
guiding_center_ū(u, t, q, v, p, λ, params) = guiding_center_ū(u, t, q, λ, params)

function guiding_center_ϕ(ϕ, t, q, p, params)
    ϕ .= p .- ϑ(t, q, params)
    nothing
end

# IDAE calls ϕ with an extra velocity slot; the constraint p = ϑ(q) does not depend on it.
guiding_center_ϕ(ϕ, t, q, v, p, params) = guiding_center_ϕ(ϕ, t, q, p, params)

# The secondary constraint ψ = ṗ - ∇ϑ q̇, obtained by differentiating ϕ = p - ϑ(q) in time.
function guiding_center_ψ(ψ, t, q, p, q̇, ṗ, params)
    ψ .= ṗ .- dϑ(t, q, params) * q̇
    nothing
end

# LDAE evaluates ψ with an additional velocity slot.
guiding_center_ψ(ψ, t, q, v, p, q̇, ṗ, params) = guiding_center_ψ(ψ, t, q, p, q̇, ṗ, params)

"Creates an ODE object for the guiding-centre problem."
function odeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    ODEProblem(guiding_center_v, timespan, timestep, q₀;
        invariants = INVARIANTS, parameters = parameters)
end

"Creates an implicit ODE object for the guiding-centre problem."
function iodeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    IODEProblem(guiding_center_ϑ, guiding_center_f, guiding_center_g,
        timespan, timestep, q₀, ϑ(0.0, q₀, parameters);
        v̄ = guiding_center_v, f̄ = guiding_center_f,
        invariants = INVARIANTS, parameters = parameters)
end

"Creates a variational (Lagrangian) ODE object for the guiding-centre problem."
function lodeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    LODEProblem(guiding_center_ϑ, guiding_center_f, guiding_center_g, guiding_center_ω,
        lagrangian, timespan, timestep, q₀, ϑ(0.0, q₀, parameters);
        v̄ = guiding_center_v, f̄ = guiding_center_f,
        invariants = INVARIANTS, parameters = parameters)
end

"Creates an implicit DAE object for the guiding-centre problem, with the full force ``f``."
function idaeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    IDAEProblem(guiding_center_ϑ, guiding_center_f, guiding_center_u, guiding_center_g,
        guiding_center_ϕ, timespan, timestep, q₀, ϑ(0.0, q₀, parameters), zero(q₀);
        v̄ = guiding_center_v, f̄ = guiding_center_f,
        invariants = INVARIANTS, parameters = parameters)
end

"Creates an implicit DAE object for the guiding-centre problem, with the split force ``f̄`` of the SPARK methods."
function idaeproblem_spark(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    IDAEProblem(guiding_center_ϑ, guiding_center_f̄, guiding_center_u, guiding_center_g,
        guiding_center_ϕ, timespan, timestep, q₀, ϑ(0.0, q₀, parameters), zero(q₀);
        v̄ = guiding_center_v, f̄ = guiding_center_f,
        invariants = INVARIANTS, parameters = parameters)
end

"Creates a variational DAE object for the guiding-centre problem."
function ldaeproblem(q₀ = q₀; timespan = DEFAULT_TIMESPAN,
        timestep = DEFAULT_TIMESTEP, parameters = default_parameters())
    LDAEProblem(guiding_center_ϑ, guiding_center_f, guiding_center_u, guiding_center_g,
        guiding_center_ϕ, guiding_center_ū, guiding_center_ḡ, guiding_center_ψ,
        guiding_center_ω, lagrangian,
        timespan, timestep, q₀, ϑ(0.0, q₀, parameters), zero(q₀);
        v̄ = guiding_center_v, f̄ = guiding_center_f,
        invariants = INVARIANTS, parameters = parameters)
end

compute_energy_error(t, q, params) = compute_invariant_error(t, q, params, hamiltonian)

function compute_toroidal_momentum_error(t, q, params)
    compute_invariant_error(t, q, params, toroidal_momentum)
end

function compute_momentum_error(t, q::DataSeries{T}, p::DataSeries{T}, params::NamedTuple) where {T}
    err = DataSeries(zero(p[begin]), ntime(p))
    for i in axes(p, 1)
        err[i] = p[i] .- ϑ(t[i], q[i], params)
    end
    return err
end

# The loop and the surface of the Poincaré invariants: an ellipse about `loop_centre` in the
# plane of the coordinates `loop_axes`, with the semi-axes `loop_radii`, sampled over the unit
# interval, and the concentric rectangle of half its extent, sampled over the unit square. Both are
# defined by the including module. The rectangle lies inside the ellipse but is not the region it
# bounds; the tests build that disc from the same constants.
function f_loop(s)
    q = collect(promote_type(eltype(loop_centre), typeof(s)), loop_centre)
    q[loop_axes[1]] += loop_radii[1] * cos(2π * s)
    q[loop_axes[2]] += loop_radii[2] * sin(2π * s)
    q
end

function f_surface(s, t)
    q = collect(promote_type(eltype(loop_centre), typeof(s), typeof(t)), loop_centre)
    q[loop_axes[1]] += loop_radii[1] * (s - 0.5)
    q[loop_axes[2]] += loop_radii[2] * (t - 0.5)
    q
end

export plot_solution, plot_phase_portrait, plot_traces

# Plot functions are implemented in the `GuidingCenter4dPlots` extension (loaded with Makie).
function plot_solution end
function plot_phase_portrait end
function plot_traces end

@doc raw"""
    poincare_invariant_1st(N; DT = Float64, plan = PoincareInvariants.DEFAULT_FIRST_PLAN)

Set up the first Poincaré invariant ``I_1 = \oint_\gamma \vartheta`` over a loop ``\gamma`` in the
four-dimensional state space, sampled at `N` points. The Lagrangian is degenerate, so the momentum
is determined by ``p = \vartheta(q)`` and the loop lives in the state space alone. Sample the loop
with `f_loop`, which spans a plane on which ``\omega`` does not vanish.

This is implemented in the `GuidingCenter4dPoincareInvariants` extension and becomes available once
PoincareInvariants is loaded.
"""
function poincare_invariant_1st end

@doc raw"""
    poincare_invariant_2nd(N; DT = Float64, plan = PoincareInvariants.DEFAULT_SECOND_PLAN)

Set up the second Poincaré invariant ``I_2 = \int_\sigma \omega`` over a surface ``\sigma`` in the
four-dimensional state space, sampled at `N` points (rounded up to the next Padua number by the
default plan). Sample the surface with `f_surface`. Over the disc a loop bounds, ``I_2`` equals
``I_1`` of that loop by Stokes' theorem.

This is implemented in the `GuidingCenter4dPoincareInvariants` extension and becomes available once
PoincareInvariants is loaded.
"""
function poincare_invariant_2nd end
