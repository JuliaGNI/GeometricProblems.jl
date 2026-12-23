# Checks shared by `guiding_center_4d.jl` and `guiding_center_4d_boozer.jl`. Each takes the problem
# module `M`, so that both files assert the same properties of their own one-form.

using Test
using ForwardDiff
using LinearAlgebra
using GeometricIntegrators
using GeometricIntegrators.SPARK
using GeometricEquations: functions, parameters
using GeometricSolutions
using PoincareInvariants

include("allocations.jl")

# States along the reference orbit of the default initial condition, integrated with an
# eighth-order Gauss method at a step far below the default one.
function reference_orbit(M; T = 100.0, h = 0.01)
    integrate(M.odeproblem(; timespan = (0.0, T), timestep = h), Gauss(4))
end

# Every derivative the module codes by hand, against automatic differentiation of the values:
# ∂ϑᵢ/∂qⱼ, ∇H, the force f = ∂L/∂q of the IODE, Ω = J - Jᵀ, and the Euler-Lagrange equations
# Ω q̇ = -∇H of the ODE vector field.
function check_derivatives(M, q)
    t = 0.0
    p = M.default_parameters()
    J = ForwardDiff.jacobian(x -> M.ϑ(t, x, p), q)
    ∇H = ForwardDiff.gradient(x -> M.hamiltonian(t, x, p), q)
    v = M.velocity(t, q, p)
    Ω = M.ω(t, q, p)
    tol = 64 * eps() * max(1, maximum(abs, J))

    @test M.dϑ(t, q, p) ≈ J atol = tol
    @test M.dH(t, q, p) ≈ ∇H atol = tol
    @test Ω ≈ J - transpose(J) atol = tol
    @test transpose(Ω) == -Ω
    @test Ω * v ≈ -∇H atol = tol
    @test det(Ω) > 0

    # f = ∂L/∂q and ϑ = ∂L/∂v of the degenerate Lagrangian L = ϑ ⋅ v - H
    w = [0.3, -0.2, 0.7, 0.1]
    f = zeros(4)
    M.guiding_center_f(f, t, q, w, p)
    @test f ≈ ForwardDiff.gradient(x -> M.lagrangian(t, x, w, p), q) atol = tol
    @test ForwardDiff.gradient(y -> M.lagrangian(t, q, y, p), w) ≈ M.ϑ(t, q, p) atol = tol

    # g contracts the columns of ∇ϑ with its argument, ḡ the rows, and ψ is ϕ̇ = 0 along a
    # trajectory: ψ = ṗ - ∇ϑ q̇ vanishes for ṗ = d/dt ϑ(q(t)).
    λ = [0.5, 0.1, -0.4, 0.2]
    g = zeros(4)
    M.guiding_center_g(g, t, q, zero(q), zero(q), λ, p)
    @test g ≈ ForwardDiff.gradient(x -> sum(M.ϑ(t, x, p) .* λ), q) atol = tol
    M.guiding_center_ḡ(g, t, q, λ, p)
    @test g ≈ ForwardDiff.derivative(s -> M.ϑ(t, q .+ s .* λ, p), 0.0) atol = tol
    ψ = zeros(4)
    M.guiding_center_ψ(ψ, t, q, zero(q), v, J * v, p)
    @test ψ ≈ zeros(4) atol = tol
    ϕ = zeros(4)
    M.guiding_center_ϕ(ϕ, t, q, M.ϑ(t, q, p) .+ λ, p)
    @test ϕ ≈ λ atol = tol
end

function _alloc_on_call(
        counter::Base.RefValue{Int}, sink::Base.RefValue{Vector{Int}}, spike_at::Int)
    counter[] += 1
    if counter[] == spike_at
        sink[] = Vector{Int}(undef, 64)
    end
    return nothing
end

function _kw_alloc_probe(sink::Base.RefValue{Vector{Int}}; allocate::Bool)
    if allocate
        sink[] = Vector{Int}(undef, 64)
    end
    return nothing
end

# Unit checks for `min_allocated`: warm-up exclusion, spike rejection, explicit count, keyword
# forwarding, invalid count rejection, and a positive control.
function check_min_allocated()
    sink = Ref(Int[])

    c = Ref(0)
    @test min_allocated(1, _alloc_on_call, c, sink, 1) == 0
    @test c[] == 2

    c[] = 0
    @test min_allocated(_alloc_on_call, c, sink, 2) == 0
    @test c[] == 6

    c[] = 0
    @test min_allocated(_alloc_on_call, c, sink, 6) == 0
    @test c[] == 6

    c[] = 0
    @test min_allocated(3, _alloc_on_call, c, sink, 2) == 0
    @test c[] == 4

    @test min_allocated(_kw_alloc_probe, sink; allocate = false) == 0
    @test min_allocated(_kw_alloc_probe, sink; allocate = true) > 0
    @test min_allocated(2, _kw_alloc_probe, sink; allocate = false) == 0
    @test min_allocated(2, _kw_alloc_probe, sink; allocate = true) > 0

    c[] = 0
    @test_throws r"^ArgumentError: min_allocated requires n >= 1" min_allocated(
        0, _alloc_on_call, c, sink, 1)
    @test_throws r"^ArgumentError: min_allocated requires n >= 1" min_allocated(
        -1, _alloc_on_call, c, sink, 1)
    @test c[] == 0

    @test min_allocated(collect, (1, 2, 3, 4)) > 0
end

# The in-place functions of the problems allocate nothing, and the vector field and the symplectic
# matrix agree exactly with the array-valued `velocity` and `ω`.
function check_in_place(M, q)
    check_min_allocated()

    t = 0.0
    p = M.default_parameters()
    v = M.velocity(t, q, p)
    θ = M.ϑ(t, q, p)
    λ = [0.5, 0.1, -0.4, 0.2]
    out = zeros(4)
    Ω = zeros(4, 4)

    M.guiding_center_v(out, t, q, p)
    @test out == v
    M.guiding_center_ϑ(out, t, q, v, p)
    @test out == θ
    M.guiding_center_ω(Ω, t, q, p)
    @test Ω == M.ω(t, q, p)

    @test min_allocated(collect, q) > 0
    @test min_allocated(M.guiding_center_v, out, t, q, p) == 0
    @test min_allocated(M.guiding_center_ϑ, out, t, q, v, p) == 0
    @test min_allocated(M.guiding_center_f, out, t, q, v, p) == 0
    @test min_allocated(M.guiding_center_f̄, out, t, q, v, p) == 0
    @test min_allocated(M.guiding_center_g, out, t, q, v, p) == 0
    @test min_allocated(M.guiding_center_ḡ, out, t, q, λ, p) == 0
    @test min_allocated(M.guiding_center_ϕ, out, t, q, θ, p) == 0
    @test min_allocated(M.guiding_center_ψ, out, t, q, θ, v, θ, p) == 0
    @test min_allocated(M.guiding_center_ω, Ω, t, q, p) == 0

    # The same with a Dual state, as the automatic Jacobians of the nonlinear solvers evaluate
    # these functions.
    qᵈ = [ForwardDiff.Dual{Nothing}(x, 1.0, 0.0) for x in q]
    outᵈ = similar(qᵈ)
    Ωᵈ = similar(qᵈ, 4, 4)
    @test min_allocated(M.guiding_center_v, outᵈ, t, qᵈ, p) == 0
    @test min_allocated(M.guiding_center_ϑ, outᵈ, t, qᵈ, qᵈ, p) == 0
    @test min_allocated(M.guiding_center_f, outᵈ, t, qᵈ, qᵈ, p) == 0
    @test min_allocated(M.guiding_center_ω, Ωᵈ, t, qᵈ, p) == 0

    # With mixed-precision parameters, the entries of each tuple share one type, as those of an
    # array do, so that no product rounds to the narrower type before it meets the wider one.
    pᵐ = merge(p, (μ = big(p.μ),))
    homogeneous(x) = all(e -> typeof(e) == typeof(first(x)), x)
    @test homogeneous(M._ϑ(t, q, pᵐ))
    @test homogeneous(M._dH(t, q, pᵐ))
    @test homogeneous(M._velocity(t, q, pᵐ))
    @test homogeneous(Tuple(Iterators.flatten(M._dϑ(t, q, pᵐ))))
end

# Energy and toroidal momentum along the reference orbit. Both are exact invariants of the flow, so
# what is left is the error of an eighth-order method at h = 0.01, far below the bound.
function check_conservation(M, sol)
    p = parameters(M.odeproblem())
    _, ΔH = M.compute_energy_error(sol.t, sol.q, p)
    _, ΔP = M.compute_toroidal_momentum_error(sol.t, sol.q, p)
    @test maximum(abs, ΔH) < 1E-11
    @test maximum(abs, ΔP) < 1E-11
    # the orbit moves, so the invariants are not satisfied trivially
    @test sol.q[end] != sol.q[0]
end

# Each problem constructor integrates, and every form reproduces the ODE solution. The projective
# VSPARK method takes the full force (`idaeproblem`), the SPARK method the split one
# (`idaeproblem_spark`).
function check_problems(M)
    tspan = (0.0, 1.0)
    tstep = 0.05
    ref = integrate(M.odeproblem(; timespan = tspan, timestep = tstep), Gauss(8))
    p = M.default_parameters()

    sol = integrate(M.lodeproblem(; timespan = tspan, timestep = tstep), MidpointProjection(VPRKGauss(2)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(M.idaeproblem(; timespan = tspan, timestep = tstep), TableauVSPARKGLRKpMidpoint(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(M.idaeproblem_spark(; timespan = tspan, timestep = tstep), SPARKGLRK(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(M.ldaeproblem(; timespan = tspan, timestep = tstep), SLRKLobattoIIIE(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-4

    # VPRKGauss(2) converges at second order on both problems, in the solution and in the
    # constraint p = ϑ(q), which its momentum satisfies only up to the truncation error. The
    # error constants differ by more than three orders of magnitude between the two problems
    # (the Cartesian field is twenty times stronger), so the check is the rate, not a threshold.
    function vprk_errors(h)
        ref = integrate(M.odeproblem(; timespan = tspan, timestep = h), Gauss(8))
        sol = integrate(M.iodeproblem(; timespan = tspan, timestep = h), VPRKGauss(2))
        err = M.compute_momentum_error(sol.t, sol.q, sol.p, p)
        relative_maximum_error(sol.q, ref.q), maximum(e -> maximum(abs, e), err)
    end
    (eq₁, ep₁), (eq₂, ep₂) = vprk_errors(tstep), vprk_errors(tstep / 2)
    @test log2(eq₁ / eq₂) > 1.9
    @test log2(ep₁ / ep₂) > 1.9
    @test eq₁ < 1E-5
end

# The loop and the surface span the plane of `loop_axes`; the disc that the loop bounds, in polar
# form over the unit square, is built from the same constants.
function f_disc(M)
    function (s, t)
        q = collect(M.loop_centre)
        q[M.loop_axes[1]] += s * M.loop_radii[1] * cos(2π * t)
        q[M.loop_axes[2]] += s * M.loop_radii[2] * sin(2π * t)
        q
    end
end

# The first invariant against an independent trapezoidal quadrature of ∮ ϑ ⋅ dγ, and against the
# second invariant over the disc the loop bounds (Stokes' theorem).
function check_poincare_invariants(M)
    p = M.default_parameters()

    @test getdim(M.poincare_invariant_1st(32)) == 4
    @test getdim(M.poincare_invariant_2nd(45)) == 4
    @test getform(M.poincare_invariant_1st(32)) === M.guiding_center_ϑ
    @test getform(M.poincare_invariant_2nd(45)) === M.guiding_center_ω

    @test M.f_loop(0.0) ≈ M.f_loop(1.0)
    @test M.f_surface(0.5, 0.5) ≈ collect(M.loop_centre)

    pinv1 = M.poincare_invariant_1st(64)
    I₁ = compute!(pinv1, getpoints(M.f_loop, pinv1), 0.0, p)

    N = 4096
    trapezoid = sum(sum(M.ϑ(0.0, M.f_loop(s), p) .* ForwardDiff.derivative(M.f_loop, s))
    for s in (0:(N - 1)) ./ N) / N

    @test !iszero(I₁)
    @test abs(I₁) > 1E-6
    @test I₁ ≈ trapezoid rtol = 1E-10

    pinv2 = M.poincare_invariant_2nd(231)
    I₂ = compute!(pinv2, getpoints(f_disc(M), pinv2), 0.0, p)
    @test I₁ ≈ I₂ rtol = 1E-4

    # The full advection path of the companion packages: four steps of a variational integrator
    # move the invariant at most by the integrator's error.
    prob = M.iodeproblem(; timespan = (0.0, 0.04), timestep = 0.01)
    sol = integrate(PIEnsembleProblem(prob, pinv1, M.f_loop), VPRKGauss(2);
        f_abstol = 1E-14, f_reltol = 1E-14)
    I = compute!(pinv1, sol, parameters(prob))
    @test length(I) == 5
    @test maximum(abs, (I .- I[begin]) ./ I[begin]) < 1E-6
end
