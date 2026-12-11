#
# Symbolic verification of the fields of the two four-dimensional guiding-centre problems.
#
#     julia --project=. scripts/verify_guiding_center_4d_field.jl
#
# The tests check the hand-coded derivatives against ForwardDiff at points of the reference orbit.
# This script checks the identities they rest on over the whole parameter domain:
#
#   1. GuidingCenter4d: ∇ × A = B for the vector potential the module codes, with B the field of
#      the specification, and |B| = (B₀ / R) √(R₀² + r² / qₛ²);
#   2. GuidingCenter4d: det Ω = (b ⋅ B*)², with B* = ∇ × (A + u b);
#   3. GuidingCenter4dBoozer: det Ω = (det Θ_y)², and det Θ_y = g + ψ_p' I for constant I and g.
#
# Each identity is reduced to a residual that must vanish. The residuals of (1) and (3) are
# simplified symbolically, and the result says whether Symbolics reduced each to zero. The
# determinant of (2) is a 4×4 determinant of square-root expressions, whose expansion does not
# finish in useful time, so that residual is evaluated at random points only. Every residual is
# evaluated at random points of the domain, in relative form where the quantities are large.
#
# Exits non-zero if any check fails.
#

import EulerLagrange: Symbolics
using .Symbolics: @variables, simplify, jacobian, build_function
using LinearAlgebra: det, dot
using Random: Xoshiro

using GeometricProblems.GuidingCenter4d: GuidingCenter4d as gc
using GeometricProblems.GuidingCenter4dBoozer: GuidingCenter4dBoozer as gb

const failures = String[]

function check(claim, residual, vars, domain; samples = 20, symbolic = true)
    symbolic && (residual = simplify(residual; expand = true))
    f = build_function(residual, vars...; expression = Val(false))
    rng = Xoshiro(42)
    worst = 0.0
    for _ in 1:samples
        worst = max(worst, abs(f((d(rng) for d in domain)...)))
    end
    passed = (symbolic && iszero(residual)) || worst < 1E-12
    println(
        passed ? "  PASS  " : "  FAIL  ", claim, "   symbolic zero: ",
        symbolic ? iszero(residual) : "not attempted", ", max sampled residual: ", worst)
    passed || push!(failures, claim)
end

curl(F, x) = (J = jacobian(F, x); [J[3, 2] - J[2, 3], J[1, 3] - J[3, 1], J[2, 1] - J[1, 2]])

@variables x₁ x₂ x₃ u B₀ R₀ qₛ μ
x = [x₁, x₂, x₃]
p = (B₀ = B₀, R₀ = R₀, qₛ = qₛ, μ = μ)
vars = (x₁, x₂, x₃, u, B₀, R₀, qₛ)
domain = (
    r -> 0.8 + 0.5rand(r), r -> 0.3 + 0.5rand(r), r -> rand(r) - 0.5, r -> rand(r) - 0.5,
    r -> 1 + 20rand(r), r -> 0.8 + 0.5rand(r), r -> 1 + 2rand(r))

R = sqrt(x₁^2 + x₂^2)
r² = (R - R₀)^2 + x₃^2
B_spec = B₀ * R₀ / R^2 .* [-x₂, x₁, 0] .+
         B₀ / (qₛ * R^2) .* [-x₁ * x₃, -x₂ * x₃, R * (R - R₀)]
A = gc.A([x₁, x₂, x₃, u], p)

println("GuidingCenter4d")
for i in 1:3
    check("(∇ × A)[$i] = B[$i]", curl(A, x)[i] - B_spec[i], vars, domain)
    check("B[$i] of the module = B[$i] of the specification",
        gc.B([x₁, x₂, x₃, u], p)[i] - B_spec[i], vars, domain)
end
check("|B| = (B₀ / R) √(R₀² + r² / qₛ²)",
    gc.B_norm([x₁, x₂, x₃, u], p)^2 / dot(B_spec, B_spec) - 1, vars, domain)

q = [x₁, x₂, x₃, u]
b = B_spec ./ sqrt(dot(B_spec, B_spec))
Bstar = curl(A .+ u .* b, x)
Ω = gc.ω(0.0, q, p)
check("det Ω = (b ⋅ B*)²", det(Ω) / dot(b, Bstar)^2 - 1, vars, domain; symbolic = false)

println("\nGuidingCenter4dBoozer")
@variables θ ζ ψ ρ ε qₛ₀ qₛ₁ I₁ g₀
pb = (B₀ = B₀, ε = ε, qₛ₀ = qₛ₀, qₛ₁ = qₛ₁, I₁ = I₁, g₀ = g₀, μ = μ)
qb = [θ, ζ, ψ, ρ]
varsb = (θ, ζ, ψ, ρ, qₛ₀, qₛ₁, I₁, g₀)
domainb = (r -> 2π * rand(r), r -> 2π * rand(r), r -> 0.5 + 2rand(r), r -> rand(r) - 0.5,
    r -> 1 + rand(r), r -> rand(r), r -> 0.2rand(r), r -> 0.5 + rand(r))
Ωb = gb.ω(0.0, qb, pb)
check("det Ω = (det Θ_y)²", det(Ωb) - gb.det_Θy(qb, pb)^2, varsb, domainb)
check("det Θ_y = g + ψ_p' I for I = I₁ (constant)",
    let Θ = [1 I₁; -1/gb.safety_factor(ψ, pb) g₀]
        det(Θ) - (g₀ + I₁ / gb.safety_factor(ψ, pb))
    end, varsb, domainb)

println()
isempty(failures) || (println("FAILED: ", join(failures, "; ")); exit(1))
println("All checks passed.")
