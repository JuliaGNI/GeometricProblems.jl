using Test
using ForwardDiff
using LinearAlgebra

import GeometricProblems.GuidingCenter4d as gc

include("helpers/guiding_center_4d_checks.jl")

# The field of the specification, written out independently of the module's own tuple algebra.
function field_spec(x, p)
    R² = x[1]^2 + x[2]^2
    R = sqrt(R²)
    p.B₀ * p.R₀ / R² .* [-x[2], x[1], 0] .+
    p.B₀ / (p.qₛ * R²) .* [-x[1] * x[3], -x[2] * x[3], R * (R - p.R₀)]
end

function curl(F, x)
    (J = ForwardDiff.jacobian(F, x);
        [J[3, 2] - J[2, 3], J[1, 3] - J[3, 1], J[2, 1] - J[1, 2]])
end

const params = gc.default_parameters()
const sol = reference_orbit(gc)
const orbit = [sol.q[n] for n in 0:100:ntime(sol)]

@testset "$(rpad("Guiding centre 4d (Cartesian): field",80))" begin
    for q in (gc.q₀, orbit...)
        x = q[1:3]
        B = field_spec(x, params)
        @test gc.B(q, params) ≈ B rtol = 8eps()
        @test gc.B_norm(q, params) ≈ norm(B) rtol = 8eps()
        @test curl(y -> gc.A(y, params), x) ≈ B rtol = 1E-13
        # B* = ∇ × (A + u b)
        @test gc.B_star(0.0, q, params) ≈
              curl(y -> gc.A(y, params) .+ q[4] .* gc.b(y, params), x) rtol = 1E-12
    end
end

@testset "$(rpad("Guiding centre 4d (Cartesian): derivatives",80))" begin
    for q in (gc.q₀, orbit[2:5:end]...)
        check_derivatives(gc, q)
    end
    check_in_place(gc, gc.q₀)
end

# Not polarised: only ϑ₄ vanishes, and each of ϑ₁, ϑ₂, ϑ₃ has a nonzero Hessian, so no two
# components of ϑ are affine together. Every pair of coordinates is coupled by Ω: all bᵢ and B*ᵢ are
# nonzero, and det Ω = (B*∥)² > 0, along the whole orbit.
@testset "$(rpad("Guiding centre 4d (Cartesian): structure",80))" begin
    for q in orbit
        Θ = gc.ϑ(0.0, q, params)
        @test Θ[4] == 0
        for i in 1:3
            @test norm(ForwardDiff.hessian(y -> gc.ϑ(0.0, y, params)[i], q)) > 1E-3
        end
        @test det(gc.ω(0.0, q, params)) ≈ gc.B_star_parallel(0.0, q, params)^2 rtol = 1E-12
        @test gc.B_star_parallel(0.0, q, params) > 0.9 * gc.B_norm(q, params)
        @test hypot(q[1], q[2]) > 1
    end

    b = gc.b(gc.q₀, params)
    Bs = gc.B_star(0.0, gc.q₀, params)
    @test all(abs.(b) .> 0.05)
    @test all(abs.(Bs) .> 1)
    Ω = gc.ω(0.0, gc.q₀, params)
    @test all(abs(Ω[i, j]) > 0.05 for i in 1:4, j in 1:4 if i != j)

    # The polarised form ϑ = (ϑₓ(y), 0) would make ∂ϑ₁/∂q₁ and ∂ϑ₂/∂q₂ vanish; here they do not.
    J = gc.dϑ(0.0, gc.q₀, params)
    @test abs(J[1, 1]) > 1E-3 && abs(J[2, 2]) > 1E-3
end

@testset "$(rpad("Guiding centre 4d (Cartesian): invariants",80))" begin
    check_conservation(gc, sol)
    # P_ζ = R (A_φ + u b_φ) = B₀ r² / 2qₛ + u B₀ R₀ / B, the closed form of the axisymmetric field
    for q in orbit
        R = hypot(q[1], q[2])
        r² = (R - params.R₀)^2 + q[3]^2
        Pζ = params.B₀ * r² / (2params.qₛ) +
             q[4] * params.B₀ * params.R₀ / gc.B_norm(q, params)
        @test gc.toroidal_momentum(0.0, q, params) ≈ Pζ rtol = 1E-13
    end
    # a trapped orbit: u changes sign
    @test minimum(q -> q[4], orbit) < 0 < maximum(q -> q[4], orbit)
end

@testset "$(rpad("Guiding centre 4d (Cartesian): problems",80))" begin
    check_problems(gc)
end

@testset "$(rpad("Guiding centre 4d (Cartesian): Poincaré invariants",80))" begin
    check_poincare_invariants(gc)
end
