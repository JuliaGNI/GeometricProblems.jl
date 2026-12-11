using Test
using ForwardDiff
using LinearAlgebra

import GeometricProblems.GuidingCenter4dBoozer as gb

include("helpers/guiding_center_4d_checks.jl")

const params = gb.default_parameters()
const sol = reference_orbit(gb)
const orbit = [sol.q[n] for n in 0:100:ntime(sol)]

@testset "$(rpad("Guiding centre 4d (Boozer): derivatives",80))" begin
    for q in (gb.q₀, orbit[2:5:end]...)
        check_derivatives(gb, q)
    end
    check_in_place(gb, gb.q₀)
    # ψ_p' = 1 / q_s, the defining relation of the poloidal flux
    for ψ in (0.5, 1.7, 2.3)
        @test ForwardDiff.derivative(y -> gb.poloidal_flux(y, params), ψ) ≈
              1 / gb.safety_factor(ψ, params) rtol = 8eps()
    end
    # The flux against a BigFloat evaluation of ln(1 + qₛ₁ψ/qₛ₀)/qₛ₁: the log1p branch, both
    # sides of its series threshold |x|³ = eps (qₛ₁ = 3∛eps at ψ = 0.5 and qₛ₀ = 1.5), a shear so
    # small that 1 + qₛ₁ψ/qₛ₀ rounds to 1, and a subnormal one, where qₛ₁ψ/qₛ₀ underflows; then
    # against the limit ψ/qₛ₀ at qₛ₁ = 0.
    q_series = 3cbrt(eps())
    for qₛ₁ in (0.5, q_series * (1 - 1e-3), q_series * (1 + 1e-3), 1e-9, 1e-17, nextfloat(0.0))
        p = merge(params, (qₛ₁ = qₛ₁,))
        for ψ in (0.5, 2.3)
            x = big(qₛ₁) * big(ψ) / big(p.qₛ₀)
            @test gb.poloidal_flux(ψ, p) ≈ log1p(x) / big(qₛ₁) rtol = 8eps()
            @test ForwardDiff.derivative(y -> gb.poloidal_flux(y, p), ψ) ≈
                  1 / gb.safety_factor(ψ, p) rtol = 8eps()
        end
    end
    # The threshold follows the working precision: with BigFloat parameters, the flux and its
    # derivative hold to the BigFloat epsilon on both sides of the BigFloat threshold, against a
    # reference at twice the precision.
    pᵇ = gb.default_parameters(BigFloat)
    q_series_big = 3cbrt(eps(BigFloat))
    for qₛ₁ in (big"1e-6", q_series_big * (1 - big"1e-3"), q_series_big * (1 + big"1e-3"), big"1e-100")
        p = merge(pᵇ, (qₛ₁ = qₛ₁,))
        ψ = big"0.5"
        ref = setprecision(2precision(BigFloat)) do
            log1p(big(qₛ₁) * big(ψ) / big(p.qₛ₀)) / big(qₛ₁)
        end
        @test gb.poloidal_flux(ψ, p) ≈ ref rtol = 8eps(BigFloat)
        @test ForwardDiff.derivative(y -> gb.poloidal_flux(y, p), ψ) ≈
              1 / gb.safety_factor(ψ, p) rtol = 8eps(BigFloat)
    end
    p₀ = merge(params, (qₛ₁ = 0.0,))
    for ψ in (0.5, 2.3)
        @test gb.poloidal_flux(ψ, p₀) ≈ ψ / p₀.qₛ₀ rtol = 8eps()
        @test ForwardDiff.derivative(y -> gb.poloidal_flux(y, p₀), ψ) ≈
              1 / gb.safety_factor(ψ, p₀) rtol = 8eps()
    end
end

# Polarised: ϑ₃ = ϑ₄ = 0 and ϑ₁, ϑ₂ depend on y = (ψ, ρ∥) only, so Ω has the block form
# [0 Θ_y; -Θ_yᵀ 0] with det Ω = (det Θ_y)². For constant I and g, det Θ_y = g + ψ_p' I.
@testset "$(rpad("Guiding centre 4d (Boozer): structure",80))" begin
    for q in orbit
        Θ = gb.ϑ(0.0, q, params)
        @test Θ[3] == 0 && Θ[4] == 0
        J = ForwardDiff.jacobian(y -> gb.ϑ(0.0, y, params), q)
        @test J[:, 1:2] == zeros(4, 2)
        @test J[3:4, :] == zeros(2, 4)
        Θy = J[1:2, 3:4]
        Ω = gb.ω(0.0, q, params)
        @test Ω[1:2, 1:2] == zeros(2, 2) && Ω[3:4, 3:4] == zeros(2, 2)
        @test Ω[1:2, 3:4] ≈ Θy
        @test det(Θy) ≈ gb.det_Θy(q, params) rtol = 8eps()
        @test det(Ω) ≈ det(Θy)^2 rtol = 1E-12
        @test det(Θy) > 1
        # the model stays in its domain: ψ > 0 and B > 0
        @test q[3] > 1.5
        @test gb.B_norm(q, params) > 0.75
    end

    # det Θ_y = (1 + ρ∥ I') g + I ψ_p' with I = I₁ ψ and constant g; g alone without a current
    q = gb.q₀
    @test gb.det_Θy(q, params) ≈
          (1 + q[4] * params.I₁) * params.g₀ +
          params.I₁ * q[3] / gb.safety_factor(q[3], params) rtol = 8eps()
    @test gb.det_Θy(q, merge(params, (I₁ = 0.0,))) ≈ params.g₀ rtol = 8eps()

    # An integer state and an integer current make Θ_y[1][1] = 1 + ρ∥ I₁ an integer while
    # -1/q_s is not: the Jacobian takes the promoted type of all four entries.
    pᵢ = merge(params, (I₁ = 1,))
    qᵢ = [0, 0, 2, 1]
    @test gb.dϑ(0.0, qᵢ, pᵢ) ≈ ForwardDiff.jacobian(y -> gb.ϑ(0.0, y, pᵢ), float(qᵢ)) rtol = 8eps()
    @test gb.ω(0.0, qᵢ, pᵢ) == gb.ω(0.0, float(qᵢ), pᵢ)
end

@testset "$(rpad("Guiding centre 4d (Boozer): invariants",80))" begin
    check_conservation(gb, sol)
    # p_ζ = ϑ₂ = -ψ_p(ψ) + ρ∥ g(ψ)
    for q in orbit
        @test gb.toroidal_momentum(0.0, q, params) ≈
              -log(1 + params.qₛ₁ * q[3] / params.qₛ₀) / params.qₛ₁ + q[4] * params.g₀ rtol = 1E-14
    end
end

@testset "$(rpad("Guiding centre 4d (Boozer): problems",80))" begin
    check_problems(gb)
end

@testset "$(rpad("Guiding centre 4d (Boozer): Poincaré invariants",80))" begin
    check_poincare_invariants(gb)
end
