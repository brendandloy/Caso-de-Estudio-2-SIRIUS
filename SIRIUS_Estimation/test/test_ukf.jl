# =============================================================================
# test_ukf.jl
#
# Pruebas del módulo UKF: pesos, puntos sigma (reproducen x y P), corrección de P
# no definida positiva y, sobre todo, la equivalencia con el filtro de Kalman
# lineal: con dinámica y medida lineales la transformada unscented es exacta y
# el UKF debe dar lo mismo que el Kalman clásico, escrito aquí con sus fórmulas.
# Con Q ≠ 0 se documenta la diferencia que introduce reutilizar los puntos
# propagados en la actualización (ver la cabecera de UKF.jl).
# =============================================================================

using Test
using LinearAlgebra
using SIRIUS_Estimation.UKF

# Sistema lineal de velocidad constante en 3D: x = [r; v], x′ = F x, y = H x = r
const DT = 10.0
const F = [I(3) DT*I(3); zeros(3, 3) I(3)]
const H = [I(3) zeros(3, 3)]
const X0 = [7.0, -3.0, 1.0, 0.1, 0.2, -0.05]
const P0 = Matrix(Diagonal([1.0, 2.0, 0.5, 1e-2, 2e-2, 5e-3]))
const R = Matrix(Diagonal([0.04, 0.09, 0.01]))
const Y = [8.5, -1.2, 0.4]
const PARAMS = build_ukf_parameters(6; alpha = 0.01, beta = 2.0, kappa = 0.0)  # los de kalman_config.json

# Un paso del Kalman lineal (Bar-Shalom et al., 2001, cap. 5)
function linear_kalman_step(x, P, Q)
    x_pred = F * x
    P_pred = F * P * F' + Q
    S = H * P_pred * H' + R
    K = P_pred * H' / S
    return x_pred + K * (Y - H * x_pred), P_pred - K * S * K', x_pred, P_pred
end

# Un paso del UKF con las mismas F y H
function ukf_step(x, P, Q)
    x_pred, P_pred, sp = ukf_predict(x, P, x -> F * x, Q, PARAMS, 0.0)
    y_pred, Pyy, Pxy = build_measurement_update_matrices(x_pred, sp, PARAMS, x -> H * x, R)
    x_est, P_est, _, _ = ukf_update(x_pred, P_pred, Y, y_pred, Pyy, Pxy)
    return x_est, P_est, x_pred, P_pred, Pyy, Pxy
end

@testset "UKF" begin
    @testset "Pesos" begin
        n, α, β, κ = 6, 0.5, 2.0, 1.0
        p = build_ukf_parameters(n; alpha = α, beta = β, kappa = κ)
        @test p.lambda ≈ α^2 * (n + κ) - n
        @test length(p.wm) == length(p.wc) == 2n + 1
        @test sum(p.wm) ≈ 1.0
        @test sum(p.wc) ≈ 2.0 - α^2 + β          # 1 + (1 − α² + β) del punto central
        @test all(p.wm[2:end] .≈ 1 / (2 * (n + p.lambda)))
    end

    @testset "Puntos sigma reproducen x y P" begin
        sp = generate_sigma_points(X0, P0, PARAMS, 0.0)
        @test length(sp) == 13
        @test sp[1] == X0
        mean_sp = sum(PARAMS.wm[i] * sp[i] for i in eachindex(sp))
        cov_sp = sum(PARAMS.wc[i] * (sp[i] - X0) * (sp[i] - X0)' for i in eachindex(sp))
        @test mean_sp ≈ X0 rtol = 1e-9
        @test cov_sp ≈ P0 rtol = 1e-9
    end

    @testset "make_positive_definite" begin
        @test make_positive_definite([2.0 1.0; 0.0 2.0], 0.0) == [2.0 0.5; 0.5 2.0]  # solo simetriza
        P_fixed = make_positive_definite([1.0 0.0; 0.0 -1e-14], 1e-12)                 # autovalor < 0 por redondeo
        @test isposdef(P_fixed)
        @test P_fixed[1, 1] - 1.0 <= 1e-12 * 10^7
        @test_throws ErrorException make_positive_definite([1.0 0.0; 0.0 -1.0], 1e-12)
    end

    @testset "Equivalencia con el Kalman lineal (Q = 0)" begin
        Q = zeros(6, 6)
        x_kf, P_kf, xp_kf, Pp_kf = linear_kalman_step(X0, P0, Q)
        x_ukf, P_ukf, xp_ukf, Pp_ukf, _, _ = ukf_step(X0, P0, Q)
        @test xp_ukf ≈ xp_kf rtol = 1e-9
        @test Pp_ukf ≈ Pp_kf rtol = 1e-9
        @test x_ukf ≈ x_kf rtol = 1e-9
        @test P_ukf ≈ P_kf rtol = 1e-9
    end

    @testset "Q ≠ 0: P_xy y P_yy sin Q (puntos reutilizados)" begin
        Q = Matrix(Diagonal([0.3, 0.3, 0.3, 1e-3, 1e-3, 1e-3]))
        _, _, xp_kf, Pp_kf = linear_kalman_step(X0, P0, Q)
        x_ukf, _, xp_ukf, Pp_ukf, Pyy, Pxy = ukf_step(X0, P0, Q)
        @test xp_ukf ≈ xp_kf rtol = 1e-9                 # la predicción sí coincide
        @test Pp_ukf ≈ Pp_kf rtol = 1e-9
        @test Pxy ≈ (Pp_kf - Q) * H' rtol = 1e-9         # el Kalman lineal usaría Pp_kf * H'
        @test Pyy ≈ H * (Pp_kf - Q) * H' + R rtol = 1e-9
        x_kf, _, _, _ = linear_kalman_step(X0, P0, Q)
        @test !isapprox(x_ukf, x_kf; rtol = 1e-6)        # y por eso el estado final difiere
    end

    @testset "Instante sin medidas" begin
        x_pred, P_pred, sp = ukf_predict(X0, P0, x -> F * x, zeros(6, 6), PARAMS, 0.0)
        y_pred, Pyy, Pxy = build_measurement_update_matrices(x_pred, sp, PARAMS, x -> Float64[], zeros(0, 0))
        @test isempty(y_pred) && size(Pyy) == (0, 0) && size(Pxy) == (6, 0)
        x_est, P_est, innovation, _ = ukf_update(x_pred, P_pred, Float64[], y_pred, Pyy, Pxy)
        @test x_est == x_pred && P_est == P_pred && isempty(innovation)
    end
end
