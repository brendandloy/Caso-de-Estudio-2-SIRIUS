# =============================================================================
# test_dynamics.jl
#
# Pruebas de la dinámica del filtro con casos analíticos: órbita circular (tras
# un cuarto de periodo, la posición ha girado 90°), conservación de la energía
# y del momento angular en una órbita excéntrica, armónicos con C = S = 0 iguales
# a dos cuerpos, y Q frente a la fórmula escrita a mano.
# =============================================================================

using Test
using Dates
using LinearAlgebra
using SIRIUS.Constants: MU_EARTH
using SIRIUS_Estimation.Dynamics

const INIT_DATE = DateTime(2000, 1, 1, 11, 59, 28)
const TWO_BODY = build_propagation_model(INIT_DATE)

energy(x) = 0.5 * dot(x[4:6], x[4:6]) - MU_EARTH / norm(x[1:3]) # km²/s²
angular_momentum(x) = cross(x[1:3], x[4:6])                      # km²/s

@testset "Dynamics" begin
    @testset "Modelo de propagación" begin
        @test !TWO_BODY.has_harmonics
        @test build_propagation_model(INIT_DATE; has_harmonics = true).has_harmonics
        @test size(TWO_BODY.C) == (5, 5)
        @test 0.0 <= TWO_BODY.theta0 < 2π
    end

    @testset "Órbita circular: cuarto de periodo" begin
        a = 7000.0
        v_c = sqrt(MU_EARTH / a)
        T = 2π * sqrt(a^3 / MU_EARTH)
        x0 = [a, 0.0, 0.0, 0.0, v_c, 0.0]
        x1 = propagate_state(x0, 0.0, T / 4, TWO_BODY)
        @test x1[1:3] ≈ [0.0, a, 0.0] atol = 1e-6    # km
        @test x1[4:6] ≈ [-v_c, 0.0, 0.0] atol = 1e-8 # km/s
    end

    @testset "Conservación en una órbita excéntrica" begin
        x0 = [7000.0, 0.0, 0.0, 0.0, 8.5, 1.5]      # e ≈ 0,3, inclinada
        x1 = propagate_state(x0, 100.0, 3000.0, TWO_BODY)
        @test energy(x1) ≈ energy(x0) rtol = 1e-10
        @test angular_momentum(x1) ≈ angular_momentum(x0) rtol = 1e-10
    end

    @testset "Armónicos" begin
        x0 = [7000.0, 0.0, 0.0, 0.0, 7.5, 0.0]
        zero_field = PropagationModel(zeros(5, 5), zeros(5, 5), TWO_BODY.theta0, true)
        @test propagate_state(x0, 0.0, 600.0, zero_field) == propagate_state(x0, 0.0, 600.0, TWO_BODY)
        with_j2 = build_propagation_model(INIT_DATE; has_harmonics = true)
        @test norm(propagate_state(x0, 0.0, 600.0, with_j2) - propagate_state(x0, 0.0, 600.0, TWO_BODY)) > 1e-3
    end

    @testset "Ruido de proceso Q" begin
        Q = build_process_noise_covariance(2.0, [1.0, 2.0, 3.0])
        @test Q == Q'
        @test (Q[1, 1], Q[1, 4], Q[4, 4]) == (4.0, 4.0, 4.0)          # σ² Δt⁴/4, σ² Δt³/2, σ² Δt²
        @test (Q[2, 2], Q[2, 5], Q[5, 5]) == (16.0, 16.0, 16.0)
        @test (Q[3, 3], Q[3, 6], Q[6, 6]) == (36.0, 36.0, 36.0)
        @test Q[1, 2] == 0.0 && Q[1, 5] == 0.0                         # ejes independientes
        @test build_process_noise_covariance(2.0, zeros(3)) == zeros(6, 6)
    end
end
