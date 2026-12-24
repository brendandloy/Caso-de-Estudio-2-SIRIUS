# =============================================================================
# test_dynamics.jl
#
# Pruebas de la dinámica del filtro, repetidas con el estado en cartesianas y en
# elementos equinocciales modificados. Con C = S = 0 (dos cuerpos), casos
# analíticos: órbita circular (tras un cuarto de periodo, la posición ha girado
# 90°) y conservación de la energía y del momento angular en una órbita
# excéntrica. Con los armónicos, el mismo estado que el propagador de SIRIUS
# (también empezando a mitad de la simulación) y la misma órbita tras un periodo
# con los dos juegos de variables. Q frente a la fórmula escrita a mano.
# =============================================================================

using Test
using Dates
using LinearAlgebra
using StaticArrays
using SIRIUS.Constants: MU_EARTH
using SIRIUS.Types: State
using SIRIUS.Propagator: propagate
using SIRIUS_Estimation.OrbitStates
using SIRIUS_Estimation.Dynamics

const INIT_EPOCH = DateTime(2000, 1, 1, 11, 59, 28)
const MODEL = build_propagation_model(INIT_EPOCH)
const TWO_BODY = PropagationModel(zeros(5, 5), zeros(5, 5), MODEL.theta0)  # sin armónicos

energy(x) = 0.5 * dot(x[4:6], x[4:6]) - MU_EARTH / norm(x[1:3]) # km²/s²
angular_momentum(x) = cross(x[1:3], x[4:6])                      # km²/s

# Propaga [r; v] con el estado en las variables de state_type y devuelve [r; v]
function propagate_with(state_type, x, t, dt, model)
    s = propagate_state(state_type, from_cartesian(state_type, x), t, dt, model)
    return to_cartesian(state_type, s)
end

const STATE_TYPES = (Cartesian(), ModifiedEquinoctial())

@testset "Dynamics" begin
    @testset "Modelo de propagación" begin
        @test size(MODEL.C) == (5, 5)
        @test 0.0 <= MODEL.theta0 < 2π
    end

    @testset "Órbita circular, cuarto de periodo: $(typeof(st))" for st in STATE_TYPES
        a = 7000.0
        v_c = sqrt(MU_EARTH / a)
        T = 2π * sqrt(a^3 / MU_EARTH)
        x0 = [a, 0.0, 0.0, 0.0, v_c, 0.0]
        x1 = propagate_with(st, x0, 0.0, T / 4, TWO_BODY)
        @test x1[1:3] ≈ [0.0, a, 0.0] atol = 1e-6    # km
        @test x1[4:6] ≈ [-v_c, 0.0, 0.0] atol = 1e-8 # km/s
    end

    @testset "Conservación en una órbita excéntrica: $(typeof(st))" for st in STATE_TYPES
        x0 = [7000.0, 0.0, 0.0, 0.0, 8.5, 1.5]      # e ≈ 0,3, inclinada
        x1 = propagate_with(st, x0, 100.0, 3000.0, TWO_BODY)
        @test energy(x1) ≈ energy(x0) rtol = 1e-10
        @test angular_momentum(x1) ≈ angular_momentum(x0) rtol = 1e-10
    end

    @testset "Armónicos, igual que el propagador de SIRIUS: $(typeof(st))" for st in STATE_TYPES
        x0 = [7000.0, 0.0, 0.0, 0.0, 6.0, 4.5]      # LEO inclinada, algo excéntrica
        truth = propagate(Dict(:rso => State(SVector{3}(x0[1:3]), SVector{3}(x0[4:6]))),
                          INIT_EPOCH, 600.0, 300.0)[:rso]   # salidas en 0, 300 y 600 s
        x_300 = Vector(vcat(truth.r[2], truth.v[2]))
        x_600 = Vector(vcat(truth.r[3], truth.v[3]))
        @test propagate_with(st, x0, 0.0, 600.0, MODEL) ≈ x_600 atol = 1e-6       # km y km/s
        @test propagate_with(st, x_300, 300.0, 300.0, MODEL) ≈ x_600 atol = 1e-6  # Tierra girada 300 s
        @test norm(propagate_with(st, x0, 0.0, 600.0, TWO_BODY)[1:3] - x_600[1:3]) > 1e-2  # J2 desplaza > 10 m
    end

    @testset "Misma órbita con los dos juegos de variables" begin
        # target_cross de ejemplo_kalman.json (a = 17100 km, e = 0,6, i = 55°), un periodo desde el perigeo
        a, e, i = 17100.0, 0.6, deg2rad(55.0)
        v_p = sqrt(MU_EARTH / a * (1 + e) / (1 - e))
        x0 = [a * (1 - e), 0.0, 0.0, 0.0, v_p * cos(i), v_p * sin(i)]
        T = 2π * sqrt(a^3 / MU_EARTH)
        x_cart = propagate_with(Cartesian(), x0, 0.0, T, MODEL)
        x_mee = propagate_with(ModifiedEquinoctial(), x0, 0.0, T, MODEL)
        @test x_mee[1:3] ≈ x_cart[1:3] atol = 1e-4    # km (0,1 m)
        @test x_mee[4:6] ≈ x_cart[4:6] atol = 1e-7    # km/s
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
