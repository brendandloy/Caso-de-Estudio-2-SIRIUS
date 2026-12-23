# =============================================================================
# test_observer_errors.jl
#
# Pruebas de la incertidumbre de la posición de los observadores: constante con
# "gnss" y creciente con "propagated", frente a la solución de Clohessy-Wiltshire
# de una órbita circular a dos cuerpos. Tras un periodo T, con x radial, y en el sentido del
# movimiento y z perpendicular al plano (errores de velocidad en ejes inerciales):
#   error inicial δx  -> (δx, −6π δx, 0)
#   error inicial δvy -> (0, −3T δvy, 0)
#   δy, δz            -> se quedan igual; δvx, δvz -> 0
# =============================================================================

using Test
using LinearAlgebra
using StaticArrays
using SIRIUS.Constants: MU_EARTH
using SIRIUS_Estimation.Inputs
using SIRIUS_Estimation.Dynamics
using SIRIUS_Estimation.ObserverErrors

const TWO_BODY = PropagationModel(zeros(5, 5), zeros(5, 5), 0.0)   # sin armónicos
const A = 7000.0                                                   # km
const PERIOD = 2π * sqrt(A^3 / MU_EARTH)                           # s

# Observador en órbita circular en el plano xy; solo importa su primer estado
function circular_track(t)
    r, v = SVector(A, 0.0, 0.0), SVector(0.0, sqrt(MU_EARTH / A), 0.0)
    return StateTrack(t, fill(r, length(t)), fill(v, length(t)))
end

@testset "ObserverErrors" begin
    sigma_r, sigma_v = [0.01, 0.02, 0.03], [1e-5, 2e-5, 3e-5]     # km, km/s

    @testset "gnss: constante" begin
        P = observer_position_covariances(circular_track([0.0, 60.0, 120.0]), "gnss", sigma_r, sigma_v, TWO_BODY)
        @test length(P) == 3
        @test all(P_k -> P_k == Diagonal(sigma_r .^ 2), P)
    end

    @testset "propagated: crece como en Clohessy-Wiltshire" begin
        t = [0.0, PERIOD / 2, PERIOD]
        P = observer_position_covariances(circular_track(t), "propagated", sigma_r, sigma_v, TWO_BODY)
        @test P[1] ≈ Diagonal(sigma_r .^ 2) rtol = 1e-9
        @test P[3][1, 1] ≈ 0.01^2 rtol = 1e-2
        @test P[3][1, 2] ≈ -6π * 0.01^2 rtol = 1e-2
        @test P[3][2, 2] ≈ (6π * 0.01)^2 + 0.02^2 + (3 * PERIOD * 2e-5)^2 rtol = 1e-3
        @test P[3][3, 3] ≈ 0.03^2 rtol = 1e-3
        @test P[3] ≈ P[3]'

        # Lo mismo si la malla no empieza en 0
        P_late = observer_position_covariances(circular_track(t .+ 500.0), "propagated", sigma_r, sigma_v, TWO_BODY)
        @test P_late[3] ≈ P[3] rtol = 1e-9
    end
end
