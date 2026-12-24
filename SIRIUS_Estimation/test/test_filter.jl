# =============================================================================
# test_filter.jl
#
# Prueba de integración del filtro con un escenario sintético sin ruido: un RSO
# que arranca en órbita circular, propagado con la dinámica del filtro, visto por
# tres observadores quietos con LOS exactas. El filtro debe arrancar en el
# primer instante con dos LOS, reducir el error inicial de la velocidad (que
# viene de la interpolación cuadrática) y, sin medidas, solo predecir. Se repite con
# cada juego de variables del estado.
# =============================================================================

using Test
using Dates
using LinearAlgebra
using StaticArrays
using SIRIUS_Estimation.Inputs
using SIRIUS_Estimation.Config
using SIRIUS_Estimation.OrbitStates
using SIRIUS_Estimation.Dynamics
using SIRIUS_Estimation.Filter

const EPOCHS = collect(0.0:10.0:140.0)
const OBSERVERS = Dict(:obs_a => SVector(0.0, 0.0, 0.0), :obs_b => SVector(0.0, 0.0, 5000.0),
                       :obs_c => SVector(-5000.0, 0.0, 0.0))
const INIT_EPOCH = DateTime(2000, 1, 1, 11, 59, 28)

toy_config(orbit_state_type) = KalmanConfig(
    "obs_", "state_measurements.csv", "los_measurements.csv", "rso_states.csv",
    true, "target", 10.0, ["a", "b", "c"], INIT_EPOCH, orbit_state_type,
    0.01, 2.0, 0.0,                                  # α, β, κ
    fill(1.0, 3), fill(0.01, 3),                     # σ iniciales
    "gnss", fill(1e-6, 3), zeros(3),                 # error de navegación: σ constante (observadores quietos)
    0.1,                                             # σ LOS (arcsec)
    false, zeros(3), 1e-12,                          # sin ruido de proceso; jitter
    5.0, 10.0, false, false, false)

# Órbita circular de 7000 km en el plano xy, propagada con la dinámica del filtro
function truth_states()
    model = build_propagation_model(INIT_EPOCH)
    states = [[7000.0, 0.0, 0.0, 0.0, sqrt(398600.4415 / 7000.0), 0.0]]
    for k in 2:length(EPOCHS)
        push!(states, propagate_state(Cartesian(), states[end], EPOCHS[k-1], EPOCHS[k] - EPOCHS[k-1], model))
    end
    return states
end

# t = 0: una sola LOS (el filtro no puede arrancar); de 10 a 120 s: tres; después, ninguna
function synthetic_inputs(states)
    n = length(EPOCHS)
    tracks = Dict(name => StateTrack(copy(EPOCHS), fill(r, n), fill(SVector(0.0, 0.0, 0.0), n))
                  for (name, r) in OBSERVERS)
    los(k, o) = LosDatum(EPOCHS[k], o, :obj_target, normalize(SVector{3}(states[k][1:3]) - OBSERVERS[o]), 8.0)
    by_time = Dict{Float64,Vector{LosDatum}}(0.0 => [los(1, :obs_a)])
    for k in 2:13
        by_time[EPOCHS[k]] = [los(k, o) for o in (:obs_a, :obs_b, :obs_c)]
    end
    return KalmanInputs(tracks, Dict{Tuple{Symbol,Symbol},LosTrack}(), by_time)
end

@testset "Filter" begin
    states = truth_states()
    inputs = synthetic_inputs(states)

    @test find_start_index(EPOCHS, inputs.measurements_by_time) == 2
    @test_throws ErrorException find_start_index(EPOCHS, Dict(0.0 => LosDatum[]))

    @testset "$name" for name in ("cartesian", "modified_equinoctial")
        history = run_filter(inputs, toy_config(name))
        @test history.epochs == EPOCHS[2:end]
        @test length(history.x_est.t) == length(history.P_est) == length(history.dop) == 14
        @test all(isfinite, history.dop[1:12]) && all(isnan, history.dop[13:14])

        truth(k) = states[k + 1]                          # history[k] ↔ EPOCHS[k + 1]
        pos_err(k) = norm(history.x_est.r[k] - SVector{3}(truth(k)[1:3]))
        vel_err(k) = norm(history.x_est.v[k] - SVector{3}(truth(k)[4:6]))

        @test pos_err(1) < 1e-3                           # km; triangulación exacta (sesgo de 2.º orden del UKF)
        @test vel_err(12) < vel_err(1)                    # las LOS corrigen la velocidad inicial
        @test pos_err(12) < 0.02                          # km, en la última medida

        # Sin medidas el filtro solo predice
        @test history.x_est.r[13] == history.x_pred.r[13]
        @test history.P_est[14] == history.P_pred[14]
    end

    @test_throws ErrorException run_filter(inputs, toy_config("keplerian"))
end
