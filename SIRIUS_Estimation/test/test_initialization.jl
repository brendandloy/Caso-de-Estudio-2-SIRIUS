# =============================================================================
# test_initialization.jl
#
# Pruebas del arranque del filtro: triangulación con LOS exactas, velocidad
# inicial con una trayectoria parabólica y pasos desiguales (la interpolación
# cuadrática es exacta) y covarianza inicial.
# =============================================================================

using Test
using LinearAlgebra
using StaticArrays
using SIRIUS_Estimation.Inputs
using SIRIUS_Estimation.Initialization

const ZERO3 = SVector(0.0, 0.0, 0.0)
const OBS = Dict(:obs_a => ZERO3, :obs_b => SVector(10.0, 0.0, 0.0), :obs_c => SVector(0.0, 0.0, 10.0))
const TIMES = [0.0, 1.0, 3.0, 10.0]

# Trayectoria parabólica del RSO: r(t) = a + b t + c t² (km, s)
const A = SVector(100.0, 50.0, 20.0)
const B = SVector(-2.0, 7.5, 0.3)
const C = SVector(0.01, -0.02, 0.005)
target_position(t) = A + B * t + C * t^2

exact_los(obs, t) = LosDatum(t, obs, :obj_target, normalize(target_position(t) - OBS[obs]), 8.0)

# Observadores quietos; en t = 1 solo ve obs_a (instante que el arranque debe saltar)
function toy_inputs(epochs_observers)
    tracks = Dict(name => StateTrack(copy(TIMES), fill(r, length(TIMES)), fill(ZERO3, length(TIMES)))
                  for (name, r) in OBS)
    by_time = Dict(t => [exact_los(o, t) for o in observer_list] for (t, observer_list) in epochs_observers)
    return KalmanInputs(tracks, Dict{Tuple{Symbol,Symbol},LosTrack}(), by_time)
end

@testset "Initialization" begin
    full = toy_inputs(Dict(0.0 => [:obs_a, :obs_b], 1.0 => [:obs_a],
                           3.0 => [:obs_a, :obs_c], 10.0 => [:obs_a, :obs_b, :obs_c]))

    @testset "Triangulación" begin
        @test triangulate_target_position(full, full.measurements_by_time[0.0], 0.0) ≈ A rtol = 1e-10
        @test triangulate_target_position(full, full.measurements_by_time[10.0], 10.0) ≈ target_position(10.0) rtol = 1e-10
        @test_throws ErrorException triangulate_target_position(full, full.measurements_by_time[1.0], 1.0)
    end

    @testset "Estado inicial (interpolación cuadrática exacta)" begin
        x0 = init_state_guess(full, 0.0)       # usa t = 3 y t = 10; salta t = 1 (una sola LOS)
        @test length(x0) == 6
        @test x0[1:3] ≈ A rtol = 1e-10
        @test x0[4:6] ≈ B rtol = 1e-8          # v(0) = b

        short = toy_inputs(Dict(0.0 => [:obs_a, :obs_b], 1.0 => [:obs_a], 3.0 => [:obs_a, :obs_c]))
        @test_throws ErrorException init_state_guess(short, 0.0)
    end

    @testset "Covarianza inicial" begin
        P0 = build_initial_covariance([1.0, 2.0, 3.0], [0.1, 0.2, 0.3])
        @test P0 ≈ Diagonal([1.0, 4.0, 9.0, 0.01, 0.04, 0.09])
        @test P0 isa Matrix{Float64}
    end
end
