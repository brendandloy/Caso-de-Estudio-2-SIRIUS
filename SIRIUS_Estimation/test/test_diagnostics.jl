# =============================================================================
# test_diagnostics.jl
#
# Pruebas de la evaluación del filtro con casos calculados a mano: errores en
# los instantes comunes, σ de la diagonal de P, módulos 3-4-5, DOP de dos LOS
# perpendiculares (√2,5·σ·d) y los casos de find_convergence_time.
# =============================================================================

using Test
using LinearAlgebra
using StaticArrays
using SIRIUS_Estimation.Inputs
using SIRIUS_Estimation.Diagnostics

const ZERO3 = SVector(0.0, 0.0, 0.0)

track(t, r, v) = StateTrack(t, SVector{3,Float64}.(r), SVector{3,Float64}.(v))

@testset "Diagnostics" begin
    @testset "Errores y σ" begin
        est = track([0.0, 10.0, 20.0], [(1, 2, 3), (3, 4, 0), (0, 0, 0)], [(0, 0, 0), (0.003, 0, 0.004), (0, 0, 0)])
        truth = track([10.0, 20.0, 30.0], [(0, 0, 0), (0, 0, 1), (5, 5, 5)], [(0, 0, 0), (0, 0, 0), (0, 0, 0)])
        t, err_r, err_v, idx = compute_state_component_errors(est, truth)
        @test t == [10.0, 20.0]                       # solo los instantes comunes
        @test idx == [2, 3]
        @test err_r[1, :] == [3.0, 4.0, 0.0]
        @test err_r[2, :] == [0.0, 0.0, -1.0]

        pos_km, vel_m_s = error_magnitudes(err_r, err_v)
        @test pos_km ≈ [5.0, 1.0]
        @test vel_m_s ≈ [5.0, 0.0]                    # 0,005 km/s = 5 m/s
        @test_throws ErrorException error_magnitudes(zeros(2, 2), zeros(2, 3))

        P_hist = [Matrix(Diagonal(fill(k^2, 6))) for k in 1.0:3.0]
        sigma_r, sigma_v = extract_component_sigmas(P_hist, [2, 3])
        @test sigma_r[:, 1] == [2.0, 3.0] && sigma_v[:, 3] == [2.0, 3.0]

        far = track([100.0], [(0, 0, 0)], [(0, 0, 0)])
        @test_throws ErrorException compute_state_component_errors(est, far)
    end

    @testset "DOP" begin
        # Observadores en (−d, 0, 0) y (0, −d, 0) mirando al RSO en el origen:
        # J = diag(1, 1, 2)/(σ d)² ⇒ DOP = σ d √(1 + 1 + 1/2)
        d, σ = 1000.0, 1e-5
        obs = Dict(:obs_a => StateTrack([0.0], [SVector(-d, 0.0, 0.0)], [ZERO3]),
                   :obs_b => StateTrack([0.0], [SVector(0.0, -d, 0.0)], [ZERO3]),
                   :obs_c => StateTrack([0.0], [SVector(-2d, 0.0, 0.0)], [ZERO3]))
        inputs = KalmanInputs(obs, Dict{Tuple{Symbol,Symbol},LosTrack}(), Dict{Float64,Vector{LosDatum}}())
        los(o) = LosDatum(0.0, o, :obj_target, SVector(1.0, 0.0, 0.0), 8.0)  # la dirección medida no interviene

        @test compute_dop(inputs, [los(:obs_a), los(:obs_b)], 0.0, ZERO3, σ) ≈ σ * d * sqrt(2.5) rtol = 1e-9
        @test isnan(compute_dop(inputs, [los(:obs_a)], 0.0, ZERO3, σ))                 # una sola LOS
        @test isnan(compute_dop(inputs, nothing, 0.0, ZERO3, σ))
        @test isnan(compute_dop(inputs, [los(:obs_a), los(:obs_c)], 0.0, ZERO3, σ))   # LOS paralelas

        rotated = rotate_dop_geometry([SVector(0.0, 0.0, 1.0)]; angle_deg = 90.0)
        @test rotated[1] ≈ SVector(0.0, -1.0, 0.0) atol = 1e-15
    end

    @testset "Tiempo de convergencia" begin
        t = collect(0.0:10.0:100.0)
        values = [9.0, 8.0, 6.0, 4.0, 6.0, 3.0, 2.0, 1.0, 1.0, 1.0, 1.0]
        c = find_convergence_time(t, values, 5.0)
        @test c.index == 6 && c.time_s == 50.0 && c.time_min ≈ 50 / 60 && c.value == 3.0

        c0 = find_convergence_time(t, fill(1.0, 11), 5.0)
        @test c0.index == 1 && c0.time_s == 0.0         # nunca supera el umbral

        @test find_convergence_time(t, fill(9.0, 11), 5.0).index === nothing      # nunca baja
        @test find_convergence_time(t, values, 5.0; max_time_s = 40.0).index === nothing  # baja a los 50 s
        @test find_convergence_time(t, values, 0.0).index === nothing             # umbral desactivado
        @test CONVERGENCE_WINDOW_S == 300.0
    end
end
