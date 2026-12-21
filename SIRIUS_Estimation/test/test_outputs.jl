# =============================================================================
# test_outputs.jl
#
# Pruebas de los CSV del filtro con una evaluación escrita a mano: columnas y
# valores de los CSV detallados, estadísticas tras la convergencia y filas de
# summary.csv, también sin convergencia (missing).
# =============================================================================

using Test
using CSV
using DataFrames
using LinearAlgebra
using Statistics
using SIRIUS_Estimation.Outputs

const NO_CONVERGENCE = (index = nothing, time_s = NaN, time_min = NaN, value = NaN)

toy_evaluation(; position_convergence = (index = 2, time_s = 10.0, time_min = 10 / 60, value = 3.0)) = (
    t = [100.0, 110.0, 120.0, 130.0],
    err_r = [3.0 4.0 0.0; 0.0 3.0 0.0; 0.0 0.0 2.0; 1.0 0.0 0.0],
    err_v = [0.003 0.0 0.004; 0.0 0.001 0.0; 0.0 0.0 0.002; 0.0 0.0 0.0],
    valid_idx = [1, 2, 3, 4],
    position_module_km = [5.0, 3.0, 2.0, 1.0],
    velocity_module_m_s = [5.0, 1.0, 2.0, 0.0],
    last_measurement_idx = 3,
    position_convergence = position_convergence,
    velocity_convergence = NO_CONVERGENCE,
)

const THRESHOLDS = (position_km = 4.0, velocity_m_s = 10.0)
read_csv(path) = CSV.read(path, DataFrame; delim = ';')

@testset "Outputs" begin
    @testset "Estadísticas tras la convergencia" begin
        s = post_convergence_stats([5.0, 3.0, 2.0, 4.0, 9.0], (index = 2, time_s = 10.0, time_min = 1 / 6), 4;
                                   scale = 1000.0)
        @test s.time_s == 10.0
        @test s.mean ≈ 3000.0                          # de 2 y 4 (índices 3 y 4), en m
        @test s.std ≈ 1000.0 * std([2.0, 4.0])
        @test s.rms ≈ 1000.0 * sqrt(10.0)
        @test all(ismissing, values(post_convergence_stats([1.0], NO_CONVERGENCE, 1)))
    end

    mktempdir() do dir
        evaluation = toy_evaluation()
        P_est = [Matrix(Diagonal(fill(k^2, 6))) for k in 1.0:4.0]

        save_detailed_csvs(dir, evaluation, P_est, THRESHOLDS)
        comp = read_csv(joinpath(dir, "state_component_errors.csv"))
        @test comp.time_s == [0.0, 10.0, 20.0, 30.0]
        @test comp.position_error_y_km == [4.0, 3.0, 0.0, 0.0]
        @test comp.position_sigma_x_km == [1.0, 2.0, 3.0, 4.0]
        @test names(comp)[end] == "velocity_sigma_z_km_s"
        pos = read_csv(joinpath(dir, "position_module.csv"))
        @test pos.position_module_m == [5000.0, 3000.0, 2000.0, 1000.0]
        @test all(pos.threshold_km .== 4.0)
        vel = read_csv(joinpath(dir, "velocity_module.csv"))
        @test vel.velocity_module_km_s ≈ [0.005, 0.001, 0.002, 0.0]

        save_summary_csv(dir, evaluation, [NaN, 2.0, 4.0, NaN], THRESHOLDS)
        summary = read_csv(joinpath(dir, "summary.csv"))
        @test summary.metric == ["position", "velocity"]
        @test summary.post_convergence_mean[1] ≈ 2000.0    # solo el índice 3 (hasta la última medida)
        @test summary.converged_within_5_min == [true, false]
        @test ismissing(summary.convergence_time_s[2])
        @test summary.mean_dop_km == [3.0, 3.0]            # los NaN no cuentan
    end
end
