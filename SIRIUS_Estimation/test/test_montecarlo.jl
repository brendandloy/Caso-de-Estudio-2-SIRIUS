# =============================================================================
# test_montecarlo.jl
#
# Pruebas del Monte Carlo sin simular: utilidades de JSON y rutas, validación
# de los casos de observadores, fila de mc_summary.csv leída de un summary.csv
# escrito a mano, estadísticas por número de observadores calculadas a mano y
# escritura de las tres gráficas.
# =============================================================================

using Test
using CSV
using DataFrames
using Statistics
using SIRIUS_Estimation.MonteCarloStats
using SIRIUS_Estimation.MonteCarloFigures
using SIRIUS_Estimation.MonteCarloRun

const SUMMARY_CSV = """
metric;threshold;threshold_unit;convergence_time_s;convergence_time_min;post_convergence_mean;post_convergence_std;post_convergence_rms;error_unit;converged_within_5_min;mean_dop_km
position;5.0;km;0.0;0.0;200.0;50.0;210.0;m;true;4.5
velocity;10.0;m/s;40.0;0.6666666666666666;2.0;0.5;2.1;m/s;true;4.5
"""

# Fila de mc_summary.csv con los valores que importan para las estadísticas
function add_case!(df, run, n_obs, rms_pos, tconv_pos, converged)
    push!(df, (run = run, seed = run, case_tag = "obs-0$(n_obs)", n_observers = n_obs,
               observers = join(["cam$i" for i in 1:n_obs], ","), sim_status = "ok", ukf_status = "ok",
               position_converged = converged, position_convergence_time_s = tconv_pos,
               position_post_mean_m = missing, position_post_std_m = missing, position_post_rms_m = rms_pos,
               velocity_converged = missing, velocity_convergence_time_s = missing,
               velocity_post_mean_m_s = missing, velocity_post_std_m_s = missing,
               velocity_post_rms_m_s = missing, mean_dop_km = missing))
end

@testset "Monte Carlo" begin
    @testset "Utilidades" begin
        base = Dict{String,Any}("a" => 1, "nested" => Dict{String,Any}("x" => 1, "y" => 2))
        deep_merge!(base, Dict{String,Any}("b" => 3, "nested" => Dict{String,Any}("y" => 5)))
        @test base == Dict{String,Any}("a" => 1, "b" => 3, "nested" => Dict{String,Any}("x" => 1, "y" => 5))

        @test resolve_path("specs/a.json", joinpath("C", "config")) == normpath(joinpath("C", "config", "specs", "a.json"))
        @test resolve_path(abspath("x.json"), "otra") == abspath("x.json")

        sim_cfg = Dict{String,Any}("observers" => Dict{String,Any}("cam1" => 1, "cam2" => 2))
        @test validate_observer_cases(sim_cfg, [Dict("observers" => ["cam1", "cam2"])]) === nothing
        @test_throws ErrorException validate_observer_cases(sim_cfg, [Dict("observers" => ["cam1", "cam9"])])

        mktempdir() do dir
            path = joinpath(dir, "sub", "a.json")
            save_json(path, Dict("n" => 2, "v" => [1, 2]))
            @test load_json_dict(path) == Dict{String,Any}("n" => 2, "v" => [1, 2])

            mc_dir = reset_mc_directory(dir, "spec")
            touch(joinpath(mc_dir, "resto.csv"))
            @test isempty(readdir(reset_mc_directory(dir, "spec")))   # vacía la carpeta anterior
        end
    end

    @testset "Fila de mc_summary.csv" begin
        mktempdir() do dir
            path = joinpath(dir, "summary.csv")
            write(path, SUMMARY_CSV)
            df = empty_summary_dataframe()
            append_summary_row!(df; run_id = 1, seed = 7, case_tag = "obs-02", observers = ["cam1", "cam2"],
                                sim_status = "ok", ukf_status = "ok", summary_csv = path)
            append_summary_row!(df; run_id = 1, seed = 7, case_tag = "obs-03", observers = ["cam1", "cam2", "cam3"],
                                sim_status = "failed", ukf_status = "not_run", summary_csv = path)
            @test nrow(df) == 2
            @test df.observers[1] == "cam1,cam2" && df.n_observers[2] == 3
            @test df.position_post_rms_m[1] == 210.0 && df.velocity_convergence_time_s[1] == 40.0
            @test df.mean_dop_km[1] == 4.5 && df.position_converged[1] === true
            @test ismissing(df.position_post_rms_m[2])                 # sin filtro, todo missing
        end
    end

    @testset "Estadísticas por número de observadores" begin
        @test finite_values([1.0, missing, NaN, 2.0]) == [1.0, 2.0]
        @test ismissing(safe_mean(Float64[])) && safe_std([3.0]) == 0.0
        @test convergence_rate([true, false, missing, true]) ≈ 200 / 3
        @test ismissing(convergence_rate([missing]))

        df = empty_summary_dataframe()
        add_case!(df, 1, 3, 100.0, 10.0, true)
        add_case!(df, 1, 2, 300.0, 40.0, true)
        add_case!(df, 2, 2, 500.0, missing, false)
        add_case!(df, 2, 3, 200.0, 20.0, true)
        stats = build_mc_statistics(df)

        @test stats.n_observers == [2, 3]                             # ordenadas
        @test stats.n_cases == [2, 2] && stats.n_ukf_ok == [2, 2]
        @test stats.position_rms_mean_m == [400.0, 150.0]
        @test stats.position_rms_std_m ≈ [std([300.0, 500.0]), std([100.0, 200.0])]
        @test stats.position_tconv_mean_s == [40.0, 15.0]              # el missing no cuenta
        @test stats.position_tconv_std_s[1] == 0.0                     # un solo valor
        @test stats.position_convergence_rate_pct == [50.0, 100.0]
        @test all(ismissing, stats.velocity_rms_mean_m_s)

        mktempdir() do dir
            save_mc_figures(dir, stats)
            @test all(f -> isfile(joinpath(dir, f)),
                      ["mc_observer_effectiveness.png", "mc_observer_dispersion.png", "mc_convergence_rate.png"])
        end
    end
end
