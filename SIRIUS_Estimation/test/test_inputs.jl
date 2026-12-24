# =============================================================================
# test_inputs.jl
#
# Pruebas del módulo Inputs con CSV pequeños escritos a mano en una carpeta
# temporal, con la misma estructura que output/<spec>/ de SIRIUS: conversión de
# valores, comprobación de columnas, lectura de estados y LOS (orden por tiempo,
# filtro por RSO y por Vmag, normalización), índice por instante (con las cámaras en
# el mismo orden sea cual sea el nombre del objeto) y errores.
# =============================================================================

using Test
using StaticArrays
using SIRIUS_Estimation.Inputs

# Escribe un CSV separado por ';' a partir de una cabecera y filas de texto
function write_csv(path, header, rows)
    open(path, "w") do io
        println(io, header)
        foreach(row -> println(io, row), rows)
    end
end

const STATE_HEADER = "t;r_x_meas;r_y_meas;r_z_meas;v_x_meas;v_y_meas;v_z_meas;" *
                     "r_x_true;r_y_true;r_z_true;v_x_true;v_y_true;v_z_true"

# Carpeta de resultados de juguete: un observador (cam1), un RSO (target) y otro objeto
function write_toy_output(dir)
    observer_dir = mkpath(joinpath(dir, "obs_cam1"))
    # Filas desordenadas a propósito: el lector debe ordenarlas por t
    write_csv(joinpath(observer_dir, "state_measurements.csv"), STATE_HEADER, [
        "10.0;7001;1;2;0.1;7.5;0.2;7000;0;0;0;7.5;0",
        "0.0;6999;0;1;0;7.4;0.1;7000;0;0;0;7.5;0",
    ])
    write_csv(joinpath(observer_dir, "los_measurements.csv"),
              "t;target_name;dir_x_meas;dir_y_meas;dir_z_meas;Vmag", [
        "10.0;obj_target;0;0;2;9.0",      # válida; dirección sin normalizar
        "0.0;obj_target;3;4;0;8.0",       # válida; llega antes en el tiempo
        "5.0;obj_target;1;0;0;11.0",      # Vmag > vmag_limit: se descarta
        "0.0;obj_otro;1;0;0;5.0",      # otro objeto: se descarta
    ])
    write_csv(joinpath(dir, "rso_states.csv"), "t;target_name;r_x;r_y;r_z;v_x;v_y;v_z", [
        "10.0;obj_target;7100;0;0;0;7.4;0",
        "0.0;obj_target;7000;0;0;0;7.5;0",
        "0.0;obj_otro;8000;0;0;0;7.0;0",
    ])
    return dir
end

toy_cfg(; kwargs...) = (obs_dir_prefix = "obs_", observers = ["cam1"],
                        state_file = "state_measurements.csv",
                        los_file = "los_measurements.csv",
                        rso_truth_file = "rso_states.csv",
                        load_truth = true, target = "target", vmag_limit = 10.0,
                        kwargs...)

@testset "Inputs" begin
    @testset "Utilidades de lectura" begin
        @test parse_float_value("1,5") == 1.5
        @test parse_float_value(" 2.25 ") == 2.25
        @test parse_float_value(2) === 2.0
        @test isnan(parse_float_value(missing))
        @test_throws ArgumentError parse_float_value("abc")

        @test normalize_los(SVector(0.0, 3.0, 4.0)) ≈ SVector(0.0, 0.6, 0.8)
        @test_throws ErrorException normalize_los(SVector(0.0, 0.0, 0.0))

        mktempdir() do dir
            path = joinpath(dir, "a.csv")
            write_csv(path, "t;x", ["0;1"])
            df = read_semicolon_csv(path)
            @test require_columns(df, [:t, :x], path) === nothing
            @test_throws ErrorException require_columns(df, [:t, :y], path)
            @test_throws ErrorException read_semicolon_csv(joinpath(dir, "no.csv"))
        end

        track = StateTrack(Float64[], SVector{3,Float64}[], SVector{3,Float64}[])
        push_state!(track, 1.0, [1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
        @test track.t == [1.0]
        @test track.r[1] == SVector(1.0, 2.0, 3.0)
        @test track.v[1] == SVector(4.0, 5.0, 6.0)
    end

    @testset "Lectores de cada CSV" begin
        mktempdir() do dir
            write_toy_output(dir)
            observer_dir = joinpath(dir, "obs_cam1")

            measured, truth = parse_observer_state_file(joinpath(observer_dir, "state_measurements.csv"))
            @test measured.t == [0.0, 10.0]                     # ordenado por t
            @test measured.r[1] == SVector(6999.0, 0.0, 1.0)    # columnas *_meas
            @test measured.v[2] == SVector(0.1, 7.5, 0.2)
            @test truth.r[2] == SVector(7000.0, 0.0, 0.0)       # columnas *_true

            los = parse_los_file(joinpath(observer_dir, "los_measurements.csv"), "target", 10.0)
            @test collect(keys(los)) == [:obj_target]
            track = los[:obj_target]
            @test track.t == [0.0, 10.0]                        # sin la de Vmag 11 ni obj_otro
            @test track.rho[1] ≈ SVector(0.6, 0.8, 0.0)         # (3, 4, 0) normalizado
            @test track.rho[2] ≈ SVector(0.0, 0.0, 1.0)
            @test track.Vmag == [8.0, 9.0]
            @test isempty(parse_los_file(joinpath(observer_dir, "los_measurements.csv"), "target", 7.0))

            rso = parse_target_truth_file(joinpath(dir, "rso_states.csv"), "target")
            @test rso[:obj_target].t == [0.0, 10.0]
            @test rso[:obj_target].r[2] == SVector(7100.0, 0.0, 0.0)
            @test_throws ErrorException parse_target_truth_file(joinpath(dir, "rso_states.csv"), "nadie")
            @test isempty(parse_target_truth_file(joinpath(dir, "no.csv"), "target"))
        end
    end

    @testset "Orden de las cámaras independiente del nombre del objeto" begin
        observers = [Symbol("obs_cam$i") for i in 1:5]
        track = LosTrack([0.0], [SVector(1.0, 0.0, 0.0)], [5.0])
        for target_name in (:obj_a, :obj_b, :obj_target_cross, :obj_filter_target)
            by_time = build_measurement_time_index(Dict((obs, target_name) => track for obs in observers))
            @test [datum.observer_name for datum in by_time[0.0]] == observers
        end
    end

    @testset "Carga completa e índice por instante" begin
        mktempdir() do dir
            write_toy_output(dir)

            inputs, truth = load_kalman_inputs(toy_cfg(), dir)
            @test collect(keys(inputs.observer_tracks)) == [:obs_cam1]
            @test collect(keys(inputs.los_tracks)) == [(:obs_cam1, :obj_target)]
            @test sort(collect(keys(inputs.measurements_by_time))) == [0.0, 10.0]
            datum = only(inputs.measurements_by_time[10.0])
            @test (datum.observer_name, datum.target_name, datum.Vmag) == (:obs_cam1, :obj_target, 9.0)
            @test datum.rho ≈ SVector(0.0, 0.0, 1.0)
            @test haskey(truth.observer_truth, :obs_cam1)
            @test haskey(truth.target_truth, :obj_target)

            @test get_observer_position_at_time(inputs, :obs_cam1, 10.0) == SVector(7001.0, 1.0, 2.0)
            @test_throws ErrorException get_observer_position_at_time(inputs, :obs_cam1, 5.0)

            # Sin verdad: el filtro solo ve lo medido
            _, no_truth = load_kalman_inputs(toy_cfg(load_truth = false), dir)
            @test isempty(no_truth.observer_truth) && isempty(no_truth.target_truth)

            @test_throws ErrorException find_observer_dirs(dir, "obs_", ["cam9"])
        end
    end
end
