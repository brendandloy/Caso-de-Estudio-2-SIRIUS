# =============================================================================
# test_config.jl
#
# Pruebas del módulo Config: argumentos de main.jl y lectura del JSON completo de un
# escenario (el que se genera a partir de mini_spec.json).
#
# Uso (desde la raíz del repositorio):
#   julia --project=. test/test_config.jl
#
# Funciones:
#   load_modified(dir, changes) : lee el escenario pequeño con unas claves cambiadas
# =============================================================================

using Test
using Dates
using JSON3
using LinearAlgebra

using SIRIUS
using SIRIUS.Config
using SIRIUS.Constants: MU_EARTH
using SIRIUS.JSONUtils: read_json, deep_merge!
using SIRIUS.Scenario: generate_config

const MINI_SPEC = joinpath(@__DIR__, "mini_spec.json")

# Genera el JSON completo, le aplica `changes` y lo lee, sin imprimir el resumen
function load_modified(dir, changes = Dict{String,Any}())
    path = joinpath(dir, "run_config.json")
    cfg = deep_merge!(generate_config(read_json(MINI_SPEC)), changes)
    write(path, JSON3.write(cfg))      # si load_config dejara el archivo abierto, Windows daría error
    return redirect_stdout(() -> load_config(path), devnull)
end

@testset "Config" begin

    @testset "parse_arguments" begin
        @test parse_arguments(["a.json"]) == (spec_path = abspath("a.json"), output_path = nothing)
        @test parse_arguments(["a.json", "res"]).output_path == abspath("res")
        @test_throws "Usage" parse_arguments(String[])
        @test_throws "Usage" parse_arguments(["a", "b", "c"])
    end

    mktempdir() do dir
        @testset "Escenario completo" begin
            env = load_modified(dir)
            @test (env.duration_hours, env.time_step_s) == (0.002, 2)
            @test env.init_epoch == DateTime(2000, 1, 1, 11, 59, 28)
            @test env.navigation_error_type == "propagated"
            @test env.target_keys == [:target_ahead]
            @test env.observer_keys == [:observer_cam1]
            @test isempty(env.stations_llh)

            # Órbita circular ecuatorial de 7000 km: el objetivo, 1° por delante de la cámara
            speed = sqrt(MU_EARTH / 7000)
            target, observer = env.objects[:target_ahead], env.objects[:observer_cam1]
            @test observer.r ≈ [7000, 0, 0]
            @test observer.v ≈ [0, speed, 0]
            @test target.r ≈ 7000 * [cosd(1), sind(1), 0]
            @test target.v ≈ speed * [-sind(1), cosd(1), 0]

            # Eje óptico en +z del cuerpo y "arriba" en -y: los ejes de la cámara son los del cuerpo
            @test env.observer_mount[:observer_cam1] ≈ I(3)
            @test env.observer_position_sigma[:observer_cam1] == fill(0.015, 3)      # km, por defecto
            @test env.observer_velocity_sigma[:observer_cam1] == fill(0.00002, 3)    # km/s, por defecto

            @test env.camera_config.image_generation_flag === true
            @test env.camera_config.sun_exclusion_deg == 30.0
            @test env.camera_config.intrinsics.fx_px == 1000.0
        end

        @testset "Claves cambiadas" begin
            station = Dict{String,Any}("Madrid" => Dict{String,Any}("lat" => 40.4, "lon" => -3.7, "h" => 0.6))
            env = load_modified(dir, Dict{String,Any}("navigation_error_type" => "gnss", "stations_llh" => station))
            @test env.navigation_error_type == "gnss"
            @test collect(keys(env.stations_llh)) == [:Madrid]

            @test_throws ErrorException load_modified(dir, Dict{String,Any}("navigation_error_type" => "otro"))
            no_mode = Dict{String,Any}("targets" => Dict{String,Any}(
                "ahead" => Dict{String,Any}("attitude" => Dict{String,Any}("type" => "no_existe"))))
            @test_throws ErrorException load_modified(dir, no_mode)
        end
    end
end
