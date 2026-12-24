# =============================================================================
# test_simulation.jl
#
# Prueba de una simulación completa, de la spec a los archivos de resultados, con un
# escenario pequeño (mini_spec.json): cámara y objetivo en la misma órbita circular, con el
# objetivo 1° por delante y la cámara mirando a +y ECI, casi hacia él. Comprueba que se
# escriben todos los archivos, los valores del primer instante (calculados a mano) y que la
# misma semilla da los mismos resultados.
#
# Uso (desde la raíz del repositorio):
#   julia --project=. test/test_simulation.jl
#
# Distancias en km.
#
# Funciones:
#   run_quietly(f, args...) : ejecuta f sin imprimir los mensajes de la simulación
#   read_results(dir, path) : lee un CSV de resultados
#   list_results(dir)       : archivos de una carpeta de resultados, con su ruta relativa
# =============================================================================

using Test
using CSV
using DataFrames
using JSON3

using SIRIUS
using SIRIUS.JSONUtils: read_json
using SIRIUS.ResultFiles
using SIRIUS.Simulation: run_spec, run_simulation

const MINI_SPEC = joinpath(@__DIR__, "mini_spec.json")
const CAM_DIR = joinpath("observers", "cam1")

run_quietly(f, args...) = redirect_stdout(() -> f(args...), devnull)

# Se lee en memoria: con el archivo abierto, Windows no deja borrar la carpeta temporal
read_results(dir, path) = CSV.read(read(joinpath(dir, path)), DataFrame; delim = ';')

list_results(dir) = sort!([relpath(joinpath(root, file), dir) for (root, _, files) in walkdir(dir) for file in files])

@testset "Simulation" begin
    mktempdir() do dir
        out = joinpath(dir, "first")
        run_quietly(run_spec, MINI_SPEC, out)

        @testset "Archivos de resultados" begin
            images = ["frame_0001_t0.0s.png", "frame_0002_t2.0s.png", "frame_0003_t4.0s.png", "frame_0004_t6.0s.png"]
            tables = [OBSERVER_STATES_FILE, LOS_MEASUREMENTS_FILE, RELATIVE_VECTORS_FILE,
                      TARGET_PIXELS_FILE, STAR_PIXELS_FILE, FRAME_STATUS_FILE]
            expected = [RUN_CONFIG_FILE; TARGET_STATES_FILE; joinpath.(CAM_DIR, tables);
                        joinpath.(CAM_DIR, IMAGES_DIR, images)]
            @test list_results(out) == sort(expected)
        end

        @testset "Valores del primer instante" begin
            # Cuerda de 1° en una circunferencia de 7000 km, inclinada 0,5° respecto a +y
            vectors = read_results(out, joinpath(CAM_DIR, RELATIVE_VECTORS_FILE))
            @test vectors.t_s == [0.0, 2.0, 4.0, 6.0]
            @test vectors.range_km_true[1] ≈ 2 * 7000 * sind(0.5)
            los = read_results(out, joinpath(CAM_DIR, LOS_MEASUREMENTS_FILE))
            @test los.los_eci_x_true[1] ≈ -sind(0.5)
            @test los.los_eci_y_true[1] ≈ cosd(0.5)

            # Eje x de la cámara en +x ECI: el objetivo sale a la izquierda del centro (64,5 px),
            # a 1000 tan(0,5°) = 8,73 px, y a la altura del centro
            pixels = read_results(out, joinpath(CAM_DIR, TARGET_PIXELS_FILE))
            @test pixels.x_pix[1] == 56
            @test pixels.y_pix[1] in (64, 65)
            @test pixels.vmag[1] ≈ los.vmag[1] atol = 1e-3          # el CSV de píxeles redondea

            status = read_results(out, joinpath(CAM_DIR, FRAME_STATUS_FILE))
            @test !any(status.is_sun_blinded) && !any(status.is_earth_in_view)
        end

        @testset "Semilla" begin
            # El JSON guardado con los resultados basta para repetirlos, byte a byte
            repeated = joinpath(dir, "repeated")
            run_quietly(run_simulation, joinpath(out, RUN_CONFIG_FILE), repeated)
            files = filter(!=(RUN_CONFIG_FILE), list_results(out))
            @test list_results(repeated) == files
            @test all(file -> read(joinpath(out, file)) == read(joinpath(repeated, file)), files)

            # Otra semilla cambia las medidas, pero no la trayectoria verdadera
            other_spec = joinpath(dir, "other_seed.json")
            write(other_spec, JSON3.write(merge(read_json(MINI_SPEC), Dict{String,Any}("seed" => 2))))
            other = joinpath(dir, "other")
            run_quietly(run_spec, other_spec, other)
            los_path = joinpath(CAM_DIR, LOS_MEASUREMENTS_FILE)
            los, los_other = read_results(out, los_path), read_results(other, los_path)
            @test los.los_eci_x_true == los_other.los_eci_x_true
            @test los.los_eci_x_meas != los_other.los_eci_x_meas
        end

        # Un JSON completo no es una spec: error claro en vez de volver a generarlo
        @test_throws "not a spec" run_spec(joinpath(out, RUN_CONFIG_FILE), joinpath(dir, "bad"))
    end
end
