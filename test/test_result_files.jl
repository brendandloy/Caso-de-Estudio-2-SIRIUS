# =============================================================================
# test_result_files.jl
#
# Pruebas de los nombres de los resultados: carpeta de cada observador, nombre a partir de la
# clave interna y nombre de las imágenes, que deben quedar en orden de tiempo.
#
# Uso (desde la raíz del repositorio):
#   julia --project=. test/test_result_files.jl
# =============================================================================

using Test
using SIRIUS
using SIRIUS.Types: to_target_key, to_observer_key, name_from_key
using SIRIUS.ResultFiles: observer_results_dir
using SIRIUS.CameraSim: frame_name

@testset "ResultFiles" begin
    @test observer_results_dir("output", "cam1") == joinpath("output", "observers", "cam1")

    # La clave distingue un objetivo y un observador que se llamen igual; el nombre se recupera entero
    @test to_target_key("cam1") != to_observer_key("cam1")
    @test name_from_key(to_target_key("cam1")) == name_from_key(to_observer_key("cam1")) == "cam1"
    @test name_from_key(to_target_key("target_polar")) == "target_polar"    # solo se quita un prefijo
    @test name_from_key(:cam1) == "cam1"

    @test frame_name(10, 18.0) == "frame_0010_t18.0s.png"
    @test frame_name(9, 1000.0) < frame_name(10, 1120.0)                    # orden de tiempo por nombre
end
