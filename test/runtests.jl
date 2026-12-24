# =============================================================================
# runtests.jl
#
# Ejecuta todas las pruebas de SIRIUS. Cada archivo se carga en su propio módulo
# para que sus constantes (trayectorias de prueba...) no choquen con los de los demás.
#
# Uso (desde la raíz del repositorio):
#   julia --project=. test/runtests.jl
#   o, en el REPL con el entorno activo:  ] test
#
# Cada archivo se puede ejecutar también por separado (ver su cabecera).
#
# Funciones: ninguna (solo pruebas)
# =============================================================================

using Test

# Archivos de prueba, de los módulos más básicos a los que dependen de más módulos
const TEST_FILES = [
    "test_json_utils.jl",
    "test_transformations.jl",
    "test_integrators.jl",
    "test_propagator.jl",
    "test_visibility.jl",
    "test_attitude.jl",
    "test_geometry.jl",
    "test_photometry.jl",
    "test_camera.jl",
    "test_navigation_error.jl",
    "test_result_files.jl",
    "test_outputs.jl",
    "test_scenario.jl",
    "test_config.jl",
    "test_simulation.jl",
]

@testset "SIRIUS" begin
    for file in TEST_FILES
        # Módulo propio por archivo, p. ej. Test_test_attitude
        name = Symbol("Test_", splitext(file)[1])
        path = joinpath(@__DIR__, file)
        @eval module $name
            include($path)
        end
    end
end
