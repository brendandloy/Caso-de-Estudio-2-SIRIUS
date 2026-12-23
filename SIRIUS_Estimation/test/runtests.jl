# =============================================================================
# runtests.jl (SIRIUS_Estimation)
#
# Ejecuta las pruebas del paquete de estimación, cada archivo en su propio módulo,
# como test/runtests.jl de SIRIUS.
#
# Uso (desde la raíz del repositorio):
#   julia --project=SIRIUS_Estimation SIRIUS_Estimation/test/runtests.jl
#   (o ] test con el entorno SIRIUS_Estimation activo)
#
# Comprueba que el paquete carga y ve SIRIUS y después ejecuta TEST_FILES; cada
# módulo que se traslade añade su test_<módulo>.jl.
# =============================================================================

using Test

# Archivos de prueba, de los módulos más básicos a los que dependen de más módulos
const TEST_FILES = [
    "test_inputs.jl",
    "test_ukf.jl",
    "test_measurements.jl",
    "test_initialization.jl",
    "test_dynamics.jl",
    "test_orbit_states.jl",
    "test_config.jl",
    "test_observer_errors.jl",
    "test_diagnostics.jl",
    "test_outputs.jl",
    "test_filter.jl",
    "test_figures.jl",
    "test_montecarlo.jl",
]

@testset "SIRIUS_Estimation" begin
    @testset "Carga del paquete" begin
        @eval using SIRIUS_Estimation
        @test isdefined(SIRIUS_Estimation, :SIRIUS)          # ve el paquete SIRIUS por ruta
        @test isdefined(SIRIUS_Estimation.SIRIUS, :Propagator)
    end

    for file in TEST_FILES
        name = Symbol("Test_", splitext(file)[1])
        path = joinpath(@__DIR__, file)
        @eval module $name
            include($path)
        end
    end
end
