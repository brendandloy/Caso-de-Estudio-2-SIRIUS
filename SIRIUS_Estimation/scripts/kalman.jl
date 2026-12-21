# =============================================================================
# kalman.jl
#
# Lanzador de terminal del filtro de Kalman (UKF) sobre los resultados de una
# simulación de SIRIUS: lee los argumentos y llama a run_kalman.
#
# Uso (desde la raíz del repositorio):
#   julia --project=SIRIUS_Estimation SIRIUS_Estimation/scripts/kalman.jl <resultados> [<config>] [<salida>]
#   <resultados> : carpeta de resultados de SIRIUS (p. ej. output/ejemplo_kalman), obligatoria
#   <config>     : por defecto, SIRIUS_Estimation/config/kalman_config.json
#   <salida>     : por defecto, <resultados>/kalman
# =============================================================================

using SIRIUS_Estimation.KalmanRun: run_kalman

const DEFAULT_CONFIG = normpath(joinpath(@__DIR__, "..", "config", "kalman_config.json"))

if !(1 <= length(ARGS) <= 3)
    println("Usage: julia --project=SIRIUS_Estimation SIRIUS_Estimation/scripts/kalman.jl <results_dir> [<config>] [<output_dir>]")
    exit(1)
end

input_dir = ARGS[1]
config_path = length(ARGS) >= 2 ? ARGS[2] : DEFAULT_CONFIG
output_dir = length(ARGS) >= 3 ? ARGS[3] : joinpath(input_dir, "kalman")

run_kalman(input_dir, config_path, output_dir)
