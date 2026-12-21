# =============================================================================
# montecarlo.jl
#
# Lanzador de terminal del Monte Carlo del filtro: lee el argumento y llama a
# run_montecarlo (ver ?run_montecarlo).
#
# Uso (desde la raíz del repositorio):
#   julia --project=SIRIUS_Estimation SIRIUS_Estimation/scripts/montecarlo.jl [<mc_config.json>]
#   Por defecto, SIRIUS_Estimation/config/mc_config.json.
# =============================================================================

using SIRIUS_Estimation.MonteCarloRun: run_montecarlo

const DEFAULT_CONFIG = normpath(joinpath(@__DIR__, "..", "config", "mc_config.json"))

if length(ARGS) > 1
    println("Usage: julia --project=SIRIUS_Estimation SIRIUS_Estimation/scripts/montecarlo.jl [<mc_config.json>]")
    exit(1)
end

run_montecarlo(isempty(ARGS) ? DEFAULT_CONFIG : ARGS[1])
