# =============================================================================
# SIRIUS_Estimation.jl
#
# Paquete de estimación de órbitas a partir de las salidas de SIRIUS: filtro de
# Kalman unscented (UKF) sobre las medidas LOS y campañas Monte Carlo. SIRIUS
# simula y escribe sus CSV en output/; este paquete los lee después. La
# dependencia va en un solo sentido: SIRIUS_Estimation usa SIRIUS (propagador,
# armónicos, constantes), pero SIRIUS no conoce este paquete.
#
# Uso (desde la raíz del repositorio):
#   julia --project=SIRIUS_Estimation SIRIUS_Estimation/scripts/kalman.jl output/<spec>
#   julia --project=SIRIUS_Estimation SIRIUS_Estimation/scripts/montecarlo.jl [<mc_config.json>]
#
# Submódulos:
#   Inputs         : estructuras de datos y lectores de los CSV de salida de SIRIUS
#   UKF            : núcleo genérico del filtro unscented (puntos sigma, predicción, actualización)
#   Measurements   : modelo de medida LOS (h(x), vector de medidas y R)
#   Initialization : arranque del filtro (triangulación, x0 y P0)
#   OrbitStates    : variables del estado orbital (cartesianas o equinocciales modificadas)
#   Dynamics       : propagación del estado (f del UKF) y ruido de proceso Q, con herramientas de SIRIUS
#   Config         : configuración del filtro (kalman_config.json -> KalmanConfig)
#   ObserverErrors : incertidumbre de la posición de cada observador según el tipo de error de navegación
#   Diagnostics    : errores frente a la verdad, σ, DOP y convergencia
#   Filter         : bucle del UKF (run_filter)
#   Outputs        : CSV de resultados del filtro
#   Figures        : gráficas del filtro (PNG, CairoMakie)
#   KalmanRun      : proceso completo sobre una carpeta de resultados (run_kalman)
#   MonteCarloStats   : tablas del Monte Carlo (mc_summary.csv, mc_statistics.csv)
#   MonteCarloFigures : gráficas del Monte Carlo
#   MonteCarloRun     : Monte Carlo completo a partir de mc_config.json (run_montecarlo)
#
# Dependencias: SIRIUS, por ruta relativa ([sources] en Project.toml); CairoMakie, CSV,
# DataFrames, DifferentialEquations, Dates, JSON3, StaticArrays, Statistics,
# LinearAlgebra, Printf y Random.
# =============================================================================

module SIRIUS_Estimation

using SIRIUS

include("Inputs.jl")
include("UKF.jl")
include("Measurements.jl")     # usa Inputs
include("Initialization.jl")   # usa Inputs
include("OrbitStates/OrbitStates.jl")
include("Dynamics.jl")          # usa OrbitStates
include("Config.jl")
include("ObserverErrors.jl")    # usa Inputs y Dynamics
include("Diagnostics.jl")       # usa Inputs
include("Filter.jl")            # usa todos los anteriores
include("Outputs.jl")           # usa Diagnostics
include("Figures.jl")           # usa Inputs, Filter y Diagnostics
include("KalmanRun.jl")
include("MonteCarloStats.jl")
include("MonteCarloFigures.jl")   # usa Figures
include("MonteCarloRun.jl")       # el último

using .Inputs
using .UKF
using .Measurements
using .Initialization
using .OrbitStates
using .Dynamics
using .Config
using .ObserverErrors
using .Diagnostics
using .Filter
using .Outputs
using .Figures
using .KalmanRun
using .MonteCarloStats
using .MonteCarloFigures
using .MonteCarloRun

end # module SIRIUS_Estimation
