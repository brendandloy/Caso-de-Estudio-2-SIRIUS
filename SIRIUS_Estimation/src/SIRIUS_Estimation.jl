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
#   julia --project=SIRIUS_Estimation -e "using SIRIUS_Estimation"
#
# Submódulos (el resto del filtro y el Monte Carlo siguen en scripts/ de SIRIUS
# mientras se trasladan, tanda a tanda):
#   Inputs : estructuras de datos y lectores de los CSV de salida de SIRIUS
#   UKF    : núcleo genérico del filtro unscented (puntos sigma, predicción, actualización)
#   Measurements   : modelo de medida LOS (h(x), vector de medidas y R)
#   Initialization : arranque del filtro (triangulación, x0 y P0)
#   Dynamics       : propagación del estado (f del UKF) y ruido de proceso Q, con herramientas de SIRIUS
#
# Dependencias: SIRIUS, por ruta relativa ([sources] en Project.toml); CSV,
# DataFrames, DifferentialEquations, Dates, StaticArrays, LinearAlgebra y Printf.
# =============================================================================

module SIRIUS_Estimation

using SIRIUS

include("Inputs.jl")
include("UKF.jl")
include("Measurements.jl")     # usa Inputs
include("Initialization.jl")   # usa Inputs
include("Dynamics.jl")

using .Inputs
using .UKF
using .Measurements
using .Initialization
using .Dynamics

end # module SIRIUS_Estimation
