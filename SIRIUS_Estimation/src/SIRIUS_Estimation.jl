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
# Submódulos: ninguno todavía (el filtro y el Monte Carlo siguen en scripts/ de
# SIRIUS mientras se trasladan, tanda a tanda).
#
# Dependencias: SIRIUS, por ruta relativa ([sources] en Project.toml).
# =============================================================================

module SIRIUS_Estimation

using SIRIUS

end # module SIRIUS_Estimation
