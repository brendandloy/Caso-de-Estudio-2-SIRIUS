# =============================================================================
# Result_files.jl
#
# Módulo ResultFiles: nombres de los archivos y carpetas de resultados de una simulación.
# Los usan quienes los escriben (Simulation, Outputs, CameraSim) y quien los lee
# (SIRIUS_Estimation), para que cada nombre esté en un solo sitio.
#
# Carpeta de resultados:
#   run_config.json                : JSON completo con el que se simuló
#   target_states.csv              : estados verdaderos de los objetivos
#   observers/<observador>/*.csv   : estados y medidas de cada observador
#   observers/<observador>/images/ : una imagen PNG por instante
#
# Funciones:
#   observer_results_dir : carpeta de un observador
#
# Dependencias: ninguna.
# =============================================================================

module ResultFiles

export RUN_CONFIG_FILE, TARGET_STATES_FILE, OBSERVER_STATES_FILE, LOS_MEASUREMENTS_FILE
export RELATIVE_VECTORS_FILE, TARGET_PIXELS_FILE, STAR_PIXELS_FILE, FRAME_STATUS_FILE
export IMAGES_DIR, observer_results_dir

const RUN_CONFIG_FILE       = "run_config.json"
const TARGET_STATES_FILE    = "target_states.csv"

# En la carpeta de cada observador
const OBSERVER_STATES_FILE  = "observer_states.csv"
const LOS_MEASUREMENTS_FILE = "los_measurements.csv"
const RELATIVE_VECTORS_FILE = "relative_vectors.csv"
const TARGET_PIXELS_FILE    = "target_pixels.csv"
const STAR_PIXELS_FILE      = "star_pixels.csv"
const FRAME_STATUS_FILE     = "frame_status.csv"
const IMAGES_DIR            = "images"

"""
    observer_results_dir(results_dir, observer_name) -> String

Carpeta de resultados de un observador, `<results_dir>/observers/<observer_name>`, con su
nombre del JSON (`"cam1"`). No la crea.
"""
observer_results_dir(results_dir::AbstractString, observer_name::AbstractString) =
    joinpath(results_dir, "observers", observer_name)

end # module ResultFiles
