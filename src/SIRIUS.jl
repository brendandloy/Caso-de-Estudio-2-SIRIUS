module SIRIUS

# =============================================================================
# Módulo principal del paquete SIRIUS
#
# Carga los submódulos en orden de dependencia (cada uno solo usa los anteriores) y los hace
# accesibles desde el paquete. Qué hace cada uno está en su cabecera; cómo se conectan, en
# docs/arquitectura.md.
# =============================================================================

include("Types.jl")
include("Constants.jl")
include("Parameters.jl")          # parámetros maestros del programa (no los elige el usuario)
include("Result_files.jl")        # nombres de los archivos de resultados
include("Integrators.jl")         # integradores de paso fijo (RK4); antes que Attitude
include("JSON_utils.jl")          # lectores y validadores de bloques del JSON; antes que Attitude
include("Transformations.jl")
include("Attitude/Attitude.jl")     # actitud de objetivos, observadores y cámaras
include("Geometry/Geometry.jl")     # forma de los objetivos; la usan el generador y Config
include("Scenario/Scenario.jl")     # generador spec -> JSON completo (lo usa scripts/main.jl)
include("Visibility.jl")          # eclipse, línea de visión y deslumbramiento; la usa Photometry
include("Camera/Camera_sim.jl")   # cámara e intrínsecos; antes que Config, que lee camera_config
include("Ephemeris.jl")           # Sol y estaciones de tierra
include("Navigation_error.jl")    # semillas del ruido y error de navegación; antes que Config
include("Config.jl")              # lectura del JSON completo
include("Outputs.jl")             # tablas de resultados y CSV
include("Propagator.jl")
include("Visualization.jl")
include("Photometry.jl")
include("Simulation.jl")          # flujo completo de la simulación (run_spec, run_simulation); el último

# Submódulos accesibles desde el paquete

using .Types
using .Constants
using .Parameters
using .Integrators
using .Transformations
using .Attitude
using .Scenario
using .Visibility
using .Ephemeris
using .NavigationError
using .Config
using .Outputs
using .Propagator
using .Visualization
using .CameraSim
using .Geometry
using .Photometry
using .Simulation

end # module SIRIUS
