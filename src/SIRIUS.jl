module SIRIUS

# ========================
# Carga de los submódulos, en orden de dependencia
# ========================

include("Types.jl")
include("Constants.jl")
include("Parameters.jl")          # parámetros maestros del programa (no los elige el usuario)
include("Integrators.jl")         # integradores de paso fijo (RK4); antes que Attitude
include("JSON_utils.jl")          # lectores y validadores de bloques del JSON; antes que Attitude
include("Transformations.jl")
include("Attitude/Attitude.jl")     # actitud de los objetivos; Environment la usa al leer el JSON
include("Geometry/Geometry.jl")     # forma de los objetivos; la usan el generador y Environment
include("Scenario/Scenario.jl")     # generador spec -> JSON completo (lo usa scripts/main.jl)
include("Visibility.jl")          # eclipse, línea de visión y deslumbramiento; la usa Photometry
include("Camera/Camera_sim.jl")   # cámara e intrínsecos; antes que Environment, que lee camera_config
include("Environment.jl")
include("Propagator.jl")
include("Visualization.jl")
include("Photometry.jl")
include("Simulation.jl")          # flujo completo de la simulación (run_spec, run_simulation); el último

# ========================
# Submódulos accesibles desde el paquete
# ========================

using .Types
using .Constants
using .Parameters
using .Integrators
using .Transformations
using .Attitude
using .Scenario
using .Visibility
using .Environment
using .Propagator
using .Visualization
using .CameraSim
using .Geometry
using .Photometry
using .Simulation

end # module SIRIUS
