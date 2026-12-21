# =============================================================================
# run_kalman_vscode.jl
#
# Lanzador para VS Code: ejecuta el filtro de Kalman (UKF) sobre los resultados
# de una simulación de SIRIUS ya hecha, con la carpeta indicada abajo.
#
# Uso: cambia `results_dir` por la carpeta de resultados que quieras filtrar y
# ejecuta este archivo (botón ▷ de VS Code o "Julia: Execute active File in REPL").
#
# Activa el entorno de SIRIUS_Estimation si no lo está, así funciona aunque Julia
# se lance sin --project=SIRIUS_Estimation.
# =============================================================================

# Entorno del paquete de estimación (carpeta padre de scripts/)
import Pkg
package_root = dirname(@__DIR__)
if Base.active_project() != joinpath(package_root, "Project.toml")
    Pkg.activate(package_root; io = devnull)
end

using SIRIUS_Estimation.KalmanRun: run_kalman

# Carpeta de resultados de SIRIUS (ruta desde la raíz del repositorio)
results_dir = joinpath(@__DIR__, "..", "..", "output", "ejemplo_kalman")

# Configuración del filtro y carpeta de salida (por defecto, <resultados>/kalman)
config_path = joinpath(@__DIR__, "..", "config", "kalman_config.json")
output_dir  = joinpath(results_dir, "kalman")

run_kalman(results_dir, config_path, output_dir)
