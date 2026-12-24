# =============================================================================
# generate_config.jl
#
# Script de entrada del generador de escenarios: lee una spec corta y escribe
# el JSON completo que consume el simulador.
#
# Uso:
#   julia --project=. scripts/generate_config.jl [<spec.json> [<salida.json>]]
#
# Por defecto: config/specs/ejemplo_leo.json -> output/ejemplo_leo/run_config.json
#
# Funciones: run_generator
# =============================================================================

using SIRIUS
using SIRIUS.Scenario: generate_config_file
using SIRIUS.ResultFiles: RUN_CONFIG_FILE

# Raíz del repositorio (este script vive en scripts/)
const ROOT = normpath(joinpath(@__DIR__, ".."))

"""
    run_generator(args=ARGS) -> String

Genera el JSON completo a partir de los argumentos `[spec.json [salida.json]]` y devuelve su
ruta. Sin argumentos usa la spec de ejemplo; sin salida escribe
`output/<nombre de la spec>/run_config.json`, el mismo que `main.jl`. También se puede llamar
desde el REPL.

# Ejemplo
```julia
run_generator(["config/specs/ejemplo_sso_geo.json", "config/mi_escenario.json"])
```
"""
function run_generator(args = ARGS)
    # Spec de entrada: la indicada o la de ejemplo
    spec_path = isempty(args) ?
        joinpath(ROOT, "config", "specs", "ejemplo_leo.json") :
        abspath(args[1])

    # Salida: la indicada o la carpeta de resultados de la spec
    out_path = length(args) >= 2 ?
        abspath(args[2]) :
        joinpath(ROOT, "output", splitext(basename(spec_path))[1], RUN_CONFIG_FILE)

    return generate_config_file(spec_path, out_path)
end

# Solo se ejecuta al lanzar el script directamente, no al hacer include desde el REPL
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    run_generator()
end
