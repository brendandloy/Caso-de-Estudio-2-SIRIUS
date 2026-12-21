# =============================================================================
# MonteCarloRun.jl
#
# Monte Carlo del filtro: genera una vez el escenario de una spec de SIRIUS y
# repite n_runs veces la simulación (cambiando solo la semilla del ruido de
# navegación y de las LOS) y el filtro con cada caso de observadores. Escribe
# en output/montecarlo/<spec>/ las tablas y gráficas del conjunto y, en
# runs/run-XXX/, la simulación y el filtro de cada caso, con sus logs.
# Trasladado de scripts/MonteCarlo.jl de SIRIUS sin cambiar el proceso.
#
# Funciones:
#   load_json_dict, save_json, deep_merge!, resolve_path : utilidades de JSON y rutas
#   with_log                 : ejecuta una función con la salida a un archivo
#   reset_mc_directory       : vacía y crea la carpeta del Monte Carlo
#   validate_observer_cases  : comprueba que los observadores de los casos existen
#   run_simulation_case      : simulación de una ejecución
#   run_kalman_case          : filtro de un caso de observadores
#   run_montecarlo           : todo el proceso a partir de mc_config.json
#
# Convenio: las rutas de mc_config.json son relativas a la carpeta del propio
# archivo. Las claves sim_script y ukf_script ya no se usan (el paquete llama
# directamente a run_simulation y run_kalman).
# Dependencias: SIRIUS (Scenario, Simulation), KalmanRun, MonteCarloStats,
# MonteCarloFigures, CSV, DataFrames, JSON3, Printf, Random.
# =============================================================================

module MonteCarloRun

export load_json_dict, save_json, deep_merge!, resolve_path, with_log, reset_mc_directory
export validate_observer_cases, run_simulation_case, run_kalman_case, run_montecarlo

using CSV
using DataFrames
using JSON3
using Printf
using Random
using SIRIUS.Scenario: generate_config, write_config, read_json
using SIRIUS.Simulation: run_simulation
using ..KalmanRun
using ..MonteCarloStats
using ..MonteCarloFigures

"""
    load_json_dict(path) -> Dict{String,Any}

Lee un JSON como `Dict` modificable.

# Excepciones
- `ErrorException`: si el archivo no existe.
"""
function load_json_dict(path::AbstractString)
    isfile(path) || error("Config file not found: $path")
    return JSON3.read(read(path, String), Dict{String,Any})
end

# Escribe `data` como JSON en `path`, creando la carpeta
function save_json(path::AbstractString, data)
    mkpath(dirname(path))
    open(io -> write(io, JSON3.write(data)), path, "w")
    return nothing
end

"""
    deep_merge!(base, overrides) -> base

Copia en `base` las claves de `overrides`, entrando en los diccionarios anidados
que existen en los dos; el resto de valores se sustituyen.
"""
function deep_merge!(base::Dict{String,Any}, overrides::Dict{String,Any})
    for (key, value) in overrides
        if value isa Dict{String,Any} && haskey(base, key) && base[key] isa Dict{String,Any}
            deep_merge!(base[key], value)
        else
            base[key] = deepcopy(value)
        end
    end
    return base
end

# Ruta absoluta de `path`, relativa a `base_dir` si no lo es ya
resolve_path(path::AbstractString, base_dir::AbstractString) =
    isabspath(path) ? normpath(path) : normpath(joinpath(base_dir, path))

"""
    with_log(f, path)

Ejecuta `f()` con la salida estándar y de errores escrita en `path`, para que la
terminal muestre solo el progreso del Monte Carlo.
"""
function with_log(f, path::AbstractString)
    open(path, "w") do io
        redirect_stdio(f; stdout = io, stderr = io)
    end
end

"""
    reset_mc_directory(output_root, spec_name) -> String

Vacía (si existe) y crea `output_root/montecarlo/<spec_name>`, para que no
queden restos de un Monte Carlo anterior.
"""
function reset_mc_directory(output_root::AbstractString, spec_name::AbstractString)
    mc_dir = joinpath(output_root, "montecarlo", spec_name)
    if isdir(mc_dir)
        println("Overwriting previous Monte Carlo results in $mc_dir")
        rm(mc_dir; recursive = true)
    end
    mkpath(mc_dir)
    return mc_dir
end

"""
    validate_observer_cases(sim_cfg, observer_cases) -> nothing

Comprueba que todos los observadores de `observer_cases` están en el JSON
completo de la simulación `sim_cfg`.

# Excepciones
- `ErrorException`: con los observadores que faltan.
"""
function validate_observer_cases(sim_cfg::Dict{String,Any}, observer_cases)
    haskey(sim_cfg, "observers") || error("Simulator base config does not contain 'observers'.")
    available = Set(String.(collect(keys(sim_cfg["observers"]))))

    for case in observer_cases
        missing_observers = setdiff(Set(String.(case["observers"])), available)
        isempty(missing_observers) || error(
            "Observer case contains observers not present in simulator config: " *
            join(sort(collect(missing_observers)), ", "))
    end
    return nothing
end

"""
    run_simulation_case(sim_cfg, sim_output, seed) -> String

Guarda `sim_cfg` en `sim_output/sim_config.json` y simula con la semilla global
`seed` (ruido de navegación y de las LOS), con la salida en `simulation.log`.

# Devuelve
- `"ok"` o `"failed"` (con aviso; el Monte Carlo sigue).
"""
function run_simulation_case(sim_cfg::Dict{String,Any}, sim_output::AbstractString, seed::Int)
    mkpath(sim_output)
    sim_cfg_path = joinpath(sim_output, "sim_config.json")
    save_json(sim_cfg_path, sim_cfg)

    try
        Random.seed!(seed)
        with_log(() -> run_simulation(sim_cfg_path, sim_output), joinpath(sim_output, "simulation.log"))
        return "ok"
    catch err
        @warn "Simulator failed for $(basename(dirname(sim_output)))." exception = (err, catch_backtrace())
        return "failed"
    end
end

"""
    run_kalman_case(ukf_cfg, sim_output, ukf_output) -> String

Guarda `ukf_cfg` en `ukf_output/kalman_config.json` y ejecuta el filtro sobre
`sim_output`, con la salida en `kalman.log`.

# Devuelve
- `"ok"` o `"failed"` (con aviso; el Monte Carlo sigue).
"""
function run_kalman_case(ukf_cfg::Dict{String,Any}, sim_output::AbstractString, ukf_output::AbstractString)
    mkpath(ukf_output)
    ukf_cfg_path = joinpath(ukf_output, "kalman_config.json")
    save_json(ukf_cfg_path, ukf_cfg)

    try
        with_log(() -> run_kalman(sim_output, ukf_cfg_path, ukf_output), joinpath(ukf_output, "kalman.log"))
        return "ok"
    catch err
        @warn "UKF failed for $(basename(ukf_output))." exception = (err, catch_backtrace())
        return "failed"
    end
end

# Lee mc_config.json y prepara lo que no cambia entre ejecuciones
function load_mc_setup(config_path::AbstractString)
    mc_cfg = load_json_dict(config_path)
    cfg_dir = dirname(config_path)

    n_runs = Int(mc_cfg["n_runs"])
    n_runs > 0 || error("'n_runs' must be greater than zero.")
    observer_cases = mc_cfg["observer_cases"]
    isempty(observer_cases) && error("'observer_cases' cannot be empty.")

    # Mismo escenario en todas las ejecuciones (semillas de la spec)
    sim_spec_path = resolve_path(String(mc_cfg["sim_spec"]), cfg_dir)
    sim_base_cfg = generate_config(read_json(sim_spec_path); spec_dir = dirname(sim_spec_path))
    validate_observer_cases(sim_base_cfg, observer_cases)
    sim_overrides = Dict{String,Any}(get(mc_cfg, "sim_overrides", Dict{String,Any}()))

    ukf_base_config_path = resolve_path(String(mc_cfg["ukf_base_config"]), cfg_dir)
    ukf_base_cfg = deep_merge!(load_json_dict(ukf_base_config_path),
                               Dict{String,Any}(get(mc_cfg, "ukf_overrides", Dict{String,Any}())))

    return (n_runs = n_runs, base_seed = Int(mc_cfg["base_seed"]), observer_cases = observer_cases,
            make_plots = Bool(get(mc_cfg, "make_plots", true)), sim_spec_path = sim_spec_path,
            sim_base_cfg = sim_base_cfg, sim_overrides = sim_overrides,
            ukf_base_config_path = ukf_base_config_path, ukf_base_cfg = ukf_base_cfg,
            output_root = resolve_path(String(mc_cfg["output_root"]), cfg_dir))
end

"""
    run_montecarlo(config_path) -> DataFrame

Ejecuta el Monte Carlo descrito en `mc_config.json` (`n_runs`, `base_seed`,
`sim_spec`, `ukf_base_config`, `output_root`, `observer_cases`,
`sim_overrides`, `ukf_overrides`, `make_plots`). La ejecución k usa la semilla
`base_seed + k − 1`; el filtro dibuja sus gráficas solo en la primera.

# Devuelve
- La tabla de estadísticas (`mc_statistics.csv`).
"""
function run_montecarlo(config_path::AbstractString)
    config_path = abspath(config_path)
    setup = load_mc_setup(config_path)

    mc_dir = reset_mc_directory(setup.output_root, splitext(basename(setup.sim_spec_path))[1])
    cp(config_path, joinpath(mc_dir, "mc_config.json"); force = true)
    write_config(joinpath(mc_dir, "sim_base_config.json"), setup.sim_base_cfg)
    cp(setup.ukf_base_config_path, joinpath(mc_dir, "kalman_base_config.json"); force = true)

    summary_df = empty_summary_dataframe()
    summary_path = joinpath(mc_dir, "mc_summary.csv")
    print_banner("Monte Carlo batch: $(basename(mc_dir))", "Runs: $(setup.n_runs)",
                 "Maximum simulated observers: $(length(setup.sim_base_cfg["observers"]))", "Output: $mc_dir")

    for run_id in 1:setup.n_runs
        seed = setup.base_seed + run_id - 1
        run_tag = @sprintf("run-%03d", run_id)
        sim_output = joinpath(mc_dir, "runs", run_tag, "sim")

        println("\n[$run_tag] Starting simulator...")
        sim_cfg = deep_merge!(deepcopy(setup.sim_base_cfg), setup.sim_overrides)
        sim_status = run_simulation_case(sim_cfg, sim_output, seed)

        for case in setup.observer_cases
            case_tag = String(case["tag"])
            observers = String.(case["observers"])
            ukf_output = joinpath(mc_dir, "runs", run_tag, "kalman_" * case_tag)

            ukf_cfg = deepcopy(setup.ukf_base_cfg)
            ukf_cfg["filter_observers"] = observers
            ukf_cfg["plot_results"] = run_id == 1   # gráficas del filtro solo en la primera ejecución

            ukf_status = "not_run"
            if sim_status == "ok"
                @printf("[%s | %s] Running UKF with %d observers...\n", run_tag, case_tag, length(observers))
                ukf_status = run_kalman_case(ukf_cfg, sim_output, ukf_output)
            end

            append_summary_row!(summary_df; run_id = run_id, seed = seed, case_tag = case_tag, observers = observers,
                                sim_status = sim_status, ukf_status = ukf_status,
                                summary_csv = joinpath(ukf_output, "summary.csv"))
            CSV.write(summary_path, summary_df; delim = ';')   # tras cada caso, por si se interrumpe
        end
    end

    stats_df = build_mc_statistics(summary_df)
    CSV.write(joinpath(mc_dir, "mc_statistics.csv"), stats_df; delim = ';')
    setup.make_plots && save_mc_figures(mc_dir, stats_df)

    print_banner("Monte Carlo batch completed.", "Run summary: $summary_path",
                 "Statistics: $(joinpath(mc_dir, "mc_statistics.csv"))")
    return stats_df
end

# Bloque de líneas entre separadores, para la terminal
function print_banner(lines...)
    println("============================================================")
    foreach(println, lines)
    println("============================================================")
end

end # module MonteCarloRun
