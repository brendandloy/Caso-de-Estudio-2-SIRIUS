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
#   save_json, resolve_path : utilidades de JSON y rutas
#   with_log                : ejecuta una función con la salida a un archivo
#   reset_mc_directory      : vacía y crea la carpeta del Monte Carlo
#   validate_observer_cases : comprueba que los observadores de los casos existen
#   run_simulation_case     : simulación de una ejecución
#   run_kalman_case         : filtro de un caso de observadores
#   prepare_mc_directory    : carpeta de resultados, con las configuraciones usadas
#   run_observer_case!      : filtro de un caso y su fila en mc_summary.csv
#   run_montecarlo          : todo el proceso a partir de mc_config.json
#
# Convenio: las rutas de mc_config.json son relativas a la carpeta del propio
# archivo. La simulación y el filtro se llaman directamente (run_simulation de
# SIRIUS y run_kalman), sin cargar scripts.
# Dependencias: SIRIUS (Scenario, Simulation), KalmanRun, MonteCarloStats,
# MonteCarloFigures, CSV, DataFrames, JSON3, Printf.
# =============================================================================

module MonteCarloRun

export save_json, resolve_path, with_log, reset_mc_directory
export validate_observer_cases, run_simulation_case, run_kalman_case, run_montecarlo

using CSV
using DataFrames
using JSON3
using Printf
using SIRIUS.JSONUtils: read_json, deep_merge!
using SIRIUS.ResultFiles: RUN_CONFIG_FILE
using SIRIUS.Scenario: generate_config, write_config
using SIRIUS.Simulation: run_simulation
using ..KalmanRun
using ..MonteCarloStats
using ..MonteCarloFigures

# Escribe `data` como JSON en `path`, creando la carpeta
function save_json(path::AbstractString, data)
    mkpath(dirname(path))
    open(io -> write(io, JSON3.write(data)), path, "w")
    return nothing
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

Guarda `sim_cfg` en `sim_output/run_config.json`, con `seed` como semilla del ruido
(`noise_seed`), y simula, con la salida en `simulation.log`.

# Devuelve
- `"ok"` o `"failed"` (con aviso; el Monte Carlo sigue).
"""
function run_simulation_case(sim_cfg::Dict{String,Any}, sim_output::AbstractString, seed::Int)
    mkpath(sim_output)
    sim_cfg_path = joinpath(sim_output, RUN_CONFIG_FILE)
    save_json(sim_cfg_path, merge(sim_cfg, Dict{String,Any}("noise_seed" => seed)))

    try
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
    mc_cfg = read_json(config_path)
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

    kalman_config_path = resolve_path(String(mc_cfg["kalman_config"]), cfg_dir)
    base_kalman_cfg = deep_merge!(read_json(kalman_config_path),
                               Dict{String,Any}(get(mc_cfg, "kalman_overrides", Dict{String,Any}())))

    return (n_runs = n_runs, base_seed = Int(mc_cfg["base_seed"]), observer_cases = observer_cases,
            plot_results = Bool(get(mc_cfg, "plot_results", true)), sim_spec_path = sim_spec_path,
            sim_base_cfg = sim_base_cfg, sim_overrides = sim_overrides,
            kalman_config_path = kalman_config_path, base_kalman_cfg = base_kalman_cfg,
            output_root = resolve_path(String(mc_cfg["output_root"]), cfg_dir))
end

"""
    run_montecarlo(config_path) -> DataFrame

Ejecuta el Monte Carlo descrito en `mc_config.json` (`n_runs`, `base_seed`,
`sim_spec`, `kalman_config`, `output_root`, `observer_cases`,
`sim_overrides`, `kalman_overrides`, `plot_results`). La ejecución k usa la semilla
`base_seed + k − 1`; el filtro dibuja sus gráficas solo en la primera.

# Devuelve
- La tabla de estadísticas (`mc_statistics.csv`).
"""
function run_montecarlo(config_path::AbstractString)
    config_path = abspath(config_path)
    setup = load_mc_setup(config_path)
    mc_dir = prepare_mc_directory(setup, config_path)

    summary_df = empty_summary_dataframe()
    summary_path = joinpath(mc_dir, "mc_summary.csv")
    print_banner("Monte Carlo batch: $(basename(mc_dir))", "Runs: $(setup.n_runs)",
                 "Maximum simulated observers: $(length(setup.sim_base_cfg["observers"]))", "Output: $mc_dir")

    for run_id in 1:setup.n_runs
        run = (id = run_id, seed = setup.base_seed + run_id - 1, tag = @sprintf("run-%03d", run_id),
               dir = joinpath(mc_dir, "runs", @sprintf("run-%03d", run_id)))

        println("\n[$(run.tag)] Starting simulator...")
        sim_cfg = deep_merge!(deepcopy(setup.sim_base_cfg), setup.sim_overrides)
        sim_status = run_simulation_case(sim_cfg, joinpath(run.dir, "sim"), run.seed)

        for case in setup.observer_cases
            run_observer_case!(summary_df, setup, run, case, sim_status)
            CSV.write(summary_path, summary_df; delim = ';')   # tras cada caso, por si se interrumpe
        end
    end

    stats_df = build_mc_statistics(summary_df)
    stats_path = joinpath(mc_dir, "mc_statistics.csv")
    CSV.write(stats_path, stats_df; delim = ';')
    setup.plot_results && save_mc_figures(joinpath(mc_dir, "figures"), stats_df)

    print_banner("Monte Carlo batch completed.", "Run summary: $summary_path", "Statistics: $stats_path")
    return stats_df
end

# Vacía la carpeta de resultados del Monte Carlo, guarda en ella las configuraciones usadas y la devuelve
function prepare_mc_directory(setup, config_path::AbstractString)
    mc_dir = reset_mc_directory(setup.output_root, splitext(basename(setup.sim_spec_path))[1])
    cp(config_path, joinpath(mc_dir, "mc_config.json"); force = true)
    write_config(joinpath(mc_dir, "sim_base_config.json"), setup.sim_base_cfg)
    cp(setup.kalman_config_path, joinpath(mc_dir, "kalman_base_config.json"); force = true)
    return mc_dir
end

"""
    run_observer_case!(summary_df, setup, run, case, sim_status) -> DataFrame

Ejecuta el filtro con los observadores de `case` sobre la simulación de la repetición `run`
(`(id, seed, tag, dir)`) y añade su fila a `summary_df`. Si la simulación falló
(`sim_status` distinto de `"ok"`), el filtro no se ejecuta, pero la fila se añade igual.
"""
function run_observer_case!(summary_df::DataFrame, setup, run, case, sim_status::AbstractString)
    case_tag = String(case["tag"])
    observers = String.(case["observers"])
    ukf_output = joinpath(run.dir, "kalman_" * case_tag)

    ukf_cfg = deepcopy(setup.base_kalman_cfg)
    ukf_cfg["observers"] = observers
    ukf_cfg["plot_results"] = run.id == 1   # gráficas del filtro solo en la primera ejecución

    ukf_status = "not_run"
    if sim_status == "ok"
        @printf("[%s | %s] Running UKF with %d observers...\n", run.tag, case_tag, length(observers))
        ukf_status = run_kalman_case(ukf_cfg, joinpath(run.dir, "sim"), ukf_output)
    end

    append_summary_row!(summary_df; run_id = run.id, seed = run.seed, case_tag = case_tag, observers = observers,
                        sim_status = sim_status, ukf_status = ukf_status,
                        summary_csv = joinpath(ukf_output, "summary.csv"))
    return summary_df
end

# Bloque de líneas entre separadores, para la terminal
function print_banner(lines...)
    println("============================================================")
    foreach(println, lines)
    println("============================================================")
end

end # module MonteCarloRun
