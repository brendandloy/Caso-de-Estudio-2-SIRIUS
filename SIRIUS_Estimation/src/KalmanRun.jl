# =============================================================================
# KalmanRun.jl
#
# Ejecución completa del filtro sobre la carpeta de resultados de una simulación
# de SIRIUS: lee la configuración y las medidas, ejecuta el UKF, lo compara con la
# verdad y escribe los CSV. Es lo que llaman scripts/kalman.jl y el Monte Carlo.
#
# Funciones:
#   evaluate_filter    : errores, módulos, última medida y convergencia
#   print_convergence  : convergencia en la terminal
#   run_kalman         : todo el proceso, de los CSV de SIRIUS a los CSV y gráficas del filtro
#
# Dependencias: Config, Inputs, Filter, Diagnostics, Outputs, Figures, Printf.
# =============================================================================

module KalmanRun

export evaluate_filter, print_convergence, run_kalman

using Printf
using ..Config
using ..Inputs
using ..Filter
using ..Diagnostics
using ..Outputs
using ..Figures

"""
    evaluate_filter(history, truth_track, measurements_by_time, thresholds) -> NamedTuple

Compara el estado estimado con la verdad: errores por componente y su módulo,
índice de la última medida y convergencia en posición y velocidad
(`find_convergence_time`, buscada solo hasta la última medida).

# Argumentos
- `history::FilterHistory`, `truth_track::StateTrack` (verdad del RSO).
- `measurements_by_time`: LOS por instante (para saber cuándo es la última).
- `thresholds`: `(position_km, velocity_m_s)`.

# Devuelve
- `(t, err_r, err_v, valid_idx, position_error_km, velocity_error_m_s,
  last_measurement_idx, position_convergence, velocity_convergence)`.

# Excepciones
- `ErrorException`: si ningún instante evaluado es anterior a la última medida.
"""
function evaluate_filter(history::FilterHistory, truth_track::StateTrack, measurements_by_time, thresholds)
    t, err_r, err_v, valid_idx = compute_state_component_errors(history.x_est, truth_track)
    position_error_km, velocity_error_m_s = error_magnitudes(err_r, err_v)

    last_measurement_idx = findlast(t .<= maximum(keys(measurements_by_time)))
    last_measurement_idx === nothing &&
        error("No measurement epoch found inside the estimation time span.")
    println("Last measurement epoch: ", (t[last_measurement_idx] - first(t)) / 60.0, " min")

    window = 1:last_measurement_idx
    position_convergence = find_convergence_time(t[window], position_error_km[window], thresholds.position_km)
    velocity_convergence = find_convergence_time(t[window], velocity_error_m_s[window], thresholds.velocity_m_s)

    return (t = t, err_r = err_r, err_v = err_v, valid_idx = valid_idx,
            position_error_km = position_error_km, velocity_error_m_s = velocity_error_m_s,
            last_measurement_idx = last_measurement_idx,
            position_convergence = position_convergence, velocity_convergence = velocity_convergence)
end

"""
    print_convergence(name, convergence, threshold, unit) -> nothing

Imprime el tiempo de convergencia de `name` ("Position", "Velocity"), o que no
converge en la ventana o que el umbral está desactivado (`threshold ≤ 0`).
"""
function print_convergence(name::AbstractString, convergence, threshold::Real, unit::AbstractString)
    if threshold <= 0.0
        println("$name convergence threshold disabled.")
    elseif convergence.index === nothing
        println("$name convergence not found within the first 5 minutes.")
    else
        @printf("%s convergence: %.3f min, module = %.6f %s\n", name, convergence.time_min, convergence.value, unit)
    end
    return nothing
end

"""
    run_kalman(input_dir, config_path, output_dir) -> NamedTuple

Ejecuta el filtro sobre los resultados de una simulación de SIRIUS y escribe en
`output_dir` los CSV y, en su carpeta `figures/`, las gráficas que pida la configuración
(`?save_detailed_csvs`, `?save_summary_csv`, `?plot_filter_results`).

# Argumentos
- `input_dir`: carpeta de resultados de SIRIUS (`output/<spec>/`).
- `config_path`: `kalman_config.json`; `output_dir`: carpeta de salida (se crea).

# Devuelve
- `(t, position_error_m, velocity_error_m_s, position_convergence, velocity_convergence)`.

# Excepciones
- `ErrorException`: si no existe `input_dir`, y las de la lectura y el filtro.
"""
function run_kalman(input_dir::AbstractString, config_path::AbstractString, output_dir::AbstractString)
    input_dir, config_path, output_dir = abspath(input_dir), abspath(config_path), abspath(output_dir)

    cfg = load_kalman_config(config_path)
    isdir(input_dir) || error("Input directory not found: $input_dir")
    mkpath(output_dir)
    println("Input directory: $input_dir")
    println("Output directory: $output_dir")

    inputs, truth = load_kalman_inputs(cfg, input_dir)
    history = run_filter(inputs, cfg)

    thresholds = (position_km = cfg.position_threshold_km, velocity_m_s = cfg.velocity_threshold_m_s)
    truth_track = truth.target_truth[Symbol(cfg.target)]
    evaluation = evaluate_filter(history, truth_track, inputs.measurements_by_time, thresholds)

    print_convergence("Position", evaluation.position_convergence, thresholds.position_km, "km")
    print_convergence("Velocity", evaluation.velocity_convergence, thresholds.velocity_m_s, "m/s")

    if cfg.plot_results
        println("Plotting results...")
        plot_filter_results(joinpath(output_dir, "figures"), evaluation, history, inputs, thresholds)
    end
    cfg.save_detailed_csv && save_detailed_csvs(output_dir, evaluation, history.P_est, thresholds)
    cfg.save_summary_csv && save_summary_csv(output_dir, evaluation, history.dop, thresholds)

    return (t = evaluation.t,
            position_error_m = 1000.0 .* evaluation.position_error_km,
            velocity_error_m_s = evaluation.velocity_error_m_s,
            position_convergence = evaluation.position_convergence,
            velocity_convergence = evaluation.velocity_convergence)
end

end # module KalmanRun
