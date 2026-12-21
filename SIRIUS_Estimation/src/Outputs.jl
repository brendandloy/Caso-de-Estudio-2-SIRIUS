# =============================================================================
# Outputs.jl
#
# CSV de resultados del filtro: errores por componente con su σ, módulos del
# error de posición y velocidad, y resumen de convergencia. Mismas columnas y
# formato (separador ';') que scripts/Kalman_RSO.jl de SIRIUS, porque los lee el
# Monte Carlo.
#
# Funciones:
#   save_detailed_csvs      : state_component_errors.csv, position_module.csv, velocity_module.csv
#   post_convergence_stats  : media, desviación típica y RMS tras la convergencia
#   save_summary_csv        : summary.csv
#
# Unidades: errores en km y km/s (módulo de velocidad también en m/s); el resumen
# en m y m/s; tiempos en s y min desde el primer instante evaluado.
# Dependencias: Diagnostics (extract_component_sigmas), CSV, DataFrames, Printf, Statistics.
# =============================================================================

module Outputs

export save_detailed_csvs, post_convergence_stats, save_summary_csv

using CSV
using DataFrames
using Printf
using Statistics
using ..Diagnostics

"""
    save_detailed_csvs(output_dir, evaluation, P_est, thresholds) -> nothing

Escribe `state_component_errors.csv` (error y σ del filtro por componente, km y
km/s), `position_module.csv` (km y m) y `velocity_module.csv` (km/s y m/s), con
el tiempo desde el primer instante evaluado.

# Argumentos
- `evaluation`: NamedTuple de `evaluate_filter` (`t`, `err_r`, `err_v`, `valid_idx`,
  `position_module_km`, `velocity_module_m_s`).
- `P_est`: covarianzas estimadas del filtro, indexadas como `evaluation.valid_idx`.
- `thresholds`: `(position_km, velocity_m_s)` de convergencia.
"""
function save_detailed_csvs(output_dir::AbstractString, evaluation, P_est, thresholds)
    t_s = evaluation.t .- first(evaluation.t)
    t_min = t_s ./ 60.0
    err_r, err_v = evaluation.err_r, evaluation.err_v

    sigma_r, sigma_v = extract_component_sigmas(P_est, evaluation.valid_idx)

    component_df = DataFrame(
        time_s = t_s,
        time_min = t_min,
        position_error_x_km = err_r[:, 1],
        position_error_y_km = err_r[:, 2],
        position_error_z_km = err_r[:, 3],
        position_sigma_x_km = sigma_r[:, 1],
        position_sigma_y_km = sigma_r[:, 2],
        position_sigma_z_km = sigma_r[:, 3],
        velocity_error_x_km_s = err_v[:, 1],
        velocity_error_y_km_s = err_v[:, 2],
        velocity_error_z_km_s = err_v[:, 3],
        velocity_sigma_x_km_s = sigma_v[:, 1],
        velocity_sigma_y_km_s = sigma_v[:, 2],
        velocity_sigma_z_km_s = sigma_v[:, 3]
    )

    position_df = DataFrame(
        time_s = t_s,
        time_min = t_min,
        position_module_km = evaluation.position_module_km,
        position_module_m = 1000.0 .* evaluation.position_module_km,
        threshold_km = fill(Float64(thresholds.position_km), length(t_s))
    )

    velocity_df = DataFrame(
        time_s = t_s,
        time_min = t_min,
        velocity_module_km_s = evaluation.velocity_module_m_s ./ 1000.0,
        velocity_module_m_s = evaluation.velocity_module_m_s,
        threshold_m_s = fill(Float64(thresholds.velocity_m_s), length(t_s))
    )

    CSV.write(joinpath(output_dir, "state_component_errors.csv"), component_df; delim=';')
    CSV.write(joinpath(output_dir, "position_module.csv"), position_df; delim=';')
    CSV.write(joinpath(output_dir, "velocity_module.csv"), velocity_df; delim=';')
    return nothing
end

"""
    post_convergence_stats(module_values, convergence, last_idx; scale = 1.0) -> NamedTuple

Tiempo de convergencia y media, desviación típica y RMS de `module_values`
desde el instante siguiente al de convergencia hasta `last_idx` (la última
medida), multiplicados por `scale` (p. ej. 1000 para pasar de km a m).

# Devuelve
- `(time_s, time_min, mean, std, rms)`, todo `missing` si no hay convergencia.
"""
function post_convergence_stats(module_values, convergence, last_idx::Int; scale::Real = 1.0)
    convergence.index === nothing &&
        return (time_s = missing, time_min = missing, mean = missing, std = missing, rms = missing)

    post = module_values[(convergence.index + 1):last_idx]

    return (
        time_s = convergence.time_s,
        time_min = convergence.time_min,
        mean = scale * mean(post),
        std = scale * std(post),
        rms = scale * sqrt(mean(abs2, post))
    )
end

"""
    save_summary_csv(output_dir, evaluation, dop, thresholds) -> nothing

Escribe `summary.csv`: una fila para la posición (m) y otra para la velocidad
(m/s) con el umbral, el tiempo de convergencia, las estadísticas posteriores
(`post_convergence_stats`), si converge en la ventana y el DOP medio (km).

# Argumentos
- `evaluation`: NamedTuple de `evaluate_filter` (módulos, convergencias y `last_measurement_idx`).
- `dop`: DOP de cada instante del filtro (km); los `NaN` no cuentan en la media.
- `thresholds`: `(position_km, velocity_m_s)`.
"""
function save_summary_csv(output_dir::AbstractString, evaluation, dop, thresholds)
    valid_dop = filter(isfinite, dop)
    mean_dop = isempty(valid_dop) ? missing : mean(valid_dop)
    mean_dop === missing || @printf("Mean DOP: %.3f km\n", mean_dop)

    last_idx = evaluation.last_measurement_idx
    pos = post_convergence_stats(evaluation.position_module_km, evaluation.position_convergence, last_idx;
                                 scale = 1000.0)
    vel = post_convergence_stats(evaluation.velocity_module_m_s, evaluation.velocity_convergence, last_idx)

    summary_df = DataFrame(
        metric = ["position", "velocity"],
        threshold = [Float64(thresholds.position_km), Float64(thresholds.velocity_m_s)],
        threshold_unit = ["km", "m/s"],
        convergence_time_s = Union{Missing,Float64}[pos.time_s, vel.time_s],
        convergence_time_min = Union{Missing,Float64}[pos.time_min, vel.time_min],
        post_convergence_mean = Union{Missing,Float64}[pos.mean, vel.mean],
        post_convergence_std = Union{Missing,Float64}[pos.std, vel.std],
        post_convergence_rms = Union{Missing,Float64}[pos.rms, vel.rms],
        error_unit = ["m", "m/s"],
        converged_within_5_min = [evaluation.position_convergence.index !== nothing,
                                  evaluation.velocity_convergence.index !== nothing],
        mean_dop_km = Union{Missing,Float64}[mean_dop, mean_dop]
    )

    CSV.write(joinpath(output_dir, "summary.csv"), summary_df; delim=';')
    return nothing
end

end # module Outputs
