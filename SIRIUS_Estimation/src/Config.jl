# =============================================================================
# Config.jl
#
# Configuración del filtro de Kalman: lectura de kalman_config.json en un struct
# con tipos fijos.
#
# Tipos: KalmanConfig
# Funciones:
#   load_kalman_config : lee el JSON y construye KalmanConfig
#   arcsec_to_rad      : segundos de arco a radianes
#
# Unidades: las del nombre de cada campo (km, km/s, m/s, arcsec); fechas en UTC.
# Dependencias: JSON3, Dates, SIRIUS (tipos de error de navegación admitidos).
# =============================================================================

module Config

export KalmanConfig, load_kalman_config, arcsec_to_rad

using Dates
using JSON3
using SIRIUS.NavigationError: check_navigation_error_type

# Misma expresión que el script antiguo, para que las σ coincidan bit a bit
arcsec_to_rad(x) = x * pi / (180.0 * 3600.0)

"""
    KalmanConfig

Configuración del filtro (una clave de `kalman_config.json` por campo).

- Entradas: `obs_dir_prefix`, `state_file`, `los_file`, `rso_truth_file` (nombres
  de carpetas y CSV de SIRIUS), `load_truth`, `target` (nombre del objetivo sin
  `obj_`), `vmag_limit`, `observers` (nombres de las cámaras), `init_epoch`
  (fecha inicial de la simulación, UTC).
- `orbit_state_type`: variables con las que el filtro describe la órbita, `"cartesian"` o
  `"modified_equinoctial"` (ver `?find_orbit_state_type`).
- UKF: `ukf_alpha`, `ukf_beta`, `ukf_kappa` (ver `?build_ukf_parameters`).
- Incertidumbres (σ por eje, ECI): `initial_position_sigma_km`,
  `initial_velocity_sigma_km_s`, `los_sigma_arcsec`.
- Error de navegación de los observadores: `navigation_error_type` (`"propagated"` o `"gnss"`,
  el mismo de la simulación), `observer_position_sigma_km` y `observer_velocity_sigma_km_s`
  (σ por eje, ECI; la de velocidad solo se usa con `"propagated"`). Ver `?observer_position_covariances`.
- Ruido de proceso: `process_noise_enabled`, `process_accel_sigma_km_s2`.
- `covariance_jitter`: ε de `make_positive_definite` (solo si falla Cholesky) y de R (siempre).
- Convergencia: `position_threshold_km` y `velocity_threshold_m_s`; ≤ 0 la desactiva.
- Salidas: `plot_results`, `save_detailed_csv`, `save_summary_csv`.
"""
struct KalmanConfig
    obs_dir_prefix::String
    state_file::String
    los_file::String
    rso_truth_file::String
    load_truth::Bool
    target::String
    vmag_limit::Float64
    observers::Vector{String}
    init_epoch::DateTime
    orbit_state_type::String
    ukf_alpha::Float64
    ukf_beta::Float64
    ukf_kappa::Float64
    initial_position_sigma_km::Vector{Float64}
    initial_velocity_sigma_km_s::Vector{Float64}
    navigation_error_type::String
    observer_position_sigma_km::Vector{Float64}
    observer_velocity_sigma_km_s::Vector{Float64}
    los_sigma_arcsec::Float64
    process_noise_enabled::Bool
    process_accel_sigma_km_s2::Vector{Float64}
    covariance_jitter::Float64
    position_threshold_km::Float64
    velocity_threshold_m_s::Float64
    plot_results::Bool
    save_detailed_csv::Bool
    save_summary_csv::Bool
end

"""
    load_kalman_config(path) -> KalmanConfig

Lee `kalman_config.json`.

# Excepciones
- `ErrorException`: si el archivo no existe o `navigation_error_type` no es un tipo admitido.
- `KeyError`: si falta una clave.
"""
function load_kalman_config(path::AbstractString)
    isfile(path) || error("Config file not found: $path")
    cfg = JSON3.read(read(path, String))

    return KalmanConfig(
        cfg.obs_dir_prefix,
        cfg.state_file,
        cfg.los_file,
        cfg.rso_truth_file,
        cfg.load_truth,
        cfg.target,
        cfg.vmag_limit,
        String.(cfg.observers),
        DateTime(cfg.init_epoch),
        cfg.orbit_state_type,
        cfg.ukf_alpha,
        cfg.ukf_beta,
        cfg.ukf_kappa,
        Float64.(cfg.initial_position_sigma_km),
        Float64.(cfg.initial_velocity_sigma_km_s),
        check_navigation_error_type(cfg.navigation_error_type),
        Float64.(cfg.observer_position_sigma_km),
        Float64.(cfg.observer_velocity_sigma_km_s),
        cfg.los_sigma_arcsec,
        cfg.process_noise_enabled,
        Float64.(cfg.process_accel_sigma_km_s2),
        cfg.covariance_jitter,
        cfg.position_threshold_km,
        cfg.velocity_threshold_m_s,
        cfg.plot_results,
        cfg.save_detailed_csv,
        cfg.save_summary_csv
    )
end

end # module Config
