# =============================================================================
# Filter.jl
#
# Bucle del filtro de Kalman unscented sobre las medidas LOS: arranque en el
# primer instante con al menos dos LOS y, en cada instante de la malla del
# observador, predicción con la dinámica orbital y actualización con las LOS de
# ese instante. Junta los módulos UKF, Measurements, ObserverErrors, Initialization y Dynamics.
# El filtro estima el estado en las variables que diga orbit_state_type (módulo
# OrbitStates). P₀ y Q se definen en posición y velocidad y se convierten; las
# medidas se comparan en posición, y el historial se guarda en posición y velocidad.
# Trasladado de run_kalman en scripts/Kalman_RSO.jl; a diferencia del script,
# saca puntos sigma nuevos de (x⁻, P⁻) antes de cada actualización.
#
# Tipos: FilterHistory
# Funciones:
#   find_start_index             : primer instante con al menos dos LOS
#   run_filter                   : ejecuta el filtro y devuelve su historial
#   filter_settings              : lo que no cambia durante el filtro (modelo, parámetros, ruido)
#   predict_state, correct_state : los dos pasos del filtro en cada instante
#
# Unidades: km, km/s, s; ECI.
# Dependencias: Inputs, UKF, Measurements, ObserverErrors, Initialization, OrbitStates, Dynamics,
# Diagnostics, Config, StaticArrays.
# =============================================================================

module Filter

export FilterHistory, find_start_index, run_filter

using StaticArrays
using ..Inputs
using ..UKF
using ..Measurements
using ..Initialization
using ..OrbitStates
using ..Dynamics
using ..ObserverErrors
using ..Diagnostics
using ..Config

"""
    FilterHistory(epochs, x_pred, x_est, P_pred, P_est, dop)

Historial del filtro, un elemento por instante de `epochs` (s): estados previsto
y estimado (`StateTrack`, km y km/s, ECI), sus covarianzas 6×6 y el DOP de
posición (km, `NaN` con menos de dos LOS).
"""
struct FilterHistory
    epochs::Vector{Float64}
    x_pred::StateTrack
    x_est::StateTrack
    P_pred::Vector{Matrix{Float64}}
    P_est::Vector{Matrix{Float64}}
    dop::Vector{Float64}
end

"""
    find_start_index(epochs, measurements_by_time) -> Int

Índice del primer instante de `epochs` con al menos dos LOS, el mínimo para
triangular el estado inicial.

# Excepciones
- `ErrorException`: si no hay ninguno.
"""
function find_start_index(epochs::AbstractVector{Float64}, measurements_by_time)
    idx = findfirst(t -> length(get(measurements_by_time, t, LosDatum[])) >= 2, epochs)
    idx === nothing && error("No epoch with at least 2 measurements found.")
    return idx
end

"""
    run_filter(inputs, cfg) -> FilterHistory

Ejecuta el UKF desde el primer instante con al menos dos LOS hasta el final de la
malla de tiempos del observador (después de la última medida solo predice).

Por qué existe: es el algoritmo de estimación sin lectura de archivos ni
salidas, para poder probarlo con datos sintéticos y reutilizarlo en el Monte Carlo.

# Argumentos
- `inputs::KalmanInputs`: medidas y estados medidos de los observadores (ver `?load_kalman_inputs`).
- `cfg::KalmanConfig`: variables del estado, parámetros del UKF, σ y ruido de proceso.

# Excepciones
- Las de `find_orbit_state_type`, `find_start_index` e `init_state_guess`.
"""
function run_filter(inputs::KalmanInputs, cfg::KalmanConfig)
    epochs_all = first(values(inputs.observer_tracks)).t
    epochs = epochs_all[find_start_index(epochs_all, inputs.measurements_by_time):end]
    settings = filter_settings(inputs, cfg)
    state_type = settings.state_type

    s = from_cartesian(state_type, init_state_guess(inputs, epochs[1]))
    P0 = build_initial_covariance(cfg.initial_position_sigma_km, cfg.initial_velocity_sigma_km_s)
    P = covariance_from_cartesian(state_type, s, P0)

    history = FilterHistory(Float64[], empty_track(), empty_track(), Matrix{Float64}[], Matrix{Float64}[], Float64[])
    for (n, t) in enumerate(epochs)
        # En el primer instante no hay nada que predecir: el estado previsto es el inicial
        s_pred, P_pred = n == 1 ? (s, P) : predict_state(s, P, epochs[n-1], t, settings)
        x_pred = to_cartesian(state_type, s_pred)

        measurements = get(inputs.measurements_by_time, t, nothing)
        r_pred = SVector{3,Float64}(x_pred[1], x_pred[2], x_pred[3])
        dop = compute_dop(inputs, measurements, t, r_pred, settings.los_sigma_rad)
        s, P = correct_state(s_pred, P_pred, measurements, t, inputs, settings)

        record_step!(history, t, x_pred, covariance_to_cartesian(state_type, s_pred, P_pred),
                     to_cartesian(state_type, s), covariance_to_cartesian(state_type, s, P), dop)
    end
    return history
end

"""
    filter_settings(inputs, cfg) -> NamedTuple

Lo que no cambia durante el filtro: variables del estado, modelo de propagación,
parámetros del UKF y covarianzas del ruido.

# Devuelve
- `(state_type, model, ukf_params, los_sigma_rad, accel_sigma, observer_covariances, jitter)`.
"""
function filter_settings(inputs::KalmanInputs, cfg::KalmanConfig)
    model = build_propagation_model(cfg.init_epoch)
    observer_covariances = Dict(
        name => observer_position_covariances(track, cfg.navigation_error_type, cfg.observer_position_sigma_km,
                                              cfg.observer_velocity_sigma_km_s, model)
        for (name, track) in inputs.observer_tracks)
    return (
        state_type = find_orbit_state_type(cfg.orbit_state_type),
        model = model,
        ukf_params = build_ukf_parameters(6; alpha = cfg.ukf_alpha, beta = cfg.ukf_beta, kappa = cfg.ukf_kappa),
        los_sigma_rad = arcsec_to_rad(cfg.los_sigma_arcsec),
        accel_sigma = cfg.process_noise_enabled ? cfg.process_accel_sigma_km_s2 : zeros(3),
        observer_covariances = observer_covariances,
        jitter = cfg.covariance_jitter)
end

"""
    predict_state(s, P, t_prev, t, settings) -> (s_pred, P_pred)

Predicción del filtro: propaga el estado `s` y su covarianza `P` de `t_prev` a `t` (s) con la
dinámica orbital y suma el ruido de proceso.
"""
function predict_state(s, P, t_prev::Float64, t::Float64, settings)
    dt = t - t_prev
    f = sp -> propagate_state(settings.state_type, sp, t_prev, dt, settings.model)
    Q = covariance_from_cartesian(settings.state_type, f(s), build_process_noise_covariance(dt, settings.accel_sigma))
    return ukf_predict(s, P, f, Q, settings.ukf_params, settings.jitter)
end

"""
    correct_state(s_pred, P_pred, measurements, t, inputs, settings) -> (s, P)

Corrección del filtro: actualiza el estado previsto con las LOS del instante `t` (s). Sin
medidas (`nothing`), devuelve la predicción.
"""
function correct_state(s_pred, P_pred, measurements, t::Float64, inputs::KalmanInputs, settings)
    state_type = settings.state_type
    sigma_points = generate_sigma_points(s_pred, P_pred, settings.ukf_params, settings.jitter)   # con Q incluido

    h = sp -> measurement_model(to_cartesian(state_type, sp), inputs, measurements, t)
    y = build_measurement_vector(measurements)
    R = build_measurement_noise_covariance(to_cartesian(state_type, s_pred), inputs, measurements, t;
                                           los_sigma_rad = settings.los_sigma_rad,
                                           observer_covariances = settings.observer_covariances,
                                           jitter = settings.jitter)
    y_pred, Pyy, Pxy = build_measurement_update_matrices(s_pred, sigma_points, settings.ukf_params, h, R)

    s, P, _, _ = ukf_update(s_pred, P_pred, y, y_pred, Pyy, Pxy)
    return s, P
end

# StateTrack vacío al que se van añadiendo estados
empty_track() = StateTrack(Float64[], SVector{3,Float64}[], SVector{3,Float64}[])

# Añade un instante al historial (estados y covarianzas en posición y velocidad)
function record_step!(history::FilterHistory, t, x_pred, P_pred, x_est, P_est, dop)
    push!(history.epochs, t)
    push_state!(history.x_pred, t, x_pred)
    push_state!(history.x_est, t, x_est)
    push!(history.P_pred, Matrix(P_pred))
    push!(history.P_est, Matrix(P_est))
    push!(history.dop, dop)
    return history
end

end # module Filter
