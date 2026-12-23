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
#   find_start_index : primer instante con al menos dos LOS
#   run_filter       : ejecuta el filtro y devuelve su historial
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
    state_type = find_orbit_state_type(cfg.orbit_state_type)
    epochs_all = first(values(inputs.observer_tracks)).t
    epochs = epochs_all[find_start_index(epochs_all, inputs.measurements_by_time):end]

    model = build_propagation_model(cfg.init_date)
    ukf_params = build_ukf_parameters(6; alpha = cfg.ukf_alpha, beta = cfg.ukf_beta, kappa = cfg.ukf_kappa)
    los_sigma_rad = arcsec_to_rad(cfg.los_sigma_arcsec)
    accel_sigma = cfg.process_noise_enabled ? cfg.process_accel_sigma_km_s2 : zeros(3)
    observer_covariances = Dict(
        name => observer_position_covariances(track, cfg.navigation_error_type, cfg.observer_position_sigma_km,
                                              cfg.observer_velocity_sigma_km_s, model)
        for (name, track) in inputs.observer_tracks)
    noise_kw = (los_sigma_rad = los_sigma_rad, observer_covariances = observer_covariances,
                jitter = cfg.covariance_jitter)

    history = FilterHistory(Float64[], empty_track(), empty_track(), Matrix{Float64}[], Matrix{Float64}[], Float64[])

    s = from_cartesian(state_type, init_state_guess(inputs, epochs[1]))
    P0 = build_initial_covariance(cfg.initial_position_sigma_km, cfg.initial_velocity_sigma_km_s)
    P = covariance_from_cartesian(state_type, s, P0)
    t_prev = epochs[1]

    for (n, t) in enumerate(epochs)
        measurements = get(inputs.measurements_by_time, t, nothing)

        if n == 1
            s_pred, P_pred = s, P
        else
            dt = t - t_prev
            f = sp -> propagate_state(state_type, sp, t_prev, dt, model)
            Q = covariance_from_cartesian(state_type, f(s), build_process_noise_covariance(dt, accel_sigma))
            s_pred, P_pred = ukf_predict(s, P, f, Q, ukf_params, cfg.covariance_jitter)
        end
        sigma_points = generate_sigma_points(s_pred, P_pred, ukf_params, cfg.covariance_jitter)   # con Q incluido

        x_pred = to_cartesian(state_type, s_pred)
        r_pred = SVector{3,Float64}(x_pred[1], x_pred[2], x_pred[3])
        dop = compute_dop(inputs, measurements, t, r_pred, los_sigma_rad)

        h = sp -> measurement_model(to_cartesian(state_type, sp), inputs, measurements, t)
        y = build_measurement_vector(measurements)
        R = build_measurement_noise_covariance(x_pred, inputs, measurements, t; noise_kw...)
        y_pred, Pyy, Pxy = build_measurement_update_matrices(s_pred, sigma_points, ukf_params, h, R)

        s, P, _, _ = ukf_update(s_pred, P_pred, y, y_pred, Pyy, Pxy)

        record_step!(history, t, x_pred, covariance_to_cartesian(state_type, s_pred, P_pred),
                     to_cartesian(state_type, s), covariance_to_cartesian(state_type, s, P), dop)
        t_prev = t
    end

    return history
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
