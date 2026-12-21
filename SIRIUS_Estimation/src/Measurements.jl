# =============================================================================
# Measurements.jl
#
# Modelo de medida del filtro para las LOS: medida prevista h(x), vector de
# medidas y covarianza del ruido de medida R. Trasladado de scripts/Kalman_RSO.jl
# de SIRIUS sin cambiar las fórmulas.
#
# Funciones:
#   measurement_model                  : h(x), direcciones unitarias previstas observador -> RSO
#   build_measurement_vector           : LOS medidas apiladas en el mismo orden
#   build_single_los_covariance        : bloque 3x3 de R de una LOS
#   build_measurement_noise_covariance : R diagonal por bloques de un instante
#
# Convenios: cada LOS es un vector unitario en ECI de 3 componentes; las medidas
# de un instante se apilan en el orden del vector `measurements` (LosDatum). La
# posición del observador es la medida (con error de navegación), la única que
# conocería un sistema real; su incertidumbre entra en R.
# Unidades: km, rad.
# Dependencias: Inputs (KalmanInputs, LosDatum), LinearAlgebra, StaticArrays.
# =============================================================================

module Measurements

export measurement_model, build_measurement_vector
export build_single_los_covariance, build_measurement_noise_covariance

using LinearAlgebra
using StaticArrays
using ..Inputs

"""
    measurement_model(x, inputs, measurements, t) -> Vector{Float64}

Medida prevista h(x): para cada `LosDatum` de `measurements`, la dirección unitaria
ρ̂ = (r − r_obs)/‖r − r_obs‖ desde la posición medida del observador en `t` hasta la
posición `x[1:3]` del RSO (km, ECI), apiladas en un vector de 3k componentes.

# Devuelve
- Un vector vacío si no hay medidas.
"""
function measurement_model(x::Vector{Float64}, inputs::KalmanInputs, measurements, t::Float64)
    if measurements === nothing || isempty(measurements)
        return Float64[]
    end

    r_rso = SVector{3,Float64}(x[1], x[2], x[3])

    y_pred = Float64[]

    for m in measurements
        r_obs = get_observer_position_at_time(inputs, m.obs_name, t)

        rho_vec = r_rso - r_obs
        rho = rho_vec / norm(rho_vec)

        append!(y_pred, collect(rho))
    end

    return y_pred
end

"""
    build_measurement_vector(measurements) -> Vector{Float64}

LOS medidas de `measurements` apiladas en el mismo orden que `measurement_model`
(vacío si no hay medidas).
"""
function build_measurement_vector(measurements)
    if measurements === nothing || isempty(measurements)
        return Float64[]
    end

    y_meas = Float64[]

    for m in measurements
        append!(y_meas, collect(m.rho))
    end

    return y_meas
end

"""
    build_single_los_covariance(r_rso, r_obs; los_sigma_rad, observer_position_sigma_km, jitter) -> Matrix{Float64}

Bloque 3×3 de R para una LOS: R = σ²(I − ρ̂ρ̂ᵀ) + H P_obs Hᵀ + ε·I, con
H = ∂ρ̂/∂r_obs = −(I − ρ̂ρ̂ᵀ)/d y P_obs diagonal con `observer_position_sigma_km`.

Por qué existe: el ruido de un vector unitario solo es perpendicular a él (dos
grados de libertad), y el error de navegación del observador también desvía la
LOS; ε·I evita que R sea singular en la dirección de ρ̂.

# Argumentos
- `r_rso`, `r_obs`: posiciones (km, ECI) del RSO (prevista) y del observador.
- `los_sigma_rad`: σ de la LOS (rad); `observer_position_sigma_km`: σ por eje (km).
- `jitter`: ε (adimensional, como la LOS).

Propagación lineal de covarianzas: Bar-Shalom et al. (2001), sec. 1.4.
"""
function build_single_los_covariance(r_rso::SVector{3,Float64}, r_obs::SVector{3,Float64};
                                     los_sigma_rad::Real, observer_position_sigma_km, jitter::Real)
    rho_vec = r_rso - r_obs
    range_km = norm(rho_vec)
    rho = rho_vec / range_km

    I3 = Matrix{Float64}(I, 3, 3)

    P_perp = I3 - collect(rho) * collect(rho)'

    R_los = Float64(los_sigma_rad)^2 * P_perp

    sigma_obs = Float64.(observer_position_sigma_km)
    P_obs = Matrix(Diagonal(sigma_obs .^ 2))

    H_obs = -P_perp / range_km
    R_obs = H_obs * P_obs * H_obs'

    R_block = R_los + R_obs
    R_block += jitter * I3

    return 0.5 * (R_block + R_block')
end

"""
    build_measurement_noise_covariance(x_pred, inputs, measurements, t; los_sigma_rad, observer_position_sigma_km, jitter) -> Matrix{Float64}

R de un instante: diagonal por bloques, un bloque `build_single_los_covariance`
por medida, evaluado en la posición prevista `x_pred[1:3]` (km, ECI). Las
palabras clave son las de `build_single_los_covariance`; sin medidas, 0×0.
"""
function build_measurement_noise_covariance(x_pred::Vector{Float64}, inputs::KalmanInputs, measurements,
                                            t::Float64; los_sigma_rad::Real, observer_position_sigma_km,
                                            jitter::Real)
    if measurements === nothing || isempty(measurements)
        return zeros(0, 0)
    end

    r_rso = SVector{3,Float64}(x_pred[1], x_pred[2], x_pred[3])

    n_meas = length(measurements)

    R = zeros(3 * n_meas, 3 * n_meas)

    for (i, m) in enumerate(measurements)
        r_obs = get_observer_position_at_time(inputs, m.obs_name, t)

        R_block = build_single_los_covariance(r_rso, r_obs; los_sigma_rad, observer_position_sigma_km, jitter)

        idx = 3 * (i - 1) + 1 : 3 * i

        R[idx, idx] .= R_block
    end

    return R
end

end # module Measurements
