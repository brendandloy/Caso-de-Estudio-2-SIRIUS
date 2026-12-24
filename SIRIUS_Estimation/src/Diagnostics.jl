# =============================================================================
# Diagnostics.jl
#
# Evaluación del filtro frente a la verdad de SIRIUS: errores por componente y
# su módulo, σ del filtro, DOP de la geometría de observación y tiempo de
# convergencia. Trasladado de scripts/Kalman_RSO.jl sin cambiar las fórmulas.
#
# Funciones:
#   compute_state_component_errors : error estimado − verdad en los instantes comunes
#   extract_component_sigmas       : σ = √diag(P) en esos instantes
#   error_magnitudes               : módulo del error de posición (km) y velocidad (m/s)
#   compute_dop, los_information   : DOP de posición (km) de las LOS de un instante
#   rotate_dop_geometry            : giro pequeño para evitar la singularidad del acimut
#   find_convergence_time          : instante desde el que el error queda bajo el umbral
#
# Unidades: km, km/s (salvo el módulo de velocidad, en m/s), s; ECI.
# Dependencias: Inputs (StateTrack, KalmanInputs), LinearAlgebra, StaticArrays.
# =============================================================================

module Diagnostics

export compute_state_component_errors, extract_component_sigmas, error_magnitudes
export compute_dop, rotate_dop_geometry, find_convergence_time, CONVERGENCE_WINDOW_S

using LinearAlgebra
using StaticArrays
using SIRIUS.Transformations: elementary_dcm
using ..Inputs

# Ventana en la que se busca la convergencia (s); la columna converged_within_5_min
# de summary.csv depende de ella
const CONVERGENCE_WINDOW_S = 300.0

"""
    compute_state_component_errors(est, truth) -> (t, err_r, err_v, valid_est_idx)

Error del estado estimado respecto a la verdad, componente a componente (ECI),
en los instantes de `est` que también están en `truth` (tolerancia 10⁻⁹ s).

# Devuelve
- `t`: instantes comunes (s); `err_r` (km) y `err_v` (km/s): matrices n×3;
  `valid_est_idx`: índices de esos instantes en `est`.

# Excepciones
- `ErrorException`: si no hay ningún instante común.
"""
function compute_state_component_errors(est::StateTrack, truth::StateTrack)
    valid_est_idx = Int[]
    valid_truth_idx = Int[]

    for i in eachindex(est.t)
        j = findfirst(ti -> isapprox(ti, est.t[i]; atol=1e-9, rtol=0.0), truth.t)

        if j !== nothing
            push!(valid_est_idx, i)
            push!(valid_truth_idx, j)
        end
    end

    isempty(valid_est_idx) && error("No matching epochs found between estimated and truth tracks.")

    n = length(valid_est_idx)

    t = zeros(n)
    err_r = zeros(n, 3)
    err_v = zeros(n, 3)

    for k in 1:n
        i = valid_est_idx[k]
        j = valid_truth_idx[k]

        t[k] = est.t[i]

        err_r[k, :] .= collect(est.r[i] - truth.r[j])
        err_v[k, :] .= collect(est.v[i] - truth.v[j])
    end

    return t, err_r, err_v, valid_est_idx
end

"""
    extract_component_sigmas(P_hist, valid_idx) -> (sigma_r, sigma_v)

σ del filtro por componente, √diag(P) (km y km/s), en los instantes `valid_idx`
del historial de covarianzas; los valores negativos por redondeo dan 0.
"""
function extract_component_sigmas(P_hist, valid_idx)
    n = length(valid_idx)

    sigma_r = zeros(n, 3)
    sigma_v = zeros(n, 3)

    for k in 1:n
        d = diag(P_hist[valid_idx[k]])

        sigma_r[k, :] .= sqrt.(max.(d[1:3], 0.0))
        sigma_v[k, :] .= sqrt.(max.(d[4:6], 0.0))
    end

    return sigma_r, sigma_v
end

"""
    error_magnitudes(err_r, err_v) -> (position_module_km, velocity_module_m_s)

Módulo euclídeo de cada fila de los errores de posición (km) y velocidad (km/s),
este último pasado a m/s.

# Excepciones
- `ErrorException`: si las matrices no tienen tres columnas.
"""
function error_magnitudes(err_r::AbstractMatrix, err_v::AbstractMatrix)
    size(err_r, 2) == 3 || error("Position error matrix must have three columns.")
    size(err_v, 2) == 3 || error("Velocity error matrix must have three columns.")

    position_module_km = vec(sqrt.(sum(abs2, err_r; dims=2)))
    velocity_module_km_s = vec(sqrt.(sum(abs2, err_v; dims=2)))

    return position_module_km, 1000.0 .* velocity_module_km_s
end

"""
    rotate_dop_geometry(dr_list; angle_deg = 0.1) -> Vector{SVector{3,Float64}}

Gira los vectores observador → RSO un ángulo pequeño alrededor de x.

Por qué existe: el acimut no está definido si algún vector es paralelo al eje z;
girar toda la geometría a la vez no cambia el DOP.
"""
function rotate_dop_geometry(dr_list; angle_deg::Float64 = 0.1)
    Rx = elementary_dcm(1, deg2rad(angle_deg))'
    return [Rx * dr for dr in dr_list]
end

"""
    compute_dop(inputs, measurements, t, r_target, los_sigma_rad) -> Float64

DOP de posición (km) de las LOS de un instante: con cada vector observador → RSO
en acimut β y elevación α, suma la información J = Σ Hᵢ R⁻¹ Hᵢᵀ, con Hᵢ el
jacobiano de (β, α) respecto a la posición y R = diag(σ²/cos²α, σ²), y devuelve
√traza(J⁻¹), el error de posición que daría solo la geometría.

# Argumentos
- `r_target`: posición prevista del RSO (km, ECI); `los_sigma_rad`: σ de la LOS (rad).

# Devuelve
- `NaN` con menos de dos LOS o si J es casi singular (LOS casi paralelas).
"""
function compute_dop(inputs::KalmanInputs, measurements, t::Float64, r_target, los_sigma_rad::Real)
    measurements === nothing && return NaN
    dr_list = SVector{3,Float64}[r_target - get_observer_position_at_time(inputs, m.observer_name, t) for m in measurements]
    filter!(dr -> norm(dr) > 0.0, dr_list)
    length(dr_list) >= 2 || return NaN

    # El acimut no está definido para una LOS paralela al eje z: se gira toda la geometría
    if any(dr -> hypot(dr[1], dr[2]) / norm(dr) < 1e-10, dr_list)
        dr_list = rotate_dop_geometry(dr_list)
    end
    any(dr -> hypot(dr[1], dr[2]) == 0.0, dr_list) && return NaN

    J = zeros(3, 3)
    for dr in dr_list
        J .+= los_information(dr, los_sigma_rad)
    end

    # Con las LOS casi paralelas, J es singular y no hay posición que estimar
    λ = eigvals(Symmetric(J))
    λmax = maximum(λ)
    (λmax <= 0.0 || minimum(λ) <= 1e-12 * λmax) && return NaN
    return sqrt(sum(1.0 ./ λ))
end

"""
    los_information(dr, los_sigma_rad) -> Matrix{Float64}

Información H R⁻¹ Hᵀ (km⁻²) que da una LOS sobre la posición, con `dr` el vector
observador → RSO (km), H el jacobiano de su acimut β y su elevación α respecto a la
posición y R = diag(σ²/cos²α, σ²).
"""
function los_information(dr::SVector{3,Float64}, los_sigma_rad::Real)
    dx, dy, dz = dr
    ρ² = dx^2 + dy^2
    ρ  = sqrt(ρ²)
    r² = ρ² + dz^2
    α  = asin(dz / sqrt(r²))          # elevación

    # Columnas: ∂β/∂r y ∂α/∂r (acimut y elevación)
    H = [
        -dy / ρ²          -(dx * dz) / (r² * ρ);
         dx / ρ²          -(dy * dz) / (r² * ρ);
         0.0               ρ / r²
    ]

    # Ruido de la LOS isótropo: en acimut crece con 1/cos(α)
    σ_β = los_sigma_rad / cos(α)
    R = [
        σ_β^2  0.0;
        0.0    los_sigma_rad^2
    ]
    return H * inv(R) * H'
end

"""
    find_convergence_time(t, values, threshold; max_time_s = CONVERGENCE_WINDOW_S) -> NamedTuple

Primer instante, dentro de los `max_time_s` primeros segundos, a partir del cual
`values` queda por debajo de `threshold` (el siguiente a la última muestra por
encima).

# Devuelve
- `(index, time_s, time_min, value)`: índice, tiempo desde `t[1]` (s y min) y
  valor en ese instante; `index = nothing` y `NaN` si no converge en la ventana
  o si `threshold ≤ 0` (umbral desactivado). Si nunca supera el umbral, converge
  en el primer instante (tiempo 0).
"""
function find_convergence_time(t::AbstractVector, values::AbstractVector, threshold::Real;
                               max_time_s::Real = CONVERGENCE_WINDOW_S)
    not_converged = (index=nothing, time_s=NaN, time_min=NaN, value=NaN)

    threshold <= 0.0 && return not_converged

    t_elapsed = Float64.(t) .- Float64(first(t))
    values = Float64.(values)

    window_mask = (t_elapsed .<= max_time_s) .& isfinite.(values)
    above_mask = window_mask .& (values .> threshold)

    if !any(above_mask)
        idx = findfirst(window_mask)
        return (index = idx, time_s = 0.0, time_min = 0.0, value = values[idx])
    end

    idx_conv = findlast(above_mask) + 1

    if idx_conv <= length(values) &&
       t_elapsed[idx_conv] <= max_time_s &&
       isfinite(values[idx_conv]) &&
       values[idx_conv] < threshold

        return (
            index = idx_conv,
            time_s = t_elapsed[idx_conv],
            time_min = t_elapsed[idx_conv] / 60.0,
            value = values[idx_conv]
        )
    end

    return not_converged
end

end # module Diagnostics
