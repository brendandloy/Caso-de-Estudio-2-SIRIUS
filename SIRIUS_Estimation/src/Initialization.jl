# =============================================================================
# Initialization.jl
#
# Arranque del filtro: estado inicial del RSO a partir de las primeras LOS
# (triangulación y velocidad por interpolación cuadrática) y covarianza inicial.
# Trasladado de scripts/Kalman_RSO.jl de SIRIUS sin cambiar las fórmulas.
#
# Funciones:
#   triangulate_target_position : posición del RSO con dos o más LOS simultáneas
#   init_state_guess            : x₀ = [r₀; v₀] con tres instantes triangulados
#   build_initial_covariance    : P₀ diagonal
#
# Unidades: km, km/s, s; ECI.
# Dependencias: Inputs (KalmanInputs), LinearAlgebra, StaticArrays.
# =============================================================================

module Initialization

export triangulate_target_position, init_state_guess, build_initial_covariance

using LinearAlgebra
using StaticArrays
using ..Inputs

"""
    triangulate_target_position(inputs, measurements, t) -> SVector{3,Float64}

Posición del RSO (km, ECI) en `t` a partir de dos o más LOS simultáneas: resuelve
por mínimos cuadrados r = r_obs,i + λᵢ ρ̂ᵢ, con incógnitas r y las distancias λᵢ,
usando las posiciones medidas de los observadores.

# Excepciones
- `ErrorException`: si hay menos de dos medidas.
"""
function triangulate_target_position(inputs::KalmanInputs, measurements, t::Float64)
    length(measurements) >= 2 || error("At least 2 measurements are required for triangulation.")

    n_lines = length(measurements)

    G = zeros(3 * n_lines, 3 + n_lines)
    d = zeros(3 * n_lines)

    for (i, m) in enumerate(measurements)
        r_obs = get_observer_position_at_time(inputs, m.observer_name, t)
        u = m.rho

        row = 3 * (i - 1)

        G[row + 1, 1] = 1.0
        G[row + 2, 2] = 1.0
        G[row + 3, 3] = 1.0

        G[row + 1, 3 + i] = -u[1]
        G[row + 2, 3 + i] = -u[2]
        G[row + 3, 3 + i] = -u[3]

        d[row + 1] = r_obs[1]
        d[row + 2] = r_obs[2]
        d[row + 3] = r_obs[3]
    end

    sol = pinv(G) * d

    return SVector{3,Float64}(sol[1], sol[2], sol[3])
end

"""
    init_state_guess(inputs, t) -> Vector{Float64}

Estado inicial x₀ = [r₀; v₀] (km, km/s, ECI) en el instante `t`: r₀ se triangula en
`t` y v₀ es la derivada en `t` del polinomio de Lagrange de grado 2 que pasa por
r₀, r₁ y r₂, triangulados en los dos siguientes instantes con al menos dos LOS
(t₁ = t + h₁, t₂ = t + h₂):
v₀ = −(h₁+h₂)/(h₁h₂)·r₀ + h₂/(h₁(h₂−h₁))·r₁ − h₁/(h₂(h₂−h₁))·r₂ (exacta si r(t) es una parábola).

# Excepciones
- `ErrorException`: si en `t` hay menos de dos LOS o no hay dos instantes posteriores con al menos dos.
"""
function init_state_guess(inputs::KalmanInputs, t::Float64)
    measurements0 = inputs.measurements_by_time[t]
    r0 = triangulate_target_position(inputs, measurements0, t)

    measurement_epochs = sort(collect(keys(inputs.measurements_by_time)))

    valid_times = Float64[]
    valid_positions = SVector{3,Float64}[]

    for tj in measurement_epochs
        tj <= t && continue

        measurements_j = inputs.measurements_by_time[tj]

        if length(measurements_j) >= 2
            push!(valid_times, tj)
            push!(valid_positions, triangulate_target_position(inputs, measurements_j, tj))

            length(valid_times) == 2 && break
        end
    end

    length(valid_times) == 2 ||
        error("Cannot initialize UKF: two later epochs with at least 2 measurements are required.")

    t1, t2 = valid_times
    r1, r2 = valid_positions

    h1 = t1 - t
    h2 = t2 - t

    v0 =
        -(h1 + h2) / (h1 * h2) * r0 +
         h2 / (h1 * (h2 - h1)) * r1 -
         h1 / (h2 * (h2 - h1)) * r2

    println(
        "Initial velocity estimated using quadratic approximation: ",
        "dt1 = ", h1, " s, dt2 = ", h2, " s."
    )

    return vcat(collect(r0), collect(v0))
end

"""
    build_initial_covariance(position_sigma_km, velocity_sigma_km_s) -> Matrix{Float64}

P₀ diagonal 6×6 con las varianzas de posición (km²) y velocidad (km²/s²) a partir
de los σ por eje en ECI.
"""
function build_initial_covariance(position_sigma_km, velocity_sigma_km_s)
    sigmas = vcat(Float64.(position_sigma_km), Float64.(velocity_sigma_km_s))

    return Matrix(Diagonal(sigmas .^ 2))
end

end # module Initialization
