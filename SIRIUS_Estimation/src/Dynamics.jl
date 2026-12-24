# =============================================================================
# Dynamics.jl
#
# Dinámica orbital del filtro: propagación de un estado en un intervalo (la f(x)
# del UKF) y ruido de proceso Q. Usa las constantes, el ángulo de rotación
# terrestre, los coeficientes EGM2008 y la aceleración de los armónicos de
# SIRIUS (Constants, Transformations, Propagator), en lugar de copias propias.
# Trasladado de scripts/Kalman_RSO.jl; la dinámica incluye los armónicos. El
# modelo de fuerzas y el integrador son los mismos para cualquier juego de
# variables del estado (módulo OrbitStates).
#
# Tipos: PropagationModel
# Funciones:
#   build_propagation_model        : coeficientes y θ₀ a partir de la fecha inicial
#   orbit_dynamics                 : ds/dt con el modelo de fuerzas del filtro
#   solve_orbit                    : integra la órbita con Vern9 y la guarda en los instantes pedidos
#   propagate_state                : s(t) -> s(t + Δt)
#   propagate_positions            : posiciones de una órbita en una lista de instantes
#   build_process_noise_covariance : Q de aceleración de ruido blanco discreto
#
# Convenio: la dinámica es la misma que la de la simulación de SIRIUS (dos
# cuerpos más armónicos EGM2008 hasta grado 4), para que el filtro no tenga
# error de modelo frente a la verdad.
# Unidades: km, km/s, s; ECI. El tiempo t se cuenta desde la fecha inicial de la
# simulación de SIRIUS (init_epoch de kalman_config.json).
# Dependencias: SIRIUS, OrbitStates, DifferentialEquations, Dates, LinearAlgebra, StaticArrays.
# =============================================================================

module Dynamics

export PropagationModel, build_propagation_model, propagate_state, propagate_positions, build_process_noise_covariance

using Dates
using DifferentialEquations
using LinearAlgebra
using StaticArrays
using SIRIUS.Parameters: PROPAGATOR_RELTOL, PROPAGATOR_ABSTOL
using SIRIUS.Parameters: PROPAGATOR_INITIAL_STEP_S, PROPAGATOR_MIN_STEP_S, PROPAGATOR_MAX_STEP_S
using SIRIUS.Transformations: initial_earth_rotation_angle
using SIRIUS.Propagator: load_gravity_coefficients, accel_earth_perturbations
using ..OrbitStates

"""
    PropagationModel(C, S, theta0)

Lo que necesita `propagate_state`: coeficientes no normalizados `C`, `S`
(índice `[n+1, m+1]`, ver `?load_gravity_coefficients`) y ángulo de rotación terrestre en
la fecha inicial `theta0` (rad). Con `C = S = 0` la dinámica es de dos cuerpos.
"""
struct PropagationModel
    C::Matrix{Float64}
    S::Matrix{Float64}
    theta0::Float64
end

"""
    build_propagation_model(init_epoch) -> PropagationModel

Modelo de propagación del filtro para una simulación que empieza en `init_epoch`
(UTC): coeficientes EGM2008 hasta grado 4 y θ₀ de esa fecha.
"""
function build_propagation_model(init_epoch::DateTime)
    C, S = load_gravity_coefficients()
    theta0 = initial_earth_rotation_angle(datetime2julian(init_epoch))
    return PropagationModel(C, S, theta0)
end

"""
    orbit_dynamics(state_type, s, t, model) -> Vector{Float64}

Derivada temporal del estado `s`, en las variables de `state_type`, en el instante
`t` (s desde la fecha inicial): dos cuerpos más los armónicos (M&G (2000) ec. 3.27–3.33).

Por qué existe: junta el modelo de fuerzas, común a todas las variables, con las
ecuaciones de movimiento de cada una (`?state_derivative`).
"""
function orbit_dynamics(state_type::OrbitStateType, s::AbstractVector{Float64}, t::Float64, model::PropagationModel)
    x = to_cartesian(state_type, s)    # los armónicos dependen de la posición
    r = SVector{3,Float64}(x[1], x[2], x[3])
    a_pert = accel_earth_perturbations(r, t, model.C, model.S, model.theta0)
    return state_derivative(state_type, s, a_pert)
end

"""
    solve_orbit(state_type, s, t_start, t_out, model) -> Vector{Vector{Float64}}

Integra `orbit_dynamics` desde el estado `s` en `t_start` (s desde la fecha inicial) y
devuelve el estado en los instantes `t_out` (s desde `t_start`, crecientes).

Por qué existe: un solo integrador para `propagate_state` y `propagate_positions`.

Integrador Vern9 con las tolerancias y los pasos del propagador de SIRIUS (`PROPAGATOR_*`,
en `src/Parameters.jl`), sin que el paso supere la duración.
"""
function solve_orbit(state_type::OrbitStateType, s::Vector{Float64}, t_start::Float64, t_out::Vector{Float64},
                     model::PropagationModel)
    duration = t_out[end]
    dynamics(u, p, τ) = orbit_dynamics(state_type, u, t_start + τ, model)

    prob = ODEProblem(dynamics, s, (0.0, duration))
    sol = solve(prob, Vern9();
        reltol = PROPAGATOR_RELTOL,
        abstol = PROPAGATOR_ABSTOL,
        dt = min(PROPAGATOR_INITIAL_STEP_S, duration),
        dtmin = PROPAGATOR_MIN_STEP_S,
        dtmax = min(PROPAGATOR_MAX_STEP_S, duration),
        maxiters = 1e7,
        adaptive = true,
        dense = false,
        saveat = t_out,
        save_everystep = false
    )
    return sol.u
end

"""
    propagate_state(state_type, s, t_current, dt, model) -> Vector{Float64}

Propaga el estado `s`, en las variables de `state_type` (`?OrbitStateType`), desde
`t_current` hasta `t_current + dt` (s desde la fecha inicial) con `orbit_dynamics`:
la misma dinámica que `propagate` de SIRIUS. Devuelve el estado en las mismas variables.

Por qué existe: es la dinámica f(s) que aplica el UKF a cada punto sigma (integrador: `?solve_orbit`).

# Ejemplo
```julia
model = build_propagation_model(init_epoch)
x1 = propagate_state(Cartesian(), [r; v], 0.0, 60.0, model)    # km y km/s, ECI
```
"""
function propagate_state(state_type::OrbitStateType, s::Vector{Float64}, t_current::Float64, dt::Float64,
                         model::PropagationModel)
    return Vector{Float64}(solve_orbit(state_type, s, t_current, [dt], model)[end])
end

"""
    propagate_positions(x0, t_samples, model) -> Vector{SVector{3,Float64}}

Posiciones (km, ECI) en los instantes `t_samples` (s desde la fecha inicial, crecientes)
de la órbita que en `t_samples[1]` tiene el estado `x0 = [r; v]` (km y km/s).

Por qué existe: propaga una órbita entera de una vez, mucho más rápido que llamar a
`propagate_state` en cada paso.
"""
function propagate_positions(x0::Vector{Float64}, t_samples::Vector{Float64}, model::PropagationModel)
    t_start = t_samples[1]
    states = solve_orbit(Cartesian(), x0, t_start, t_samples .- t_start, model)
    return [SVector{3,Float64}(x[1], x[2], x[3]) for x in states]
end

"""
    build_process_noise_covariance(dt, accel_sigma_km_s2) -> Matrix{Float64}

Ruido de proceso Q (6×6) en un paso `dt` (s) para una aceleración aleatoria
constante en el paso, de σ por eje `accel_sigma_km_s2` (km/s², ECI): por eje,
Q = σ²·[Δt⁴/4  Δt³/2; Δt³/2  Δt²] (posición, velocidad). Con σ = 0, Q = 0.

Por qué existe: representa las aceleraciones que la dinámica del filtro no
modela. Bar-Shalom et al. (2001), cap. 6 (aceleración de ruido blanco discreto).
"""
function build_process_noise_covariance(dt::Float64, accel_sigma_km_s2)
    sigma_a = Float64.(accel_sigma_km_s2)

    Q = zeros(6, 6)

    for i in 1:3
        q = sigma_a[i]^2

        Q[i, i] = q * dt^4 / 4.0
        Q[i, i + 3] = q * dt^3 / 2.0
        Q[i + 3, i] = q * dt^3 / 2.0
        Q[i + 3, i + 3] = q * dt^2
    end

    return Q
end

end # module Dynamics
