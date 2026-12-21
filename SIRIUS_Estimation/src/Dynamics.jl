# =============================================================================
# Dynamics.jl
#
# Dinámica orbital del filtro: propagación de un estado en un intervalo (la f(x)
# del UKF) y ruido de proceso Q. Usa las constantes, el ángulo de rotación
# terrestre, los coeficientes EGM2008 y la aceleración de los armónicos de
# SIRIUS (Constants, Transformations, Propagator), en lugar de copias propias.
# Trasladado de scripts/Kalman_RSO.jl sin cambiar las fórmulas.
#
# Tipos: PropagationModel
# Funciones:
#   build_propagation_model        : coeficientes y θ₀ a partir de la fecha inicial
#   propagate_state                : x(t) -> x(t + Δt) con Vern9
#   build_process_noise_covariance : Q de aceleración de ruido blanco discreto
#
# Convenio: con has_harmonics = false (por defecto, como el script) la dinámica
# es de dos cuerpos; con true se suman los armónicos hasta grado 4 de SIRIUS.
# Unidades: km, km/s, s; ECI. El tiempo t se cuenta desde la fecha inicial de la
# simulación de SIRIUS (init_date de kalman_config.json).
# Dependencias: SIRIUS, DifferentialEquations, Dates, LinearAlgebra, StaticArrays.
# =============================================================================

module Dynamics

export PropagationModel, build_propagation_model, propagate_state, build_process_noise_covariance

using Dates
using DifferentialEquations
using LinearAlgebra
using StaticArrays
using SIRIUS.Constants: MU_EARTH
using SIRIUS.Parameters: PROPAGATOR_RELTOL, PROPAGATOR_ABSTOL
using SIRIUS.Transformations: theta0_from_utc
using SIRIUS.Propagator: load_coefs_n4, accel_earth_perturbations

"""
    PropagationModel(C, S, theta0, has_harmonics)

Lo que necesita `propagate_state`: coeficientes no normalizados `C`, `S`
(índice `[n+1, m+1]`, ver `?load_coefs_n4`), ángulo de rotación terrestre en la
fecha inicial `theta0` (rad) y si se suman los armónicos.
"""
struct PropagationModel
    C::Matrix{Float64}
    S::Matrix{Float64}
    theta0::Float64
    has_harmonics::Bool
end

"""
    build_propagation_model(init_date; has_harmonics = false) -> PropagationModel

Modelo de propagación del filtro para una simulación que empieza en `init_date`
(UTC): coeficientes EGM2008 hasta grado 4 y θ₀ de esa fecha.
"""
function build_propagation_model(init_date::DateTime; has_harmonics::Bool = false)
    C, S = load_coefs_n4()
    theta0 = theta0_from_utc(datetime2julian(init_date))
    return PropagationModel(C, S, theta0, has_harmonics)
end

"""
    propagate_state(x, t_current, dt, model) -> Vector{Float64}

Propaga el estado `x = [r; v]` (km, km/s, ECI) desde `t_current` hasta
`t_current + dt` (s desde la fecha inicial) integrando r̈ = −μ r/r³ y, si
`model.has_harmonics`, la aceleración de los armónicos (M&G (2000) ec. 3.27–3.33).

Por qué existe: es la dinámica f(x) que aplica el UKF a cada punto sigma.

Integrador Vern9 con las tolerancias del propagador de SIRIUS
(`PROPAGATOR_RELTOL`, `PROPAGATOR_ABSTOL`) y paso máximo `min(2700, dt)` s.
"""
function propagate_state(x::Vector{Float64}, t_current::Float64, dt::Float64, model::PropagationModel)
    u0 = x[1:6]

    function dynamics(u, p, τ)
        r = SVector{3,Float64}(u[1], u[2], u[3])
        v = SVector{3,Float64}(u[4], u[5], u[6])

        a = -MU_EARTH / norm(r)^3 * r
        if model.has_harmonics
            a += accel_earth_perturbations(r, t_current + τ, model.C, model.S, model.theta0)
        end

        return vcat(collect(v), collect(a))
    end

    prob = ODEProblem(dynamics, u0, (0.0, dt))
    sol = solve(prob, Vern9();
        reltol = PROPAGATOR_RELTOL,
        abstol = PROPAGATOR_ABSTOL,
        dt = min(60.0, dt),          # paso inicial (s)
        dtmin = 1e-3,
        dtmax = min(2700.0, dt),
        maxiters = 1e7,
        adaptive = true,
        dense = false,
        saveat = [dt],               # solo el instante final
        save_everystep = false
    )

    return Vector{Float64}(sol.u[end])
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
