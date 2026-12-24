module Propagator

# =============================================================================
# Módulo Propagator
#
# Propagación de las órbitas con gravedad central y armónicos del campo terrestre hasta grado y
# orden 4 (EGM2008). Integra en ECI con el método Vern9 de paso adaptativo. No incluye arrastre
# atmosférico, presión de radiación solar ni la atracción del Sol y la Luna.
#
# Funciones:
#   propagate                   : trayectorias de todos los objetos (propagate_object, una)
#   accel_earth_perturbations   : aceleración de los armónicos (harmonic_functions, harmonic_acceleration)
#   load_gravity_coefficients   : coeficientes C_nm y S_nm sin normalizar
#
# Dependencias: Constants, Parameters (tolerancias y pasos del integrador), Transformations
# (rotación terrestre), Types y DifferentialEquations.
# =============================================================================

export propagate
export load_gravity_coefficients, accel_earth_perturbations  # también los usa SIRIUS_Estimation (dinámica del filtro)

using ..Constants
using ..Parameters: PROPAGATOR_RELTOL, PROPAGATOR_ABSTOL   # tolerancias del integrador (parámetros maestros)
using ..Parameters: PROPAGATOR_INITIAL_STEP_S, PROPAGATOR_MIN_STEP_S, PROPAGATOR_MAX_STEP_S   # pasos del integrador
using ..Transformations
using ..Types

using DifferentialEquations
using StaticArrays
using LinearAlgebra
using Dates

"""
    load_gravity_coefficients() -> (C, S)

Coeficientes C_nm y S_nm del campo gravitatorio terrestre (EGM2008) hasta grado y orden 4, sin
normalizar. El índice empieza en 1: C_nm está en `C[n+1, m+1]`.
"""
function load_gravity_coefficients()

    # Tablas de 5 × 5: grado y orden de 0 a 4
    C = zeros(5, 5)
    S = zeros(5, 5)

    # --- Coeficientes Cnm ---
    C_vals = [
        (2, 0, -1.0826261739e-03),
        (2, 1, -2.6673947524e-10),  (2, 2,  1.5746153257e-06),
        (3, 0,  2.5324105186e-06),  (3, 1,  2.1931496313e-06),
        (3, 2,  3.0904390039e-07),  (3, 3,  1.0058351341e-07),
        (4, 0,  1.6198975999e-06),  (4, 1, -5.0864356044e-07),
        (4, 2,  7.8374545740e-08),  (4, 3,  5.9215017764e-08),
        (4, 4, -3.9832042487e-09)
    ]

    # --- Coeficientes Snm ---
    S_vals = [
        (2, 0,  0.0000000000e+00),
        (2, 1,  1.7872706485e-09),  (2, 2, -9.0387278920e-07),
        (3, 0,  0.0000000000e+00),  (3, 1,  2.6808708940e-07),
        (3, 2, -2.1143062093e-07),  (3, 3,  1.9722158184e-07),
        (4, 0,  0.0000000000e+00),  (4, 1, -4.4926543214e-07),
        (4, 2,  1.4813503725e-07),  (4, 3, -1.2009461262e-08),
        (4, 4,  6.5246728719e-09)
    ]


   # --- Cargar valores en las matrices ---
    for (n, m, val) in C_vals
        C[n+1, m+1] = val
    end
    for (n, m, val) in S_vals
        S[n+1, m+1] = val
    end

    return C, S
end


"""
    accel_earth_perturbations(r_eci, t, C, S, θ₀; Nmax=size(C, 1) - 1) -> SVector{3,Float64}

Aceleración perturbadora (km/s², ECI) del campo gravitatorio terrestre: armónicos de grado 2 a
`Nmax`, sin el término central μ/r² (Montenbruck y Gill, 2000, ec. 3.27–3.33). Es la parte no
kepleriana de la dinámica que integra `propagate`.

La posición se rota a ECEF con el ángulo de rotación terrestre, se evalúa allí y se vuelve a
ECI.

# Argumentos
- `r_eci`: posición en ECI (km); `t`: tiempo desde la época inicial (s).
- `C`, `S`: coeficientes no normalizados, índice `[n+1, m+1]` (`load_gravity_coefficients`).
- `θ₀`: ángulo de rotación terrestre en la época inicial (rad, `initial_earth_rotation_angle`).
- `Nmax`: grado máximo; por defecto, el de la tabla `C`, `S`. Si se añaden coeficientes de más
  grado, se usan sin cambiar nada más.
"""
function accel_earth_perturbations(r_eci::SVector{3,Float64}, t::Float64, C, S, θ₀; Nmax::Int = size(C, 1) - 1)
    U = elementary_dcm(3, earth_rotation_angle(θ₀, t))   # ECI -> ECEF
    r_ecef = U * r_eci
    V, W = harmonic_functions(r_ecef, Nmax + 1)          # la aceleración de grado n usa V, W de grado n+1
    return U' * harmonic_acceleration(V, W, C, S, Nmax)  # ECEF -> ECI
end

"""
    harmonic_functions(r_ecef, n_max) -> (V, W)

Funciones V_nm y W_nm del potencial terrestre en `r_ecef` (km, ECEF) hasta grado y orden
`n_max`, con las recursiones de Montenbruck y Gill (2000), ec. 3.29–3.31. V_nm está en
`V[n+1, m+1]`; los términos con m > n valen 0.
"""
function harmonic_functions(r_ecef::SVector{3,Float64}, n_max::Int)
    x, y, z = r_ecef
    r2 = x^2 + y^2 + z^2

    # Factores que se repiten en las recursiones
    xR_r2 = x * R_EARTH / r2
    yR_r2 = y * R_EARTH / r2
    zR_r2 = z * R_EARTH / r2
    R2_r2 = (R_EARTH^2) / r2

    V = zeros(n_max + 1, n_max + 1)
    W = zeros(n_max + 1, n_max + 1)
    V[1, 1] = R_EARTH / sqrt(r2)                         # V00 (ec. 3.31); W00 = 0

    for m in 0:n_max
        # Diagonal V_mm, W_mm a partir de la anterior (ec. 3.29)
        if m > 0
            V[m+1, m+1] = (2m - 1) * (xR_r2 * V[m, m] - yR_r2 * W[m, m])
            W[m+1, m+1] = (2m - 1) * (xR_r2 * W[m, m] + yR_r2 * V[m, m])
        end

        # Resto de la columna, n > m (ec. 3.30); para n = m+1 el segundo término es nulo
        for n in (m + 1):n_max
            num1 = (2n - 1) / (n - m)
            num2 = (n + m - 1) / (n - m)
            V_prev, W_prev = n > m + 1 ? (V[n-1, m+1], W[n-1, m+1]) : (0.0, 0.0)
            V[n+1, m+1] = num1 * zR_r2 * V[n, m+1] - num2 * R2_r2 * V_prev
            W[n+1, m+1] = num1 * zR_r2 * W[n, m+1] - num2 * R2_r2 * W_prev
        end
    end
    return V, W
end

"""
    harmonic_acceleration(V, W, C, S, Nmax) -> SVector{3,Float64}

Aceleración (km/s², ECEF) de los armónicos de grado 2 a `Nmax`, a partir de V_nm y W_nm
hasta grado `Nmax + 1` (Montenbruck y Gill, 2000, ec. 3.33).
"""
function harmonic_acceleration(V, W, C, S, Nmax::Int)
    gm_R2 = MU_EARTH / (R_EARTH^2)
    ax = ay = az = 0.0

    for n in 2:Nmax, m in 0:n
        Cnm, Snm = C[n+1, m+1], S[n+1, m+1]

        if m == 0
            ax += gm_R2 * (-Cnm * V[n+2, 2])             # V_{n+1,1}
            ay += gm_R2 * (-Cnm * W[n+2, 2])             # W_{n+1,1}
        else
            factorial_ratio = (n - m + 2) * (n - m + 1)  # (n-m+2)! / (n-m)!
            ax += gm_R2 * 0.5 * (
                -Cnm * V[n+2, m+2] - Snm * W[n+2, m+2] +       # términos de orden m+1
                factorial_ratio * (Cnm * V[n+2, m] + Snm * W[n+2, m])  # términos de orden m-1
            )
            ay += gm_R2 * 0.5 * (
                -Cnm * W[n+2, m+2] + Snm * V[n+2, m+2] +
                factorial_ratio * (-Cnm * W[n+2, m] + Snm * V[n+2, m])
            )
        end

        az += gm_R2 * (n - m + 1) * (-Cnm * V[n+2, m+1] - Snm * W[n+2, m+1])   # igual para todo m
    end
    return SVector(ax, ay, az)
end


"""
    propagate(initial_states, start_time, sim_time, Δt_out) -> Dict{Symbol,TrajectoryData}

Propaga cada objeto de `initial_states` (estado inicial en ECI, km y km/s) desde `start_time`
(`DateTime`, UTC) durante `sim_time` (s), y guarda su estado cada `Δt_out` (s).

Modelo: gravedad central más los armónicos hasta grado 4 (`?accel_earth_perturbations`).
"""
function propagate(initial_states::Dict{Symbol, State}, start_time, sim_time, Δt_out)
    θ₀ = initial_earth_rotation_angle(datetime2julian(start_time))
    C, S = load_gravity_coefficients()

    # Misma malla de salida que la dirección del Sol y las estaciones (propagate_scenario)
    t_samples = collect(0.0:Δt_out:sim_time)

    results = Dict{Symbol, TrajectoryData}()
    for (name, state) in initial_states
        println("Propagating $name...")
        results[name] = propagate_object(state, t_samples, C, S, θ₀)
    end
    return results
end

# Trayectoria de un objeto en los instantes `t_samples` (s desde la época inicial, desde 0)
function propagate_object(state::State, t_samples::Vector{Float64}, C, S, θ₀)
    # Ecuaciones del movimiento: gravedad central y armónicos. El integrador exige el argumento p
    function dynamics(u, p, t)
        r, v = SVector{3}(u[1:3]), SVector{3}(u[4:6])
        a_central = -MU_EARTH / norm(r)^3 * r
        return vcat(v, a_central + accel_earth_perturbations(r, t, C, S, θ₀))
    end

    prob = ODEProblem(dynamics, vcat(state.r, state.v), (0.0, t_samples[end]))
    sol = solve(prob, Vern9();
        reltol = PROPAGATOR_RELTOL,
        abstol = PROPAGATOR_ABSTOL,
        dt = PROPAGATOR_INITIAL_STEP_S,
        dtmin = PROPAGATOR_MIN_STEP_S,
        dtmax = PROPAGATOR_MAX_STEP_S,
        maxiters = 1e7,
        adaptive = true,
        dense = false,
        saveat = t_samples,         # solo estos instantes: con un paso escalar añadiría el final
        save_everystep = false
    )
    return TrajectoryData([SVector{3}(u[1:3]) for u in sol.u], [SVector{3}(u[4:6]) for u in sol.u], sol.t)
end

end