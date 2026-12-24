# =============================================================================
# Outputs.jl
#
# Módulo Outputs: tablas de resultados de la simulación y escritura de sus CSV. Los de la
# cámara (píxeles, estrellas y estado de cada imagen) los escribe CameraSim.
#
# Funciones:
#   build_target_state_df     : target_states.csv, estado verdadero de los objetivos
#   build_observer_state_df   : observer_states.csv, estado de un observador
#   build_los_df              : los_measurements.csv, medidas de dirección
#   build_relative_vectors_df : relative_vectors.csv (relative_geometry, time_index)
#   measurements_by_target    : medidas de un observador, en orden de objetivo
#   export_data_csvs!         : escribe los cuatro
#
# Dependencias: Types, ResultFiles, Transformations (ángulo entre vectores), Attitude (dcm_to_quat), CSV y
# DataFrames.
# =============================================================================

module Outputs

export export_data_csvs!

using ..Types: LOSMeasurement, name_from_key
using ..ResultFiles
using ..Transformations: angle_between_deg
using ..Attitude: dcm_to_quat          # actitud de los objetivos en relative_vectors.csv

using CSV
using DataFrames
using LinearAlgebra
using StaticArrays

# Componente i (1, 2 o 3) de una lista de vectores 3D, como columna
component(vs, i) = [v[i] for v in vs]

"""
    build_target_state_df(data, target_keys) -> DataFrame

Tabla con el estado verdadero (ECI, km y km/s) de todos los objetivos, objetivo
tras objetivo: columnas `t_s`, `target_name`, `r_x_km`…`r_z_km`,
`v_x_km_s`…`v_z_km_s`.

Por qué existe: es `target_states.csv`, la referencia de los objetivos para el Kalman.

# Argumentos
- `data::Dict{Symbol,TrajectoryData}`: trayectorias propagadas.
- `target_keys::Vector{Symbol}`: objetivos, en el orden en que se escriben.

# Devuelve
- `DataFrame`.

# Excepciones
- `KeyError`: si falta la trayectoria de algún objetivo.
"""
function build_target_state_df(data, target_keys)
    trajs = [data[k] for k in target_keys]
    r = vcat(SVector{3,Float64}[], (tr.r for tr in trajs)...)     # posiciones de todos, en orden
    v = vcat(SVector{3,Float64}[], (tr.v for tr in trajs)...)

    return DataFrame(
        t_s = vcat(Float64[], (tr.t for tr in trajs)...),
        target_name = vcat(String[], (fill(name_from_key(k), length(data[k].t)) for k in target_keys)...),
        r_x_km = component(r, 1), r_y_km = component(r, 2), r_z_km = component(r, 3),
        v_x_km_s = component(v, 1), v_y_km_s = component(v, 2), v_z_km_s = component(v, 3)
    )
end

"""
    build_observer_state_df(data, observer_name; has_nav_error) -> DataFrame

Tabla con el estado verdadero del observador (`*_true`) y, si `has_nav_error`, el estado
con error de navegación (`*_meas`, trayectoria `nav_<observador>`; ver `add_propagated_nav_error!` y `add_gnss_nav_error!`). ECI, km y km/s.

Por qué existe: es `observer_states.csv` de cada observador.

# Argumentos
- `data::Dict{Symbol,TrajectoryData}`: trayectorias propagadas.
- `observer_name::Symbol`: observador.
- `has_nav_error::Bool`: añadir las columnas con error de navegación.

# Devuelve
- `DataFrame`.

# Excepciones
- `KeyError`: si `has_nav_error` es `true` y no existe la trayectoria `nav_<observador>`.
"""
function build_observer_state_df(data, observer_name; has_nav_error::Bool)
    traj = data[observer_name]
    df = DataFrame(
        t_s = traj.t,
        r_x_km_true = component(traj.r, 1), r_y_km_true = component(traj.r, 2), r_z_km_true = component(traj.r, 3),
        v_x_km_s_true = component(traj.v, 1), v_y_km_s_true = component(traj.v, 2), v_z_km_s_true = component(traj.v, 3)
    )

    if has_nav_error
        nav = data[Symbol("nav_", String(observer_name))]      # trayectoria con error de navegación
        df.r_x_km_meas = component(nav.r, 1); df.r_y_km_meas = component(nav.r, 2); df.r_z_km_meas = component(nav.r, 3)
        df.v_x_km_s_meas = component(nav.v, 1); df.v_y_km_s_meas = component(nav.v, 2); df.v_z_km_s_meas = component(nav.v, 3)
    end
    return df
end

# Medidas de un observador como pares (objetivo, medida), objetivo tras objetivo en orden alfabético
# (el orden de un Dict depende de cómo se llamen las claves); vacío si no tiene medidas
function measurements_by_target(los_meas, observer_name)
    haskey(los_meas, observer_name) || return Tuple{Symbol,LOSMeasurement}[]
    by_target = sort!(collect(los_meas[observer_name]); by = first)
    return Tuple{Symbol,LOSMeasurement}[(target, m) for (target, list) in by_target for m in list]
end

"""
    build_los_df(los_meas, observer_name; has_nav_error) -> DataFrame

Tabla con las medidas LOS de un observador, objetivo tras objetivo: dirección
verdadera (ECI, unitaria), magnitud y, si `has_nav_error`, la dirección medida con error.

Por qué existe: es `los_measurements.csv` de cada observador, la entrada del Kalman.

# Argumentos
- `los_meas`: medidas de todos los observadores (`camera_sim!`).
- `observer_name::Symbol`: observador.
- `has_nav_error::Bool`: añadir las columnas `los_eci_*_meas`.

# Devuelve
- `DataFrame` (vacío, con las columnas, si el observador no tiene medidas).

# Excepciones
- Ninguna.
"""
function build_los_df(los_meas, observer_name; has_nav_error::Bool)
    pairs = measurements_by_target(los_meas, observer_name)
    measurements = LOSMeasurement[m for (_, m) in pairs]
    dir_true = [m.dir_true for m in measurements]

    df = DataFrame(
        t_s = Float64[m.t for m in measurements],
        target_name = String[name_from_key(target) for (target, _) in pairs],
        los_eci_x_true = component(dir_true, 1), los_eci_y_true = component(dir_true, 2), los_eci_z_true = component(dir_true, 3),
        vmag = Float64[m.vmag for m in measurements]
    )

    if has_nav_error
        dir_meas = [m.dir_meas for m in measurements]
        df.los_eci_x_meas = component(dir_meas, 1); df.los_eci_y_meas = component(dir_meas, 2); df.los_eci_z_meas = component(dir_meas, 3)
    end
    return df
end

"""
    time_index(ts, t) -> Int

Posición del instante `t` (s) en la malla de tiempos `ts` de una trayectoria.

Por qué existe: las medidas LOS guardan el instante, no su índice, y todas las trayectorias
comparten la malla 0:Δt:T.

# Excepciones
- `ErrorException`: si `t` no es un instante de la malla (tolerancia de 1 μs).
"""
function time_index(ts::AbstractVector, t::Real)
    k = findfirst(τ -> abs(τ - t) <= 1e-6, ts)
    k === nothing && error("time_index: t = $t s is not a sample of the trajectory.")
    return k
end

"""
    relative_geometry(r_obs, r_target, C_ci, C_ib_target, u_sun) -> NamedTuple

Geometría relativa observador-objetivo en un instante (Memoria Nagoya, ec. 2.3 y 2.27):

    ρ = r_target - r_obs (ECI),   ρ_c = C_ci ρ (ejes cámara),   d = |ρ|,
    α = arccos(û☉ · (-ρ/d))   (ángulo de fase: Sol y observador vistos desde el objetivo),

y las actitudes del objetivo (C_bi = C_ibᵀ) y de la cámara (C_ci) como cuaterniones (algoritmo de
Markley). Con las dos se obtiene la del objetivo respecto a la cámara (pose): C_cb = C_ci C_ib.

Por qué existe: son las columnas de referencia de `relative_vectors.csv`.

# Argumentos
- `r_obs`, `r_target::AbstractVector`: posiciones del observador y del objetivo en ECI (km).
- `C_ci::AbstractMatrix`: DCM ECI -> cámara del observador.
- `C_ib_target::AbstractMatrix`: DCM cuerpo -> ECI del objetivo (`DCM_b2i`).
- `u_sun::AbstractVector`: dirección unitaria del Sol en ECI (geocéntrica; desde el objetivo
  difiere menos de 0,003° hasta GEO).

# Devuelve
- `(rho_eci, rho_cam, range_km, phase_angle_deg, q_bi, q_ci)`.

# Excepciones
- Ninguna (si los dos puntos coinciden, el ángulo de fase sale `NaN`).
"""
function relative_geometry(r_obs::AbstractVector, r_target::AbstractVector, C_ci::AbstractMatrix,
                           C_ib_target::AbstractMatrix, u_sun::AbstractVector)
    ρ = SVector{3,Float64}(r_target - r_obs)
    d = norm(ρ)
    return (rho_eci = ρ, rho_cam = SVector{3,Float64}(C_ci * ρ), range_km = d,
            phase_angle_deg = angle_between_deg(u_sun, -ρ / d),
            q_bi = dcm_to_quat(C_ib_target'), q_ci = dcm_to_quat(C_ci))
end

"""
    build_relative_vectors_df(los_meas, observer_name, data, geometry; has_nav_error) -> DataFrame

Tabla de vectores relativos observador-objetivo de una cámara: una fila por medida LOS
(instante y objetivo visible), con
- medidas (si `has_nav_error`): dirección con ruido en ejes cámara (`los_cam_*_meas`,
  C_ci û) y en ECI (`los_eci_*_meas`);
- `vmag` (sin ruido) y la dirección del Sol en ECI (`sun_eci_*`);
- referencia verdadera: ρ en ECI y en ejes cámara (km), distancia, ángulo de fase y
  cuaterniones C_bi del objetivo y C_ci de la cámara (escalar primero, `relative_geometry`).

Por qué existe: es `relative_vectors.csv`, la salida sin imágenes para estimar la actitud
(de los objetivos, con su pose o su curva de luz, o del observador) sin cruzar otros CSV.

# Argumentos
- `los_meas`: medidas de todos los observadores (`camera_sim!`).
- `observer_name::Symbol`: observador.
- `data::Dict{Symbol,TrajectoryData}`: trayectorias propagadas.
- `geometry`: `(sun_dir, C_ci, attitude_b2i)`: dirección del Sol, C_ci de cada observador y
  C_ib de cada objetivo, una por instante.
- `has_nav_error::Bool`: añadir las columnas `*_meas`.

# Devuelve
- `DataFrame` (vacío, con las columnas, si el observador no tiene medidas).

# Excepciones
- `ErrorException`: si una medida no cae en la malla de tiempos (`time_index`).
"""
function build_relative_vectors_df(los_meas, observer_name::Symbol, data, geometry; has_nav_error::Bool)
    pairs = measurements_by_target(los_meas, observer_name)
    observer, C_ci = data[observer_name], geometry.C_ci[observer_name]
    time_indices = Int[time_index(observer.t, m.t) for (_, m) in pairs]
    geometries = [relative_geometry(observer.r[k], data[target].r[k], C_ci[k], geometry.attitude_b2i[target][k], geometry.sun_dir[k])
           for ((target, _), k) in zip(pairs, time_indices)]

    df = DataFrame(t_s = Float64[m.t for (_, m) in pairs], target_name = String[name_from_key(target) for (target, _) in pairs])
    if has_nav_error
        u_eci = SVector{3,Float64}[m.dir_meas for (_, m) in pairs]
        u_cam = SVector{3,Float64}[C_ci[k] * u for (k, u) in zip(time_indices, u_eci)]
        df.los_cam_x_meas = component(u_cam, 1); df.los_cam_y_meas = component(u_cam, 2); df.los_cam_z_meas = component(u_cam, 3)
        df.los_eci_x_meas = component(u_eci, 1); df.los_eci_y_meas = component(u_eci, 2); df.los_eci_z_meas = component(u_eci, 3)
    end
    sun = SVector{3,Float64}[geometry.sun_dir[k] for k in time_indices]
    ρ, ρc = SVector{3,Float64}[g.rho_eci for g in geometries], SVector{3,Float64}[g.rho_cam for g in geometries]
    q, qc = SVector{4,Float64}[g.q_bi for g in geometries], SVector{4,Float64}[g.q_ci for g in geometries]
    df.vmag = Float64[m.vmag for (_, m) in pairs]
    df.sun_eci_x = component(sun, 1); df.sun_eci_y = component(sun, 2); df.sun_eci_z = component(sun, 3)
    df.rho_eci_x_km_true = component(ρ, 1); df.rho_eci_y_km_true = component(ρ, 2); df.rho_eci_z_km_true = component(ρ, 3)
    df.rho_cam_x_km_true = component(ρc, 1); df.rho_cam_y_km_true = component(ρc, 2); df.rho_cam_z_km_true = component(ρc, 3)
    df.range_km_true = Float64[g.range_km for g in geometries]
    df.phase_angle_deg_true = Float64[g.phase_angle_deg for g in geometries]
    df.q_bi_eta_true = component(q, 1); df.q_bi_1_true = component(q, 2); df.q_bi_2_true = component(q, 3); df.q_bi_3_true = component(q, 4)
    df.q_ci_eta_true = component(qc, 1); df.q_ci_1_true = component(qc, 2); df.q_ci_2_true = component(qc, 3); df.q_ci_3_true = component(qc, 4)
    return df
end

"""
    export_data_csvs!(data, los_meas, env, geometry; output_root) -> Nothing

Escribe los CSV de la simulación: `target_states.csv` en `output_root` y, por cada observador,
`observer_states.csv`, `los_measurements.csv` y `relative_vectors.csv` en su carpeta
(`?observer_results_dir`).

# Argumentos
- `data`, `los_meas`: trayectorias y medidas LOS de la simulación.
- `env`: configuración leída con `load_config`.
- `geometry`: `(sun_dir, C_ci, attitude_b2i)` (ver `build_relative_vectors_df`).
- `output_root`: carpeta de resultados.

# Devuelve
- `nothing`.
"""
function export_data_csvs!(data, los_meas, env, geometry; output_root=joinpath(@__DIR__, "..", "output"))

    has_nav_error = env.navigation_error_flag

    # Estados verdaderos de los objetivos
    mkpath(output_root)
    target_df = build_target_state_df(data, env.target_keys)
    CSV.write(joinpath(output_root, TARGET_STATES_FILE), target_df; delim=';')

    for observer_name in env.observer_keys
        outdir = observer_results_dir(output_root, name_from_key(observer_name))
        mkpath(outdir)

        state_df = build_observer_state_df(data, observer_name; has_nav_error=has_nav_error)
        CSV.write(joinpath(outdir, OBSERVER_STATES_FILE), state_df; delim=';')

        los_df = build_los_df(los_meas, observer_name; has_nav_error=has_nav_error)
        CSV.write(joinpath(outdir, LOS_MEASUREMENTS_FILE), los_df; delim=';')

        vectors_df = build_relative_vectors_df(los_meas, observer_name, data, geometry; has_nav_error=has_nav_error)
        CSV.write(joinpath(outdir, RELATIVE_VECTORS_FILE), vectors_df; delim=';')
    end

    return nothing
end

end # module Outputs
