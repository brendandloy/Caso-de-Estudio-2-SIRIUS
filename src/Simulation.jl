# =============================================================================
# Simulation.jl
#
# Módulo Simulation: encadena los módulos de SIRIUS para simular un escenario
# completo. Es lo que ejecutan scripts/main.jl, el lanzador de VS Code,
# benchmark.jl y el Monte Carlo de SIRIUS_Estimation.
#
# Flujo de run_simulation (JSON completo -> resultados):
#   1. Configuración (Config.load_config)
#   2. Propagación de órbitas, posiciones de las estaciones, dirección del Sol y error de
#      navegación de los observadores (antes de propagar o en cada instante, según su tipo)
#   3. Objetivos: forma (Geometry), actitud (Attitude) y magnitud vista desde cada
#      observador (Photometry)
#   4. Observadores: actitud, orientación de la cámara y simulación de la cámara (CameraSim)
#   5. Exportación de CSV (Outputs), incluidos los vectores relativos observador-objetivo
#
# Funciones:
#   run_spec                   : spec -> JSON completo (run_config.json) -> simulación
#   run_simulation             : simulación a partir de un JSON completo
#   propagate_scenario         : paso 2
#   show_orbits                : figura 3D de las órbitas (si graphic_display_flag)
#   compute_targets_photometry : paso 3
#   simulate_observers!        : paso 4
#
# Dependencias: todos los módulos de src/, que SIRIUS.jl incluye antes que este.
# =============================================================================

module Simulation

export run_simulation, run_spec

using ..Types: LOSMeasurement, name_from_key
using ..ResultFiles: RUN_CONFIG_FILE
using ..Constants: DATA_DIR
using ..Config: load_config
using ..Ephemeris: load_kernels, sun_dir_eci, ground_station_positions_eci
using ..NavigationError: add_propagated_nav_error!, add_gnss_nav_error!
using ..Outputs: export_data_csvs!
using ..Propagator: propagate
using ..Attitude: bind_attitude, compute_attitude, camera_dcm_history
using ..Geometry: generate_target_model
using ..Photometry: compute_apparent_magnitude
using ..CameraSim: camera_sim!
using ..Visualization: setup_scene, add_orbit!
using ..JSONUtils: read_json
using ..Scenario: generate_config_file

using SPICE: utc2et
using StaticArrays

"""
    run_simulation(cfg_path, output_path) -> Nothing

Simula un escenario a partir de su JSON completo (el `run_config.json` que escribe el generador)
y escribe los resultados en `output_path`: los CSV y, si se piden, los PNG.

Es el punto de entrada común: la llaman `run_spec`, tras generar el JSON, y el Monte Carlo de
`SIRIUS_Estimation`, con los JSON ya hechos.
"""
function run_simulation(cfg_path::AbstractString, output_path::AbstractString)
    t0 = time()
    load_kernels(DATA_DIR)                              # efemérides SPICE (solo la primera vez)

    env = load_config(cfg_path)
    data, sun_dir = propagate_scenario(env)
    env.graphic_display_flag && show_orbits(data)

    photometry_data, target_attitude = compute_targets_photometry(env, data, sun_dir)
    los_data, cam_dcm = simulate_observers!(env, data, photometry_data, sun_dir, output_path)

    geometry = (sun_dir = sun_dir, C_ci = cam_dcm, attitude_b2i = target_attitude)
    export_data_csvs!(data, los_data, env, geometry; output_root = output_path)
    println("Execution time: ", time() - t0, " s")
    return nothing
end

"""
    propagate_scenario(env) -> (Dict{Symbol,TrajectoryData}, Vector{SVector{3,Float64}})

Propaga todas las órbitas del escenario y calcula, en los mismos instantes 0:Δt:T, las
posiciones de las estaciones y la dirección del Sol: todo lo que depende solo del tiempo.

Si `navigation_error_flag`, añade las trayectorias `nav_*` de los observadores con error de
navegación; con el error `"propagated"`, también sus estados iniciales a `env.objects`.

# Devuelve
- `(data, sun_dir)`: trayectorias por nombre (objetivos, observadores, `nav_*` y estaciones;
  ECI, km) y dirección unitaria del Sol en ECI en cada instante.
"""
function propagate_scenario(env)
    duration_s = env.duration_hours * 3600                      # duración (s)
    t_samples = 0.0:env.time_step_s:duration_s                  # misma malla que propagate

    # "propagated": error en el estado inicial, antes de propagar; "gnss": en cada instante, después
    error_type = env.navigation_error_flag ? env.navigation_error_type : "none"
    error_type == "propagated" && add_propagated_nav_error!(env.objects, env.observer_keys, env.observer_position_sigma, env.observer_velocity_sigma, env.noise_rngs)
    data = propagate(env.objects, env.init_epoch, duration_s, env.time_step_s)
    error_type == "gnss" && add_gnss_nav_error!(data, env.observer_keys, env.observer_position_sigma, env.observer_velocity_sigma, env.noise_rngs)

    merge!(data, ground_station_positions_eci(env.stations_llh, env.init_epoch, t_samples))
    sun_dir = sun_dir_eci.(Ref(utc2et(env.init_epoch)), t_samples)
    return data, sun_dir
end

"""
    show_orbits(data) -> Nothing

Muestra en una figura 3D (GLMakie) las órbitas propagadas, sin las que llevan error de
navegación (`nav_*`). Solo se usa con `graphic_display_flag`; necesita pantalla.
"""
function show_orbits(data)
    fig, ax = setup_scene()
    for (name, traj) in data
        startswith(String(name), "nav_") && continue           # mismas órbitas con error de navegación
        add_orbit!(ax, traj.r, String(name))
    end
    display(fig)
    return nothing
end

"""
    compute_targets_photometry(env, data, sun_dir) -> (Dict, Dict)

Todo lo que depende de los objetivos, antes de simular las cámaras: de cada uno genera su modelo
fotométrico (bloque `shape`), su actitud (bloque `attitude`) y su magnitud aparente vista desde
cada observador.

# Devuelve
- `photometry_data`: `Dict` (observador, objetivo) -> salida de `compute_apparent_magnitude`.
- `target_attitude`: `Dict` objetivo -> su C_ib (cuerpo -> ECI) en cada instante, para
  `relative_vectors.csv`.
"""
function compute_targets_photometry(env, data, sun_dir)
    photometry_data = Dict{Tuple{Symbol,Symbol}, NamedTuple}()
    target_attitude = Dict{Symbol, AbstractVector}()
    no_context = (camera_mount = nothing, target_names = nothing, trajectories = nothing)

    for target_name in env.target_keys
        target_model = generate_target_model(env.target_shape[target_name])  # malla, áreas y ópticas
        spec = bind_attitude(env.target_attitude[target_name], no_context)  # los objetivos no tienen cámara
        attitude = compute_attitude(spec, data[target_name], sun_dir)
        target_attitude[target_name] = attitude.DCM_b2i

        # Magnitud vista desde cada observador
        for observer_name in env.observer_keys
            photometry_data[(observer_name, target_name)] = compute_apparent_magnitude(
                data[observer_name], data[target_name], sun_dir, target_model, env.photometry_config, attitude.DCM_b2i)
        end
    end
    return photometry_data, target_attitude
end

"""
    simulate_observers!(env, data, photometry_data, sun_dir, output_path) -> (Dict, Dict)

Para cada observador, calcula la actitud del satélite y la orientación de su cámara
(C_ci = C_cb · C_bi) y simula la cámara (`?camera_sim!`), que escribe sus resultados y da las
medidas LOS. Necesita las trayectorias de los objetivos por el modo `tracking`.

# Devuelve
- `los_data`: medidas LOS por observador y objetivo.
- `cam_dcm`: C_ci (ECI -> cámara) de cada observador en cada instante, para
  `relative_vectors.csv`.
"""
function simulate_observers!(env, data, photometry_data, sun_dir, output_path)
    los_data = Dict{Symbol, Dict{Symbol, Vector{LOSMeasurement}}}()
    cam_dcm = Dict{Symbol, AbstractVector}()

    # Trayectorias de los objetivos por su nombre del JSON (sin prefijo), para el modo "tracking"
    target_trajs = Dict(name_from_key(k) => data[k] for k in env.target_keys)

    for observer_name in env.observer_keys
        C_cb = env.observer_mount[observer_name]                   # montaje de la cámara (cuerpo -> cámara)
        context = (camera_mount = C_cb, target_names = keys(target_trajs), trajectories = target_trajs)
        spec = bind_attitude(env.observer_attitude[observer_name], context)
        C_ci = camera_dcm_history(C_cb, compute_attitude(spec, data[observer_name], sun_dir))  # ECI -> cámara
        cam_dcm[observer_name] = C_ci
        camera_sim!(data, los_data, photometry_data, C_ci, sun_dir, observer_name, env.target_keys, output_path, env.camera_config,
                    env.noise_rngs[observer_name])
    end
    return los_data, cam_dcm
end

"""
    run_spec(spec_path, output_path=nothing) -> Nothing

Ejecuta la simulación completa a partir de una spec escrita a mano: genera el JSON completo,
`run_config.json`, en la carpeta de resultados (por defecto `output/<nombre de la spec>/`) y
simula con él. Así cada resultado guarda la configuración y las semillas con las que se obtuvo.

Da error si el archivo no existe, no es una spec (p. ej. un `run_config.json`) o no es válida.

# Ejemplo
```julia
run_spec("config/specs/ejemplo_actitud.json")
```
"""
function run_spec(spec_path::AbstractString, output_path::Union{AbstractString,Nothing} = nothing)
    spec_path = abspath(spec_path)
    name = splitext(basename(spec_path))[1]                # nombre de la spec, sin .json
    root = normpath(joinpath(@__DIR__, ".."))              # raíz del repositorio

    # Sin carpeta indicada: una por escenario, para no mezclar resultados de specs distintas
    output_path === nothing && (output_path = joinpath(root, "output", name))

    # Un JSON completo tiene los elementos (SMA...) en cada objetivo; una spec tiene "orbit"/"pattern"
    spec = read_json(spec_path)
    targets = get(spec, "targets", Dict{String,Any}())
    any(o -> o isa AbstractDict && haskey(o, "SMA"), values(targets)) && error(
        "'$spec_path' is a full scenario JSON, not a spec. Pass the spec from config/specs/ " *
        "(or call run_simulation(path, output_path) to simulate a full JSON).")

    # 1. Spec -> JSON completo, en la carpeta de resultados
    output_path = normpath(abspath(output_path))
    cfg_path = joinpath(output_path, RUN_CONFIG_FILE)
    generate_config_file(spec_path, cfg_path)

    # 2. Simulación con el JSON generado
    run_simulation(cfg_path, output_path)
    return nothing
end

end # module Simulation
