# =============================================================================
# Config.jl
#
# Módulo Config: lee el JSON completo de un escenario y lo convierte en lo que necesita la
# simulación, con los tipos ya comprobados. También lee los argumentos de scripts/main.jl.
#
# Funciones:
#   parse_arguments                       : argumentos de la línea de comandos
#   load_config                           : JSON completo -> configuración de la simulación
#   camera_settings, parse_targets!,
#   parse_observers!                      : lectura de cada sección
#   print_config_summary                  : resumen en la terminal
#
# Dependencias: Types, Transformations, Attitude, Geometry, CameraSim (lectura de sus bloques),
# NavigationError y JSON3.
# =============================================================================

module Config

export parse_arguments, load_config

using ..Types: GroundStationLLH, State, to_target_key, to_observer_key
using ..Transformations: kepler_to_cartesian
using ..Attitude: AttitudeSpec, parse_member_attitude    # lectura del bloque "attitude" de cada miembro
using ..Attitude: camera_mount_block, parse_camera_mount # montaje de la cámara de cada observador (C_cb)
using ..Geometry: ShapeSpec, parse_member_shape          # lectura del bloque "shape" de cada objetivo
using ..CameraSim: camera_intrinsics, sensor_fov_deg, sun_exclusion_deg   # lectura de camera_config
using ..NavigationError: check_navigation_error_type, observer_noise_rngs

using Dates
using JSON3
using StaticArrays

"""
    parse_arguments(args=ARGS) -> NamedTuple

Lee los argumentos de `scripts/main.jl`: la spec es obligatoria y la carpeta de
resultados, opcional.

# Argumentos
- `args`: `[spec.json]` o `[spec.json, output_path]`.

# Devuelve
- `(spec_path, output_path)`: rutas absolutas; sin `output_path`, `nothing` (main.jl usa entonces
  `output/<nombre de la spec>/`).

# Excepciones
- `ErrorException`: si no hay argumentos o hay más de dos (el mensaje indica el uso).

# Ejemplo
```julia
parse_arguments(["config/specs/ejemplo_leo.json"])     # output_path = nothing -> output/ejemplo_leo/
```
"""
function parse_arguments(args = ARGS)
    # La spec es obligatoria: así siempre queda claro qué escenario se simula
    1 <= length(args) <= 2 || error(
        "Usage: julia --project=. scripts/main.jl <spec.json> [<output_path>]"
    )

    return (
        spec_path   = abspath(args[1]),
        output_path = length(args) == 2 ? abspath(args[2]) : nothing
    )
end

"""
    load_config(path) -> NamedTuple

Lee el JSON completo de un escenario (el que escribe el generador) y lo convierte
en lo que necesita la simulación: estados iniciales en ECI, actitud, forma y
montaje de la cámara de cada miembro, estaciones y configuración de cámara y
fotometría. Imprime un resumen.

Por qué existe: es el único punto en el que el simulador lee el JSON; el resto de
módulos trabaja con los tipos ya validados.

# Argumentos
- `path::AbstractString`: JSON completo (normalmente el `run_config.json` de unos resultados).

# Devuelve
- `NamedTuple` con los tiempos (`duration_hours`, `time_step_s`,
  `init_epoch`), los flags, `navigation_error_type`, `camera_config`, `photometry_config`, `objects`
  (estado inicial de cada miembro), `target_keys`, `target_attitude`, `target_shape`,
  `observer_keys`, `observer_attitude`, `observer_mount`, `observer_position_sigma`, `observer_velocity_sigma`,
  `noise_rngs` (`observer_noise_rngs`) y `stations_llh`.

# Excepciones
- Las de JSON3 (JSON mal formado) y las de validación de cada bloque
  (`parse_member_attitude`, `parse_member_shape`, `parse_camera_mount`).
- `ErrorException`: si `navigation_error_type` no es uno de `NAVIGATION_ERROR_TYPES`.
"""
function load_config(path::AbstractString)

    # Se lee el texto en memoria: JSON3.read(path) mapea el archivo (mmap) y, mientras la sesión
    # de Julia siga abierta, Windows no deja sobrescribirlo (p. ej. al regenerar la spec)
    cfg = JSON3.read(read(path, String))

    objects = Dict{Symbol, State}()                 # estado inicial de objetivos y observadores (ECI)
    targets = parse_targets!(objects, cfg.targets)
    observers = parse_observers!(objects, cfg.observers)
    stations_llh = Dict{Symbol, GroundStationLLH}(
        Symbol(name) => GroundStationLLH(s.lat, s.lon, s.h) for (name, s) in cfg.stations_llh)

    env = (
        duration_hours         = cfg.duration_hours,
        time_step_s = cfg.time_step_s,
        init_epoch             = DateTime(cfg.init_epoch),
        navigation_error_flag  = cfg.navigation_error_flag,
        navigation_error_type  = check_navigation_error_type(cfg.navigation_error_type),
        graphic_display_flag   = cfg.graphic_display_flag,
        camera_config          = camera_settings(cfg),
        photometry_config      = cfg.photometry_config,
        objects                = objects,
        observer_attitude           = observers.attitude,
        observer_mount              = observers.mount,
        observer_position_sigma          = observers.pos_sigma,
        observer_velocity_sigma          = observers.vel_sigma,
        observer_keys               = observers.keys,
        noise_rngs             = observer_noise_rngs(cfg.noise_seed, observers.keys),
        target_keys               = targets.keys,
        target_attitude           = targets.attitude,
        target_shape              = targets.shape,
        stations_llh           = stations_llh
    )
    print_config_summary(env)
    return env
end

# camera_config del JSON, sus intrínsecos y su exclusión solar ya validados y los flags que usa la
# cámara (en la raíz del JSON)
camera_settings(cfg) = merge(NamedTuple(cfg.camera_config), (
    intrinsics                       = camera_intrinsics(cfg.camera_config),
    sun_exclusion_deg                = sun_exclusion_deg(cfg.camera_config),
    star_csv_flag                    = Bool(cfg.star_csv_flag),
    navigation_error_flag            = Bool(cfg.navigation_error_flag),
    ignore_fov_for_measurements_flag = Bool(cfg.ignore_fov_for_measurements_flag),
    image_generation_flag            = Bool(cfg.image_generation_flag)))

"""
    parse_targets!(objects, entries) -> NamedTuple

Lee la sección `targets` del JSON: añade a `objects` el estado inicial de cada
objetivo (clave `target_<nombre>`) y valida sus bloques `attitude` y `shape`.

Por qué existe: separa la lectura de cada sección de `load_config`.

# Argumentos
- `objects::Dict{Symbol,State}`: estados iniciales; se modifica.
- `entries`: sección `targets` del JSON (JSON3).

# Devuelve
- `(keys, attitude, shape)`: claves en el orden del JSON y `Dict` clave -> `AttitudeSpec` / `ShapeSpec`.

# Excepciones
- Las de `parse_member_attitude` y `parse_member_shape` (bloques ausentes o no válidos).
"""
function parse_targets!(objects::Dict{Symbol,State}, entries)
    member_keys = Symbol[]                          # claves en el orden del JSON
    attitude = Dict{Symbol, AttitudeSpec}()         # actitud de cada objetivo (modo + parámetros)
    shape = Dict{Symbol, ShapeSpec}()               # forma de cada objetivo (tipo + medidas + semilla)

    for (name, dict) in entries
        key = to_target_key(name)
        objects[key] = kepler_to_cartesian(dict)
        attitude[key] = parse_member_attitude(dict, String(name))
        shape[key] = parse_member_shape(dict, String(name))   # si aún hay algo por sortear, se sortea aquí
        push!(member_keys, key)
    end
    return (keys = member_keys, attitude = attitude, shape = shape)
end

"""
    parse_observers!(objects, entries) -> NamedTuple

Lee la sección `observers` del JSON: añade a `objects` el estado inicial de cada
observador (clave `observer_<nombre>`) y valida su actitud, el montaje de su cámara y
sus errores de navegación.

Por qué existe: separa la lectura de cada sección de `load_config`.

# Argumentos
- `objects::Dict{Symbol,State}`: estados iniciales; se modifica.
- `entries`: sección `observers` del JSON (JSON3).

# Devuelve
- `(keys, attitude, mount, pos_sigma, vel_sigma)`: claves en el orden del JSON y
  `Dict` clave -> `AttitudeSpec`, C_cb (cuerpo -> cámara) y σ de posición (km) y velocidad (km/s).

# Excepciones
- Las de `parse_member_attitude` y `parse_camera_mount`.
"""
function parse_observers!(objects::Dict{Symbol,State}, entries)
    member_keys = Symbol[]                          # claves en el orden del JSON
    attitude = Dict{Symbol, AttitudeSpec}()             # actitud del satélite de cada observador
    mount = Dict{Symbol, SMatrix{3,3,Float64,9}}()      # montaje de su cámara, C_cb (cuerpo -> cámara)
    pos_sigma = Dict{Symbol, SVector{3,Float64}}()
    vel_sigma = Dict{Symbol, SVector{3,Float64}}()

    for (name, dict) in entries
        key = to_observer_key(name)
        objects[key] = kepler_to_cartesian(dict)
        attitude[key] = parse_member_attitude(dict, String(name); role = "Observer")
        # "camera_mount" opcional: por defecto C_cb = I, con aviso
        mount[key] = parse_camera_mount(camera_mount_block(dict, String(name)), String(name))
        pos_sigma[key] = SVector{3,Float64}(dict.position_sigma_km)
        vel_sigma[key] = SVector{3,Float64}(dict.velocity_sigma_km_s)
        push!(member_keys, key)
    end
    return (keys = member_keys, attitude = attitude, mount = mount, pos_sigma = pos_sigma, vel_sigma = vel_sigma)
end

# Resumen de la configuración leída, en la terminal
print_config_summary(env) = println("""
    Loaded config:
    - Duration (h): $(env.duration_hours)h
    - Step (s): $(env.time_step_s)s
    - Epoch: $(env.init_epoch)
    - Navigation error: $(env.navigation_error_flag ? env.navigation_error_type : "none")
    - Graphics: $(env.graphic_display_flag)
    - Camera: $(env.camera_config.intrinsics.resolution_x) × $(env.camera_config.intrinsics.resolution_y) px, FOV $(join(round.(sensor_fov_deg(env.camera_config.intrinsics), digits = 2), "° × "))°, Sun exclusion $(env.camera_config.sun_exclusion_deg)°
    - Objects: $(keys(env.objects))
    - Stations: $(keys(env.stations_llh))
    """)

end # module Config
