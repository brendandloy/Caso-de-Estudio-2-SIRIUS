module Scenario

# =============================================================================
# Módulo Scenario
#
# Generador de JSON de escenario para SIRIUS. Convierte una spec corta
# (config/specs/*.json) en un JSON completo, con el mismo esquema que ya lee
# Config.load_config.
#
# Scripts que contiene:
#   Scenario.jl        : este archivo; registros, helpers comunes y autocarga de plugins
#   Builder.jl         : valores por defecto, validación, construcción y escritura del JSON
#   Orbital_utils.jl   : helpers de física orbital compartidos por los plugins de órbita
#   Relative_utils.jl  : helpers de movimiento relativo (LVLH -> elementos) para las disposiciones CW
#   Orbits/            : keplerian.jl, leo.jl, sso.jl, geo.jl, random_leo.jl
#   Patterns/          : single.jl, formation.jl, walker.jl, tle.jl
#   Layouts/           : along_track.jl, element_offsets.jl, cw_state.jl, cw_ellipse.jl, pco.jl
#                        (disposiciones de una formación)
#
# Hay tres tipos de "plugin", cada uno en su carpeta y con un contrato fijo:
#   Orbits/    f(params, ctx)          -> Dict con SMA, ECC, INC, RAAN, AOP, TA
#   Patterns/  f(group,  ctx)          -> Vector{Dict} de elementos (miembros)
#   Layouts/   f(chief, layout, ctx)   -> Vector{Dict} de miembros a partir de la órbita jefe
#
# Para añadir un tipo nuevo basta con crear un archivo en la carpeta que
# corresponda y terminarlo con register_orbit! / register_pattern! /
# register_layout!. No hay que tocar nada más: este módulo incluye
# automáticamente todos los .jl de esas carpetas.
#
# La actitud (objetivos y observadores) y el montaje de la cámara (observadores) no son
# plugins de Scenario: el Builder valida los bloques "attitude" y "camera_mount" con el
# módulo Attitude (src/Attitude/), el mismo que usa el simulador.
# Lo mismo con la forma: el bloque "shape" lo resuelve y valida el módulo Geometry.
#
# Dependencias: Constants (MU_EARTH, R_EARTH, J2_EARTH, OMEGA_EARTH), Transformations (initial_earth_rotation_angle),
# Attitude (parse_attitude, attitude_block, bind_attitude, camera_mount_block,
# parse_camera_mount) y Geometry (shape_block, resolve_shape),
# que deben estar cargados antes
# (ver scripts/generate_config.jl).
# Patterns/tle.jl necesita además los paquetes SatelliteToolboxTle,
# SatelliteToolboxSgp4 y SatelliteToolboxTransformations en el Project.toml.
# =============================================================================

export generate_config, generate_config_file, write_config
export register_orbit!, register_pattern!, register_layout!

using ..Constants          # MU_EARTH, R_EARTH (km), J2_EARTH, OMEGA_EARTH (rad/s), TROPICAL_YEAR_DAYS
using ..Parameters: RANDOM_LEO_ALTITUDE_RANGE_KM, CW_MAX_ECC, CW_MAX_RATIO, TLE_MAX_DAYS   # parámetros maestros
using ..JSONUtils: check_keys, get_or_draw_seed, read_json, deep_merge!   # validación de claves y semillas, común a todos los módulos
using ..Transformations: initial_earth_rotation_angle, kepler_to_cartesian  # misma rotación terrestre (ERA) que el simulador
using ..Attitude: parse_attitude, attitude_block, bind_attitude   # bloque "attitude" de objetivos y observadores
using ..Attitude: camera_mount_block, parse_camera_mount          # bloque "camera_mount" de los observadores
using ..Geometry: shape_block, resolve_shape, char_length, parse_shape   # bloque "shape" de los objetivos
using Dates
using JSON3
using LinearAlgebra
using Random          # generador aleatorio con semilla (órbitas aleatorias)

# -----------------------------------------------------------------------------
# Registros
# -----------------------------------------------------------------------------

# Un registro por tipo de plugin: nombre del tipo -> función que lo implementa
const ORBITS    = Dict{String,Function}()
const PATTERNS  = Dict{String,Function}()
const LAYOUTS   = Dict{String,Function}()

# Registra una función de órbita bajo un nombre; devuelve nothing
register_orbit!(name::AbstractString, f::Function)    = (ORBITS[String(name)]    = f; nothing)

# Registra una función de patrón bajo un nombre; devuelve nothing
register_pattern!(name::AbstractString, f::Function)  = (PATTERNS[String(name)]  = f; nothing)

# Registra una función de disposición de formación bajo un nombre; devuelve nothing
register_layout!(name::AbstractString, f::Function)   = (LAYOUTS[String(name)]   = f; nothing)

"""
    lookup(registry, kind, name) -> Function

Función registrada con el nombre `name` en un registro (`ORBITS`, `PATTERNS` o `LAYOUTS`), o
error con la lista de los disponibles. `kind` describe el registro en el mensaje.

Permite añadir tipos nuevos sin editar el código existente: el Builder no conoce ningún tipo
concreto, solo pregunta por el nombre que aparece en la spec.
"""
function lookup(registry::AbstractDict, kind::AbstractString, name::AbstractString)
    # Si no existe, se informa de los tipos que sí hay para detectar erratas
    haskey(registry, name) || error(
        "Unknown $kind type '$name'. Available: " * join(sort!(collect(keys(registry))), ", ")
    )
    return registry[name]
end

# -----------------------------------------------------------------------------
# Helpers para los plugins
# -----------------------------------------------------------------------------

# Lee un parámetro obligatorio como Float64; error claro si falta
get_required(p::AbstractDict, key::AbstractString) =
    haskey(p, key) ? Float64(p[key]) : error("Missing required parameter '$key'.")

# Lee un parámetro opcional como Float64; devuelve `default` si falta
get_optional(p::AbstractDict, key::AbstractString, default::Real) =
    haskey(p, key) ? Float64(p[key]) : Float64(default)

"""
    get_integer(p, key) -> Int

Lee el parámetro obligatorio `key`, que debe ser un número entero. JSON no distingue entre `3` y
`3.0`, así que admite los dos y rechaza `3.5`.
"""
function get_integer(p::AbstractDict, key::AbstractString)
    x = get_required(p, key)
    isinteger(x) || error("Parameter '$key' must be an integer (got $x).")
    return Int(x)
end

"""
    build_orbit(spec, ctx) -> Dict{String,Any}

Elementos keplerianos (`SMA, ECC, INC, RAAN, AOP, TA`; km y grados) de un bloque `orbit`, con el
plugin de órbita registrado para su campo `type`.

Los patrones (single, formation, walker...) la usan para obtener la órbita base sin saber qué
tipos hay. Da error si falta `type`, no está registrado o el plugin rechaza los parámetros.

# Ejemplo
```julia
orbit = Dict("type" => "GEO", "longitude_deg" => 0.0)
el = build_orbit(orbit, ctx)              # Dict con SMA ≈ 42164.17, INC = 0, TA ≈ 280.33
```
"""
function build_orbit(spec::AbstractDict, ctx)
    haskey(spec, "type") || error("Orbit block without 'type'.")
    return lookup(ORBITS, "orbit", String(spec["type"]))(spec, ctx)
end

# -----------------------------------------------------------------------------
# Núcleo + autocarga de plugins
# -----------------------------------------------------------------------------

include(joinpath(@__DIR__, "Builder.jl"))
include(joinpath(@__DIR__, "Orbital_utils.jl"))   # helpers compartidos por los plugins de órbita
include(joinpath(@__DIR__, "Relative_utils.jl"))  # helpers de movimiento relativo (Clohessy-Wiltshire)

# Se incluyen todos los .jl de cada carpeta de plugins, en orden alfabético
for sub in ("Orbits", "Layouts", "Patterns")
    dir = joinpath(@__DIR__, sub)
    isdir(dir) || continue

    # Si el módulo se precompila, esto permite detectar archivos nuevos; si falla, no importa
    try
        include_dependency(dir)
    catch
    end

    for f in sort!(filter(endswith(".jl"), readdir(dir)))
        include(joinpath(dir, f))
    end
end

end # module Scenario
