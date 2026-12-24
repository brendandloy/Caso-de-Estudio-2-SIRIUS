module Types

export State, TrajectoryData, GroundStationLLH, LOSMeasurement, AttitudeData, NoiseRNGs
export to_target_key, to_observer_key, name_from_key

using Random: Xoshiro
using StaticArrays

struct State
    r::SVector{3, Float64}
    v::SVector{3, Float64}
end

struct TrajectoryData
    r::Vector{SVector{3, Float64}}  # posiciones
    v::Vector{SVector{3, Float64}}  # velocidades
    t::Vector{Float64}              # tiempos
end

struct GroundStationLLH
    lat_deg::Float64
    lon_deg::Float64
    h_m::Float64               # altura elipsoidal (m)
end

struct LOSMeasurement
    t::Float64
    dir_true::SVector{3,Float64}
    dir_meas::SVector{3,Float64}
    vmag::Float64
end

# Generadores aleatorios de un observador, uno por tipo de ruido: así, activar o quitar uno (p. ej. las
# imágenes) no cambia los demás. Los crea `NavigationError.observer_noise_rngs`
struct NoiseRNGs
    navigation::Xoshiro         # error de navegación
    los::Xoshiro                # error de las medidas LOS
    image::Xoshiro              # ruido de la imagen (fotones y lectura)
end

struct AttitudeData
    DCM_b2i::Vector{SMatrix{3,3,Float64,9}}
end

# Los objetivos y los observadores comparten el diccionario de trayectorias. El prefijo de su
# clave evita que choquen si se llaman igual en el JSON; en los resultados va el nombre sin él
const TARGET_PREFIX = "target_"
const OBSERVER_PREFIX = "observer_"
to_target_key(name) = Symbol(TARGET_PREFIX, name)
to_observer_key(name) = Symbol(OBSERVER_PREFIX, name)

"""
    name_from_key(key) -> String

Nombre del JSON de un objetivo u observador a partir de su clave interna:
`:observer_cam1` -> `"cam1"`. Sin prefijo, devuelve la clave tal cual.
"""
function name_from_key(key::Symbol)
    text = String(key)
    for prefix in (TARGET_PREFIX, OBSERVER_PREFIX)
        startswith(text, prefix) && return String(chopprefix(text, prefix))
    end
    return text
end

end