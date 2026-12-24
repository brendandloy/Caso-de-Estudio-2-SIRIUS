module Types

# =============================================================================
# Módulo Types
#
# Tipos que comparten los módulos de SIRIUS y claves internas de objetivos y observadores.
# Posiciones en km, velocidades en km/s y tiempos en s desde la época inicial, todo en ECI (J2000)
# salvo que se indique.
#
# Tipos:
#   State            : posición y velocidad en un instante
#   TrajectoryData   : trayectoria propagada
#   GroundStationLLH : estación de tierra
#   LOSMeasurement   : medida de dirección de un observador a un objetivo
#   NoiseRNGs        : generadores aleatorios del ruido de un observador
#   AttitudeData     : historia de actitud de un objeto
#
# Funciones:
#   to_target_key, to_observer_key : nombre del JSON -> clave interna
#   name_from_key                  : clave interna -> nombre del JSON
#
# Dependencias: ninguna del proyecto.
# =============================================================================

export State, TrajectoryData, GroundStationLLH, LOSMeasurement, AttitudeData, NoiseRNGs
export to_target_key, to_observer_key, name_from_key

using Random: Xoshiro
using StaticArrays

# Estado de un objeto en un instante, en ECI
struct State
    r::SVector{3, Float64}          # posición (km)
    v::SVector{3, Float64}          # velocidad (km/s)
end

# Trayectoria de un objeto en ECI: un elemento por instante de `t`
struct TrajectoryData
    r::Vector{SVector{3, Float64}}  # posiciones (km)
    v::Vector{SVector{3, Float64}}  # velocidades (km/s)
    t::Vector{Float64}              # instantes (s desde la época inicial)
end

# Estación de tierra en coordenadas geodésicas (WGS84)
struct GroundStationLLH
    lat_deg::Float64
    lon_deg::Float64           # positiva hacia el este
    h_m::Float64               # altura elipsoidal (m)
end

# Medida de la línea de visión (LOS) de un observador a un objetivo
struct LOSMeasurement
    t::Float64                      # instante (s)
    dir_true::SVector{3,Float64}    # dirección unitaria verdadera (ECI)
    dir_meas::SVector{3,Float64}    # dirección con error (ECI); NaN si no se simula el error
    vmag::Float64                   # magnitud aparente
end

# Generadores aleatorios de un observador, uno por tipo de ruido: así, activar o quitar uno
# (p. ej. las imágenes) no cambia los demás. Los crea `NavigationError.observer_noise_rngs`
struct NoiseRNGs
    navigation::Xoshiro         # error de navegación
    los::Xoshiro                # error de las medidas LOS
    image::Xoshiro              # ruido de la imagen (fotones y lectura)
end

# Historia de actitud: DCM cuerpo -> ECI (C_ib) en cada instante de la trayectoria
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

end # module Types
