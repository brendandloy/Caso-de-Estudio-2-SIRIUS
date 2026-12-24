# =============================================================================
# Navigation_error.jl
#
# Módulo NavigationError: error con el que cada observador conoce su propia órbita, y
# generadores aleatorios con semilla de todos los ruidos de la simulación.
#
# Funciones:
#   observer_noise_rngs         : generadores de cada observador (navegación, LOS e imagen)
#   check_navigation_error_type : comprueba la clave "navigation_error_type"
#   add_propagated_nav_error!   : error "propagated" (inicial, crece al propagarse)
#   add_gnss_nav_error!         : error "gnss" (independiente en cada instante)
#
# Dependencias: Types.
# =============================================================================

module NavigationError

export observer_noise_rngs, check_navigation_error_type, add_propagated_nav_error!, add_gnss_nav_error!

using ..Types: NoiseRNGs, State, TrajectoryData

using Random
using StaticArrays

"""
    observer_noise_rngs(seed, observer_keys) -> Dict{Symbol,NoiseRNGs}

Generadores aleatorios del ruido de cada observador: navegación, medidas LOS e imagen.
Salen todos de `seed` (`noise_seed` del JSON), en el orden de `observer_keys`: misma semilla,
mismo ruido.
"""
function observer_noise_rngs(seed::Integer, observer_keys::Vector{Symbol})
    seeds = Xoshiro(seed)                       # da la semilla de cada generador
    next_rng() = Xoshiro(rand(seeds, UInt64))
    return Dict(key => NoiseRNGs(next_rng(), next_rng(), next_rng()) for key in observer_keys)
end

# Valores admitidos de "navigation_error_type" en el JSON
const NAVIGATION_ERROR_TYPES = ("propagated", "gnss")

# Devuelve el tipo de error de navegación como String; error si no es uno de los admitidos
function check_navigation_error_type(type)
    type in NAVIGATION_ERROR_TYPES || error(
        "Unknown 'navigation_error_type': \"$type\". Allowed: $(join(NAVIGATION_ERROR_TYPES, ", ")).")
    return String(type)
end

"""
    add_propagated_nav_error!(objects, observer_keys, observer_position_sigma, observer_velocity_sigma, noise_rngs) -> Nothing

Error de navegación `"propagated"`: añade a `objects`, por cada observador, el objeto
`nav_<observador>`, cuyo estado inicial es el verdadero más un error gaussiano.

Al propagarlo como un objeto más, el error crece con el tiempo: representa un
observador que solo conoce su órbita en el instante inicial.

# Argumentos
- `objects::Dict{Symbol,State}`: estados iniciales (ECI, km y km/s); se modifica.
- `observer_keys::Vector{Symbol}`: observadores.
- `observer_position_sigma`, `observer_velocity_sigma`: σ por eje ECI de cada observador (km y km/s).
- `noise_rngs`: generadores aleatorios de cada observador (`observer_noise_rngs`).

# Devuelve
- `nothing`.

# Excepciones
- `KeyError`: si falta el estado o la σ de algún observador.
"""
function add_propagated_nav_error!(objects::Dict{Symbol,State}, observer_keys::Vector{Symbol},
                  observer_position_sigma::Dict{Symbol,SVector{3,Float64}}, observer_velocity_sigma::Dict{Symbol,SVector{3,Float64}},
                  noise_rngs::Dict{Symbol,NoiseRNGs})

    for observer_key in observer_keys
        st = objects[observer_key]

        σr = observer_position_sigma[observer_key]
        σv = observer_velocity_sigma[observer_key]

        rng = noise_rngs[observer_key].navigation
        δr = σr .* randn(rng, SVector{3,Float64})
        δv = σv .* randn(rng, SVector{3,Float64})

        nav_name = Symbol("nav_", String(observer_key))

        objects[nav_name] = State(
            st.r + δr,
            st.v + δv
        )
    end

    return nothing
end

"""
    add_gnss_nav_error!(data, observer_keys, observer_position_sigma, observer_velocity_sigma, noise_rngs) -> Nothing

Error de navegación `"gnss"`: añade a `data`, por cada observador, la trayectoria
`nav_<observador>`, que es la verdadera más un error gaussiano nuevo en cada instante.

El error no crece con el tiempo: representa un observador que mide su posición de forma
continua con un receptor GNSS. Simplificación: los errores de instantes distintos son
independientes (en un receptor real, los de instantes cercanos se parecen).

# Argumentos
- `data::Dict{Symbol,TrajectoryData}`: trayectorias ya propagadas (ECI, km y km/s); se modifica.
- `observer_keys::Vector{Symbol}`: observadores.
- `observer_position_sigma`, `observer_velocity_sigma`: σ por eje ECI de cada observador (km y km/s).
- `noise_rngs`: generadores aleatorios de cada observador (`observer_noise_rngs`).

# Devuelve
- `nothing`.

# Excepciones
- `KeyError`: si falta la trayectoria o la σ de algún observador.
"""
function add_gnss_nav_error!(data::Dict{Symbol,TrajectoryData}, observer_keys::Vector{Symbol},
                       observer_position_sigma::Dict{Symbol,SVector{3,Float64}}, observer_velocity_sigma::Dict{Symbol,SVector{3,Float64}},
                       noise_rngs::Dict{Symbol,NoiseRNGs})
    for observer_key in observer_keys
        rng = noise_rngs[observer_key].navigation
        traj = data[observer_key]
        σr, σv = observer_position_sigma[observer_key], observer_velocity_sigma[observer_key]
        data[Symbol("nav_", observer_key)] = TrajectoryData(
            [r + σr .* randn(rng, SVector{3,Float64}) for r in traj.r],
            [v + σv .* randn(rng, SVector{3,Float64}) for v in traj.v],
            traj.t)
    end
    return nothing
end

end # module NavigationError
