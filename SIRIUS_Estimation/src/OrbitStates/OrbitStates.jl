# =============================================================================
# OrbitStates.jl
#
# Variables con las que se describe el estado orbital: posición y velocidad
# (`Cartesian`) o elementos equinocciales modificados (`ModifiedEquinoctial`).
# Las dos describen la misma órbita en el mismo sistema de referencia (ECI) con
# seis números; cambia cuáles son. No fijan ni las fuerzas ni el integrador.
#
# Cada juego de variables es un tipo vacío y Julia elige el método según el tipo
# (despacho múltiple). Lo que tiene que definir cada uno, en su archivo:
#   from_cartesian(tipo, x)           : [r; v] -> estado
#   to_cartesian(tipo, s)             : estado -> [r; v]
#   state_derivative(tipo, s, a_pert) : ds/dt con dos cuerpos más a_pert
# y su nombre en el JSON, con register_orbit_state_type!.
#
# Funciones comunes a todos:
#   register_orbit_state_type!, find_orbit_state_type : nombre del JSON -> tipo
#   cartesian_jacobian                                : ∂[r; v]/∂s, numérico
#   covariance_from_cartesian, covariance_to_cartesian : covarianzas 6×6
#
# Archivos:
#   cartesian.jl            : Cartesian
#   modified_equinoctial.jl : ModifiedEquinoctial
#
# Para añadir otro: un archivo nuevo con su tipo, sus tres métodos y su registro,
# incluido al final de este módulo.
#
# Unidades: km, km/s, s, rad; ECI.
# Dependencias: SIRIUS (Constants), LinearAlgebra, StaticArrays.
# =============================================================================

module OrbitStates

export OrbitStateType, Cartesian, ModifiedEquinoctial
export from_cartesian, to_cartesian, state_derivative
export register_orbit_state_type!, find_orbit_state_type
export cartesian_jacobian, covariance_from_cartesian, covariance_to_cartesian

using LinearAlgebra
using StaticArrays
using SIRIUS.Constants: MU_EARTH

# Paso relativo de la derivada numérica del jacobiano (diferencias centradas)
const JACOBIAN_RELATIVE_STEP = 1e-6

"""
    OrbitStateType

Tipo abstracto de los juegos de variables del estado orbital (`Cartesian`,
`ModifiedEquinoctial`).
"""
abstract type OrbitStateType end

# Nombre en la clave "orbit_state_type" del JSON -> tipo
const ORBIT_STATE_TYPES = Dict{String,OrbitStateType}()

"""
    register_orbit_state_type!(name, state_type) -> nothing

Asocia `name`, el valor de la clave `orbit_state_type` del JSON, a un juego de variables.
"""
register_orbit_state_type!(name::AbstractString, state_type::OrbitStateType) =
    (ORBIT_STATE_TYPES[String(name)] = state_type; nothing)

"""
    find_orbit_state_type(name) -> OrbitStateType

Juego de variables registrado con el nombre `name` (p. ej. `"modified_equinoctial"`).

# Excepciones
- `ErrorException`: si no existe; el mensaje da los nombres disponibles.
"""
function find_orbit_state_type(name::AbstractString)
    haskey(ORBIT_STATE_TYPES, name) || error(
        "Unknown orbit_state_type '$name'. Available: $(join(sort(collect(keys(ORBIT_STATE_TYPES))), ", ")).")
    return ORBIT_STATE_TYPES[name]
end

"""
    from_cartesian(state_type, x) -> Vector{Float64}

Pasa el estado cartesiano `x = [r; v]` (km, km/s, ECI) a las variables de
`state_type`. Inversa de `to_cartesian`.
"""
function from_cartesian end

"""
    to_cartesian(state_type, s) -> Vector{Float64}

Pasa el estado `s`, en las variables de `state_type`, a `[r; v]` (km, km/s, ECI).
Inversa de `from_cartesian`.
"""
function to_cartesian end

"""
    state_derivative(state_type, s, a_pert) -> Vector{Float64}

Derivada temporal del estado `s`, en las variables de `state_type`, con la
atracción central de la Tierra (μ/r²) más una aceleración perturbadora.

Por qué existe: es la única parte de la ecuación de movimiento que depende de las
variables; el modelo de fuerzas que calcula `a_pert` es común a todas.

# Argumentos
- `a_pert`: aceleración perturbadora en ejes ECI (km/s²), sin el término central.
"""
function state_derivative end

"""
    cartesian_jacobian(state_type, s) -> Matrix{Float64}

J = ∂[r; v]/∂s (6×6) en el estado `s`, por diferencias centradas de `to_cartesian`.

Por qué existe: es lo que hace falta para convertir covarianzas. Se deriva
`to_cartesian` y no `from_cartesian` porque es continua en L = ±180°.
"""
function cartesian_jacobian(state_type::OrbitStateType, s::AbstractVector{Float64})
    J = zeros(6, 6)
    for i in 1:6
        step = zeros(6)
        step[i] = JACOBIAN_RELATIVE_STEP * max(1.0, abs(s[i]))
        J[:, i] = (to_cartesian(state_type, s + step) - to_cartesian(state_type, s - step)) / (2.0 * step[i])
    end
    return J
end

"""
    covariance_from_cartesian(state_type, s, P_cart) -> Matrix{Float64}

Covarianza en las variables de `state_type`, P_s = J⁻¹ P J⁻ᵀ, a partir de la de
posición y velocidad `P_cart` (km, km/s, ECI), linealizando en el estado `s`.
"""
function covariance_from_cartesian(state_type::OrbitStateType, s::AbstractVector{Float64}, P_cart::AbstractMatrix{Float64})
    J = cartesian_jacobian(state_type, s)
    P_s = J \ P_cart / J'
    return 0.5 * (P_s + P_s')
end

"""
    covariance_to_cartesian(state_type, s, P_s) -> Matrix{Float64}

Covarianza de posición y velocidad (km, km/s, ECI), P = J P_s Jᵀ, a partir de la de
las variables de `state_type`, linealizando en el estado `s`.
"""
function covariance_to_cartesian(state_type::OrbitStateType, s::AbstractVector{Float64}, P_s::AbstractMatrix{Float64})
    J = cartesian_jacobian(state_type, s)
    P_cart = J * P_s * J'
    return 0.5 * (P_cart + P_cart')
end

include("cartesian.jl")
include("modified_equinoctial.jl")

end # module OrbitStates
