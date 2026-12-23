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
#
# Archivos:
#   cartesian.jl            : Cartesian
#   modified_equinoctial.jl : ModifiedEquinoctial
#
# Para añadir otro: un archivo nuevo con su tipo y sus tres métodos, incluido al
# final de este módulo.
#
# Unidades: km, km/s, s, rad; ECI.
# Dependencias: SIRIUS (Constants), LinearAlgebra, StaticArrays.
# =============================================================================

module OrbitStates

export OrbitStateType, Cartesian, ModifiedEquinoctial
export from_cartesian, to_cartesian, state_derivative

using LinearAlgebra
using StaticArrays
using SIRIUS.Constants: MU_EARTH

"""
    OrbitStateType

Tipo abstracto de los juegos de variables del estado orbital (`Cartesian`,
`ModifiedEquinoctial`).
"""
abstract type OrbitStateType end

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

include("cartesian.jl")
include("modified_equinoctial.jl")

end # module OrbitStates
