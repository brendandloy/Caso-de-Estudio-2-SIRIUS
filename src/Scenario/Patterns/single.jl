# =============================================================================
# single.jl
#
# Patrón más simple: un único objeto con una órbita. Registra el patrón "single".
#
#   "cam1": {"pattern": "single", "orbit": {"type": "leo", "altitude_km": 621.86, "INC": 90,
#                                           "RAAN": 0, "TA": 0}, ...}
#
# Si se omite "pattern", el Builder usa "single" por defecto.
#
# Funciones: single_pattern
# =============================================================================

"""
    single_pattern(group, ctx) -> Vector{Dict{String,Any}}

Un único miembro, con la órbita del bloque `orbit` del grupo (obligatorio). Devuelve una lista de
un elemento porque el Builder espera una lista de miembros de todos los patrones.
"""
function single_pattern(group::AbstractDict, ctx)
    haskey(group, "orbit") || error("Pattern 'single' needs an 'orbit' block.")
    return [build_orbit(group["orbit"], ctx)]
end

register_pattern!("single", single_pattern)
