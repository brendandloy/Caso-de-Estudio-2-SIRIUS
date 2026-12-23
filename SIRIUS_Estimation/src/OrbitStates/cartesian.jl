# =============================================================================
# cartesian.jl
#
# Estado orbital en cartesianas: s = [r; v] (km, km/s, ECI).
# =============================================================================

"""
    Cartesian()

Posición y velocidad en ECI, `[x, y, z, vx, vy, vz]` (km, km/s).
"""
struct Cartesian <: OrbitStateType end

# El estado ya es cartesiano: no hay nada que convertir
from_cartesian(::Cartesian, x::AbstractVector{Float64}) = x
to_cartesian(::Cartesian, s::AbstractVector{Float64}) = s

# ṙ = v, v̇ = −μ r/r³ + a_pert
function state_derivative(::Cartesian, s::AbstractVector{Float64}, a_pert::AbstractVector{Float64})
    r, v = s[1:3], s[4:6]
    return vcat(v, -MU_EARTH / norm(r)^3 * r + a_pert)
end
