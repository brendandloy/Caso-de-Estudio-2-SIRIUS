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
covariance_from_cartesian(::Cartesian, s::AbstractVector{Float64}, P_cart::AbstractMatrix{Float64}) = P_cart
covariance_to_cartesian(::Cartesian, s::AbstractVector{Float64}, P_s::AbstractMatrix{Float64}) = P_s

# ṙ = v, v̇ = −μ r/r³ + a_pert
function state_derivative(::Cartesian, s::AbstractVector{Float64}, a_pert::AbstractVector{Float64})
    r = SVector{3,Float64}(s[1], s[2], s[3])
    v = SVector{3,Float64}(s[4], s[5], s[6])
    a = -MU_EARTH / norm(r)^3 * r + a_pert
    return vcat(collect(v), collect(a))
end

register_orbit_state_type!("cartesian", Cartesian())
