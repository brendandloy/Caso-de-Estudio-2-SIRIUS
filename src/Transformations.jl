module Transformations

export elementary_dcm, earth_rotation_angle, rotate_z, angle_between_deg, boresight_eci, llh_to_ecef, kepler_to_cartesian, initial_earth_rotation_angle

using ..Constants
using ..Types

using LinearAlgebra
using StaticArrays

@inline function earth_rotation_angle(θ₀::Float64, t::Float64)
    return θ₀ + OMEGA_EARTH * t
end

"""
    elementary_dcm(axis, α) -> SMatrix{3,3,Float64,9}

Matriz elemental de cambio de base del T6 (diap. 19): rotación de ángulo `α`
del sistema alrededor del eje 1 (x), 2 (y) o 3 (z).

# Argumentos
- `axis::Int`: 1, 2 o 3.
- `α::Real`: ángulo en radianes.

# Devuelve
- `SMatrix{3,3,Float64,9}`: C_x(α), C_y(α) o C_z(α).

# Excepciones
- `ErrorException`: si `axis` no es 1, 2 o 3.

# Ejemplo
```julia
elementary_dcm(3, π/2) * [0, 1, 0]       # ≈ [1, 0, 0]: el eje y de partida, visto desde el sistema girado
```
"""
function elementary_dcm(axis::Int, α::Real)
    c, s = cos(α), sin(α)
    axis == 1 && return @SMatrix [1.0 0.0 0.0; 0.0 c s; 0.0 -s c]
    axis == 2 && return @SMatrix [c 0.0 -s; 0.0 1.0 0.0; s 0.0 c]
    axis == 3 && return @SMatrix [c s 0.0; -s c 0.0; 0.0 0.0 1.0]
    error("Elementary rotation axis must be 1, 2 or 3 (got $axis).")
end

# Giro de ángulo θ (rad) de un vector alrededor de z (p. ej. ECEF -> ECI con θ = ERA)
@inline rotate_z(r::SVector{3,Float64}, θ::Float64) = elementary_dcm(3, θ)' * r

"""
    angle_between_deg(u, v) -> Float64

Ángulo (°, en [0, 180]) entre dos vectores unitarios. Limita el producto escalar a [-1, 1]
porque el redondeo puede sacarlo de ese intervalo.
"""
angle_between_deg(u::AbstractVector, v::AbstractVector) = acosd(clamp(dot(u, v), -1.0, 1.0))

"""
    boresight_eci(C_ci) -> SVector{3,Float64}

Eje óptico de la cámara en ECI: la fila 3 de `C_ci` (las filas de una DCM son los ejes del
sistema de llegada).
"""
boresight_eci(C_ci::AbstractMatrix) = SVector{3,Float64}(C_ci[3, 1], C_ci[3, 2], C_ci[3, 3])

@inline function llh_to_ecef(lat_rad::Float64, lon_rad::Float64, h_km::Float64)
    sφ, cφ = sin(lat_rad), cos(lat_rad)
    N = WGS84_A / sqrt(1 - WGS84_E2*sφ^2)
    x = (N + h_km) * cφ * cos(lon_rad)
    y = (N + h_km) * cφ * sin(lon_rad)
    z = (N*(1 - WGS84_E2) + h_km) * sφ
    return SVector{3,Float64}(x, y, z)
end


#------------------------------------FUNCTIONS----------------------------------------------

"""
    kepler_to_cartesian(elements) -> State

Posición (km) y velocidad (km/s) en ECI de unos elementos keplerianos: `SMA` (km), `ECC` e
`INC`, `RAAN`, `AOP` y `TA` (°). `elements` puede ser un bloque del JSON, un `NamedTuple` o
un diccionario con esas claves como `Symbol` o como texto.
"""
function kepler_to_cartesian(elements)::State
    a, e = Float64(elements.SMA), Float64(elements.ECC)
    i, Ω = deg2rad(Float64(elements.INC)), deg2rad(Float64(elements.RAAN))
    ω, ν = deg2rad(Float64(elements.AOP)), deg2rad(Float64(elements.TA))

    p = a * (1 - e^2)

    # Perifocal
    r_pf = @SVector [
        p * cos(ν) / (1 + e*cos(ν)),
        p * sin(ν) / (1 + e*cos(ν)),
        0.0
    ]

    v_pf = @SVector [
        -sqrt(MU_EARTH/p) * sin(ν),
         sqrt(MU_EARTH/p) * (e + cos(ν)),
         0.0
    ]

    # Perifocal -> inercial: inversa (transpuesta) de los giros Ω alrededor de z, i de x y ω de z
    Q = elementary_dcm(3, Ω)' * elementary_dcm(1, i)' * elementary_dcm(3, ω)'

    return State(Q * r_pf, Q * v_pf)
end

# El generador guarda los elementos en un Dict con claves de texto
kepler_to_cartesian(elements::Dict{String}) =
    kepler_to_cartesian((; (Symbol(k) => elements[k] for k in ("SMA", "ECC", "INC", "RAAN", "AOP", "TA"))...))


function initial_earth_rotation_angle(jd::Float64)
    era = 2π*(0.7790572732640 + 1.00273781191135448*(jd - JD_J2000))
    return mod(era, 2π)
end
end