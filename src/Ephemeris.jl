# =============================================================================
# Ephemeris.jl
#
# Módulo Ephemeris: efemérides SPICE. Dirección del Sol y posición de las estaciones de
# tierra en ECI (J2000).
#
# Funciones:
#   load_kernels                 : carga los kernels SPICE de data/ (solo la primera vez)
#   sun_dir_eci                  : dirección unitaria del Sol vista desde la Tierra
#   ground_station_positions_eci : posición de las estaciones de tierra en cada instante (km)
#
# Dependencias: Types, Transformations y SPICE.
# =============================================================================

module Ephemeris

export load_kernels, sun_dir_eci, ground_station_positions_eci

using ..Types: GroundStationLLH, TrajectoryData
using ..Transformations: llh_to_ecef, rotate_z, initial_earth_rotation_angle, earth_rotation_angle

using Dates
using LinearAlgebra
using SPICE
using StaticArrays

const _KERNELS_LOADED = Ref(false)

function load_kernels(kernel_dir::AbstractString)
    if _KERNELS_LOADED[]
        return
    end

    furnsh(joinpath(kernel_dir, "de440s.bsp"))
    furnsh(joinpath(kernel_dir, "naif0012.tls.txt"))

    _KERNELS_LOADED[] = true
    return nothing
end

function sun_dir_eci(t0::Float64, t_sim::Float64)
    et = t0 + t_sim
    state, _ = spkezr("SUN", et, "J2000", "NONE", "EARTH")
    v = state[1:3] / norm(state[1:3])
    return SVector{3,Float64}(v)
end

function ground_station_positions_eci(stations::Dict{Symbol,GroundStationLLH}, start_time, tvec::AbstractVector{<:Real})
    out = Dict{Symbol, TrajectoryData}()
    t_out = collect(Float64.(tvec))

    # Compute θ₀ for the start time
    jd = datetime2julian(start_time)
    θ₀ = initial_earth_rotation_angle(jd)

    for (key, st) in stations
        # 1) Convert LLH → ECEF (one time per station)
        lat = deg2rad(st.lat_deg)
        lon = deg2rad(st.lon_deg)
        altitude_km = st.h_m / 1000.0
        r_ecef = llh_to_ecef(lat, lon, altitude_km)

        positions = rotate_z.(Ref(r_ecef), earth_rotation_angle.(θ₀, t_out))

        # [PENDIENTE] Velocidad en ECI (ω⊕ × r); no influye sin estaciones observadoras. Ver docs/pendientes.md
        zero_velocity = SVector{3,Float64}(0.0, 0.0, 0.0)
        velocities = fill(zero_velocity, length(t_out))

        # 3×N matrix (each column is one timestamp)
        out[key] = TrajectoryData(positions, velocities, t_out)
    end

    return out
end

end # module Ephemeris
