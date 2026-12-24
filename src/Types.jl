module Types

export State, TrajectoryData, GroundStationLLH, LOSMeasurement, AttitudeData, NoiseRNGs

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
    Vmag::Float64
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

end