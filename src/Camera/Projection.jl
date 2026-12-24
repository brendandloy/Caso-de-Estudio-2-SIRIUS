# =============================================================================
# Projection.jl
#
# Paso de direcciones en el cielo a píxeles: qué fuentes (estrellas u objetos) caen en el
# sensor, en qué píxel y con cuánto flujo. Se incluye desde Camera_sim.jl.
#
# Una fuente se ve si su píxel cae dentro del sensor (FOV rectangular); antes se descartan las
# que están fuera de un cono que contiene todo el sensor (prefiltro rápido para el catálogo).
# RA y Dec en grados (ICRS ≈ ECI J2000).
#
# Funciones:
#   wrap360, vec_to_radec, radec_to_vec             : RA/Dec <-> vector unitario
#   mag_to_flux                                     : magnitud -> flujo
#   filter_declination_band, filter_cone, in_sensor : filtros de las fuentes
#   radec_to_pixels!, compute_pixels_and_flux       : píxeles y flujos
#   light_sources_in_view                           : todo lo anterior, para una orientación de la cámara
# =============================================================================

# Ascensión recta en [0, 360)
@inline function wrap360(x)
    return mod(x, 360.0)
end

# Flujo de una fuente de magnitud m (escala de Pogson): flux0 es el flujo de la magnitud mag0
@inline function mag_to_flux(m::Real, mag0::Real, flux0::Real)
    return flux0 * 10.0^(-0.4 * (m - mag0))
end

# Ascensión recta y declinación (°) de un vector unitario en ECI
function vec_to_radec(v::AbstractVector{<:Real})
    x, y, z = v

    dec = rad2deg(asin(z))
    ra  = rad2deg(atan(y, x))

    return wrap360(ra), dec
end

# Vector unitario en ECI de una ascensión recta y una declinación (°)
function radec_to_vec(ra_deg::Real, dec_deg::Real)
    α = deg2rad(Float64(ra_deg))
    δ = deg2rad(Float64(dec_deg))
    cδ = cos(δ)

    return SVector{3,Float64}(
        cδ * cos(α),
        cδ * sin(α),
        sin(δ)
    )
end

"""
    filter_declination_band(light_sources, boresight_vec, cone_deg) -> DataFrame

Primer filtro, muy rápido: fuentes con declinación a menos de `cone_deg/2` (°) de la del
boresight. `light_sources` lleva `ra` y `dec` en grados, y `boresight_vec` es unitario en ECI.
"""
function filter_declination_band(light_sources, boresight_vec, cone_deg::Real)
    _, dec0 = vec_to_radec(boresight_vec)
    half = cone_deg / 2
    return light_sources[dec0 - half .<= light_sources.dec .<= dec0 + half, :]
end

"""
    filter_cone(light_sources, boresight_vec, cone_deg) -> DataFrame

Fuentes a menos de `cone_deg/2` (°) del boresight, por separación angular. Mismos argumentos que
`filter_declination_band`.
"""
function filter_cone(light_sources, boresight_vec, cone_deg::Real)
    b = SVector{3,Float64}(boresight_vec)
    cos_half = cos(deg2rad(cone_deg / 2))
    is_in_cone = [dot(radec_to_vec(ra, dec), b) >= cos_half for (ra, dec) in zip(light_sources.ra, light_sources.dec)]
    return light_sources[is_in_cone, :]
end

# Píxel que se asigna a una fuente detrás de la cámara (z_c <= 0): queda fuera de la imagen
const OFF_IMAGE = typemin(Int) ÷ 2

"""
    radec_to_pixels!(x, y, ra, dec, C_ci, cam) -> Nothing

Proyecta direcciones (RA, Dec) sobre la imagen con el modelo pinhole y los intrínsecos de la
cámara (Porras, 2026, Nagoya, ec. 2.5):

  ρ_c = C_ci · û_i,   x' = x_c/z_c,   y' = y_c/z_c,   (x'', y'') = distort(x', y'),
  u = f_x x'' + α y'' + u0,   v = f_y y'' + v0.

Ejes cámara dextrógiros (x_c derecha, y_c abajo, z_c = boresight). Es la proyección gnomónica
(TAN) de Ferrando (CE3, ec. 2.15–2.19), con focales y punto principal propios.

Las fuentes detrás de la cámara, o fuera del dominio de validez de la distorsión radial (donde
r(1 + k1 r² + ...) deja de crecer y la imagen se doblaría), reciben `OFF_IMAGE`.

# Argumentos
- `x`, `y`: salida, columna y fila redondeadas (desde 1; (1, 1) es arriba a la izquierda).
- `ra`, `dec`: direcciones en ECI/ICRS (°), de la misma longitud.
- `C_ci`: DCM ECI -> cámara en este instante.

# Ejemplo
```julia
x = zeros(Int, 1); y = zeros(Int, 1)
radec_to_pixels!(x, y, [0.0], [0.0], C_ci, cam)    # boresight -> (u0, v0) redondeado
```
"""
function radec_to_pixels!(x::Vector{Int}, y::Vector{Int},
                          ra::Vector{Float64}, dec::Vector{Float64},
                          C_ci::AbstractMatrix, cam::CameraIntrinsics)

    @assert length(x) == length(y) == length(ra) == length(dec)

    C = SMatrix{3,3,Float64,9}(C_ci)

    @inbounds for i in eachindex(ra)
        # Dirección en ejes cámara
        ρ = C * radec_to_vec(ra[i], dec[i])

        # Detrás del plano imagen (no ocurre si se ha filtrado con el cono)
        if ρ[3] <= 0.0
            x[i] = OFF_IMAGE
            y[i] = OFF_IMAGE
            continue
        end

        # Coordenadas normalizadas; fuera del dominio de la distorsión no hay imagen
        xn, yn = ρ[1] / ρ[3], ρ[2] / ρ[3]
        if !radial_distortion_ok(cam, xn^2 + yn^2)
            x[i] = OFF_IMAGE
            y[i] = OFF_IMAGE
            continue
        end

        # Distorsión y matriz K: x hacia la derecha y y hacia abajo
        xd, yd = distort(cam, xn, yn)
        x[i] = round(Int, cam.fx_px * xd + cam.skew_px * yd + cam.u0_px)
        y[i] = round(Int, cam.fy_px * yd + cam.v0_px)
    end

    return nothing
end

"""
    compute_pixels_and_flux(light_sources, C_ci, cam; mag0=8.0, flux0=20_000.0) -> NamedTuple

Píxeles (columna `x`, fila `y`) y flujo relativo de una lista de fuentes con `ra`, `dec` (°) y
`mag`, para una orientación de la cámara `C_ci` (ECI -> cámara). `mag0` y `flux0` son la
magnitud y el flujo de referencia de la escala.
"""
function compute_pixels_and_flux(light_sources::DataFrame, C_ci::AbstractMatrix, cam::CameraIntrinsics;
                             mag0::Real = 8.0, flux0::Real = 20_000.0)

    n = nrow(light_sources)

    # Force dense, type-stable arrays (fast in hot loops)
    ra  = Vector{Float64}(light_sources.ra)
    dec = Vector{Float64}(light_sources.dec)
    mag = Vector{Float64}(light_sources.mag)

    x = Vector{Int}(undef, n)
    y = Vector{Int}(undef, n)

    # Project to pixels with the camera orientation
    radec_to_pixels!(x, y, ra, dec, C_ci, cam)

    # Magnitude -> flux (relative scaling)
    flux = similar(x, Float64)
    @inbounds for i in eachindex(mag)
        flux[i] = mag_to_flux(mag[i], mag0, flux0)
    end

    return (x = x, y = y, flux = flux)
end

# Píxel (x, y) dentro del sensor (píxeles desde 1); OFF_IMAGE queda fuera
in_sensor(x::Integer, y::Integer, cam::CameraIntrinsics) = 1 <= x <= cam.resolution_x && 1 <= y <= cam.resolution_y

"""
    light_sources_in_view(light_sources, C_ci, config) -> NamedTuple

Fuentes (estrellas o RSOs, con `ra`, `dec` en grados y `mag`) que caen en el sensor con la
orientación `C_ci` (ECI -> cámara), y sus píxeles y flujos.

Pasos: cono de prefiltro (`prefilter_cone_deg`), proyección con los intrínsecos y selección de
las que caen dentro del sensor (FOV rectangular).

# Devuelve
- `(light_sources, pixels)`: filas de `light_sources` en el sensor y su `(x, y, flux)`.
"""
function light_sources_in_view(light_sources::DataFrame, C_ci::AbstractMatrix, config)
    cam = config.intrinsics
    b = boresight_eci(C_ci)
    cone = prefilter_cone_deg(cam)
    near = filter_cone(filter_declination_band(light_sources, b, cone), b, cone)
    pixels = compute_pixels_and_flux(near, C_ci, cam; mag0 = config.mag0, flux0 = config.flux0)
    keep = in_sensor.(pixels.x, pixels.y, Ref(cam))
    return (light_sources = near[keep, :], pixels = (x = pixels.x[keep], y = pixels.y[keep], flux = pixels.flux[keep]))
end
