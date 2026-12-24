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

# Normalice RA to [0,360)
@inline function wrap360(x)
    return mod(x, 360.0)
end

@inline function mag_to_flux(m::Real, mag0::Real, flux0::Real)
    return flux0 * 10.0^(-0.4 * (m - mag0))
end

function vec_to_radec(v::AbstractVector{<:Real})
    x, y, z = v

    dec = rad2deg(asin(z))
    ra  = rad2deg(atan(y, x))   # atan2(y, x)

    return wrap360(ra), dec
end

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

Primer filtro, muy rápido: fuentes con declinación a menos de `cone_deg/2` de la del
boresight (banda en Dec).

# Argumentos
- `light_sources::DataFrame`: fuentes con `ra`, `dec` (°).
- `boresight_vec`: boresight unitario en ECI.
- `cone_deg::Real`: apertura total del cono de prefiltro (°).

# Devuelve
- Las filas de `light_sources` dentro de la banda.

# Excepciones
- Ninguna.
"""
function filter_declination_band(light_sources, boresight_vec, cone_deg::Real)
    _, dec0 = vec_to_radec(boresight_vec)
    half = cone_deg / 2
    return light_sources[dec0 - half .<= light_sources.dec .<= dec0 + half, :]
end

"""
    filter_cone(light_sources, boresight_vec, cone_deg) -> DataFrame

Fuentes a menos de `cone_deg/2` del boresight (separación angular).

# Argumentos
- `light_sources::DataFrame`: fuentes con `ra`, `dec` (°).
- `boresight_vec`: boresight unitario en ECI.
- `cone_deg::Real`: apertura total del cono (°).

# Devuelve
- Las filas de `light_sources` dentro del cono.

# Excepciones
- Ninguna.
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

Proyecta direcciones (RA, Dec) sobre la imagen con el modelo pinhole y los intrínsecos de
la cámara: se pasa cada dirección a ejes cámara y se divide por z_c (coordenadas
normalizadas), se aplica la distorsión (`distort`) y después la matriz K (Memoria Nagoya,
ec. 2.5):

  ρ_c = C_ci · û_i,   x' = x_c/z_c,   y' = y_c/z_c,   (x'', y'') = distort(x', y'),
  u = f_x x'' + α y'' + u0,   v = f_y y'' + v0.

Ejes cámara dextrógiros (x_c derecha, y_c abajo, z_c = boresight); píxeles desde 1. Es la
proyección gnomónica (TAN) del CE3 de I. Ferrando (ec. 2.15–2.19), con focales y punto
principal propios.

# Argumentos
- `x::Vector{Int}`, `y::Vector{Int}`: salida, columna y fila (1 = arriba a la izquierda).
- `ra::Vector{Float64}`, `dec::Vector{Float64}`: direcciones en ECI/ICRS (°).
- `C_ci::AbstractMatrix`: DCM ECI -> cámara en este instante.
- `cam::CameraIntrinsics`: intrínsecos.

# Devuelve
- `nothing` (rellena `x` e `y`, redondeados al píxel). Las fuentes detrás de la cámara, o
  fuera del dominio de validez de la distorsión radial (donde r(1 + k1 r² + ...) deja de
  crecer y la imagen se doblaría), reciben `OFF_IMAGE`.

# Excepciones
- `AssertionError`: si los vectores no tienen la misma longitud.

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

Calcula los píxeles y el flujo relativo de una lista de fuentes (estrellas o RSOs)
para una orientación de la cámara.

# Argumentos
- `light_sources::DataFrame`: fuentes con columnas `ra`, `dec` (°) y `mag`.
- `C_ci::AbstractMatrix`: DCM ECI -> cámara en este instante.
- `cam::CameraIntrinsics`: intrínsecos.
- `mag0`, `flux0`: magnitud y flujo de referencia de la escala de flujo.

# Devuelve
- `(x, y, flux)`: columnas, filas y flujos relativos.

# Excepciones
- Ninguna.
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

Fuentes (estrellas o RSOs) que caen en el sensor con una orientación de la cámara, y sus
píxeles y flujos: cono de prefiltro (`prefilter_cone_deg`), proyección con los intrínsecos
y selección de las que caen dentro del sensor (FOV rectangular).

Por qué existe: es la misma selección para estrellas y RSOs. Con actitud constante en ECI
las estrellas se calculan una sola vez; si la actitud cambia, una vez por imagen.

# Argumentos
- `light_sources::DataFrame`: fuentes con `ra`, `dec` (°) y `mag`.
- `C_ci::AbstractMatrix`: DCM ECI -> cámara en este instante.
- `config`: `camera_config` (usa `intrinsics`, `mag0` y `flux0`).

# Devuelve
- `(light_sources, pixels)`: filas de `light_sources` en el sensor y su `(x, y, flux)`.

# Excepciones
- Ninguna.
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
