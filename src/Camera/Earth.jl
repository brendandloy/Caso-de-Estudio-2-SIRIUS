# =============================================================================
# Earth.jl
#
# La Tierra en la imagen: cuánto ocupa, qué estrellas tapa y con qué brillo se pinta. Se
# incluye desde Camera_sim.jl.
#
# La Tierra es una esfera de radio R⊕ + altura de la atmósfera. Su presencia se mide con una
# malla de rayos. Cada píxel cuyo rayo choca con ella recibe la luz de una superficie
# lambertiana de albedo EARTH_ALBEDO: máxima en el punto subsolar, nula de noche.
#
# Funciones:
#   earth_coverage, is_earth_near_view,
#   earth_coverage_rays, grid_centers                      : fracción de la imagen que ocupa
#   hide_stars_behind_earth                                : quita las estrellas tapadas
#   earth_lambert_factor, earth_pixel_vmag, paint_earth!   : brillo de la superficie
# =============================================================================

"""
    earth_coverage(C_ci, r_obs, u_sun, cam, coverage_rays) -> NamedTuple

Tierra en la imagen de un instante:
- `is_earth_in_view`: si la Tierra toca la imagen. Un disco sin huecos que toca el sensor o
  cruza su borde o cabe dentro, así que basta con mirar los píxeles del borde
  y la malla; solo se escaparía una Tierra más pequeña que una celda
  de la malla y lejos del borde.
- `earth_fraction`: fracción de la imagen que es Tierra, con una malla de n × n rayos
  (n = `EARTH_COVERAGE_GRID_SIZE`): rayos que chocan con la Tierra / n².
- `earth_daylight_fraction`: fracción de la imagen que es Tierra de día: rayos cuyo punto
  de choque P cumple P·û☉ > 0 (sin crepúsculo) / n².

Si el disco de la Tierra no toca el cono de prefiltro (`is_earth_near_view`), no se lanza
ningún rayo y todo vale `false` o 0.

Por qué existe: la Tierra de día satura la cámara (`paint_earth!`); con estas columnas se
pueden filtrar después las imágenes sin repetir la simulación.

# Argumentos
- `C_ci::AbstractMatrix`: DCM ECI -> cámara; `r_obs`: posición del observador (ECI, km).
- `u_sun::SVector{3,Float64}`: dirección unitaria del Sol en ECI.
- `cam::CameraIntrinsics`.
- `coverage_rays`: salida de `earth_coverage_rays(cam)`.

# Devuelve
- `(is_earth_in_view, earth_fraction, earth_daylight_fraction)`.

# Excepciones
- Ninguna.
"""
function earth_coverage(C_ci::AbstractMatrix, r_obs::SVector{3,Float64}, u_sun::SVector{3,Float64},
                        cam::CameraIntrinsics, coverage_rays)
    is_earth_near_view(C_ci, r_obs, cam) ||
        return (is_earth_in_view = false, earth_fraction = 0.0, earth_daylight_fraction = 0.0)
    C_ic = SMatrix{3,3,Float64,9}(C_ci')                  # ejes cámara -> ECI
    hits = daylight = 0
    for ray in coverage_rays.grid
        P = earth_ray_hit(r_obs, C_ic * ray)
        P === nothing && continue
        hits += 1
        daylight += dot(P, u_sun) > 0
    end
    # ¿Choca con la Tierra el rayo de algún píxel del borde del sensor?
    is_in_view = hits > 0 || any(ray -> earth_ray_hit(r_obs, C_ic * ray) !== nothing, coverage_rays.border)
    n_rays = length(coverage_rays.grid)
    return (is_earth_in_view = is_in_view, earth_fraction = hits / n_rays, earth_daylight_fraction = daylight / n_rays)
end

# ¿Toca el disco de la Tierra el cono de prefiltro? Ángulo eje óptico-nadir γ menos el
# semiángulo de la Tierra ρ⊕, frente al semiángulo del cono (prefiltro rápido)
function is_earth_near_view(C_ci::AbstractMatrix, r_obs::SVector{3,Float64}, cam::CameraIntrinsics)
    γ = angle_between_deg(boresight_eci(C_ci), -r_obs / norm(r_obs))
    return γ - earth_angular_radius_deg(r_obs) <= prefilter_cone_deg(cam) / 2
end

"""
    earth_coverage_rays(cam) -> NamedTuple

Rayos con los que `earth_coverage` busca la Tierra en la imagen, en ejes cámara: una malla
de n × n rayos (n = `EARTH_COVERAGE_GRID_SIZE`) y los de los píxeles del borde del sensor.

Por qué existe: solo dependen de la cámara. Deshacer la distorsión de cada píxel es lo más
lento de `earth_coverage`; así se hace una vez y en cada instante solo se giran a ECI.

# Argumentos
- `cam::CameraIntrinsics`.

# Devuelve
- `(grid, border)`: vectores de direcciones unitarias.
"""
function earth_coverage_rays(cam::CameraIntrinsics)
    nx, ny, n = cam.resolution_x, cam.resolution_y, EARTH_COVERAGE_GRID_SIZE
    grid = [camera_ray(cam, u, v) for v in grid_centers(ny, n) for u in grid_centers(nx, n)]
    border = vcat([camera_ray(cam, u, v) for v in (1, ny) for u in 1:nx],
                  [camera_ray(cam, u, v) for v in 2:ny-1 for u in (1, nx)])
    return (grid = grid, border = border)
end

# Centros de n celdas iguales a lo largo de N píxeles (el sensor va de ½ a N + ½)
grid_centers(N::Integer, n::Integer) = range(0.5 + N / (2n), N + 0.5 - N / (2n); length = n)

"""
    hide_stars_behind_earth(field, r_obs, C_ci, cam) -> NamedTuple

Campo estelar sin las estrellas que tapa la Tierra vista desde `r_obs` (`is_earth_occulted`).
Si la Tierra está lejos de la imagen (`is_earth_near_view`) o no tapa ninguna, devuelve el
mismo `field`, sin copiarlo.

Por qué existe: las estrellas están en el infinito, así que la Tierra tapa siempre la misma
parte del cielo vista desde un punto; la fotometría ya quita los RSOs tapados, pero las
estrellas no pasan por ella. Con actitud constante, devolver el mismo objeto permite seguir
usando la imagen de fondo precalculada en los instantes sin Tierra.

# Argumentos
- `field`: campo estelar (`light_sources_in_view`), o `nothing`.
- `r_obs::SVector{3,Float64}`: posición del observador en ECI (km).
- `C_ci::AbstractMatrix`: DCM ECI -> cámara; `cam::CameraIntrinsics`.

# Devuelve
- `(light_sources, pixels)` con las estrellas visibles, o `field` sin cambios.

# Excepciones
- Ninguna.
"""
function hide_stars_behind_earth(field, r_obs::SVector{3,Float64}, C_ci::AbstractMatrix, cam::CameraIntrinsics)
    (field === nothing || !is_earth_near_view(C_ci, r_obs, cam)) && return field
    is_visible = [!is_earth_occulted(r_obs, radec_to_vec(ra, dec)) for (ra, dec) in zip(field.light_sources.ra, field.light_sources.dec)]
    all(is_visible) && return field
    r = field.pixels
    return (light_sources = field.light_sources[is_visible, :], pixels = (x = r.x[is_visible], y = r.y[is_visible], flux = r.flux[is_visible]))
end

# Factor de Lambert en el punto P de la superficie terrestre (ECI, km): coseno del ángulo entre la
# normal local P/|P| y la dirección del Sol u_sun; 0 en el lado de noche
earth_lambert_factor(P::AbstractVector, u_sun::AbstractVector) = max(0.0, dot(P, u_sun) / norm(P))

"""
    earth_pixel_vmag(cos_sun, Ω_pix) -> Float64

Magnitud V de la luz de la Tierra que recoge un píxel de ángulo sólido `Ω_pix` (sr):

    V = V☉ - 2,5 log₁₀(A cos θ☉ Ω_pix / π)

con A = `EARTH_ALBEDO`, θ☉ el ángulo entre la normal local y el Sol (`cos_sun`, factor de
Lambert) y V☉ = `SUN_VMAG`. Una superficie lambertiana iluminada con irradiancia E☉ cos θ☉
refleja con radiancia L = A E☉ cos θ☉ / π, igual en todas direcciones (es el factor
a cos θ / π de Montenbruck y Gill, 2000, ec. 3.137). El píxel recoge L Ω_pix sea cual sea la
distancia, y el Sol llega a la cámara con la misma E☉, así que F_pix / F☉ = A cos θ☉ Ω_pix / π
y la magnitud sale como en la fotometría de los RSOs (CE2 de Ortiz, ec. 4.6).

# Argumentos
- `cos_sun::Real`: factor de Lambert, en [0, 1] (`earth_lambert_factor`).
- `Ω_pix::Real`: ángulo sólido del píxel (sr).

# Devuelve
- `Float64`: magnitud V; `Inf` de noche (`cos_sun = 0`), que da flujo nulo.

# Excepciones
- Ninguna.

# Ejemplo
```julia
earth_pixel_vmag(1.0, 1e-6π / EARTH_ALBEDO)      # = SUN_VMAG + 15: F_pix / F☉ = 1e-6
```
"""
function earth_pixel_vmag(cos_sun::Real, Ω_pix::Real)
    cos_sun > 0 || return Inf
    return SUN_VMAG - 2.5 * log10(EARTH_ALBEDO * cos_sun * Ω_pix / π)
end

"""
    paint_earth!(img, rays_cam, C_ci, r_obs, u_sun, config) -> Nothing

Suma a la imagen la luz de la Tierra: a cada píxel cuyo rayo choca con la Tierra
(`earth_ray_hit`, esfera de radio R⊕ + atmósfera) le añade el flujo de su magnitud
(`earth_pixel_vmag`, `mag_to_flux`), con el factor de Lambert del punto de choque. El ángulo
sólido del píxel es el de una cámara pinhole, Ω = cos³γ / (f_x f_y), con γ el ángulo del rayo
con el eje óptico (`ray[3] = cos γ`); no se corrige la distorsión.

Por qué existe: la Tierra iluminada es lo más brillante de la imagen; así entra en la misma
escala de flujo que estrellas y RSOs y pasa por el mismo ruido y el mismo estiramiento al guardar.

# Argumentos
- `img::Matrix{Float64}`: imagen (ny × nx) en flujo; se modifica.
- `rays_cam::Matrix{SVector{3,Float64}}`: rayos de cada píxel en ejes cámara (`camera_rays`).
- `C_ci::AbstractMatrix`: DCM ECI -> cámara en este instante.
- `r_obs::SVector{3,Float64}`: posición del observador en ECI (km).
- `u_sun::SVector{3,Float64}`: dirección unitaria del Sol en ECI.
- `config`: `camera_config` (usa `intrinsics`, `mag0` y `flux0`).

# Devuelve
- `nothing`.

# Excepciones
- `ErrorException`: si `img` y `rays_cam` no tienen el mismo tamaño.
"""
function paint_earth!(img::Matrix{Float64}, rays_cam::Matrix{SVector{3,Float64}}, C_ci::AbstractMatrix,
                      r_obs::SVector{3,Float64}, u_sun::SVector{3,Float64}, config)
    size(img) == size(rays_cam) || error("paint_earth!: image $(size(img)) and rays $(size(rays_cam)) differ in size.")
    cam = config.intrinsics
    C_ic = SMatrix{3,3,Float64,9}(C_ci')                  # ejes cámara -> ECI
    Ω_axis = 1 / (cam.fx_px * cam.fy_px)                  # ángulo sólido del píxel en el eje óptico (sr)
    @inbounds for k in eachindex(img, rays_cam)
        ray = rays_cam[k]
        P = earth_ray_hit(r_obs, C_ic * ray)
        P === nothing && continue
        vmag = earth_pixel_vmag(earth_lambert_factor(P, u_sun), Ω_axis * ray[3]^3)
        img[k] += mag_to_flux(vmag, config.mag0, config.flux0)
    end
    return nothing
end
