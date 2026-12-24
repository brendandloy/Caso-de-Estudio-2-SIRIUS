# =============================================================================
# Intrinsics.jl
#
# Cámara: intrínsecos (bloque camera_config), distorsión, campo de visión y dirección del
# rayo de cada píxel. Se incluye desde Camera_sim.jl.
#
# Modelo pinhole con distorsión de Brown-Conrady (Brown, 1966 y 1971). Coordenadas normalizadas
# x' = x_c/z_c, y' = y_c/z_c, distorsión (x'', y'') y matriz K (Memoria Nagoya, ec. 2.5):
# u = f_x x'' + α y'' + u0, v = f_y y'' + v0. Focales en píxeles; píxeles desde 1 (el píxel k
# ocupa [k - ½, k + ½]).
#
# Funciones:
#   camera_intrinsics, distortion_coeffs, sun_exclusion_deg : lectura de camera_config
#   distort, undistort, radial_distortion_ok                : distorsión, su inversa y su validez
#   pixel_to_normalized, camera_ray, camera_rays            : píxel -> dirección en ejes cámara
#   sensor_fov_deg, prefilter_cone_deg                      : campo de visión y cono que lo contiene
# =============================================================================

"""
    CameraIntrinsics(resolution_x, resolution_y, fx_px, fy_px, u0_px, v0_px, skew_px[, k1, k2, k3, p1, p2])

Parámetros intrínsecos de la cámara pinhole (Memoria Nagoya, ec. 2.5): resolución (px),
focales efectivas en píxeles por radián, punto principal (px, desde 1), skew α (px) y
coeficientes de distorsión de Brown-Conrady, adimensionales (por defecto 0, sin distorsión).
Se construye y valida con `camera_intrinsics`.
"""
struct CameraIntrinsics
    resolution_x::Int
    resolution_y::Int
    fx_px::Float64
    fy_px::Float64
    u0_px::Float64
    v0_px::Float64
    skew_px::Float64
    k1::Float64
    k2::Float64
    k3::Float64
    p1::Float64
    p2::Float64
end

# Sin distorsión
CameraIntrinsics(nx, ny, fx, fy, u0, v0, skew) = CameraIntrinsics(nx, ny, fx, fy, u0, v0, skew, 0.0, 0.0, 0.0, 0.0, 0.0)

# Coeficientes del bloque "distortion" (todos opcionales)
const DISTORTION_KEYS = ("k1", "k2", "k3", "p1", "p2")

"""
    camera_intrinsics(camera_config) -> CameraIntrinsics

Lee y valida los intrínsecos del bloque `camera_config`. Obligatorios: `resolution_x`,
`resolution_y`, `fx_px`, `fy_px`. Opcionales: `u0_px`, `v0_px` (por defecto, o si valen
`null`, el centro del sensor, (N + 1)/2), `skew_px` (por defecto 0) y el bloque
`distortion` con `k1`, `k2`, `k3`, `p1`, `p2` (cada uno por defecto 0).

Por qué existe: los intrínsecos se validan una vez, al leer el JSON, y la cámara trabaja
con un tipo de campos fijos.

# Argumentos
- `camera_config`: bloque del JSON (JSON3 o `Dict`).

# Devuelve
- `CameraIntrinsics`.

# Excepciones
- `ErrorException`: si falta una clave obligatoria, la resolución no es un entero positivo,
  una focal no es positiva o el bloque `distortion` tiene una clave desconocida.

# Ejemplo
```julia
cam = camera_intrinsics(Dict("resolution_x" => 1024, "resolution_y" => 1024,
                             "fx_px" => 2132.63, "fy_px" => 2132.63))   # u0 = v0 = 512.5
```
"""
function camera_intrinsics(camera_config)
    block = to_dict(camera_config)
    who = "camera_config"
    nx, ny = (get_number(block, k, who) for k in ("resolution_x", "resolution_y"))
    (isinteger(nx) && isinteger(ny) && nx > 0 && ny > 0) ||
        error("$who: 'resolution_x' and 'resolution_y' must be positive integers.")
    fx, fy = get_number(block, "fx_px", who), get_number(block, "fy_px", who)
    (fx > 0 && fy > 0) || error("$who: 'fx_px' and 'fy_px' must be > 0 (got $fx, $fy).")

    # Punto principal: por defecto, el centro del sensor con píxeles desde 1
    u0 = get(block, "u0_px", nothing) === nothing ? (nx + 1) / 2 : get_number(block, "u0_px", who)
    v0 = get(block, "v0_px", nothing) === nothing ? (ny + 1) / 2 : get_number(block, "v0_px", who)
    skew = haskey(block, "skew_px") ? get_number(block, "skew_px", who) : 0.0
    k1, k2, k3, p1, p2 = distortion_coeffs(get(block, "distortion", Dict{String,Any}()), "$who.distortion")
    return CameraIntrinsics(Int(nx), Int(ny), fx, fy, u0, v0, skew, k1, k2, k3, p1, p2)
end

"""
    sun_exclusion_deg(camera_config) -> Float64

Lee y valida `sun_exclusion_deg` de `camera_config`: semiángulo (°) del cono alrededor del
eje óptico dentro del cual el Sol satura la imagen. Lo fija el diseño del parasol (*baffle*);
valores típicos de sensores estelares, 30–45°.

# Argumentos
- `camera_config`: bloque `camera_config` del JSON (Dict o JSON3.Object).

# Devuelve
- `Float64` en [0, 180).

# Excepciones
- `ErrorException`: si falta la clave, no es un número o está fuera de [0, 180).
"""
function sun_exclusion_deg(camera_config)
    who = "camera_config"
    θ = get_number(to_dict(camera_config), "sun_exclusion_deg", who)
    0 <= θ < 180 || error("$who: 'sun_exclusion_deg' must be in [0, 180) (got $θ).")
    return θ
end

# Coeficientes (k1, k2, k3, p1, p2) del bloque "distortion"; los que faltan valen 0
function distortion_coeffs(d, who::AbstractString)
    d isa AbstractDict || error("$who: must be a block {k1, k2, k3, p1, p2}.")
    check_keys(d, DISTORTION_KEYS; who = who)
    return Tuple(haskey(d, k) ? get_number(d, k, who) : 0.0 for k in DISTORTION_KEYS)
end

"""
    distort(cam, x, y) -> (x_d, y_d)

Aplica la distorsión de Brown-Conrady a unas coordenadas normalizadas (x, y) = (x_c/z_c, y_c/z_c)
(Brown, 1966 y 1971; modelo de OpenCV y de `cameraIntrinsics` de MATLAB):

    r² = x² + y²,   R = 1 + k1 r² + k2 r⁴ + k3 r⁶
    x_d = x R + 2 p1 x y + p2 (r² + 2x²)
    y_d = y R + p1 (r² + 2y²) + 2 p2 x y

Los términos radiales (k) estiran o encogen la imagen con la distancia al centro; los
tangenciales (p), la lente descentrada respecto al sensor.

# Argumentos
- `cam::CameraIntrinsics`; `x`, `y`: coordenadas normalizadas.

# Devuelve
- `(x_d, y_d)`, coordenadas normalizadas con distorsión.

# Excepciones
- Ninguna.

# Ejemplo
```julia
distort(CameraIntrinsics(1024, 1024, 1e3, 1e3, 512.5, 512.5, 0.0, 0.1, 0, 0, 0, 0), 0.2, 0.0)   # (0.2008, 0.0)
```
"""
function distort(cam::CameraIntrinsics, x::Real, y::Real)
    r2 = x^2 + y^2
    R = 1 + r2 * (cam.k1 + r2 * (cam.k2 + r2 * cam.k3))
    xd = x * R + 2cam.p1 * x * y + cam.p2 * (r2 + 2x^2)
    yd = y * R + cam.p1 * (r2 + 2y^2) + 2cam.p2 * x * y
    return xd, yd
end

"""
    undistort(cam, x_d, y_d; iters=50) -> (x, y)

Inversa de `distort` por punto fijo (como `undistortPoints` de OpenCV): x = (x_d − Δ_t(x, y))/R(x, y),
iterando desde (x_d, y_d). Converge mientras la distorsión sea moderada.

Por qué existe: para saber qué dirección cae en una esquina del sensor (`prefilter_cone_deg`).

# Argumentos
- `cam::CameraIntrinsics`; `x_d`, `y_d`: coordenadas normalizadas con distorsión.
- `iters::Int`: número de iteraciones.

# Devuelve
- `(x, y)`, coordenadas normalizadas sin distorsión.

# Excepciones
- Ninguna.
"""
function undistort(cam::CameraIntrinsics, xd::Real, yd::Real; iters::Int = 50)
    x, y = Float64(xd), Float64(yd)
    for _ in 1:iters
        r2 = x^2 + y^2
        R = 1 + r2 * (cam.k1 + r2 * (cam.k2 + r2 * cam.k3))
        dx = 2cam.p1 * x * y + cam.p2 * (r2 + 2x^2)
        dy = cam.p1 * (r2 + 2y^2) + 2cam.p2 * x * y
        x, y = (xd - dx) / R, (yd - dy) / R
    end
    return x, y
end

# Distorsión radial dentro de su dominio de validez: r_d = r R(r) creciente con r,
# d(r R)/dr = 1 + 3k1 r² + 5k2 r⁴ + 7k3 r⁶ > 0. Fuera, el modelo "dobla" la imagen
radial_distortion_ok(cam::CameraIntrinsics, r2::Real) = 1 + r2 * (3cam.k1 + r2 * (5cam.k2 + r2 * 7cam.k3)) > 0

# Coordenadas normalizadas (x', y') = (x_c/z_c, y_c/z_c) de un píxel (u, v): inversa de K y de la distorsión
function pixel_to_normalized(cam::CameraIntrinsics, u::Real, v::Real)
    yd = (v - cam.v0_px) / cam.fy_px
    xd = (u - cam.u0_px - cam.skew_px * yd) / cam.fx_px
    return undistort(cam, xd, yd)
end

# Dirección unitaria, en ejes cámara, del rayo que llega al píxel (u, v): deshace K y la distorsión
function camera_ray(cam::CameraIntrinsics, u::Real, v::Real)
    x, y = pixel_to_normalized(cam, u, v)
    return normalize(SVector(x, y, 1.0))
end

"""
    camera_rays(cam) -> Matrix{SVector{3,Float64}}

Dirección unitaria, en ejes cámara, del rayo que llega al centro de cada píxel:
`rays[v, u] = normalize([x', y', 1])`, con `(x', y')` las coordenadas normalizadas del píxel
(`pixel_to_normalized`, que deshace K y la distorsión). Misma forma que la imagen (ny × nx).

Por qué existe: los rayos solo dependen de los intrínsecos; se calculan una vez por cámara y
en cada imagen solo se giran a ECI, en lugar de deshacer K y la distorsión en cada píxel.

# Argumentos
- `cam::CameraIntrinsics`.

# Devuelve
- `Matrix{SVector{3,Float64}}` de tamaño `resolution_y × resolution_x`.

# Excepciones
- Ninguna.
"""
function camera_rays(cam::CameraIntrinsics)
    rays = Matrix{SVector{3,Float64}}(undef, cam.resolution_y, cam.resolution_x)
    for u in 1:cam.resolution_x, v in 1:cam.resolution_y
        rays[v, u] = camera_ray(cam, u, v)
    end
    return rays
end

"""
    sensor_fov_deg(cam) -> (fov_x, fov_y)

Campo de visión (°) horizontal y vertical del sensor: ángulo entre los bordes izquierdo y
derecho (superior e inferior) vistos desde la cámara, `atan((u0 - ½)/f_x) + atan((N + ½ - u0)/f_x)`.
Con el punto principal centrado es `2 atan(N/(2 f_x))`. No es una entrada: se informa.

# Argumentos
- `cam::CameraIntrinsics`.

# Devuelve
- `(fov_x, fov_y)` en grados (sin skew ni distorsión: es el FOV nominal de K).

# Excepciones
- Ninguna.

# Ejemplo
```julia
sensor_fov_deg(CameraIntrinsics(1024, 1024, 2132.63, 2132.63, 512.5, 512.5, 0.0))   # ≈ (27.0, 27.0)
```
"""
function sensor_fov_deg(cam::CameraIntrinsics)
    edges(c, n, f) = atand((c - 0.5) / f) + atand((n + 0.5 - c) / f)
    return edges(cam.u0_px, cam.resolution_x, cam.fx_px), edges(cam.v0_px, cam.resolution_y, cam.fy_px)
end

"""
    prefilter_cone_deg(cam) -> Float64

Apertura total (°) del cono de prefiltro alrededor del boresight: el doble del ángulo a la
esquina del sensor más alejada, multiplicado por `FOV_PREFILTER_MARGIN` y limitado a 179.8°.

La esquina se pasa a dirección deshaciendo K y la distorsión (`pixel_to_normalized`).

Por qué existe: filtrar el catálogo con un cono es rápido; el margen cubre los errores de
la inversa de la distorsión y evita perder fuentes cerca del borde.

# Argumentos
- `cam::CameraIntrinsics`.

# Devuelve
- `Float64` en grados.

# Excepciones
- Ninguna.
"""
function prefilter_cone_deg(cam::CameraIntrinsics)
    corners = ((u, v) for u in (0.5, cam.resolution_x + 0.5), v in (0.5, cam.resolution_y + 0.5))
    θ_corner = maximum(atand(hypot(pixel_to_normalized(cam, u, v)...)) for (u, v) in corners)
    return min(2 * FOV_PREFILTER_MARGIN * θ_corner, 179.8)
end
