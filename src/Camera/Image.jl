# =============================================================================
# Image.jl
#
# Formación de la imagen: PSF gaussiana, fondo, ruido, contraste y guardado del PNG. Se
# incluye desde Camera_sim.jl.
#
# Funciones:
#   gaussian_kernel, render_psf_gaussian!           : PSF y pintado de las fuentes
#   add_background!, sky_background                 : fondo del cielo
#   add_poisson_noise! (poisson_sample,
#   poisson_knuth), add_read_noise!                 : ruido de fotones y de lectura
#   start_frame!, paint_star_field!, finish_frame!  : pasos de una imagen
#   prepare_display!, frame_name, save_frame        : contraste, nombre y guardado
# =============================================================================

"""
    gaussian_kernel(fwhm_x_pix, fwhm_y_pix; k_sigma=4.0) -> (K, rx, ry)

Núcleo gaussiano normalizado (suma 1) de la PSF, con anchura propia en cada eje:
`exp(-Δx²/2σ_x² - Δy²/2σ_y²)`, con σ = FWHM / (2√(2 ln 2)). Se corta a `k_sigma` σ.

Por qué existe: con f_x ≠ f_y (píxeles no cuadrados) una PSF circular en el cielo es
elíptica en el sensor; con f_x = f_y es circular.

# Argumentos
- `fwhm_x_pix`, `fwhm_y_pix`: FWHM en columnas y en filas (px).
- `k_sigma::Real`: radio del núcleo en σ.

# Devuelve
- `K::Matrix{Float64}` de (2ry + 1) × (2rx + 1) y los semianchos `rx`, `ry` (px).

# Excepciones
- Ninguna.
"""
function gaussian_kernel(fwhm_x_pix::Real, fwhm_y_pix::Real; k_sigma::Real = 4.0)

    σx = Float64(fwhm_x_pix) / 2.3548200450309493
    σy = Float64(fwhm_y_pix) / 2.3548200450309493
    rx, ry = ceil(Int, k_sigma * σx), ceil(Int, k_sigma * σy)

    K = Matrix{Float64}(undef, 2ry + 1, 2rx + 1)
    @inbounds for j in 1:(2ry + 1), i in 1:(2rx + 1)
        dx = Float64(i - (rx + 1))
        dy = Float64(j - (ry + 1))
        K[j, i] = exp(-dx^2 / (2σx^2) - dy^2 / (2σy^2))
    end

    # Normalize once so total kernel sum = 1
    K ./= sum(K)

    return K, rx, ry
end

"""
    render_psf_gaussian!(img, pixels, cam, fwhm_deg; k_sigma=4.0) -> Nothing

Suma a `img` la PSF gaussiana de cada fuente de `pixels`. La FWHM angular se pasa a
píxeles con la escala del centro de la imagen en cada eje: `f_x · fwhm` y `f_y · fwhm`
(fwhm en rad); con píxeles cuadrados la mancha es circular. El skew no se tiene en cuenta
en la PSF (α ≈ 0 en sensores reales).

# Argumentos
- `img::Matrix{Float64}`: imagen (ny × nx); se modifica.
- `pixels::NamedTuple`: `(x, y, flux)` de las fuentes (`light_sources_in_view`).
- `cam::CameraIntrinsics`: intrínsecos.
- `fwhm_deg::Real`: FWHM de la PSF (°).

# Devuelve
- `nothing`.

# Excepciones
- Ninguna.
"""
function render_psf_gaussian!(img::Matrix{Float64}, pixels::NamedTuple, cam::CameraIntrinsics,
                              fwhm_deg::Real; k_sigma::Real = 4.0)

    x = pixels.x
    y = pixels.y
    flux = pixels.flux

    ny, nx = size(img)

    fwhm_rad = deg2rad(Float64(fwhm_deg))
    K, rx, ry = gaussian_kernel(cam.fx_px * fwhm_rad, cam.fy_px * fwhm_rad; k_sigma = k_sigma)

    @inbounds for k in eachindex(x)

        ix0 = x[k]
        iy0 = y[k]

        # Check if kernel is in image
        if ix0 + rx < 1 || ix0 - rx > nx || iy0 + ry < 1 || iy0 - ry > ny
            continue
        end

        F = flux[k]

        for kj in 1:(2ry + 1)
            j = iy0 + (kj - (ry + 1))
            if j < 1 || j > ny
                continue
            end
            for ki in 1:(2rx + 1)
                i = ix0 + (ki - (rx + 1))
                if i < 1 || i > nx
                    continue
                end
                img[j, i] += F * K[kj, ki]
            end
        end
    end

    return nothing
end

function add_background!(img::Matrix{Float64}, level::Real)
    img .+= level
    return nothing
end

@inline function poisson_knuth(rng::AbstractRNG, λ::Float64)
    # Knuth algorithm; efficient for small λ
    L = exp(-λ)
    k = 0
    p = 1.0
    while p > L
        k += 1
        p *= rand(rng)
    end
    return k - 1
end

@inline function poisson_sample(rng::AbstractRNG, λ::Float64)
    # Hybrid: Knuth for small λ, Normal approx for large λ
    if λ <= 0.0
        return 0
    elseif λ < 30.0
        return poisson_knuth(rng, λ)
    else
        # Normal approximation; clamp to nonnegative integer
        x = λ + sqrt(λ) * randn(rng)
        return Int(floor(x < 0.0 ? 0.0 : x + 0.5))
    end
end

function add_poisson_noise!(rng::AbstractRNG, img::Matrix{Float64})

    @inbounds for idx in eachindex(img)
        λ = img[idx]
        img[idx] = Float64(poisson_sample(rng, λ))
    end

    return nothing
end

function add_read_noise!(rng::AbstractRNG, img::Matrix{Float64}, sigma::Real)

    σ = Float64(sigma)

    @inbounds for idx in eachindex(img)
        img[idx] += σ * randn(rng)
    end

    return nothing
end

function prepare_display!(img::Matrix{Float64}, upper_percentile::Real, lower_percentage::Real)

    v = vec(img)
    vmax = quantile(v, upper_percentile/100)
    # Lower level defined from zero, not from the image minimum
    vmin = (lower_percentage / 100) * vmax

    scale = max(vmax - vmin, eps(Float64))

    img .= clamp.((img .- vmin) ./ scale, 0, 1.0)

    return nothing
end

function save_frame(img::Matrix{Float64}, image_name::AbstractString, outdir::AbstractString, config)
    img_out = copy(img)
    prepare_display!(img_out, config.upper_percentile, config.lower_percentage)

    save(joinpath(outdir, image_name), colorview(Gray, img_out))

    return nothing
end

# Nombre del PNG del instante número i (desde 1), t en s: "frame_0010_t18.0s.png". El número, con
# ceros delante, hace que los archivos salgan en orden de tiempo al ordenarlos por nombre
frame_name(i::Int, t::Real) = "frame_$(lpad(i, 4, '0'))_t$(t)s.png"

"""
    start_frame!(sky, star_field, config) -> Nothing

Deja en la imagen de trabajo `sky.img` las estrellas y el fondo del instante: copia
la imagen de fondo si el campo es el estático sin cambios, o la pinta de nuevo (actitud
variable, o la Tierra tapa estrellas del campo estático).

Por qué existe: es el primer paso de cada imagen en `camera_sim!`, antes de los RSOs.

# Argumentos
- `sky`: salida de `setup_star_field` (con `img` e `img_static`).
- `star_field`: campo estelar del instante (`frame_star_field!`).
- `config`: `camera_config`.

# Devuelve
- `nothing`.

# Excepciones
- Ninguna.
"""
function start_frame!(sky, star_field, config)
    if sky.is_static && star_field === sky.field     # campo estático sin estrellas tapadas
        copyto!(sky.img, sky.img_static)
    else
        fill!(sky.img, 0.0)
        paint_star_field!(sky.img, star_field, config)
    end
    return nothing
end

"""
    paint_star_field!(img, star_field, config) -> Nothing

Pinta en `img` las estrellas de `star_field` con la PSF gaussiana y suma el fondo
de cielo uniforme.

Por qué existe: es lo mismo con actitud constante (una vez) y variable (en cada imagen).

# Argumentos
- `img::Matrix{Float64}`: imagen (ny × nx); se modifica.
- `star_field`: salida de `light_sources_in_view`.
- `config`: `camera_config` (usa `intrinsics`, `fwhm_deg`, `background_level`).

# Devuelve
- `nothing`.

# Excepciones
- Ninguna.
"""
function paint_star_field!(img::Matrix{Float64}, star_field, config)
    render_psf_gaussian!(img, star_field.pixels, config.intrinsics, config.fwhm_deg)
    add_background!(img, config.background_level)
    return nothing
end

"""
    sky_background(star_field, config) -> Matrix{Float64}

Imagen de partida de cada instante con actitud constante en ECI: estrellas y fondo
de cielo, que no cambian entre imágenes. Con actitud variable (`star_field = nothing`)
devuelve una imagen vacía, que solo sirve de molde para la imagen de trabajo.

Por qué existe: con actitud constante el campo estelar se pinta una sola vez y en
cada instante se copia, en lugar de recalcularlo.

# Argumentos
- `star_field`: salida de `light_sources_in_view`, o `nothing` si la actitud cambia.
- `config`: `camera_config` (resolución, `intrinsics`, `fwhm_deg`, `background_level`).

# Devuelve
- `Matrix{Float64}` de tamaño `resolution_y × resolution_x`.

# Excepciones
- Ninguna.
"""
function sky_background(star_field, config)
    img = zeros(Float64, config.resolution_y, config.resolution_x)
    star_field === nothing || paint_star_field!(img, star_field, config)
    return img
end

"""
    finish_frame!(rng, img, image_name, outdir, config) -> Nothing

Termina la imagen de un instante: le añade ruido de Poisson (fotones) y de lectura
del sensor y la guarda como PNG en `outdir`.

Por qué existe: es el último paso de cada imagen en `camera_sim!`, después de pintar
estrellas y RSOs.

# Argumentos
- `rng::AbstractRNG`: generador aleatorio del ruido de imagen de este observador.
- `img::Matrix{Float64}`: imagen sin ruido; se modifica.
- `image_name::AbstractString`: nombre del PNG (instante).
- `outdir::AbstractString`: carpeta de imágenes del observador.
- `config`: `camera_config` (usa `read_noise_sigma` y los percentiles de `save_frame`).

# Devuelve
- `nothing`.

# Excepciones
- Las de escritura del PNG (carpeta sin permisos, disco lleno).
"""
function finish_frame!(rng::AbstractRNG, img::Matrix{Float64}, image_name::AbstractString, outdir::AbstractString, config)
    add_poisson_noise!(rng, img)
    add_read_noise!(rng, img, config.read_noise_sigma)
    save_frame(img, image_name, outdir, config)
    return nothing
end
