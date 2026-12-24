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

Núcleo gaussiano normalizado (suma 1) de la PSF, `exp(-Δx²/2σ_x² - Δy²/2σ_y²)`, con
σ = FWHM / (2√(2 ln 2)) y cortado a `k_sigma` σ. Devuelve la matriz `K`, de
(2ry + 1) × (2rx + 1), y sus semianchos `rx`, `ry` (px).

Cada eje lleva su FWHM (px, en columnas y en filas) porque con píxeles no cuadrados
(f_x ≠ f_y) una PSF circular en el cielo es elíptica en el sensor.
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

Suma a `img` la PSF gaussiana de cada fuente de `pixels`, el `(x, y, flux)` de
`light_sources_in_view`.

La FWHM angular (°) se pasa a píxeles con la escala del centro de la imagen en cada eje,
`f_x · fwhm` y `f_y · fwhm`. El skew no se tiene en cuenta en la PSF (α ≈ 0 en sensores
reales).
"""
function render_psf_gaussian!(img::Matrix{Float64}, pixels::NamedTuple, cam::CameraIntrinsics,
                              fwhm_deg::Real; k_sigma::Real = 4.0)

    x = pixels.x
    y = pixels.y
    flux = pixels.flux

    ny, nx = size(img)

    # La mancha es igual para todas las fuentes: un solo núcleo, escalado por el flujo de cada una
    fwhm_rad = deg2rad(Float64(fwhm_deg))
    K, rx, ry = gaussian_kernel(cam.fx_px * fwhm_rad, cam.fy_px * fwhm_rad; k_sigma = k_sigma)

    @inbounds for k in eachindex(x)

        ix0 = x[k]
        iy0 = y[k]

        # Mancha entera fuera de la imagen: nada que pintar
        if ix0 + rx < 1 || ix0 - rx > nx || iy0 + ry < 1 || iy0 - ry > ny
            continue
        end

        # Suma el núcleo centrado en el píxel de la fuente, solo la parte que cae en la imagen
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

# Suma el fondo de cielo uniforme, en unidades de flujo
function add_background!(img::Matrix{Float64}, level::Real)
    img .+= level
    return nothing
end

# Sorteo de una Poisson de media λ con el algoritmo de Knuth: multiplica uniformes hasta bajar de
# exp(-λ). Exacto, pero el número de sorteos crece con λ
@inline function poisson_knuth(rng::AbstractRNG, λ::Float64)
    L = exp(-λ)
    k = 0
    p = 1.0
    while p > L
        k += 1
        p *= rand(rng)
    end
    return k - 1
end

# Sorteo de una Poisson de media λ: exacto (Knuth) si λ < 30 y, si no, con la aproximación normal
# N(λ, λ), mucho más rápida y casi igual a partir de ese valor
@inline function poisson_sample(rng::AbstractRNG, λ::Float64)
    if λ <= 0.0
        return 0
    elseif λ < 30.0
        return poisson_knuth(rng, λ)
    else
        # Se redondea al entero más cercano y nunca es negativa
        x = λ + sqrt(λ) * randn(rng)
        return Int(floor(x < 0.0 ? 0.0 : x + 0.5))
    end
end

# Ruido de fotones: cada píxel pasa a ser un sorteo de Poisson cuya media es su flujo
function add_poisson_noise!(rng::AbstractRNG, img::Matrix{Float64})
    @inbounds for idx in eachindex(img)
        λ = img[idx]
        img[idx] = Float64(poisson_sample(rng, λ))
    end

    return nothing
end

# Ruido de lectura del sensor: gaussiano, de media cero y desviación `sigma` (unidades de flujo)
function add_read_noise!(rng::AbstractRNG, img::Matrix{Float64}, sigma::Real)
    σ = Float64(sigma)

    @inbounds for idx in eachindex(img)
        img[idx] += σ * randn(rng)
    end

    return nothing
end

"""
    prepare_display!(img, upper_percentile, lower_percentage)

Ajusta el contraste de la imagen para guardarla, a [0, 1]. El blanco es el percentil
`upper_percentile` de los píxeles y el negro, el `lower_percentage` % de ese blanco.

La escala depende de cada imagen: el mismo objeto puede verse más o menos claro en dos imágenes si
cambia lo demás (p. ej. si entra la Tierra).
"""
function prepare_display!(img::Matrix{Float64}, upper_percentile::Real, lower_percentage::Real)
    v = vec(img)
    vmax = quantile(v, upper_percentile/100)
    # El negro se mide desde cero, no desde el mínimo de la imagen
    vmin = (lower_percentage / 100) * vmax

    scale = max(vmax - vmin, eps(Float64))

    img .= clamp.((img .- vmin) ./ scale, 0, 1.0)

    return nothing
end

# Guarda la imagen como PNG en escala de grises, con el contraste ajustado en una copia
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

Primer paso de cada imagen, antes de los RSOs: deja en la imagen de trabajo `sky.img` las
estrellas y el fondo del instante.

Si el campo de estrellas es el estático sin cambios, copia la imagen de fondo ya calculada; si
no (actitud variable, o la Tierra tapa estrellas), la pinta de nuevo. `sky` es la salida de
`setup_star_field` y `star_field`, la de `frame_star_field!`.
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

Pinta en `img` las estrellas de `star_field` (`light_sources_in_view`) con la PSF gaussiana y
suma el fondo de cielo uniforme (`background_level`).
"""
function paint_star_field!(img::Matrix{Float64}, star_field, config)
    render_psf_gaussian!(img, star_field.pixels, config.intrinsics, config.fwhm_deg)
    add_background!(img, config.background_level)
    return nothing
end

"""
    sky_background(star_field, config) -> Matrix{Float64}

Imagen de fondo con las estrellas y el cielo, de `resolution_y × resolution_x` píxeles.

Con actitud constante, las estrellas no se mueven: se pinta una vez y se copia en cada
instante, en lugar de recalcularla. Con actitud variable, `star_field` es `nothing` y la imagen
sale vacía, como molde para la imagen de trabajo.
"""
function sky_background(star_field, config)
    img = zeros(Float64, config.resolution_y, config.resolution_x)
    star_field === nothing || paint_star_field!(img, star_field, config)
    return img
end

"""
    finish_frame!(rng, img, image_name, outdir, config) -> Nothing

Último paso de cada imagen, con las estrellas y los RSOs ya pintados: le añade ruido de Poisson
(fotones) y de lectura del sensor y la guarda como PNG en `outdir`. `rng` es el generador del
ruido de imagen de este observador.
"""
function finish_frame!(rng::AbstractRNG, img::Matrix{Float64}, image_name::AbstractString, outdir::AbstractString, config)
    add_poisson_noise!(rng, img)
    add_read_noise!(rng, img, config.read_noise_sigma)
    save_frame(img, image_name, outdir, config)
    return nothing
end
