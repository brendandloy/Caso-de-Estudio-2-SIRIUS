# =============================================================================
# Stars.jl
#
# Catálogo de estrellas Hipparcos y campo de estrellas de cada imagen. Se incluye desde
# Camera_sim.jl.
#
# Con actitud constante en ECI, el campo de estrellas se calcula una sola vez; si la actitud
# cambia, en cada imagen.
#
# Funciones:
#   load_hipparcos     : catálogo filtrado por magnitud
#   setup_star_field   : campo de estrellas antes de recorrer los instantes
#   frame_star_field!  : campo de estrellas de un instante
#   star_catalog_rows  : filas de star_pixels.csv
# =============================================================================

"""
    load_hipparcos(path, vmag_limit) -> DataFrame

Estrellas del catálogo Hipparcos (archivo FITS) con magnitud V ≤ `vmag_limit`: `ra`, `dec` (°, ICRS)
y `mag`. Se descartan las que no tienen magnitud.
"""
function load_hipparcos(path::AbstractString, vmag_limit::Real)
    f = FITS(path)
    hdu = f[2]                  # tabla de estrellas

    # --- Coordenadas ---
    ra   = read(hdu, "RAdeg")   # grados
    dec  = read(hdu, "DEdeg")   # grados

    # --- Magnitud ---
    vmag = read(hdu, "Vmag")    # Johnson V
    
    close(f)

    # --- Filtro por magnitud ---
    mask = (vmag .<= vmag_limit) .& isfinite.(Float64.(vmag))

    return DataFrame(
        ra  = ra[mask],
        dec = dec[mask],
        mag = vmag[mask]
    )
end

"""
    setup_star_field(C_ci, outdir, config) -> NamedTuple

Prepara lo que la cámara necesita de las estrellas antes de recorrer los instantes: carga el
catálogo Hipparcos y, si la actitud es constante en ECI, calcula una sola vez el campo de
estrellas, su imagen de fondo y `star_pixels.csv`. Con actitud variable, el campo lo calcula
`frame_star_field!` en cada instante.

# Argumentos
- `C_ci`: DCM ECI -> cámara en cada instante.
- `outdir`: carpeta del observador.

# Devuelve
- `stars_all`: catálogo filtrado por magnitud.
- `is_static`: si la actitud es constante; `needs_stars`: si hacen falta estrellas (PNG o CSV).
- `field`: campo estático, o `nothing`.
- `img_static`, `img`: imagen de fondo e imagen de trabajo (`nothing` si no se generan PNG).
"""
function setup_star_field(C_ci::AbstractVector, outdir::AbstractString, config)
    stars_all = load_hipparcos(joinpath(DATA_DIR, "I_239_vmag10_reduced.fits"), config.vmag_limit)
    is_static = all(C -> C == C_ci[1], C_ci)                   # actitud constante en ECI
    needs_stars = config.image_generation_flag || config.star_csv_flag

    field = is_static && needs_stars ? light_sources_in_view(stars_all, C_ci[1], config) : nothing
    field !== nothing && config.star_csv_flag &&
        CSV.write(joinpath(outdir, STAR_PIXELS_FILE), star_catalog_rows(field); delim=';')

    img_static = config.image_generation_flag ? sky_background(field, config) : nothing
    img = config.image_generation_flag ? similar(img_static) : nothing    # imagen de trabajo, reutilizada
    return (stars_all = stars_all, is_static = is_static, needs_stars = needs_stars,
            field = field, img_static = img_static, img = img)
end

"""
    frame_star_field!(star_catalog, sky, C_ci, r_obs, t, image_name, config) -> Union{NamedTuple, Nothing}

Campo de estrellas de un instante, sin las que tapa la Tierra (`hide_stars_behind_earth`): el
estático de `setup_star_field` o, con actitud variable, uno nuevo con la orientación de la
cámara. En ese caso añade sus estrellas a `star_catalog` (si `star_csv_flag`).

Devuelve `nothing` si no hacen falta estrellas. Con actitud constante y sin estrellas tapadas,
es el mismo objeto que `sky.field`.

# Argumentos
- `sky`: salida de `setup_star_field`.
- `C_ci`: DCM ECI -> cámara; `r_obs`: posición del observador en ECI (km).
- `t`, `image_name`: instante (s) y nombre de su imagen.
"""
function frame_star_field!(star_catalog::DataFrame, sky, C_ci::AbstractMatrix, r_obs::SVector{3,Float64},
                           t::Real, image_name::AbstractString, config)
    sky.needs_stars || return nothing
    cam = config.intrinsics
    sky.is_static && return hide_stars_behind_earth(sky.field, r_obs, C_ci, cam)
    field = hide_stars_behind_earth(light_sources_in_view(sky.stars_all, C_ci, config), r_obs, C_ci, cam)
    if config.star_csv_flag
        rows = star_catalog_rows(field)
        insertcols!(rows, 1, :t_s => Float64(t), :image_name => image_name)   # primeras columnas: instante e imagen
        append!(star_catalog, rows)
    end
    return field
end

# Filas de star_pixels.csv para un campo estelar: píxel (x, y) y magnitud de cada estrella
star_catalog_rows(star_field) = DataFrame(x_pix = star_field.pixels.x, y_pix = star_field.pixels.y, vmag = star_field.light_sources.mag)
