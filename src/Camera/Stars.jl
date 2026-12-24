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

function load_hipparcos(path::AbstractString, vmag_limit::Real)

    f = FITS(path)
    hdu = f[2] 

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

Prepara lo que la cámara necesita de las estrellas antes del bucle temporal: carga
el catálogo Hipparcos y, si la actitud es constante en ECI, calcula una sola vez el
campo estelar, su imagen de fondo y `star_pixels.csv`.

Por qué existe: con actitud constante las estrellas no se mueven en la imagen y no
hace falta recalcularlas en cada instante; con actitud variable se recalculan en
`frame_star_field!`.

# Argumentos
- `C_ci::AbstractVector`: DCM ECI -> cámara en cada instante.
- `outdir::AbstractString`: carpeta del observador.
- `config`: `camera_config` con los flags.

# Devuelve
- `(stars_all, is_static, needs_stars, field, img_static, img)`: catálogo, si la
  actitud es constante, si hacen falta estrellas (PNG o CSV), campo estático (o
  `nothing`), imagen de fondo e imagen de trabajo (`nothing` si no se generan PNG).

# Excepciones
- Las de lectura del catálogo FITS (`load_hipparcos`).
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

Campo estelar de un instante: el estático de `setup_star_field` o, con actitud
variable, uno nuevo con la orientación de la cámara, sin las estrellas que tapa la
Tierra (`hide_stars_behind_earth`). Con actitud variable, sus estrellas se añaden a
`star_catalog` (si `star_csv_flag`).

Por qué existe: separa del bucle de `camera_sim!` la diferencia entre actitud
constante y variable.

# Argumentos
- `star_catalog::DataFrame`: estrellas de cada imagen (actitud variable); se modifica.
- `sky`: salida de `setup_star_field`.
- `C_ci::AbstractMatrix`: DCM ECI -> cámara en este instante.
- `r_obs::SVector{3,Float64}`: posición del observador en ECI (km).
- `t::Real`, `image_name::AbstractString`: instante (s) y nombre de su imagen.
- `config`: `camera_config`.

# Devuelve
- El campo estelar (`light_sources_in_view`), o `nothing` si no hacen falta estrellas. Con actitud
  constante y sin estrellas tapadas, es el mismo objeto que `sky.field`.

# Excepciones
- Ninguna.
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
