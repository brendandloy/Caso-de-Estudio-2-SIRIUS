# =============================================================================
# Camera_sim.jl
#
# Módulo CameraSim: simulador de la cámara de cada observador (CE3 de I. Ferrando,
# ampliado con la orientación de la cámara). En cada instante selecciona las estrellas
# (Hipparcos) y los RSOs dentro del FOV, los proyecta sobre el sensor, renderiza la
# imagen con PSF gaussiana y ruido, y guarda medidas LOS y posiciones en píxeles.
#
# Orientación de la cámara: llega como C_ci (ECI -> cámara) por instante, C_ci = C_cb · C_bi
# (ver Attitude/Mount.jl). Ejes cámara dextrógiros: x_c derecha de la imagen, y_c abajo,
# z_c = boresight.
#
# Exclusión solar: si el Sol está a menos de camera_config.sun_exclusion_deg del eje óptico,
# su luz entra en la óptica y satura la imagen; en ese instante no se genera imagen ni
# medidas. Cada instante queda en frame_status.csv, con el ángulo Sol-boresight y la parte
# de la imagen que ocupa la Tierra.
#
# Archivos del módulo (en src/Camera/):
#   Camera_sim.jl    : camera_sim! (punto de entrada, recorre los instantes), frame_conditions
#                      y las tablas de salida (empty_camera_tables, write_camera_tables)
#   Intrinsics.jl    : intrínsecos, distorsión, campo de visión y rayo de cada píxel
#   Projection.jl    : fuentes que caen en el sensor, su píxel y su flujo
#   Stars.jl         : catálogo Hipparcos y campo de estrellas de cada imagen
#   Earth.jl         : la Tierra en la imagen
#   Image.jl         : PSF, fondo, ruido y guardado del PNG
#   Measurements.jl  : objetos detectados y medidas LOS
#
# Dependencias: Types, ResultFiles (nombres de los archivos de resultados), Constants
# (DATA_DIR, SUN_VMAG), Parameters (FOV_PREFILTER_MARGIN,
# EARTH_COVERAGE_GRID_SIZE, EARTH_ALBEDO), JSONUtils (lectura de camera_config), Transformations
# (eje óptico en ECI, ángulo entre vectores) y Visibility (ángulo Sol-boresight y geometría
# de la Tierra), que deben estar cargados antes.
# =============================================================================

module CameraSim

export camera_sim!, CameraIntrinsics, camera_intrinsics, sensor_fov_deg, sun_exclusion_deg, distort, undistort

using FITSIO
using DataFrames
using Images, ImageIO
using Random
using Statistics
using StaticArrays
using LinearAlgebra
using CSV

using ..Types
using ..ResultFiles
using ..Constants: DATA_DIR, SUN_VMAG     # carpeta data/ (catálogo Hipparcos); magnitud del Sol
using ..Parameters: FOV_PREFILTER_MARGIN, EARTH_COVERAGE_GRID_SIZE, EARTH_ALBEDO   # parámetros maestros de la cámara
using ..JSONUtils: to_dict, get_number, check_keys  # lectura y validación de camera_config
using ..Transformations: boresight_eci, angle_between_deg
using ..Visibility: sun_boresight_angle_deg, earth_angular_radius_deg, earth_ray_hit, is_earth_occulted

include(joinpath(@__DIR__, "Intrinsics.jl"))
include(joinpath(@__DIR__, "Projection.jl"))
include(joinpath(@__DIR__, "Stars.jl"))
include(joinpath(@__DIR__, "Earth.jl"))
include(joinpath(@__DIR__, "Image.jl"))
include(joinpath(@__DIR__, "Measurements.jl"))

"""
    camera_sim!(data, los_measurements, photometry_data, C_ci, sun_dir, observer_name, target_names, output_path, config, noise_rngs)

Simula la cámara de un observador: en cada instante comprueba la exclusión solar
y, si el Sol no deslumbra la cámara, selecciona las estrellas y los RSOs visibles
dentro del FOV, los proyecta con la orientación de la cámara, genera la imagen (si
`image_generation_flag`) y guarda medidas LOS y posiciones en píxeles. En un
instante deslumbrado no hay imagen ni medidas. Las estrellas tapadas por la Tierra
no se pintan.

La orientación de la cámara llega como C_ci (ECI -> cámara) por instante,
calculada como C_cb · C_bi (montaje × actitud del satélite). Si es la misma en
todos los instantes, el campo estelar se calcula una sola vez, como antes; si no,
se recalcula en cada imagen.

# Argumentos
- `data::Dict{Symbol,TrajectoryData}`: trayectorias propagadas (ECI, km).
- `los_measurements`: diccionario de salida con las medidas LOS de cada observador.
- `photometry_data`: magnitud y visibilidad de cada par (observador, objetivo).
- `C_ci::AbstractVector`: DCM ECI -> cámara de este observador, una por instante.
- `sun_dir::AbstractVector`: dirección unitaria del Sol en ECI, una por instante.
- `observer_name::Symbol`: observador.
- `target_names::Vector{Symbol}`: objetivos.
- `output_path`: carpeta de resultados (se crea la del observador, `?observer_results_dir`).
- `config`: `camera_config` con los flags y `sun_exclusion_deg`.
- `noise_rngs::NoiseRNGs`: generadores aleatorios de este observador (medidas LOS e imagen).

# Devuelve
- `nothing`. Escribe `target_pixels.csv`, `frame_status.csv` (en cada instante: ángulo
  Sol-boresight, si la cámara está deslumbrada, si la Tierra está en la imagen, qué fracción
  ocupa y qué fracción de la imagen es Tierra de día), los PNG (si se piden) y
  `star_pixels.csv` (si `star_csv_flag`; con actitud variable lleva además
  las columnas `t_s` e `image_name`).

# Excepciones
- `ErrorException`: si `C_ci` o `sun_dir` no tienen un valor por instante de la trayectoria.
"""
function camera_sim!(data::Dict{Symbol,TrajectoryData}, los_measurements::Dict{Symbol, Dict{Symbol, Vector{LOSMeasurement}}}, photometry_data::Dict{Tuple{Symbol,Symbol},NamedTuple},
    C_ci::AbstractVector, sun_dir::AbstractVector, observer_name::Symbol, target_names::Vector{Symbol}, output_path, config,
    noise_rngs::NoiseRNGs)

    observer_traj = data[observer_name]
    target_trajs = [data[name] for name in target_names]
    check_time_steps(observer_name, observer_traj, C_ci, sun_dir)
    observer_measurements = los_measurements[observer_name] = Dict{Symbol, Vector{LOSMeasurement}}()

    outdir = observer_results_dir(output_path, name_from_key(observer_name))
    images_dir = joinpath(outdir, IMAGES_DIR)
    mkpath(config.image_generation_flag ? images_dir : outdir)
    tables = empty_camera_tables()
    sky = setup_star_field(C_ci, outdir, config)
    coverage_rays = earth_coverage_rays(config.intrinsics)   # solo dependen de la cámara: se calculan una vez
    pixel_rays = nothing                                     # se calculan la primera vez que se pinta la Tierra

    # --- Bucle temporal: Sol y Tierra -> estrellas -> RSOs (medidas, píxeles, PSF) -> ruido y PNG ---
    for i in eachindex(observer_traj.r)
        C, r_obs, t = C_ci[i], observer_traj.r[i], observer_traj.t[i]
        image_name = frame_name(i, t)
        status = frame_conditions(C, r_obs, sun_dir[i], config, coverage_rays)
        push!(tables.frame_status, (image_name = image_name, t_s = Float64(t), status...))
        status.is_sun_blinded && continue          # cámara deslumbrada: sin imagen ni medidas

        star_field = frame_star_field!(tables.star_catalog, sky, C, r_obs, t, image_name, config)
        detected_targets, targets_in_fov, target_pixels = targets_in_view(target_names, target_trajs, photometry_data, observer_name, r_obs, i, C, config)
        measured_targets = config.ignore_fov_for_measurements_flag ? detected_targets : targets_in_fov
        add_los_measurements!(noise_rngs.los, observer_measurements, measured_targets, t, config.los_sigma_arcsec, config.navigation_error_flag)
        log_target_pixels!(tables.target_pixel_table, observer_name, targets_in_fov, target_pixels, t, image_name)

        config.image_generation_flag || continue
        start_frame!(sky, star_field, config)
        if status.is_earth_in_view
            pixel_rays === nothing && (pixel_rays = camera_rays(config.intrinsics))
            paint_earth!(sky.img, pixel_rays, C, r_obs, sun_dir[i], config)
        end
        render_psf_gaussian!(sky.img, target_pixels, config.intrinsics, config.fwhm_deg)
        finish_frame!(noise_rngs.image, sky.img, image_name, images_dir, config)
    end

    # Con actitud variable, un único CSV con las estrellas de cada imagen
    has_star_table = !sky.is_static && config.star_csv_flag
    write_camera_tables(outdir, tables; has_star_table = has_star_table)
    return nothing
end

# Error si no hay una orientación de la cámara y una dirección del Sol por instante de la trayectoria
function check_time_steps(observer_name::Symbol, observer_traj::TrajectoryData, C_ci::AbstractVector, sun_dir::AbstractVector)
    n = length(observer_traj.r)
    length(C_ci) == n || error("camera_sim!: $(length(C_ci)) camera orientations for $n time steps of '$observer_name'.")
    length(sun_dir) == n || error("camera_sim!: $(length(sun_dir)) Sun directions for $n time steps of '$observer_name'.")
    return nothing
end

# Tablas de salida de la cámara, vacías: una fila por objeto e imagen, por estrella e imagen y por instante
empty_camera_tables() = (
    target_pixel_table   = DataFrame(observer_name = String[], target_name = String[], t_s = Float64[], image_name = String[],
                             x_pix = Int[], y_pix = Int[], vmag = Float64[]),
    star_catalog = DataFrame(t_s = Float64[], image_name = String[], x_pix = Int[], y_pix = Int[], vmag = Float64[]),
    frame_status = DataFrame(image_name = String[], t_s = Float64[], sun_angle_deg = Float64[], is_sun_blinded = Bool[],
                             is_earth_in_view = Bool[], earth_fraction = Float64[], earth_daylight_fraction = Float64[]))

# Escribe las tablas. Las de objetos y estado de cada imagen, siempre, aunque no haya PNG: qué vio
# la cámara, cuándo y dónde, y en qué instantes observó
function write_camera_tables(outdir::AbstractString, tables; has_star_table::Bool)
    has_star_table && CSV.write(joinpath(outdir, STAR_PIXELS_FILE), tables.star_catalog; delim=';')
    CSV.write(joinpath(outdir, TARGET_PIXELS_FILE), tables.target_pixel_table; delim=';')
    CSV.write(joinpath(outdir, FRAME_STATUS_FILE), tables.frame_status; delim=';')
    return nothing
end

"""
    frame_conditions(C_ci, r_obs, u_sun, config, coverage_rays) -> NamedTuple

Condiciones de observación de un instante, las de `frame_status.csv`: ángulo entre el Sol y
el eje óptico, si la cámara está deslumbrada (ángulo menor que `config.sun_exclusion_deg`)
y la Tierra en la imagen (`earth_coverage`).

Por qué existe: separa del bucle de `camera_sim!` la decisión de observar o no y lo que se
registra de cada instante.

# Argumentos
- `C_ci::AbstractMatrix`: DCM ECI -> cámara en este instante.
- `r_obs::SVector{3,Float64}`: posición del observador en ECI (km).
- `u_sun::SVector{3,Float64}`: dirección unitaria del Sol en ECI.
- `config`: `camera_config` (usa `sun_exclusion_deg` e `intrinsics`).
- `coverage_rays`: salida de `earth_coverage_rays`.

# Devuelve
- `(sun_angle_deg, is_sun_blinded, is_earth_in_view, earth_fraction, earth_daylight_fraction)`.

# Excepciones
- Ninguna.
"""
function frame_conditions(C_ci::AbstractMatrix, r_obs::SVector{3,Float64}, u_sun::SVector{3,Float64}, config, coverage_rays)
    θ_sun = sun_boresight_angle_deg(C_ci, u_sun)
    sun = (sun_angle_deg = round(θ_sun, digits = 3), is_sun_blinded = θ_sun < config.sun_exclusion_deg)
    return merge(sun, earth_coverage(C_ci, r_obs, u_sun, config.intrinsics, coverage_rays))
end

end # module CameraSim
