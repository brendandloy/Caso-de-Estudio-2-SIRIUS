# =============================================================================
# Measurements.jl
#
# Objetos que detecta la cámara y sus medidas: dirección (LOS) con su error y posición en
# píxeles. Se incluye desde Camera_sim.jl.
#
# Funciones:
#   detected_targets_table, targets_in_view : objetos visibles y dentro del sensor
#   add_los_measurements!, add_los_noise    : medidas LOS con ruido
#   log_target_pixels!                      : filas de target_pixels.csv
# =============================================================================

"""
    detected_targets_table(target_names, target_trajs, photometry_data, observer_name, r_obs, i, vmag_limit) -> DataFrame

RSOs que detecta el observador en el instante de índice `i`: visibles según la fotometría (línea
de visión libre y no en umbra) y con magnitud `V ≤ vmag_limit`, la misma magnitud límite que se
aplica a las estrellas. Tabla con `target_name`, `ra`, `dec` (°) y `mag`.

Es el único punto donde se decide qué RSOs entran en la imagen, en `target_pixels.csv` y en las
medidas LOS, así que el corte de magnitud vale para todos.

# Argumentos
- `target_trajs`: trayectorias de los objetivos (ECI, km), en el orden de `target_names`.
- `photometry_data`: `vmag` e `is_visible` de cada par (observador, objetivo).
- `r_obs`: posición del observador en ECI (km).
"""
function detected_targets_table(target_names::Vector{Symbol}, target_trajs::Vector{TrajectoryData},
    photometry_data::AbstractDict{Tuple{Symbol,Symbol},<:NamedTuple},
    observer_name::Symbol, r_obs::SVector{3,Float64}, i::Int, vmag_limit::Real)

    target_name_col = Symbol[]
    ra_col  = Float64[]
    dec_col = Float64[]
    mag_col = Float64[]

    @inbounds for (target_name, target_traj) in zip(target_names, target_trajs)
        phot = photometry_data[(observer_name, target_name)]
        phot.is_visible[i] || continue

        vmag = phot.vmag[i]
        (isfinite(vmag) && vmag <= vmag_limit) || continue    # más débil que el límite: no se detecta

        # Dirección observador -> objetivo como ascensión recta y declinación
        rel = target_traj.r[i] - r_obs
        d = norm(rel)
        d > 0.0 || continue
        
        α, δ = vec_to_radec(rel / d)

        push!(target_name_col, target_name)
        push!(ra_col, α)
        push!(dec_col, δ)
        push!(mag_col, vmag)
    end

    return DataFrame(target_name = target_name_col, ra = ra_col, dec = dec_col, mag = mag_col)
end

"""
    targets_in_view(target_names, target_trajs, photometry_data, observer_name, r_obs, i, C_ci, config) -> (DataFrame, DataFrame, NamedTuple)

RSOs que detecta el observador en el instante de índice `i` (`?detected_targets_table`) y, de
ellos, los que caen en el sensor (`light_sources_in_view`), con sus píxeles. `C_ci` es la DCM
ECI -> cámara de ese instante.

# Devuelve
- `(detected_targets, targets_in_fov, target_pixels)`: las dos tablas, con `target_name`, `ra`,
  `dec` (°) y `mag`, y los `(x, y, flux)` de los que caen en el sensor.
"""
function targets_in_view(target_names, target_trajs, photometry_data, observer_name::Symbol, r_obs::SVector{3,Float64},
                        i::Int, C_ci::AbstractMatrix, config)
    detected_targets = detected_targets_table(target_names, target_trajs, photometry_data, observer_name, r_obs, i, config.vmag_limit)
    nrow(detected_targets) == 0 && return detected_targets, detected_targets, (x = Int[], y = Int[], flux = Float64[])

    targets_in_fov, target_pixels = light_sources_in_view(detected_targets, C_ci, config)
    return detected_targets, targets_in_fov, target_pixels
end

"""
    add_los_noise(rng, u, σ_rad) -> SVector{3,Float64}

Dirección `u` (unitaria) con un error angular gaussiano de desviación `σ_rad` (rad) en cada una de
las dos direcciones perpendiculares a ella; el resultado se normaliza.
"""
function add_los_noise(rng::AbstractRNG, u::SVector{3,Float64}, σ_rad::Real)
    σ = Float64(σ_rad)

    if σ <= 0.0
        return u
    end

    # Base ortonormal del plano perpendicular a u, con el eje de referencia menos alineado con ella
    ref = abs(u[3]) < 0.9 ? SVector{3,Float64}(0.0, 0.0, 1.0) : SVector{3,Float64}(1.0, 0.0, 0.0)

    e1 = normalize(cross(u, ref))
    e2 = normalize(cross(u, e1))

    du = σ * randn(rng) * e1 + σ * randn(rng) * e2

    return normalize(u + du)
end

"""
    add_los_measurements!(rng, observer_measurements, detected_targets, t, los_sigma_arcsec, has_meas_error)

Añade a `observer_measurements` una medida LOS por objetivo de `detected_targets` en el instante `t`
(s): dirección verdadera en ECI, magnitud y dirección con error (`los_sigma_arcsec`, ″). Sin error
de medida (`has_meas_error = false`), la dirección con error es `NaN`.
"""
function add_los_measurements!(rng::AbstractRNG, observer_measurements::Dict{Symbol,Vector{LOSMeasurement}}, detected_targets::DataFrame, t::Float64,
                   los_sigma_arcsec::Real, has_meas_error::Bool)

    σ_los = deg2rad(Float64(los_sigma_arcsec) / 3600.0)

    @inbounds for k in 1:nrow(detected_targets)

        target_name = detected_targets.target_name[k]

        u_true = radec_to_vec(detected_targets.ra[k], detected_targets.dec[k])
        u_meas = has_meas_error ? add_los_noise(rng, u_true, σ_los) : SVector{3,Float64}(NaN, NaN, NaN)

        target_measurements = get!(observer_measurements, target_name) do
            LOSMeasurement[]
        end

        push!(target_measurements,
            LOSMeasurement(
                t,
                u_true,
                u_meas,
                Float64(detected_targets.mag[k])
            )
        )
    end

    return nothing
end

"""
    log_target_pixels!(target_pixel_table, observer_name, targets_in_fov, target_pixels, t, image_name) -> Nothing

Añade a `target_pixel_table` (el contenido de `target_pixels.csv`) una fila por RSO en el FOV:
observador, objetivo, instante `t` (s), imagen, píxel (x, y) y magnitud con 3 decimales.
"""
function log_target_pixels!(target_pixel_table::DataFrame, observer_name::Symbol, targets_in_fov::DataFrame, target_pixels,
                     t::Real, image_name::AbstractString)
    for j in 1:nrow(targets_in_fov)
        push!(target_pixel_table, (
            observer_name = name_from_key(observer_name),
            target_name   = name_from_key(targets_in_fov.target_name[j]),
            t_s           = Float64(t),
            image_name    = image_name,
            x_pix         = target_pixels.x[j],
            y_pix         = target_pixels.y[j],
            vmag          = round(targets_in_fov.mag[j], digits = 3)
        ))
    end
    return nothing
end
