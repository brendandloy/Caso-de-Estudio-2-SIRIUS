# =============================================================================
# Measurements.jl
#
# Objetos que detecta la cámara y sus medidas: dirección (LOS) con su error y posición en
# píxeles. Se incluye desde Camera_sim.jl.
#
# Funciones:
#   detected_targets_table, targets_in_view : objetos visibles y dentro del sensor
#   add_los_measurements!, add_los_noise    : medidas LOS con ruido
#   log_target_pixels!                      : filas de debris_positions.csv
# =============================================================================

"""
    detected_targets_table(obj_names, obj_trajs, photometry_data, obs_name, r_obs, i, vmag_lim) -> DataFrame

RSOs que detecta el observador en el instante `i`: visibles según la fotometría (línea de
visión libre y no en umbra) y con magnitud `V ≤ vmag_lim`, la misma magnitud límite de la
cámara que se aplica a las estrellas del catálogo.

Por qué existe: es el único punto donde se decide qué RSOs entran en la imagen, en
`debris_positions.csv` y en las medidas LOS, así que el corte de magnitud vale para todos.

# Argumentos
- `obj_names`, `obj_trajs`: objetivos y sus trayectorias (ECI, km).
- `photometry_data`: `Vmag` e `is_visible` de cada par (observador, objetivo).
- `obs_name::Symbol`, `r_obs::SVector{3,Float64}`: observador y su posición (ECI, km).
- `i::Int`: índice del instante.
- `vmag_lim::Real`: magnitud límite de la cámara (`Vmag_lim` de `camera_config`).

# Devuelve
- `DataFrame` con `obj_name`, `ra`, `dec` (°) y `mag`.

# Excepciones
- Ninguna.
"""
function detected_targets_table(obj_names::Vector{Symbol}, obj_trajs::Vector{TrajectoryData},
    photometry_data::AbstractDict{Tuple{Symbol,Symbol},<:NamedTuple},
    obs_name::Symbol, r_obs::SVector{3,Float64}, i::Int, vmag_lim::Real)

    obj_name_col = Symbol[]
    ra_col  = Float64[]
    dec_col = Float64[]
    mag_col = Float64[]

    @inbounds for (obj_name, obj_traj) in zip(obj_names, obj_trajs)
        phot = photometry_data[(obs_name, obj_name)]
        phot.is_visible[i] || continue

        m_obj = phot.Vmag[i]
        (isfinite(m_obj) && m_obj <= vmag_lim) || continue    # más débil que el límite: no se detecta

        rel = obj_traj.r[i] - r_obs
        d = norm(rel)
        d > 0.0 || continue
        
        α, δ = vec_to_radec(rel / d)

        push!(obj_name_col, obj_name)
        push!(ra_col, α)
        push!(dec_col, δ)
        push!(mag_col, m_obj)
    end

    return DataFrame(obj_name = obj_name_col, ra = ra_col, dec = dec_col, mag = mag_col)
end

"""
    targets_in_view(obj_names, obj_trajs, photometry_data, obs_name, r_obs, i, C_ci, config) -> (DataFrame, DataFrame, NamedTuple)

RSOs que detecta el observador en el instante `i` (iluminados, en LOS y con `V ≤ Vmag_lim`,
ver `detected_targets_table`) y, de ellos, los que caen en el sensor de la cámara
(`light_sources_in_view`), con sus píxeles.

Por qué existe: separa la selección de RSOs del bucle de `camera_sim!`.

# Argumentos
- `obj_names`, `obj_trajs`: objetivos y sus trayectorias.
- `photometry_data`: magnitud y visibilidad de cada par (observador, objetivo).
- `obs_name::Symbol`, `r_obs::SVector{3,Float64}`: observador y su posición (ECI, km).
- `i::Int`: índice del instante.
- `C_ci::AbstractMatrix`: DCM ECI -> cámara en este instante.
- `config`: `camera_config` (usa `intrinsics`, `mag0`, `flux0` y `Vmag_lim`).

# Devuelve
- `(debris, debris_fov, render_debris)`: tablas con `obj_name`, `ra`, `dec` (°) y `mag`,
  y los `(x, y, flux)` de los que caen en el sensor.

# Excepciones
- Ninguna.
"""
function targets_in_view(obj_names, obj_trajs, photometry_data, obs_name::Symbol, r_obs::SVector{3,Float64},
                        i::Int, C_ci::AbstractMatrix, config)
    debris = detected_targets_table(obj_names, obj_trajs, photometry_data, obs_name, r_obs, i, config.Vmag_lim)
    nrow(debris) == 0 && return debris, debris, (x = Int[], y = Int[], flux = Float64[])

    debris_fov, render_debris = light_sources_in_view(debris, C_ci, config)
    return debris, debris_fov, render_debris
end

function add_los_noise(rng::AbstractRNG, u::SVector{3,Float64}, σ_rad::Real)
    σ = Float64(σ_rad)

    if σ <= 0.0
        return u
    end

    # Build an orthonormal basis in the plane normal to the LOS.
    ref = abs(u[3]) < 0.9 ? SVector{3,Float64}(0.0, 0.0, 1.0) : SVector{3,Float64}(1.0, 0.0, 0.0)

    e1 = normalize(cross(u, ref))
    e2 = normalize(cross(u, e1))

    du = σ * randn(rng) * e1 + σ * randn(rng) * e2

    return normalize(u + du)
end

function add_los_measurements!(rng::AbstractRNG, obs_measurements::Dict{Symbol,Vector{LOSMeasurement}}, debris::DataFrame, t::Float64,
                   los_sigma_arcsec::Real, has_meas_error::Bool)

    σ_los = deg2rad(Float64(los_sigma_arcsec) / 3600.0)

    @inbounds for k in 1:nrow(debris)

        obj_name = debris.obj_name[k]

        u_true = radec_to_vec(debris.ra[k], debris.dec[k])
        u_meas = has_meas_error ? add_los_noise(rng, u_true, σ_los) : SVector{3,Float64}(NaN, NaN, NaN)

        obj_measurements = get!(obs_measurements, obj_name) do
            LOSMeasurement[]
        end

        push!(obj_measurements,
            LOSMeasurement(
                t,
                u_true,
                u_meas,
                Float64(debris.mag[k])
            )
        )
    end

    return nothing
end

"""
    log_target_pixels!(debris_log, obs_name, debris_fov, render_debris, image_name) -> Nothing

Añade a `debris_log` una fila por RSO en el FOV: observador, objetivo, imagen,
píxel (x, y) y magnitud (texto con 3 decimales y coma decimal).

Por qué existe: es el contenido de `debris_positions.csv`; separa su formato del bucle.

# Argumentos
- `debris_log::DataFrame`: tabla de salida; se modifica.
- `obs_name::Symbol`: observador.
- `debris_fov::DataFrame`: RSOs en el FOV (`targets_in_view`).
- `render_debris`: sus píxeles (`compute_pixels_and_flux`).
- `image_name::AbstractString`: imagen (instante) a la que corresponden.

# Devuelve
- `nothing`.

# Excepciones
- Ninguna.
"""
function log_target_pixels!(debris_log::DataFrame, obs_name::Symbol, debris_fov::DataFrame, render_debris,
                     image_name::AbstractString)
    for j in 1:nrow(debris_fov)
        push!(debris_log, (
            observer_name = String(obs_name),
            debris_name   = String(debris_fov.obj_name[j]),
            image_name    = image_name,
            x_pix         = render_debris.x[j],
            y_pix         = render_debris.y[j],
            Vmag          = replace(string(round(debris_fov.mag[j], digits = 3)), "." => ",")
        ))
    end
    return nothing
end
