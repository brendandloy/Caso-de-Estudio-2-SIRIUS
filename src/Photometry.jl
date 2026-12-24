# =============================================================================
# Photometry.jl
#
# Módulo Photometry: magnitud aparente de cada objetivo visto desde cada observador
# en cada instante, con el modelo de reflexión de Phong por facetas (Ortiz,
# CE2). Antes comprueba con Visibility que el objetivo está en línea de
# visión y qué fracción ν del disco solar ve (función de sombra): en umbra (ν = 0)
# no se ve, y en penumbra su flujo se multiplica por ν. El deslumbramiento por el
# Sol es de la cámara, no del objetivo: lo comprueba CameraSim con la exclusión solar.
#
# Funciones: compute_apparent_magnitude (API), _compute_apparent_magnitude_epoch,
# _phong_model.
#
# Unidades: posiciones y distancias en km, áreas de las facetas en km² (A/d² sin
# unidades); phi_sun de photometry_config.
# =============================================================================

module Photometry

export compute_apparent_magnitude

using ..Types
using ..Visibility      # función de sombra y línea de visión
using ..Geometry: TargetModel

using LinearAlgebra
using StaticArrays

# =============================================================================
# Public API
# =============================================================================

"""
    compute_apparent_magnitude(observer_traj, target_traj, sun_dir, target_model, phot_cfg, DCM_t) -> NamedTuple

Magnitud aparente de un objetivo visto desde un observador en cada instante: la que la cámara
convierte en flujo y la que se guarda en las medidas LOS.

# Argumentos
- `observer_traj`, `target_traj`: trayectorias (ECI, km).
- `sun_dir`: dirección unitaria del Sol en ECI; `DCM_t`: DCM cuerpo -> ECI del objetivo. Las dos,
  una por instante.
- `target_model`: facetas y propiedades ópticas del objetivo (`generate_target_model`).
- `phot_cfg`: bloque `photometry_config` (usa `phi_sun`).

# Devuelve
- `(t, vmag, shadow_fraction, is_eclipsed, is_occluded, is_visible)`, un vector por campo:
  `shadow_fraction` es ν (1 iluminado, 0 umbra), `is_eclipsed` indica umbra y `vmag = Inf` si el
  objetivo no se ve.
"""
function compute_apparent_magnitude(observer_traj::TrajectoryData, target_traj::TrajectoryData, sun_dir::Vector{SVector{3,Float64}},
    target_model::TargetModel, phot_cfg, DCM_t::Vector{SMatrix{3,3,Float64,9}})

    N = length(observer_traj.t)

    vmag            = Vector{Float64}(undef, N)
    shadow_fraction = Vector{Float64}(undef, N)
    is_eclipsed     = falses(N)
    is_occluded     = falses(N)
    is_visible      = falses(N)

    u_n_eci = similar(target_model.normals)           # normales en ECI, reutilizadas en cada instante

    @inbounds for k in 1:N

        # Normales de las facetas: de ejes cuerpo a ECI
        mul!(u_n_eci, DCM_t[k], target_model.normals)

        res = _compute_apparent_magnitude_epoch(observer_traj.r[k], target_traj.r[k], sun_dir[k],
                                                u_n_eci, target_model, phot_cfg)

        vmag[k]            = res.vmag
        shadow_fraction[k] = res.shadow_fraction
        is_eclipsed[k]     = res.is_eclipsed
        is_occluded[k]     = res.is_occluded
        is_visible[k]      = res.is_visible
    end

    return (
        t = observer_traj.t,
        vmag = vmag,
        shadow_fraction = shadow_fraction,
        is_eclipsed = is_eclipsed,
        is_occluded = is_occluded,
        is_visible = is_visible
    )
end

# =============================================================================
# Internal photometry logic
# =============================================================================

"""
    _compute_apparent_magnitude_epoch(r_obs, r_target, u_sun, u_n_eci, target_model, phot_cfg) -> NamedTuple

Visibilidad y magnitud en un instante: si el objetivo está en umbra (ν = 0) o tapado por la
Tierra, `vmag = Inf`; si no, la del modelo de Phong con el flujo multiplicado por la función de
sombra ν, es decir, `V = V_Phong - 2,5 log₁₀ ν` (Montenbruck y Gill, 2000, sec. 3.4.2).

`u_n_eci` son las normales de las facetas en ECI (3 × M), que se dan ya giradas; las posiciones,
en ECI (km). Devuelve los mismos campos que `compute_apparent_magnitude`, salvo `t`.
"""
@inline function _compute_apparent_magnitude_epoch(r_obs::SVector{3,Float64}, r_target::SVector{3,Float64},
    u_sun::SVector{3,Float64}, u_n_eci, target_model::TargetModel, phot_cfg)

    # 1. ¿Le da el Sol? ¿Lo tapa la Tierra?
    ν = shadow_function(r_target, u_sun)
    is_eclipsed = ν <= 0.0                            # umbra
    has_los = has_line_of_sight(r_obs, r_target)
    is_occluded = !has_los

    if is_eclipsed || is_occluded
        return (vmag = Inf, 
                shadow_fraction = ν,
                is_eclipsed = is_eclipsed, 
                is_occluded = is_occluded,
                is_visible = false)
    end

    # 2. Magnitud con el modelo de reflexión
    v_obs = r_obs - r_target
    d = norm(v_obs)
    u_obs = v_obs / d

    vmag, has_valid_facets = _phong_model(d, u_n_eci, u_sun, u_obs, target_model, phot_cfg)
    vmag -= 2.5 * log10(ν)                            # penumbra: flujo × ν (ν = 1 iluminado: sin cambio)

    return (vmag = vmag, 
            shadow_fraction = ν,
            is_eclipsed = false, 
            is_occluded = false,
            is_visible = has_valid_facets)
end

"""
    _phong_model(d, u_n, u_sun, u_obs, target_model, phot_cfg) -> (Float64, Bool)

Magnitud del flujo reflejado hacia el observador con el modelo de Phong (Ortiz, CE2), sumado
faceta a faceta. Para cada faceta j vista e iluminada (cos θ_in > 0 y cos θ_v > 0):

    F_j = Φ (C_diff + C_spec cos^α(θ_s) / cos θ_in) cos θ_in · A_j cos θ_v / d²

con θ_in el ángulo entre la normal n y el Sol s, θ_v entre n y el observador, y θ_s entre el
observador y la dirección especular u_spec = 2 (n·s) n - s, que ya es unitaria:
|u_spec|² = 4 (n·s)² - 4 (n·s)² + 1 = 1. La magnitud sale de F = Σ F_j.

# Argumentos
- `d`: distancia observador-objetivo (km).
- `u_n`: normales de las facetas en ECI (3 × M).
- `u_sun`, `u_obs`: direcciones unitarias del objetivo al Sol y al observador (ECI).

# Devuelve
- `(vmag, true)`, o `(Inf, false)` si ninguna faceta está a la vez iluminada y vista.
"""
function _phong_model(d::Float64, u_n, u_sun::SVector{3,Float64}, u_obs::SVector{3,Float64},
    target_model::TargetModel, phot_cfg)

    TOL = 1e-9
    F_tot = 0.0                                       # flujo total (sin dividir aún por d²)
    has_valid_facets = false

    for j in axes(u_n, 2)
        n = SVector(u_n[1, j], u_n[2, j], u_n[3, j])  # normal de la faceta j (ECI)
        cos_in = dot(n, u_sun)
        cos_v  = dot(n, u_obs)
        (cos_in > TOL && cos_v > TOL) || continue     # faceta no iluminada o no vista
        has_valid_facets = true

        u_spec = 2.0 * cos_in * n - u_sun             # dirección de reflexión especular (unitaria)
        cos_s = max(dot(u_spec, u_obs), 0.0)
        rho_spec = target_model.C_spec * cos_s^target_model.alpha / cos_in
        F_tot += phot_cfg.phi_sun * (target_model.C_diff + rho_spec) * cos_in * target_model.areas[j] * cos_v
    end
    has_valid_facets || return (Inf, false)

    F_tot /= d^2
    # [PENDIENTE] Origen de la constante -12.6988 por justificar (Vref_phong y Fref_phong no se usan); ver docs/pendientes.md
    vmag = -12.6988 - 2.5 * log10(F_tot)

    return (vmag, true)
end
end # module Photometry
