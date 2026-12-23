# =============================================================================
# modified_equinoctial.jl
#
# Estado orbital en elementos equinocciales modificados, s = [p, f, g, h, k, L]
# (Walker et al., 1985, ec. 2), a partir de los keplerianos:
#   p = a(1 − e²)                 semilado recto (km)
#   f = e cos(ω+Ω)                componentes del vector excentricidad en los
#   g = e sin(ω+Ω)                ejes equinocciales f̂, ĝ
#   h = tan(i/2) cos Ω            orientación del plano orbital
#   k = tan(i/2) sin Ω
#   L = Ω + ω + ν                 longitud verdadera (rad)
#
# Sin perturbaciones, los cinco primeros son constantes y solo avanza L. Valen
# para órbitas circulares y ecuatoriales, donde los keplerianos no están
# definidos; la única singularidad es i = 180°.
#
# Convenio de L: from_cartesian la da en (−π, π] y al integrar se acumula (2π por
# vuelta). No se reduce: L solo entra en senos y cosenos, y así las medias entre
# puntos sigma no saltan. Límite conocido: tras miles de vueltas se pierde precisión.
#
# Referencias:
#   Walker, Ireland y Owens (1985), Celestial Mechanics 36, 409-419, ec. 2 y 9, con
#     la errata de (1986), Celestial Mechanics 38, 391-392: en la ec. 9 original,
#     dg/dt lleva cos L en lugar de sin L y el signo del término en N cambiado.
#   Pontani (2021), J. Optim. Theory Appl. 191, ec. 1-7 (las mismas, ya corregidas).
# Dependencias: LinearAlgebra.
# =============================================================================

# 1 + cos i por debajo del cual se considera i = 180° (h y k divergen)
const RETROGRADE_EQUATORIAL_TOL = 1e-12

"""
    ModifiedEquinoctial()

Elementos equinocciales modificados `[p, f, g, h, k, L]` (km, –, –, –, –, rad)
respecto a ECI. Definición y convenio de L, en la cabecera de
`modified_equinoctial.jl`.
"""
struct ModifiedEquinoctial <: OrbitStateType end

"""
    equinoctial_axes(h, k) -> (f_hat, g_hat, w_hat)

Ejes equinocciales en ECI (unitarios): `f_hat` y `g_hat` en el plano orbital y
`w_hat` según el momento angular. L se mide desde `f_hat` hacia `g_hat`.

Es la rotación Rz(Ω)·Rx(i)·Rz(−Ω) aplicada a los ejes x, y, z, escrita con
h = tan(i/2) cos Ω y k = tan(i/2) sin Ω.
"""
function equinoctial_axes(h::Float64, k::Float64)
    s2 = 1.0 + h^2 + k^2
    f_hat = [1.0 + h^2 - k^2, 2.0 * h * k, -2.0 * k] / s2
    g_hat = [2.0 * h * k, 1.0 - h^2 + k^2, 2.0 * h] / s2
    w_hat = [2.0 * k, -2.0 * h, 1.0 - h^2 - k^2] / s2
    return f_hat, g_hat, w_hat
end

# p sale del momento angular (h² = μp); h y k, de su dirección; f y g, del vector
# excentricidad e = v × h/μ − r/r; y L, del ángulo de r en los ejes equinocciales
function from_cartesian(::ModifiedEquinoctial, x::AbstractVector{Float64})
    r, v = x[1:3], x[4:6]
    h_vec = cross(r, v)
    w_hat = h_vec / norm(h_vec)

    one_plus_cos_i = 1.0 + w_hat[3]
    one_plus_cos_i > RETROGRADE_EQUATORIAL_TOL ||
        error("Modified equinoctial elements are singular for i = 180 deg.")
    h = -w_hat[2] / one_plus_cos_i
    k = w_hat[1] / one_plus_cos_i

    f_hat, g_hat, _ = equinoctial_axes(h, k)
    ecc_vec = cross(v, h_vec) / MU_EARTH - r / norm(r)

    p = dot(h_vec, h_vec) / MU_EARTH
    L = atan(dot(r, g_hat), dot(r, f_hat))
    return [p, dot(ecc_vec, f_hat), dot(ecc_vec, g_hat), h, k, L]
end

# r = p/w, con w = 1 + f cos L + g sin L, en la dirección que marca L
function to_cartesian(::ModifiedEquinoctial, s::AbstractVector{Float64})
    p, f, g, h, k, L = s
    f_hat, g_hat, _ = equinoctial_axes(h, k)
    sin_L, cos_L = sincos(L)

    r_norm = p / (1.0 + f * cos_L + g * sin_L)
    r = r_norm * (cos_L * f_hat + sin_L * g_hat)
    v = sqrt(MU_EARTH / p) * (-(g + sin_L) * f_hat + (f + cos_L) * g_hat)
    return vcat(r, v)
end

# Walker et al. (1985), ec. 9, con la errata de 1986. a_r, a_t y a_n son S, C y N del
# artículo: radial, perpendicular a r en el sentido del movimiento y normal al plano
function state_derivative(::ModifiedEquinoctial, s::AbstractVector{Float64}, a_pert::AbstractVector{Float64})
    p, f, g, h, k, L = s
    f_hat, g_hat, w_hat = equinoctial_axes(h, k)
    sin_L, cos_L = sincos(L)

    a_r = dot(a_pert, cos_L * f_hat + sin_L * g_hat)
    a_t = dot(a_pert, -sin_L * f_hat + cos_L * g_hat)
    a_n = dot(a_pert, w_hat)

    w = 1.0 + f * cos_L + g * sin_L
    s2 = 1.0 + h^2 + k^2
    sqrt_p_mu = sqrt(p / MU_EARTH)
    plane_term = (h * sin_L - k * cos_L) * a_n / w     # giro de f̂, ĝ al girar el plano

    return [
        sqrt_p_mu * 2.0 * p / w * a_t,
        sqrt_p_mu * (a_r * sin_L + ((w + 1.0) * cos_L + f) * a_t / w - g * plane_term),
        sqrt_p_mu * (-a_r * cos_L + ((w + 1.0) * sin_L + g) * a_t / w + f * plane_term),
        sqrt_p_mu * s2 * cos_L / (2.0 * w) * a_n,
        sqrt_p_mu * s2 * sin_L / (2.0 * w) * a_n,
        sqrt(MU_EARTH * p) * (w / p)^2 + sqrt_p_mu * plane_term,
    ]
end

register_orbit_state_type!("modified_equinoctial", ModifiedEquinoctial())
