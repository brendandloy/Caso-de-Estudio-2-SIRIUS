# =============================================================================
# UKF.jl
#
# Núcleo del filtro de Kalman unscented (UKF): pesos, puntos sigma, predicción y
# actualización con medidas. Es genérico: recibe la dinámica f(x) y el modelo de
# medida h(x) como funciones, así que no sabe nada de órbitas ni de LOS (esos
# modelos van en otros módulos). Trasladado de scripts/Kalman_RSO.jl de SIRIUS;
# a diferencia del script, la actualización usa puntos sigma nuevos.
#
# Tipos: UKFParameters
# Funciones:
#   build_ukf_parameters               : λ y pesos de media y covarianza
#   make_positive_definite             : simetriza y, solo si falla Cholesky, añade jitter
#   generate_sigma_points              : 2n+1 puntos sigma de (x, P)
#   ukf_predict                        : propaga los puntos con f y reconstruye (x⁻, P⁻)
#   build_measurement_update_matrices  : ŷ, P_yy y P_xy a partir de los puntos y h
#   ukf_update                         : ganancia y estado y covarianza a posteriori
#
# Convenio: el ruido de proceso es aditivo (P⁻ = … + Q), así que los puntos
# propagados no lo contienen. Antes de la actualización hay que sacar puntos
# nuevos de (x⁻, P⁻) con generate_sigma_points, para que Q entre en P_xy y P_yy
# (van der Merwe, 2004, alg. 8, p. 108-109, variante de puntos nuevos).
#
# Referencias: van der Merwe (2004), Sigma-Point Kalman Filters for Probabilistic
# Inference in Dynamic State-Space Models (tesis); T8 (parte 2) de Dinámica Orbital
# y Control de Actitud, diap. 49-58, que resume el UKF sin escribir Q ni R y con
# los pesos Wᵢ = λ/(2(n+λ)) (aquí 1/(2(n+λ)), los que hacen que Σ Wᵢᵐ = 1);
# Bar-Shalom, Li y Kirubarajan (2001), cap. 5 (Kalman lineal).
# Dependencias: LinearAlgebra.
# =============================================================================

module UKF

export UKFParameters, build_ukf_parameters, make_positive_definite, generate_sigma_points
export ukf_predict, build_measurement_update_matrices, ukf_update

using LinearAlgebra

# Intentos de make_positive_definite con jitter, multiplicándolo por 10 en cada uno
const MAX_JITTER_ATTEMPTS = 8

"""
    UKFParameters(lambda, mean_weights, covariance_weights)

Parámetro de escala `lambda` (λ) y pesos de los 2n+1 puntos sigma para la media
(`mean_weights`) y la covarianza (`covariance_weights`). Se construye con `build_ukf_parameters`.
"""
struct UKFParameters
    lambda::Float64
    mean_weights::Vector{Float64}
    covariance_weights::Vector{Float64}
end

"""
    build_ukf_parameters(n; alpha, beta, kappa) -> UKFParameters

λ y pesos de la transformada unscented para un estado de dimensión `n`:
λ = α²(n+κ) − n, W₀ᵐ = λ/(n+λ), W₀ᶜ = W₀ᵐ + 1 − α² + β y Wᵢ = 1/(2(n+λ)) para i ≥ 1.

# Argumentos
- `alpha`: dispersión de los puntos alrededor de la media (típico 10⁻⁴ a 1).
- `beta`: información previa de la distribución (2 es óptimo para una gaussiana).
- `kappa`: escala secundaria (normalmente 0).

Van der Merwe (2004), ec. 3.12; T8 (parte 2), diap. 51-52.
"""
function build_ukf_parameters(n::Int; alpha::Real, beta::Real, kappa::Real)
    lambda = alpha^2 * (n + kappa) - n

    mean_weights = fill(1.0 / (2.0 * (n + lambda)), 2 * n + 1)
    covariance_weights = fill(1.0 / (2.0 * (n + lambda)), 2 * n + 1)

    mean_weights[1] = lambda / (n + lambda)
    covariance_weights[1] = lambda / (n + lambda) + 1.0 - alpha^2 + beta

    return UKFParameters(lambda, mean_weights, covariance_weights)
end

"""
    make_positive_definite(P, jitter) -> Matrix{Float64}

Devuelve (P + Pᵀ)/2 si admite la factorización de Cholesky; si no, (P + Pᵀ)/2 + ε·I
con el menor ε = jitter·10ᵏ (k = 0, 1, …, 7) que la permite.

Por qué existe: el redondeo puede dejar P ligeramente asimétrica o con algún
autovalor ≈ 0 o negativo, y entonces no se pueden sacar los puntos sigma. ε solo
se suma cuando hace falta: sumarlo en cada paso actuaría como un ruido de proceso.

# Excepciones
- `ErrorException`: si ningún ε lo consigue.
"""
function make_positive_definite(P::AbstractMatrix{Float64}, jitter::Real)
    P_sym = Symmetric(0.5 * (P + P'))
    issuccess(cholesky(P_sym; check = false)) && return Matrix(P_sym)

    for _ in 1:MAX_JITTER_ATTEMPTS
        P_try = P_sym + jitter * I
        issuccess(cholesky(P_try; check = false)) && return Matrix(P_try)
        jitter *= 10.0
    end

    error("Covariance matrix is not positive definite.")
end

"""
    generate_sigma_points(x, P, ukf_params, jitter) -> Vector{Vector{Float64}}

Los 2n+1 puntos sigma: χ₀ = x y χᵢ = x ± Lᵢ, con Lᵢ la columna i de L, siendo
L·Lᵀ = (n+λ)·P (Cholesky, tras `make_positive_definite(P, jitter)`).
Van der Merwe (2004), ec. 3.12; T8 (parte 2), diap. 51-52.
"""
function generate_sigma_points(x::Vector{Float64}, P::AbstractMatrix{Float64},
                               ukf_params::UKFParameters, jitter::Real)
    n = length(x)

    P_safe = make_positive_definite(P, jitter)

    S = cholesky(Symmetric((n + ukf_params.lambda) * P_safe)).L

    sigma_points = Vector{Vector{Float64}}(undef, 2 * n + 1)

    sigma_points[1] = copy(x)

    for i in 1:n
        delta = S[:, i]

        sigma_points[i + 1] = x + delta
        sigma_points[i + 1 + n] = x - delta
    end

    return sigma_points
end

"""
    ukf_predict(x, P, f, Q, ukf_params, jitter) -> (x_pred, P_pred)

Paso de predicción: propaga cada punto sigma con la dinámica, χᵢ′ = f(χᵢ), y
reconstruye x⁻ = Σ Wᵢᵐ χᵢ′ y P⁻ = Σ Wᵢᶜ (χᵢ′ − x⁻)(χᵢ′ − x⁻)ᵀ + Q.

# Argumentos
- `f`: función `x -> x′` que lleva un estado al instante siguiente.
- `Q`: covarianza del ruido de proceso en ese intervalo.

# Devuelve
- `x_pred` y `P_pred` (simetrizada). Los puntos propagados no se devuelven: no
  incluyen Q y la actualización necesita puntos nuevos (ver la cabecera).
"""
function ukf_predict(x::Vector{Float64}, P::AbstractMatrix{Float64}, f, Q::AbstractMatrix{Float64},
                     ukf_params::UKFParameters, jitter::Real)
    sigma_points = generate_sigma_points(x, P, ukf_params, jitter)

    propagated_sigma_points = [f(sp) for sp in sigma_points]

    n = length(x)

    x_pred = zeros(n)

    for i in eachindex(propagated_sigma_points)
        x_pred += ukf_params.mean_weights[i] * propagated_sigma_points[i]
    end

    P_pred = zeros(n, n)

    for i in eachindex(propagated_sigma_points)
        dx = propagated_sigma_points[i] - x_pred
        P_pred += ukf_params.covariance_weights[i] * (dx * dx')
    end

    P_pred += Matrix(Q)
    P_pred = 0.5 * (P_pred + P_pred')

    return x_pred, P_pred
end

"""
    build_measurement_update_matrices(x_pred, sigma_points_pred, ukf_params, h, R) -> (y_pred, Pyy, Pxy)

Medida prevista y covarianzas a partir de los puntos sigma χᵢ de (x⁻, P⁻):
γᵢ = h(χᵢ), ŷ = Σ Wᵢᵐ γᵢ, P_yy = Σ Wᵢᶜ (γᵢ − ŷ)(γᵢ − ŷ)ᵀ + R y
P_xy = Σ Wᵢᶜ (χᵢ − x⁻)(γᵢ − ŷ)ᵀ.

# Argumentos
- `sigma_points_pred`: puntos sacados de (x⁻, P⁻) con `generate_sigma_points`,
  no los propagados en la predicción.
- `h`: función `x -> y` con las medidas previstas para un estado; si devuelve un
  vector vacío (instante sin medidas), todo sale vacío.
- `R`: covarianza del ruido de medida.
"""
function build_measurement_update_matrices(x_pred::Vector{Float64}, sigma_points_pred,
                                           ukf_params::UKFParameters, h, R::AbstractMatrix{Float64})
    y_sigma = [h(sp) for sp in sigma_points_pred]

    n_x = length(x_pred)
    n_y = length(y_sigma[1])

    n_y == 0 && return Float64[], zeros(0, 0), zeros(n_x, 0)

    y_pred = zeros(n_y)

    for i in eachindex(y_sigma)
        y_pred += ukf_params.mean_weights[i] * y_sigma[i]
    end

    Pyy = zeros(n_y, n_y)
    Pxy = zeros(n_x, n_y)

    for i in eachindex(sigma_points_pred)
        dx = sigma_points_pred[i] - x_pred
        dy = y_sigma[i] - y_pred

        Pyy += ukf_params.covariance_weights[i] * (dy * dy')
        Pxy += ukf_params.covariance_weights[i] * (dx * dy')
    end

    Pyy += Matrix(R)
    Pyy = 0.5 * (Pyy + Pyy')   # simetría frente al redondeo

    return y_pred, Pyy, Pxy
end

"""
    ukf_update(x_pred, P_pred, y_meas, y_pred, Pyy, Pxy) -> (x_est, P_est, innovation, Pyy)

Paso de actualización: K = P_xy P_yy⁻¹, x⁺ = x⁻ + K(y − ŷ) y P⁺ = P⁻ − K P_yy Kᵀ
(simetrizada). Sin medidas (`y_meas` vacío) devuelve la predicción sin cambios.
Van der Merwe (2004), ec. 3.179-3.181; T8 (parte 2), diap. 54.
"""
function ukf_update(x_pred::Vector{Float64}, P_pred::Matrix{Float64}, y_meas::Vector{Float64},
                    y_pred::Vector{Float64}, Pyy::Matrix{Float64}, Pxy::Matrix{Float64})
    isempty(y_meas) && return x_pred, P_pred, Float64[], zeros(0, 0)

    innovation = y_meas - y_pred

    K = Pxy / Pyy

    x_est = x_pred + K * innovation

    P_est = P_pred - K * Pyy * K'
    P_est = 0.5 * (P_est + P_est')

    return x_est, P_est, innovation, Pyy
end

end # module UKF
