# =============================================================================
# ObserverErrors.jl
#
# Incertidumbre de la posición de los observadores que supone el filtro, según el
# tipo de error de navegación de la simulación (navigation_error_type de SIRIUS):
#   "gnss"       : la misma en todos los instantes
#   "propagated" : la inicial, propagada con la órbita del observador (crece)
#
# Funciones:
#   observer_position_covariances    : covarianza de la posición en cada instante
#   propagated_position_covariances  : la del tipo "propagated"
#
# Unidades: km, km/s, s; ECI.
# Dependencias: Inputs (StateTrack), Dynamics, LinearAlgebra.
# =============================================================================

module ObserverErrors

export observer_position_covariances

using LinearAlgebra
using ..Inputs: StateTrack
using ..Dynamics: PropagationModel, propagate_positions

"""
    observer_position_covariances(track, navigation_error_type, sigma_r, sigma_v, model) -> Vector{Matrix{Float64}}

Covarianza 3×3 de la posición de un observador (km², ECI) en cada instante de su
trayectoria medida `track`, según el tipo de error de navegación.

Por qué existe: es la incertidumbre del observador que entra en R
(`?build_measurement_noise_covariance`); debe crecer igual que el error de la simulación.

# Argumentos
- `track::StateTrack`: trayectoria medida del observador (con error de navegación).
- `navigation_error_type`: `"gnss"` (σ constante) o `"propagated"` (la inicial, propagada).
- `sigma_r`, `sigma_v`: σ por eje de la posición (km) y la velocidad (km/s), ECI; con
  `"propagated"`, las del instante inicial, y con `"gnss"` solo se usa la primera.
- `model::PropagationModel`: dinámica del filtro (solo se usa con `"propagated"`).
"""
function observer_position_covariances(track::StateTrack, navigation_error_type::AbstractString,
                                       sigma_r, sigma_v, model::PropagationModel)
    navigation_error_type == "propagated" &&
        return propagated_position_covariances(track, sigma_r, sigma_v, model)
    return fill(Matrix(Diagonal(sigma_r .^ 2)), length(track.t))
end

"""
    propagated_position_covariances(track, sigma_r, sigma_v, model) -> Vector{Matrix{Float64}}

Covarianza de la posición (km², ECI) en cada instante de `track` si en el primero el estado
tiene errores independientes de σ por eje `sigma_r` (km) y `sigma_v` (km/s).

Propaga siete órbitas: la medida y otras seis, cada una con el estado inicial desplazado 1σ
en una de sus seis componentes. Con d_i(t) la separación en posición de la órbita i, la
covarianza es P(t) = Σ d_i d_iᵀ. Equivale a Φ P₀ Φᵀ (Montenbruck y Gill, 2000, cap. 7),
con las columnas de Φ por diferencias finitas.
"""
function propagated_position_covariances(track::StateTrack, sigma_r, sigma_v, model::PropagationModel)
    x0 = Vector{Float64}(vcat(track.r[1], track.v[1]))
    reference = propagate_positions(x0, track.t, model)
    covariances = [zeros(3, 3) for _ in track.t]

    for (i, sigma) in enumerate(vcat(sigma_r, sigma_v))
        x_shifted = copy(x0)
        x_shifted[i] += sigma
        for (P, r, r_ref) in zip(covariances, propagate_positions(x_shifted, track.t, model), reference)
            d = r - r_ref
            P .+= d * d'
        end
    end
    return covariances
end

end # module ObserverErrors
