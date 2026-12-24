# =============================================================================
# compare_dcm_to_quat.jl
#
# Compara la precisión de dos formas de obtener el cuaternión de una DCM:
#   - fórmula clásica (Porras, Attitude Kinematics, diap. 36):
#     q_η = ½ √(1 + tr C), q_v = [C23 - C32, C31 - C13, C12 - C21] / (4 q_η)
#   - algoritmo de Markley (Markley y Crassidis, 2014, ec. 2.135), `dcm_to_quat` de src/.
# Para cada ángulo de giro φ se sortean ejes uniformes, se construye C = quat_to_dcm(q) y se
# mide el ángulo entre q y el cuaternión recuperado. Se repite añadiendo a C un error δ en
# cada elemento (sin reortonormalizar), como el que dejan productos y propagaciones de DCM.
#
# Uso (desde la raíz del repositorio):
#   julia --project=. scripts/compare_dcm_to_quat.jl [carpeta_resultados]
#   (sin argumento escribe en output/compare_dcm_to_quat/)
#
# Salida: dcm_to_quat_error.csv, con el error máximo de cada método para cada φ y δ:
#   gap_rad (π - φ), phi_deg, delta, n_axes, err_classic_max_rad, err_markley_max_rad
# e imprime un resumen. Semilla fija (RNG_SEED): siempre da lo mismo.
#
# Funciones (helpers del script): dcm_to_quat_classic, quat_angle_error.
# Dependencias: SIRIUS.Attitude (quat_to_dcm, dcm_to_quat, random_unit_vector), CSV, DataFrames.
# =============================================================================

using SIRIUS.Attitude: quat_to_dcm, dcm_to_quat, random_unit_vector
using CSV, DataFrames, LinearAlgebra, Random, StaticArrays

const RNG_SEED = 2026
const N_AXES = 1000                                     # ejes sorteados por cada φ
const GAPS_RAD = vcat(π, 10 .^ range(0, -12; length = 97))  # π - φ: φ = 0 y de 123° a π - 1e-12
const DELTAS = (0.0, 1e-10)                             # error añadido a cada elemento de C

"""
    dcm_to_quat_classic(C) -> SVector{4,Float64}

Cuaternión (escalar primero) de una DCM C_bi con la fórmula clásica (Porras, Attitude
Kinematics, diap. 36), que divide por q_η = cos(φ/2): el error crece como 1/q_η cerca de
φ = 180° y a 180° da `NaN`.
"""
function dcm_to_quat_classic(C::AbstractMatrix)
    qe = 0.5 * sqrt(max(1 + C[1, 1] + C[2, 2] + C[3, 3], 0.0))
    qv = SVector(C[2, 3] - C[3, 2], C[3, 1] - C[1, 3], C[1, 2] - C[2, 1]) / (4qe)
    return SVector(qe, qv[1], qv[2], qv[3])
end

"""
    quat_angle_error(q_ref, q) -> Float64

Ángulo (rad) del giro que lleva de `q_ref` a `q`: `2 atan(‖v‖, |η|)` con
`[η; v] = q_ref* ⊗ q`. Con `atan` en lugar de `acos` no se pierde precisión cerca de cero,
y con `|η|` da lo mismo `q` que `-q`. `NaN` si `q` lo tiene.
"""
function quat_angle_error(q_ref::AbstractVector, q::AbstractVector)
    a0, a = q_ref[1], SVector(-q_ref[2], -q_ref[3], -q_ref[4])     # conjugado de q_ref
    b0, b = q[1], SVector(q[2], q[3], q[4])
    η = a0 * b0 - dot(a, b)
    v = a0 * b + b0 * a + cross(a, b)
    return 2 * atan(norm(v), abs(η))
end

output_dir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "..", "output", "compare_dcm_to_quat")
mkpath(output_dir)
rng = MersenneTwister(RNG_SEED)

rows = DataFrame(gap_rad = Float64[], phi_deg = Float64[], delta = Float64[], n_axes = Int[],
                 err_classic_max_rad = Float64[], err_markley_max_rad = Float64[])
for δ in DELTAS, gap in GAPS_RAD
    φ = π - gap
    err_classic, err_markley = 0.0, 0.0
    for _ in 1:N_AXES
        e = random_unit_vector(rng)
        q = SVector(cos(φ / 2), (sin(φ / 2) * e)...)
        C = quat_to_dcm(q) + δ * (2 * rand(rng, 3, 3) .- 1)      # error uniforme en [-δ, δ]
        err_classic = max(err_classic, quat_angle_error(q, dcm_to_quat_classic(C)))      # max propaga NaN
        err_markley = max(err_markley, quat_angle_error(q, dcm_to_quat(C)))
    end
    push!(rows, (gap, rad2deg(φ), δ, N_AXES, err_classic, err_markley))
end

# Giro de 180° exacto: la fórmula clásica divide por cero
q180 = SVector(0.0, 0.0, 0.0, 1.0)
err180_classic = quat_angle_error(q180, dcm_to_quat_classic(quat_to_dcm(q180)))
err180_markley = quat_angle_error(q180, dcm_to_quat(quat_to_dcm(q180)))

CSV.write(joinpath(output_dir, "dcm_to_quat_error.csv"), rows; delim = ';')

println("Error máximo (rad) en $(N_AXES) ejes por cada φ, semilla $(RNG_SEED):")
for δ in DELTAS, gap in (π, 1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12)
    r = rows[(rows.delta .== δ) .& isapprox.(rows.gap_rad, gap; rtol = 1e-6), :]
    isempty(r) && continue
    println("  δ = $δ, π - φ = $(round(gap, sigdigits = 3)): clásica $(round(r.err_classic_max_rad[1], sigdigits = 3)), ",
            "Markley $(round(r.err_markley_max_rad[1], sigdigits = 3))")
end
println("180° exactos: clásica $(err180_classic), Markley $(err180_markley)")
println("Resultados en ", joinpath(output_dir, "dcm_to_quat_error.csv"))
