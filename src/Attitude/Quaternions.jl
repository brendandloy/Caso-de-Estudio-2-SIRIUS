# =============================================================================
# Quaternions.jl
#
# Parametrizaciones de actitud (Porras, Attitude Kinematics) y sorteo de actitudes
# aleatorias. Se incluye desde Attitude.jl. Las diapositivas citadas son de esos apuntes.
#
# Convención: todas las DCM de este archivo son del tipo C_bi, es decir, pasan
# componentes del sistema de referencia (ECI o LVLH) al sistema cuerpo.
#
#   Matrices elementales (diap. 19), rotación α del sistema alrededor de x, y, z:
#     C_x(α) = [1 0 0; 0 c s; 0 -s c]   C_y(α) = [c 0 -s; 0 1 0; s 0 c]   C_z(α) = [c s 0; -s c 0; 0 0 1]
#   Euler (diap. 22): secuencia "abc", ángulos [θ1, θ2, θ3] en orden de aplicación
#     C = C_c(θ3) · C_b(θ2) · C_a(θ1)        p. ej. "321" -> C = C_x(φ) C_y(θ) C_z(ψ)
#   Cuaternión (diap. 36-37): q = [cos(φ/2), e sin(φ/2)], escalar primero
#     C(q) = (q_η² - q_vᵀq_v) I + 2 q_v q_vᵀ - 2 q_η [q_v×]
#   Cinemática (diap. 49), con ω en ejes cuerpo:
#     q̇ = ½ Ω(ω) q,   Ω(ω) = [0 -ωᵀ; ω -[ω×]]
#
# Funciones:
#   skew, quat_to_dcm, euler_to_dcm       : parametrizaciones -> DCM
#   dcm_to_quat                           : DCM -> cuaternión, cualquier actitud (Markley, ec. 2.135)
#   omega_matrix, quaternion_rate         : cinemática del cuaternión (diap. 49)
#   attitude_substeps, quat_step          : propagación paso a paso con RK4 y subpasos
#   parse_orientation                     : lee "q" o "euler_deg" + "sequence" de un bloque
#   random_quaternion, random_unit_vector : sorteo uniforme de actitudes y ejes
# =============================================================================

# Matriz antisimétrica [v×] tal que [v×] w = v × w
skew(v::AbstractVector) = @SMatrix [0.0 -v[3] v[2]; v[3] 0.0 -v[1]; -v[2] v[1] 0.0]

# Tolerancia para aceptar un cuaternión escrito a mano como unitario (luego se normaliza)
const QUAT_NORM_TOL = 1e-3

"""
    quat_to_dcm(q) -> SMatrix{3,3,Float64,9}

DCM C_bi (referencia -> cuerpo) de un cuaternión `[q_η, q_1, q_2, q_3]`, escalar primero:
`C(q) = (q_η² - q_vᵀq_v) I + 2 q_v q_vᵀ - 2 q_η [q_v×]` (Porras, Attitude Kinematics,
diap. 36-37).

El cuaternión se normaliza antes, para admitir valores escritos a mano con pocos decimales
(p. ej. `[0.7071, 0, 0, 0.7071]`). Da error si no tiene 4 componentes o su norma se aleja de 1
más de `QUAT_NORM_TOL`.

# Ejemplo
```julia
# 90° alrededor de z: el eje x del cuerpo apunta al eje y del sistema de referencia
C = quat_to_dcm([cosd(45), 0, 0, sind(45)])
C' * [1, 0, 0]          # ≈ [0, 1, 0]
```
"""
function quat_to_dcm(q::AbstractVector)
    length(q) == 4 || error("Quaternion must have 4 components [q0, q1, q2, q3] (got $(length(q))).")
    n = norm(q)
    abs(n - 1) <= QUAT_NORM_TOL || error("Quaternion is not unitary (norm = $(round(n, sigdigits = 6))).")

    qe = q[1] / n                                       # parte escalar q_η
    qv = SVector{3,Float64}(q[2], q[3], q[4]) / n       # parte vectorial q_v
    I3 = SMatrix{3,3,Float64,9}(I)

    return (qe^2 - dot(qv, qv)) * I3 + 2 * qv * qv' - 2 * qe * skew(qv)
end

"""
    dcm_to_quat(C) -> SVector{4,Float64}

Cuaternión (escalar primero, `q_η ≥ 0`) de una DCM C_bi con el algoritmo de Markley
(Markley y Crassidis, 2014, sec. 2.9.3, ec. 2.135), válido para cualquier actitud.

La fórmula clásica (Porras, Attitude Kinematics, diap. 36) divide por q_η = cos(φ/2) y falla
cerca de φ = 180°, que en `pointing` o en `fixed` con LVLH se alcanza una vez por órbita. Aquí
se forman con los elementos de C cuatro vectores, cada uno igual a 4 q_k q:

    [1 + tr C,    C23 - C32,         C31 - C13,         C12 - C21      ] = 4 q_η q
    [C23 - C32,   1 + 2C11 - tr C,   C12 + C21,         C13 + C31      ] = 4 q_1 q
    [C31 - C13,   C21 + C12,         1 + 2C22 - tr C,   C23 + C32      ] = 4 q_2 q
    [C12 - C21,   C31 + C13,         C32 + C23,         1 + 2C33 - tr C] = 4 q_3 q

y se normaliza el de mayor |q_k|: el de q_η si tr C es el mayor de tr C, C11, C22 y C33, o
el de q_i si lo es C_ii. Con el primero se recupera la fórmula clásica.

Signo: q y -q son la misma actitud; se devuelve el de q_η ≥ 0 (Markley y Crassidis, 2014,
p. 47). Así cada actitud tiene un único q, pero una actitud que varía de forma continua
cambia de signo al cruzar q_η = 0. Para comparar actitudes, usar |q₁ · q₂|.

# Ejemplo
```julia
dcm_to_quat(elementary_dcm(3, π/2))      # ≈ [0.7071, 0, 0, 0.7071]
dcm_to_quat(elementary_dcm(3, π))        # ≈ [0, 0, 0, 1]: 180° alrededor de z
```
"""
function dcm_to_quat(C::AbstractMatrix)
    tr_C = C[1, 1] + C[2, 2] + C[3, 3]
    k = argmax((tr_C, C[1, 1], C[2, 2], C[3, 3]))     # 1: mayor |q_η|; 2-4: mayor |q_i|, i = k - 1
    v = if k == 1
        SVector(1 + tr_C, C[2, 3] - C[3, 2], C[3, 1] - C[1, 3], C[1, 2] - C[2, 1])
    elseif k == 2
        SVector(C[2, 3] - C[3, 2], 1 + 2C[1, 1] - tr_C, C[1, 2] + C[2, 1], C[1, 3] + C[3, 1])
    elseif k == 3
        SVector(C[3, 1] - C[1, 3], C[2, 1] + C[1, 2], 1 + 2C[2, 2] - tr_C, C[2, 3] + C[3, 2])
    else
        SVector(C[1, 2] - C[2, 1], C[3, 1] + C[1, 3], C[3, 2] + C[2, 3], 1 + 2C[3, 3] - tr_C)
    end
    q = v / norm(v)                                   # v = 4 q_k q
    return q[1] < 0 ? -q : q                          # hemisferio q_η ≥ 0
end

"""
    omega_matrix(ω) -> SMatrix{4,4,Float64,16}

Matriz Ω(ω) de la cinemática del cuaternión escalar primero, `q̇ = ½ Ω(ω) q`, con
`Ω = [0 -ωᵀ; ω -[ω×]]` y ω en ejes cuerpo (rad/s). Cumple `Ω² = -|ω|² I₄`
(Porras, Attitude Kinematics, diap. 49).
"""
function omega_matrix(ω::AbstractVector)
    wx, wy, wz = ω[1], ω[2], ω[3]
    return @SMatrix [0.0  -wx  -wy  -wz;
                     wx   0.0   wz  -wy;
                     wy  -wz   0.0   wx;
                     wz   wy  -wx   0.0]
end

"""
    quaternion_rate(q, ω) -> SVector{4,Float64}

Derivada del cuaternión, `q̇ = ½ Ω(ω) q` (`?omega_matrix`), con ω en ejes cuerpo (rad/s).
Es el segundo miembro que integra `quat_step`.
"""
quaternion_rate(q::SVector{4,Float64}, ω::AbstractVector) = 0.5 * (omega_matrix(ω) * q)

"""
    attitude_substeps(ω, Δt) -> Int

Número de subpasos del RK4 para avanzar `Δt` (s) con velocidad angular `ω` (rad/s), de modo
que en cada uno el cuerpo gire como mucho `ATTITUDE_MAX_STEP_DEG`: `n = ⌈|ω| Δt / θ_max⌉ ≥ 1`.

El error del RK4 depende del ángulo girado por paso (≈ θ⁵), no del tiempo: sin subpasos, con
un paso de salida largo (p. ej. 120 s a 2 °/s, 240°) el resultado no valdría.
"""
function attitude_substeps(ω::AbstractVector, Δt::Real)
    θ = norm(ω) * abs(Δt)                                 # ángulo girado en el intervalo (rad)
    return max(1, ceil(Int, θ / deg2rad(ATTITUDE_MAX_STEP_DEG)))
end

"""
    quat_step(q, ω, Δt) -> SVector{4,Float64}

Avanza el cuaternión `q` (C_bi, escalar primero) un intervalo `Δt` (s) con velocidad angular
`ω` en ejes cuerpo (rad/s), constante en el intervalo.

Integra `q̇ = ½ Ω(ω) q` con Runge-Kutta 4 en `attitude_substeps(ω, Δt)` subpasos iguales y
renormaliza tras cada uno, porque el RK4 no conserva |q| = 1 de forma exacta. Como la ecuación
es lineal, cada subpaso es el desarrollo de Taylor de la solución exacta `exp(½ Ω h)` hasta
cuarto orden, con un error de fase ≈ 8e-13 rad (θ_max = 1°). Se usa RK4 y no la exponencial
porque servirá igual cuando ω varíe en el paso (dinámica con inercia, ecuaciones de Euler).

# Ejemplo
```julia
q1 = quat_step(SVector(1.0, 0, 0, 0), SVector(0, 0, deg2rad(90)), 1.0)    # 90° alrededor de z
quat_to_dcm(q1)' * [1, 0, 0]                                              # ≈ [0, 1, 0]
```
"""
function quat_step(q::AbstractVector, ω::AbstractVector, Δt::Real)
    q4 = SVector{4,Float64}(q)
    iszero(norm(ω)) && return q4                          # sin giro: no cambia

    n = attitude_substeps(ω, Δt)
    h = Δt / n                                            # subpaso (s)
    kinematics(x, _) = quaternion_rate(x, ω)              # ω constante en el intervalo
    for _ in 1:n
        q4 = runge_kutta_4(kinematics, q4, 0.0, h)
        q4 = q4 / norm(q4)                                # renormalización
    end
    return q4
end

"""
    euler_to_dcm(angles, sequence) -> SMatrix{3,3,Float64,9}

DCM C_bi a partir de tres ángulos de Euler `[θ1, θ2, θ3]` (rad), en el orden en que se
aplican: para la secuencia `"abc"`, `C = C_c(θ3) · C_b(θ2) · C_a(θ1)` (Porras, Attitude
Kinematics, diap. 22).

`sequence` son tres dígitos de {1, 2, 3} sin dos seguidos iguales ("321", "313"...). Da error
si no es válida o no hay 3 ángulos.

# Ejemplo
```julia
# 3-2-1 (yaw ψ, pitch θ, roll φ)
C = euler_to_dcm(deg2rad.([30, 10, 5]), "321")      # = C_x(5°) C_y(10°) C_z(30°)
```
"""
function euler_to_dcm(angles::AbstractVector, sequence::AbstractString)
    length(angles) == 3 || error("Euler angles: 3 angles needed (got $(length(angles))).")
    is_valid_sequence = length(sequence) == 3 && all(c -> c in ('1', '2', '3'), sequence) &&
         sequence[1] != sequence[2] && sequence[2] != sequence[3]
    is_valid_sequence || error("Euler sequence must be 3 digits of 1/2/3 with no two consecutive equal, e.g. \"321\" or \"313\" (got \"$sequence\").")

    ax = [parse(Int, c) for c in sequence]          # ejes en orden de aplicación
    # La primera rotación queda a la derecha: C = C_c(θ3) C_b(θ2) C_a(θ1)
    return elementary_dcm(ax[3], angles[3]) * elementary_dcm(ax[2], angles[2]) * elementary_dcm(ax[1], angles[1])
end

"""
    parse_orientation(block, who; required) -> Union{SMatrix{3,3,Float64,9}, Nothing}

Lee la orientación del cuerpo respecto al sistema de referencia del modo (ECI o LVLH), escrita
como cuaternión (`q`) o como ángulos de Euler (`euler_deg` + `sequence`), y devuelve su C_bi.

Sin orientación devuelve `nothing`, o da error si es obligatoria (`required`). También da error
si aparecen las dos formas a la vez, falta `sequence` o los valores no son válidos; `who`
identifica el bloque en el mensaje.

# Ejemplo
```julia
parse_orientation(Dict("euler_deg" => [90, 0, 0], "sequence" => "321"), "target"; required = true)
parse_orientation(Dict("q" => [1, 0, 0, 0]), "target"; required = true)      # identidad
```
"""
function parse_orientation(block::AbstractDict, who::AbstractString; required::Bool)
    has_q     = haskey(block, "q")
    has_euler = haskey(block, "euler_deg")

    has_q && has_euler && error("$who: give the orientation either as 'q' or as 'euler_deg', not both.")
    !has_euler && haskey(block, "sequence") && error("$who: 'sequence' without 'euler_deg'.")

    # Los errores de conversión se repiten con el nombre del objetivo delante
    with_who(f) = try
        f()
    catch err
        err isa ErrorException ? error("$who: " * err.msg) : rethrow()
    end

    # Una sola de las dos formas; si no hay ninguna, depende de si es obligatoria
    if has_q
        q = get_vector(block, "q", 4, who)
        return with_who(() -> quat_to_dcm(q))
    elseif has_euler
        haskey(block, "sequence") || error("$who: 'euler_deg' needs a 'sequence' (e.g. \"321\").")
        seq = block["sequence"]
        seq isa AbstractString || error("$who: 'sequence' must be a text such as \"321\" (got $(repr(seq))).")
        angles = deg2rad.(get_vector(block, "euler_deg", 3, who))
        return with_who(() -> euler_to_dcm(angles, seq))
    end

    required && error("$who: missing orientation: 'q' = [q0, q1, q2, q3] or 'euler_deg' = [θ1, θ2, θ3] + 'sequence'.")
    return nothing
end

"""
    random_quaternion(rng) -> SVector{4,Float64}

Sortea con `rng` un cuaternión unitario (escalar primero, `q_η ≥ 0`), con distribución uniforme
sobre todas las orientaciones posibles.

Cuatro normales N(0,1) independientes forman un vector de R⁴ cuya dirección es uniforme sobre
la esfera unidad S³, porque la densidad gaussiana solo depende de la norma. Como los
cuaterniones unitarios cubren las rotaciones (q y -q son la misma), la actitud es uniforme.
Sortear tres ángulos de Euler uniformes no lo consigue: acumula orientaciones cerca de los
polos.
"""
function random_quaternion(rng::AbstractRNG)
    q = SVector{4,Float64}(randn(rng), randn(rng), randn(rng), randn(rng))
    q = q / norm(q)
    return q[1] < 0 ? -q : q              # q y -q son la misma actitud; se elige q_η >= 0
end

"""
    random_unit_vector(rng) -> SVector{3,Float64}

Sortea con `rng` una dirección uniforme sobre la esfera unidad (mismo método que
`random_quaternion`, con tres normales).
"""
function random_unit_vector(rng::AbstractRNG)
    v = SVector{3,Float64}(randn(rng), randn(rng), randn(rng))
    return v / norm(v)
end
