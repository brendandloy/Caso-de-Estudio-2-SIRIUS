# =============================================================================
# Orbital_utils.jl
#
# Funciones auxiliares compartidas por los plugins de órbita (Orbits/*.jl).
# Se incluye desde Scenario.jl, por lo que comparte su espacio de nombres
# (también ve get_required, get_optional, ELEMENT_KEYS, etc.).
#
# Constantes que usa (de Constants): TROPICAL_YEAR_DAYS, J2_EARTH
#
# Funciones:
#   sma_ecc_from_altitudes : (altitud) o (perigeo, apogeo) -> (SMA, ECC).
#   argument_of_perigee    : AOP obligatorio solo si la órbita no es circular.
#   parse_ltan             : "10:30" / 10.5 -> horas decimales.
#   ut_hours               : hora UT del día de una época, en horas.
#   era_deg                : ángulo de rotación terrestre (ERA) del simulador.
#   true_to_mean_anomaly_deg: anomalía verdadera -> media (para desplazar miembros).
#   mean_to_true_anomaly_deg: anomalía media -> verdadera (resuelve Kepler por Newton).
#   cartesian_to_kepler     : posición y velocidad inerciales -> elementos keplerianos.
#   sso_inclination_deg     : inclinación de una órbita heliosíncrona.
#   raan_from_ltan          : RAAN que corresponde a una LTAN dada.
#
# Importante: era_deg llama a Transformations.initial_earth_rotation_angle, la MISMA función
# que usa el simulador para rotar la Tierra. Así la longitud de un GEO y la
# LTAN de una SSO son coherentes con el simulador por construcción.
#
# Los ejemplos de los docstrings usan este contexto:
#   ctx = (R = 6378.1363, mu = 398600.4415, epoch = DateTime("2000-01-01T11:59:28"))
# =============================================================================

"""
    sma_ecc_from_altitudes(p, ctx; who) -> Tuple{Float64,Float64}

Semieje mayor (km) y excentricidad a partir de alturas (km) sobre `ctx.R`, con dos formas
excluyentes que comparten las órbitas LEO y SSO:

- `altitude_km`: órbita circular, `SMA = R + h`, `ECC = 0`.
- `perigee_km` + `apogee_km`: `SMA = R + (hp+ha)/2`, `ECC = (ha-hp)/(ha+hp+2R)`.

Da error si se mezclan las dos, falta alguna clave o `apogee_km < perigee_km`. `who` es el tipo de
órbita, para el mensaje.
"""
function sma_ecc_from_altitudes(p::AbstractDict, ctx; who::AbstractString)
    has_alt = haskey(p, "altitude_km")
    has_per = haskey(p, "perigee_km")
    has_apo = haskey(p, "apogee_km")

    if has_alt && (has_per || has_apo)
        error("'$who': use either 'altitude_km' (circular) or 'perigee_km' + 'apogee_km', not both.")
    elseif has_alt
        # Forma circular: la altura es constante
        return ctx.R + get_required(p, "altitude_km"), 0.0
    elseif has_per && has_apo
        hp = get_required(p, "perigee_km")
        ha = get_required(p, "apogee_km")
        ha >= hp || error("'$who': apogee_km must be >= perigee_km.")
        # Las alturas se miden sobre ctx.R, así que rp = R + hp y ra = R + ha
        return ctx.R + (hp + ha) / 2, (ha - hp) / (ha + hp + 2 * ctx.R)
    else
        error("'$who': provide 'altitude_km' or both 'perigee_km' and 'apogee_km'.")
    end
end

# AOP (deg): obligatorio si la órbita es elíptica; en una circular no tiene significado y vale 0
argument_of_perigee(p::AbstractDict, ecc::Real) = ecc > 0 ? get_required(p, "AOP") : get_optional(p, "AOP", 0.0)

"""
    parse_ltan(x) -> Float64

Convierte una hora local del nodo ascendente (LTAN) a horas decimales, en [0, 24). Acepta un
número (`10.5`) o un texto `"HH:MM"` / `"HH:MM:SS"`; con otro formato o fuera de rango da error.

# Ejemplo
```julia
parse_ltan("10:30:36")    # 10.51
```
"""
function parse_ltan(x)::Float64
    if x isa Real
        h = Float64(x)
    elseif x isa AbstractString
        parts = split(strip(x), ":")
        (1 <= length(parts) <= 3) || error("LTAN '$x': use 'HH:MM' or 'HH:MM:SS'.")

        nums = tryparse.(Float64, parts)
        any(isnothing, nums) && error("LTAN '$x': non-numeric field.")
        # Minutos y segundos deben estar en [0, 60)
        all(0 .<= nums[2:end] .< 60) || error("LTAN '$x': minutes and seconds must be in [0, 60).")

        h = nums[1] + (length(nums) >= 2 ? nums[2] / 60 : 0.0) + (length(nums) == 3 ? nums[3] / 3600 : 0.0)
    else
        error("LTAN must be a number of hours or a 'HH:MM' string (got $(typeof(x))).")
    end

    (0 <= h < 24) || error("LTAN must be in [0, 24) h (got $h).")
    return h
end

# Hora UT del día de la época, en horas decimales (p. ej. 11:59:28 -> 11.9911)
ut_hours(epoch::DateTime)::Float64 =
    hour(epoch) + minute(epoch) / 60 + (second(epoch) + millisecond(epoch) / 1000) / 3600

# ERA (deg) en la época dada; es el θ₀ del simulador (mismo datetime2julian que Propagator)
era_deg(epoch::DateTime)::Float64 = rad2deg(initial_earth_rotation_angle(datetime2julian(epoch)))

"""
    sso_inclination_deg(sma, ecc, ctx) -> Float64

Inclinación (°) para que el plano orbital preceda a la velocidad media de la Tierra alrededor del
Sol, con `sma` en km. Usa la precesión nodal por J2:

    Ω̇ = -3/2 · J2 · (R/p)² · n · cos(i)   con   Ω̇ = 2π / año trópico

y despeja `cos(i) = -2Ω̇ / (3 J2 (R/p)² n)`, con `p = a(1-e²)` y `n = √(μ/a³)`. Es una fórmula de
primer orden en J2; la diferencia con elementos osculadores es de décimas de grado y no afecta a
la simulación.

Sale mayor de 90° (órbita retrógrada). Da error si `|cos(i)| > 1`, es decir, si no existe una SSO
con esa altura y excentricidad (en circular, por encima de unos 5970 km de altitud).

# Ejemplo
```julia
sso_inclination_deg(ctx.R + 600, 0.0, ctx)      # ≈ 97.79
```
"""
function sso_inclination_deg(sma::Real, ecc::Real, ctx)::Float64
    n    = sqrt(ctx.mu / sma^3)                         # movimiento medio kepleriano (rad/s)
    p    = sma * (1 - ecc^2)                            # semilatus rectum (km)
    Ωdot = 2π / (TROPICAL_YEAR_DAYS * 86400.0)          # velocidad nodal requerida (rad/s)

    c = -2 * Ωdot / (3 * J2_EARTH * (ctx.R / p)^2 * n)  # cos(i)

    abs(c) <= 1 || error("No sun-synchronous orbit exists for SMA=$(round(sma, digits=1)) km, " *
                         "ECC=$ecc (cos(i) = $(round(c, digits=3)) is outside [-1, 1]).")
    return rad2deg(acos(c))
end

"""
    raan_from_ltan(ltan_h, epoch) -> Float64

RAAN (°, en [0, 360)) cuyo nodo ascendente tiene hora solar media local `ltan_h` (horas) en
`epoch` (UTC). La longitud este del nodo es `λ = 15°·(LTAN − UT)`, y su ascensión recta,
`RAAN = ERA + λ`.

La LTAN es hora solar media: el Sol verdadero (el que usa SPICE para la iluminación) difiere de
ella según la ecuación del tiempo, hasta unos ±16 min en LTAN (≈ ±4° en RAAN) según la fecha.

# Ejemplo
```julia
raan_from_ltan(10.5, DateTime("2000-01-01T11:59:28"))     # ≈ 257.96
```
"""
function raan_from_ltan(ltan_h::Real, epoch::DateTime)::Float64
    λ_node = 15.0 * (ltan_h - ut_hours(epoch))   # longitud este del nodo ascendente (deg)
    return mod(era_deg(epoch) + λ_node, 360.0)
end

"""
    true_to_mean_anomaly_deg(ta_deg, ecc) -> Float64

Convierte anomalía verdadera en anomalía media (°, en [0, 360)), pasando por la excéntrica:
`tan(E/2) = sqrt((1-e)/(1+e))·tan(ν/2)` y `M = E - e·sin(E)`, con `ecc` en [0, 1).

La anomalía media crece linealmente con el tiempo, así que es la variable correcta para separar
miembros de una formación (misma órbita, distinto instante) sin que la excentricidad distorsione
el espaciado.

# Ejemplo
```julia
true_to_mean_anomaly_deg(90.0, 0.2)       # ≈ 67.24
```
"""
function true_to_mean_anomaly_deg(ta_deg::Real, ecc::Real)::Float64
    ν = deg2rad(ta_deg)
    # Anomalía excéntrica; atan con dos argumentos conserva el cuadrante correcto
    E = 2 * atan(sqrt(1 - ecc) * sin(ν / 2), sqrt(1 + ecc) * cos(ν / 2))
    return mod(rad2deg(E - ecc * sin(E)), 360.0)
end

"""
    mean_to_true_anomaly_deg(m_deg, ecc) -> Float64

Convierte anomalía media en verdadera (°, en [0, 360)), la inversa de `true_to_mean_anomaly_deg`.
Resuelve la ecuación de Kepler `M = E - e·sin(E)` por Newton-Raphson. Da error si `ecc` no está en
[0, 1) o si Newton no converge.
"""
function mean_to_true_anomaly_deg(m_deg::Real, ecc::Real)::Float64
    0 <= ecc < 1 || error("mean_to_true_anomaly_deg: eccentricity $ecc must be in [0, 1).")

    M = deg2rad(mod(m_deg, 360.0))
    E = ecc < 0.8 ? M : π          # semilla estándar de Newton

    for _ in 1:50
        dE = (E - ecc * sin(E) - M) / (1 - ecc * cos(E))
        E -= dE
        if abs(dE) < 1e-13
            ν = 2 * atan(sqrt(1 + ecc) * sin(E / 2), sqrt(1 - ecc) * cos(E / 2))
            return mod(rad2deg(ν), 360.0)
        end
    end
    error("mean_to_true_anomaly_deg: Kepler equation did not converge (M=$m_deg deg, e=$ecc).")
end

"""
    cartesian_to_kepler(r, v, mu) -> Dict{String,Any}

Elementos keplerianos (km y grados, ángulos en [0, 360)) de una posición (km) y una velocidad
(km/s) inerciales, con `mu` en km³/s². Es la inversa de `kepler_to_cartesian` y resuelve los casos
singulares con sus mismas convenciones:

- Órbita circular (`ECC < 1e-10`): `AOP = 0` y `TA` es el argumento de latitud.
- Órbita ecuatorial: `RAAN = 0` y los ángulos se miden desde el eje x inercial.

Da error si el momento angular es nulo o la órbita no está ligada (energía ≥ 0).
"""
function cartesian_to_kepler(r::AbstractVector, v::AbstractVector, mu::Real)
    r_norm = norm(r)
    h  = cross(r, v)
    h_norm = norm(h)
    h_norm > 0 || error("cartesian_to_kepler: zero angular momentum (rectilinear motion).")
    ĥ = h / h_norm

    # Semieje mayor, de la energía
    energy = dot(v, v) / 2 - mu / r_norm
    energy < 0 || error("cartesian_to_kepler: orbit is not bound (energy >= 0).")
    a = -mu / (2 * energy)

    # Forma e inclinación
    ecc_vec = cross(v, h) / mu - r / r_norm                     # vector excentricidad
    e = norm(ecc_vec)
    inc = acos(clamp(ĥ[3], -1.0, 1.0))

    # Línea de nodos; si es nula la órbita es ecuatorial y se toma el eje x como referencia
    node = [-h[2], h[1], 0.0]
    node_norm = norm(node)
    is_equatorial = node_norm < 1e-10 * h_norm
    xref = is_equatorial ? [1.0, 0.0, 0.0] : node / node_norm
    raan = is_equatorial ? 0.0 : atan(node[2], node[1])
    yref = cross(ĥ, xref)

    # Ángulo de un vector dentro del plano orbital, medido desde xref
    ang(w) = atan(dot(w, yref), dot(w, xref))

    # En una órbita circular no hay perigeo: la posición se mide desde el nodo
    is_circular = e < 1e-10
    aop = is_circular ? 0.0 : ang(ecc_vec)
    ta  = is_circular ? ang(r) : ang(r) - aop

    return Dict{String,Any}(
        "SMA"  => a,
        "ECC"  => e,
        "INC"  => rad2deg(inc),
        "RAAN" => mod(rad2deg(raan), 360.0),
        "AOP"  => mod(rad2deg(aop), 360.0),
        "TA"   => mod(rad2deg(ta), 360.0)
    )
end