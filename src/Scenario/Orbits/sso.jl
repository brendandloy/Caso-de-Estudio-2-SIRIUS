# =============================================================================
# sso.jl
#
# Plugin de órbita: heliosíncrona (SSO). Registra el tipo "SSO".
#
# Entradas (todas en la spec):
#   - Tamaño: "altitude_km" (circular) o "perigee_km" + "apogee_km" (elíptica)
#   - "ltan" : hora local media del nodo ascendente, "10:30" o 10.5
#   - "TA"   : anomalía verdadera (argumento de latitud si la órbita es circular)
#   - "AOP"  : obligatorio solo si la órbita es elíptica
#
#   {"type": "SSO", "altitude_km": 600, "ltan": "10:30", "TA": 0}
#
# Se calculan (y NO se pueden escribir, da error):
#   INC  : de la precesión nodal por J2 (ver Orbital_utils.sso_inclination_deg)
#   RAAN : de la LTAN y la época (ver Orbital_utils.raan_from_ltan)
#
# Si quieres fijar INC y RAAN a mano, usa el tipo "keplerian".
#
# Funciones: sso_elements
# =============================================================================

"""
    sso_elements(p, ctx) -> Dict{String,Any}

Elementos keplerianos (km y grados) de una órbita heliosíncrona a partir de su altura
(`altitude_km`, o `perigee_km` y `apogee_km`), la hora local del nodo ascendente (`ltan`), `TA` y,
si es elíptica, `AOP`. `INC` y `RAAN` se calculan: si se escriben, da error.

# Ejemplo
```julia
p = Dict("type" => "SSO", "altitude_km" => 600, "ltan" => "10:30", "TA" => 0)
sso_elements(p, ctx)
# SMA = 6978.1363, ECC = 0, INC ≈ 97.79, RAAN ≈ 257.96, AOP = 0, TA = 0 (época 2000-01-01T11:59:28)
```
"""
function sso_elements(p::AbstractDict, ctx)
    # INC y RAAN salen de la física del tipo: error si el usuario intenta fijarlos
    check_keys(p, ("type", "altitude_km", "perigee_km", "apogee_km", "ltan", "AOP", "TA");
               who = "SSO", computed = ("INC", "RAAN"))

    sma, ecc = sma_ecc_from_altitudes(p, ctx; who = "SSO")

    haskey(p, "ltan") || error("'SSO': missing required parameter 'ltan' (e.g. \"10:30\").")
    ltan_h = parse_ltan(p["ltan"])

    # Inclinación que hace que el nodo siga al Sol medio; falla si no existe SSO
    inc = sso_inclination_deg(sma, ecc, ctx)

    # RAAN que da la LTAN pedida en la época inicial del escenario
    raan = raan_from_ltan(ltan_h, ctx.epoch)

    return Dict{String,Any}(
        "SMA"  => sma,
        "ECC"  => ecc,
        "INC"  => inc,
        "RAAN" => raan,
        "AOP"  => argument_of_perigee(p, ecc),
        "TA"   => get_required(p, "TA")
    )
end

register_orbit!("SSO", sso_elements)
