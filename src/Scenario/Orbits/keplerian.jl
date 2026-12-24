# =============================================================================
# keplerian.jl
#
# Plugin de órbita: elementos keplerianos en bruto (km, grados). Registra el
# tipo "keplerian". Es la vía de escape: reproduce exactamente lo que se
# escribía a mano en los JSON y sirve para cualquier órbita sin tipo propio.
#
#   {"type": "keplerian", "SMA": 8800, "ECC": 0.2, "INC": 90, "RAAN": 10, "AOP": 0, "TA": 357.5}
#
# Los seis elementos son obligatorios: ningún valor por defecto es neutro,
# y un olvido en RAAN o TA colocaría el objeto en otro sitio sin avisar.
#
# Funciones: keplerian_elements
# =============================================================================

"""
    keplerian_elements(p, ctx) -> Dict{String,Any}

Los seis elementos keplerianos (km y grados) tal como se escriben en la spec, como `Float64`. Da
error si falta alguno. `ctx` no se usa; lo exige el contrato de los plugins de órbita.
"""
function keplerian_elements(p::AbstractDict, ctx)
    # Solo se admiten "type" y los seis elementos (detecta erratas como "RAAm")
    check_keys(p, ("type", ELEMENT_KEYS...); who = "keplerian")

    return Dict{String,Any}(
        "SMA"  => get_required(p, "SMA"),
        "ECC"  => get_required(p, "ECC"),
        "INC"  => get_required(p, "INC"),
        "RAAN" => get_required(p, "RAAN"),
        "AOP"  => get_required(p, "AOP"),
        "TA"   => get_required(p, "TA")
    )
end

register_orbit!("keplerian", keplerian_elements)
