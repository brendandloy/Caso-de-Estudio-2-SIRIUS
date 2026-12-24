# =============================================================================
# JSON_utils.jl
#
# Módulo JSONUtils: lectores y validadores comunes de los bloques del JSON (spec y
# JSON completo del simulador). Los usan Attitude, Geometry y Scenario, para que
# todos apliquen las mismas reglas y den los mismos mensajes de error.
#
# Funciones:
#   read_json        : archivo JSON -> Dict{String,Any}
#   deep_merge!      : fusión recursiva de diccionarios
#   to_dict          : objeto JSON3 -> Dict{String,Any} / Vector{Any}, recursivo
#   check_keys       : rechaza claves no admitidas (y las calculadas por el tipo)
#   get_number       : número obligatorio y finito
#   get_vector       : vector numérico obligatorio de n componentes
#   get_unit_vector  : vector de 3 componentes normalizado
#   get_or_draw_seed : semilla del bloque o una nueva sorteada (con aviso)
#
# Dependencias: ninguna del proyecto; se incluye antes que Attitude.
# =============================================================================

module JSONUtils

export read_json, deep_merge!, to_dict, check_keys, get_number, get_vector, get_unit_vector, get_or_draw_seed

using JSON3
using LinearAlgebra
using Random
using StaticArrays

"""
    read_json(path) -> Dict{String,Any}

Lee un archivo JSON y lo devuelve como diccionario. Da error si no existe o no se puede
interpretar (p. ej. llaves sobrantes al final).
"""
function read_json(path::AbstractString)
    isfile(path) || error("File not found: $path")
    try
        return JSON3.read(read(path, String), Dict{String,Any})
    catch err
        error("Could not parse '$path' (check for extra braces at the end): " * sprint(showerror, err))
    end
end

"""
    deep_merge!(base, over) -> base

Fusiona `over` dentro de `base` de forma recursiva: los diccionarios se mezclan clave a clave y
cualquier otro valor de `over` sustituye al de `base`. Permite cambiar un solo valor anidado
(p. ej. `fwhm_deg`) sin repetir todo el bloque `camera_config` en la spec.

# Ejemplo
```julia
base = Dict("camera_config" => Dict("fwhm_deg" => 0.0659, "mag0" => 8.0))
over = Dict("camera_config" => Dict("fwhm_deg" => 0.1))
deep_merge!(base, over)     # camera_config = Dict("fwhm_deg" => 0.1, "mag0" => 8.0)
```
"""
function deep_merge!(base::AbstractDict, over::AbstractDict)
    for (k, v) in over
        if v isa AbstractDict && haskey(base, k) && base[k] isa AbstractDict
            deep_merge!(base[k], v)         # ambos son diccionarios: se mezclan
        else
            base[k] = deepcopy(v)           # se copia para no compartir memoria con `over`
        end
    end
    return base
end

"""
    to_dict(x)

Convierte de forma recursiva un objeto JSON en tipos base de Julia: diccionarios a
`Dict{String,Any}` y vectores a `Vector{Any}`; los escalares se quedan igual.

El simulador lee el JSON con JSON3 (claves `Symbol`) y el generador con `Dict{String,Any}`: así
los lectores de bloques reciben siempre el mismo tipo.
"""
function to_dict(x)
    x isa AbstractDict   && return Dict{String,Any}(String(k) => to_dict(v) for (k, v) in x)
    x isa AbstractVector && return Any[to_dict(v) for v in x]
    return x
end

"""
    check_keys(block, allowed; who, computed=()) -> Nothing

Da error si el bloque tiene claves fuera de `allowed`. Una errata (p. ej. `w_deg` en vez de
`w_deg_s`) se ignoraría en silencio y la simulación usaría otro valor sin avisar.

`computed` son las claves que el tipo calcula solo (p. ej. `INC` en una órbita SSO): si
aparecen, el error explica que no se pueden fijar a mano. `who` identifica el bloque.

# Ejemplo
```julia
check_keys(Dict("type" => "spin", "w_deg" => 1), ("type", "w_deg_s"); who = "target")
# error: target: unknown key(s) w_deg. Allowed: type, w_deg_s
```
"""
function check_keys(block::AbstractDict, allowed; who::AbstractString, computed = ())
    allowed_set = Set(String.(collect(allowed)))
    bad = sort!([String(k) for k in keys(block) if !(String(k) in allowed_set)])  # claves no admitidas
    isempty(bad) && return nothing

    # Claves que el tipo calcula solo: error específico, con la alternativa
    fixed = filter(in(Set(String.(collect(computed)))), bad)
    isempty(fixed) || error("$who: $(join(fixed, ", ")) fixed/computed by this orbit type and cannot be set. " *
                            "Use type 'keplerian' if you need to define it manually.")

    error("$who: unknown key(s) $(join(bad, ", ")). Allowed: $(join(sort!(collect(allowed_set)), ", "))")
end

"""
    get_number(block, key, who) -> Float64

Lee el número obligatorio `key` de un bloque. Da error si falta, no es un número o no es finito;
`who` identifica el bloque en el mensaje.
"""
function get_number(block::AbstractDict, key::AbstractString, who::AbstractString)
    haskey(block, key) || error("$who: missing '$key'.")
    x = block[key]
    (x isa Real && !(x isa Bool)) || error("$who: '$key' must be a number (got $(repr(x))).")
    isfinite(x) || error("$who: '$key' must be finite.")
    return Float64(x)
end

"""
    get_vector(block, key, n, who) -> Vector{Float64}

Lee el vector obligatorio `key`, de `n` números finitos; si no lo es, da error. `who` identifica
el bloque en el mensaje.
"""
function get_vector(block::AbstractDict, key::AbstractString, n::Int, who::AbstractString)
    haskey(block, key) || error("$who: missing '$key'.")
    v = block[key]
    (v isa AbstractVector && length(v) == n && all(x -> x isa Real && !(x isa Bool), v)) ||
        error("$who: '$key' must be a list of $n numbers (got $(repr(v))).")
    out = Float64.(v)
    all(isfinite, out) || error("$who: '$key' must have finite values.")
    return out
end

"""
    get_unit_vector(block, key, who) -> SVector{3,Float64}

Lee el vector obligatorio `key`, de 3 componentes, y lo normaliza. Da error si no es válido o su
norma es cero.
"""
function get_unit_vector(block::AbstractDict, key::AbstractString, who::AbstractString)
    v = SVector{3,Float64}(get_vector(block, key, 3, who))
    n = norm(v)
    n > 0 || error("$who: '$key' has zero norm.")
    return v / n
end

"""
    get_or_draw_seed(block, who; hint) -> Int

Lee la semilla `"seed"` de un bloque (un entero ≥ 0) o, si no la tiene, sortea una nueva y la
imprime para que se pueda repetir el resultado. `hint` es dónde añadirla, para el aviso (p. ej.
`"to its 'shape' block"`), y `who` identifica el bloque.
"""
function get_or_draw_seed(block::AbstractDict, who::AbstractString; hint::AbstractString)
    if haskey(block, "seed")
        s = block["seed"]
        (s isa Real && !(s isa Bool) && isinteger(s) && s >= 0) ||
            error("$who: 'seed' must be an integer >= 0 (got $(repr(s))).")
        return Int(s)
    end

    # Sin semilla: una nueva de la entropía del sistema, impresa para poder repetir
    seed = Int(rand(RandomDevice(), UInt32))
    println("$who: no 'seed'; using seed = $seed (add \"seed\": $seed $hint to repeat it).")
    return seed
end

end # module JSONUtils
