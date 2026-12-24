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

Lee un archivo JSON y lo devuelve como diccionario.

# Argumentos
- `path::AbstractString`: ruta del archivo JSON.

# Devuelve
- `Dict{String,Any}` con el contenido del archivo.

# Excepciones
- `ErrorException`: si el archivo no existe.
- `ErrorException`: si el JSON no se puede interpretar (p. ej. llaves sobrantes al final).

# Ejemplo
```julia
spec = read_json("config/specs/ejemplo_leo.json")
keys(spec)        # "scenario", "targets", "observers"
```
"""
function read_json(path::AbstractString)
    isfile(path) || error("File not found: $path")
    try
        return JSON3.read(read(path, String), Dict{String,Any})
    catch err
        error("Could not parse '$path' (revisa llaves sobrantes al final): " * sprint(showerror, err))
    end
end

"""
    deep_merge!(base, over) -> base

Fusiona `over` dentro de `base` de forma recursiva: los diccionarios se
mezclan clave a clave y cualquier otro valor de `over` sustituye al de `base`.

Por qué existe: permite cambiar un solo valor anidado (p. ej. `fwhm_deg`) sin
repetir todo el bloque `camera_config` en la spec.

# Argumentos
- `base::AbstractDict`: diccionario que se modifica.
- `over::AbstractDict`: diccionario cuyos valores tienen prioridad.

# Devuelve
- `base`, ya modificado.

# Excepciones
- Ninguna.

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

Convierte recursivamente un objeto JSON en tipos base de Julia: diccionarios a
`Dict{String,Any}` y vectores a `Vector{Any}`.

Por qué existe: el simulador lee el JSON con JSON3 (claves `Symbol`) y el
generador con `Dict{String,Any}`. Así los modos leen siempre el mismo tipo.

# Argumentos
- `x`: diccionario, vector o escalar.

# Devuelve
- La misma estructura con claves `String`.

# Excepciones
- Ninguna.

# Ejemplo
```julia
to_dict(JSON3.read("{\\"type\\": \\"spin\\"}"))    # Dict{String,Any}("type" => "spin")
```
"""
function to_dict(x)
    x isa AbstractDict   && return Dict{String,Any}(String(k) => to_dict(v) for (k, v) in x)
    x isa AbstractVector && return Any[to_dict(v) for v in x]
    return x
end

"""
    check_keys(block, allowed; who, computed=()) -> Nothing

Comprueba que un bloque del JSON no tiene claves fuera de las admitidas.

Por qué existe: una errata (p. ej. `w_deg` en vez de `w_deg_s`, o `"RAAm"`) se
ignoraría en silencio y la simulación usaría otro valor sin avisar. Con `computed`
impide además fijar a mano un valor que el tipo calcula solo (p. ej. `INC` en una
órbita SSO). La usan Attitude, Geometry y Scenario.

# Argumentos
- `block::AbstractDict`: bloque leído del JSON (claves `String` o `Symbol`).
- `allowed`: colección de claves admitidas.
- `who::AbstractString`: texto que identifica el bloque en el mensaje de error.
- `computed`: claves que el tipo de órbita calcula por sí mismo; si aparecen, el error lo explica.

# Devuelve
- `nothing` si todas las claves son válidas.

# Excepciones
- `ErrorException`: si aparece una clave de `computed` (no se puede fijar a mano).
- `ErrorException`: si aparece cualquier otra clave que no esté en `allowed` (las lista todas).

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

Lee un número obligatorio de un bloque.

# Argumentos
- `block::AbstractDict`: bloque leído del JSON.
- `key::AbstractString`: nombre del parámetro.
- `who::AbstractString`: texto que identifica el bloque en el mensaje de error.

# Devuelve
- `Float64`: el valor leído.

# Excepciones
- `ErrorException`: si falta, no es un número o no es finito.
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

Lee un vector numérico obligatorio de `n` componentes.

# Argumentos
- `block::AbstractDict`: bloque leído del JSON.
- `key::AbstractString`: nombre del parámetro.
- `n::Int`: número de componentes esperado.
- `who::AbstractString`: texto que identifica el bloque en el mensaje de error.

# Devuelve
- `Vector{Float64}` de longitud `n`.

# Excepciones
- `ErrorException`: si falta, no es un vector de `n` números o tiene valores no finitos.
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

Lee un vector de 3 componentes y lo normaliza.

# Argumentos
- `block::AbstractDict`: bloque leído del JSON.
- `key::AbstractString`: nombre del parámetro.
- `who::AbstractString`: texto que identifica el bloque en el mensaje de error.

# Devuelve
- `SVector{3,Float64}` unitario.

# Excepciones
- `ErrorException`: si falta, no tiene 3 componentes o su norma es cero.
"""
function get_unit_vector(block::AbstractDict, key::AbstractString, who::AbstractString)
    v = SVector{3,Float64}(get_vector(block, key, 3, who))
    n = norm(v)
    n > 0 || error("$who: '$key' has zero norm.")
    return v / n
end

"""
    get_or_draw_seed(block, who; hint) -> Int

Lee la semilla `"seed"` de un bloque o, si no la tiene, sortea una nueva y la
imprime para que se pueda repetir el resultado.

Por qué existe: la actitud `random`, la forma de cada objetivo y la spec completa
siguen la misma regla con la semilla; así se valida y se avisa igual en todos.

# Argumentos
- `block::AbstractDict`: bloque leído del JSON.
- `who::AbstractString`: texto que identifica el bloque en los mensajes.
- `hint::AbstractString`: dónde añadir la semilla, para el aviso (p. ej. `"to its 'shape' block"`).

# Devuelve
- `Int`: la semilla leída o sorteada (≥ 0).

# Excepciones
- `ErrorException`: si `"seed"` existe pero no es un entero ≥ 0.

# Ejemplo
```julia
get_or_draw_seed(Dict("seed" => 42), "target"; hint = "to its 'shape' block")   # 42
```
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
