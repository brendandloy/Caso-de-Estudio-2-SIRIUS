# =============================================================================
# Builder.jl
#
# Núcleo del generador: convierte una spec en el JSON completo de escenario.
# Se incluye desde Scenario.jl, por lo que comparte su espacio de nombres
# (ve getreq, getopt, lookup, los registros, etc.).
#
# Constantes:
#   ELEMENT_KEYS, DEFAULT_TEMPLATE, DEFAULT_MEMBER_FIELDS, SPEC_KEYS, FREE_KEY_BLOCKS,
#   KEY_ORDER, KEY_PRIORITY
#
# Si se añade o cambia un valor de DEFAULT_TEMPLATE o DEFAULT_MEMBER_FIELDS, hay que
# actualizar también config/specs/plantilla.json, que los lista todos.
#
# Funciones:
#   read_json, deep_merge!          : lectura de JSON y fusión recursiva de diccionarios
#   sortkey, write_scalar,
#   write_value, write_config       : escritura del JSON con orden de claves estable
#   validate_elements               : comprobaciones físicas de cada miembro
#   check_known_keys                : rechaza claves desconocidas en scenario / member_fields
#   resolve_attitude                : bloque "attitude" de cada miembro (validado con el módulo Attitude)
#   resolve_camera_mount            : bloque "camera_mount" de cada observador (montaje de la cámara)
#   resolve_member_shape            : bloque "shape" de cada objetivo (resuelto con el módulo Geometry)
#   build_section                   : construye objectives u observers
#   member_name, build_member       : nombre y entrada de cada miembro en el JSON
#   generate_config                 : spec -> Dict completo de escenario
#   scenario_defaults               : valores por defecto < template < scenario / member_fields
#   generator_context               : contexto de los plugins (época, μ, R, generadores aleatorios)
#   generate_config_file            : spec.json -> JSON en disco
#
# Prioridad de valores (de menor a mayor):
#   - Escenario: DEFAULT_TEMPLATE < archivo "template" < bloque "scenario".
#   - Miembros:  DEFAULT_MEMBER_FIELDS < bloque "member_fields" < campo del grupo.
#   - Actitud:   sin valor por defecto; cada grupo (objetivos y observadores) la define
#                con su bloque "attitude".
#   - Cámara:    cada grupo de observadores puede dar su bloque "camera_mount"; si no,
#                se usa el montaje por defecto (boresight = +z cuerpo) y se avisa.
#   - Forma:     sin valor por defecto; cada grupo de objetivos la define con su
#                bloque "shape" (lo que no se dé se sortea, una vez por miembro; con
#                "seed" en el bloque, todos los miembros comparten malla y ópticas).
# =============================================================================

# Los seis elementos keplerianos que lee el simulador
const ELEMENT_KEYS = ("SMA", "ECC", "INC", "RAAN", "AOP", "TA")

# Valores de fábrica del escenario (los de tus config_*.json); se pisan con "template" y "scenario"
const DEFAULT_TEMPLATE = Dict{String,Any}(
    "Duration_hours"                   => 0.2,
    "Data_time_step_seconds"           => 2,
    "init_epoch"                       => "2000-01-01T11:59:28",
    "navigation_error_flag"            => true,
    "navigation_error_type"            => "propagated",  # error inicial que se propaga; "gnss": en cada instante
    "graphic_display_flag"             => false,
    "image_generation_flag"            => false,
    "ignore_fov_for_measurements_flag" => false,
    "star_csv_flag"                    => false,
    "camera_config" => Dict{String,Any}(
        "Vmag_lim"          => 10.0,
        "resolution_x"      => 1024,
        "resolution_y"      => 1024,
        "fx_px"             => 2132.6334822862937,   # = 512/tan(13.5°): FOV de 27°, como el antiguo fov_deg
        "fy_px"             => 2132.6334822862937,
        "u0_px"             => nothing,              # null = centro del sensor, (N + 1)/2
        "v0_px"             => nothing,
        "skew_px"           => 0.0,
        "distortion"        => Dict{String,Any}(     # Brown-Conrady; 0 = sin distorsión
            "k1" => 0.0, "k2" => 0.0, "k3" => 0.0, "p1" => 0.0, "p2" => 0.0),
        "mag0"              => 8.0,
        "flux0"             => 20000.0,
        "fwhm_deg"          => 0.0659,
        "background_level"  => 500,
        "sigma_read_noise"  => 100.0,
        "upper_percentile"  => 99.9,
        "lower_percentage"  => 0.0,
        "los_sigma_arcsec"  => 42.43,
        "sun_exclusion_deg" => 30.0                  # semiángulo de exclusión solar del parasol
    ),
    "photometry_config" => Dict{String,Any}(
        "phi_sun"         => 455.0,
        "Vref_phong"      => -10.0,
        "Fref_phong"      => 0.000001
    ),
    "stations_llh" => Dict{String,Any}()
)

# Valores de fábrica de los campos propios de cada miembro (cámaras)
# La actitud de los objetivos no tiene valor de fábrica: es obligatoria en cada grupo
const DEFAULT_MEMBER_FIELDS = Dict{String,Any}(
    "position_sigma_km"   => [0.015, 0.015, 0.015],
    "velocity_sigma_km_s" => [0.00002, 0.00002, 0.00002]
)

# Claves admitidas en el nivel superior de una spec
const SPEC_KEYS = ("template", "seed", "scenario", "member_fields", "objectives", "observers")

# Bloques de DEFAULT_TEMPLATE cuyas claves son nombres libres (no se comprueban)
const FREE_KEY_BLOCKS = ("stations_llh",)

# -----------------------------------------------------------------------------
# JSON: lectura, fusión y escritura (con orden de claves estable)
# -----------------------------------------------------------------------------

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
keys(spec)        # "scenario", "objectives", "observers"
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

# Orden de claves del JSON de salida (el simulador no lo exige, pero queda legible)
const KEY_ORDER = [
    "Duration_hours", "Data_time_step_seconds", "init_epoch",
    "navigation_error_flag", "navigation_error_type", "graphic_display_flag", "image_generation_flag",
    "ignore_fov_for_measurements_flag", "star_csv_flag",
    "noise_seed", "camera_config", "photometry_config", "objectives", "observers", "stations_llh",
    "Vmag_lim", "resolution_x", "resolution_y", "fx_px", "fy_px", "u0_px", "v0_px", "skew_px",
    "distortion", "k1", "k2", "k3", "p1", "p2",
    "mag0", "flux0", "fwhm_deg",
    "background_level", "sigma_read_noise", "upper_percentile", "lower_percentage", "los_sigma_arcsec",
    "sun_exclusion_deg", "phi_sun", "Vref_phong", "Fref_phong",
    "SMA", "ECC", "INC", "RAAN", "AOP", "TA",
    "attitude", "camera_mount", "shape", "position_sigma_km", "velocity_sigma_km_s",
    # Dentro de los bloques "attitude", "camera_mount" y "shape": primero el tipo y luego sus parámetros
    "type", "class", "objective", "w_deg_s", "w_dir", "boresight", "up",
    "x_m", "y_m", "z_m", "thickness_m", "radius_m", "top_radius_m", "height_m", "lc_m",
    "seed", "frame", "q", "euler_deg", "sequence",
    "primary", "secondary", "roll", "body_axis", "direction"
]

# Clave -> posición en KEY_ORDER
const KEY_PRIORITY = Dict(k => i for (i, k) in enumerate(KEY_ORDER))

"""
    sortkey(k) -> Tuple{Int,String,Int}

Clave de ordenación de un nombre: primero las claves del esquema (en el
orden de KEY_ORDER) y luego el resto en orden natural (cam2 antes que cam10).

Por qué existe: Julia no garantiza el orden de las claves de un `Dict`, y sin
esto el JSON saldría desordenado (o con cam10 antes que cam2).

# Argumentos
- `k::AbstractString`: nombre de la clave.

# Devuelve
- `Tuple{Int,String,Int}`: (prioridad, texto sin dígitos finales, número final).

# Excepciones
- Ninguna.

# Ejemplo
```julia
sort(["cam10", "cam2", "SMA"]; by = sortkey)     # ["SMA", "cam2", "cam10"]
```
"""
function sortkey(k::AbstractString)
    pri = get(KEY_PRIORITY, k, typemax(Int))      # las claves del esquema van antes
    m = match(r"^(.*?)(\d+)$", k)                 # separa el texto del número final
    return m === nothing ? (pri, String(k), 0) : (pri, String(m.captures[1]), parse(Int, m.captures[2]))
end

"""
    write_scalar(io, x)

Escribe un valor escalar como JSON en `io`.

Por qué existe: JSON no admite NaN ni Inf; esta función lo detecta antes de
escribir un JSON que el simulador no podría leer.

# Argumentos
- `io::IO`: flujo de salida.
- `x`: número, texto o booleano.

# Devuelve
- `nothing`.

# Excepciones
- `ErrorException`: si `x` es un decimal no finito (NaN o Inf).

# Ejemplo
```julia
write_scalar(stdout, 2.5)        # imprime 2.5
write_scalar(stdout, NaN)        # error: Non-finite value cannot be written to JSON.
```
"""
function write_scalar(io::IO, x)
    x isa AbstractFloat && !isfinite(x) && error("Non-finite value cannot be written to JSON.")
    print(io, JSON3.write(x))
end

"""
    write_value(io, x, level)

Escribe recursivamente un valor como JSON con sangría de 4 espacios por nivel.
Los diccionarios salen con las claves ordenadas por `sortkey` y los vectores
en una sola línea.

Por qué existe: `JSON3.pretty` pone cada número de un vector en su propia
línea y no ordena las claves; este formato imita el de tus JSON escritos a mano.

# Argumentos
- `io::IO`: flujo de salida.
- `x`: diccionario, vector o escalar.
- `level::Int`: nivel de anidamiento actual (controla la sangría).

# Devuelve
- `nothing`.

# Excepciones
- `ErrorException`: si hay un decimal no finito en `x`.

# Ejemplo
```julia
write_value(stdout, Dict("b" => [1, 2], "a" => 1.5), 0)
# {
#     "a": 1.5,
#     "b": [1, 2]
# }
```
"""
function write_value(io::IO, x, level::Int)
    if x isa AbstractDict
        isempty(x) && return print(io, "{}")
        ks = sort!(String.(collect(keys(x))); by = sortkey)
        println(io, "{")
        for (j, k) in enumerate(ks)
            print(io, "    "^(level + 1), JSON3.write(k), ": ")
            write_value(io, x[k], level + 1)
            println(io, j < length(ks) ? "," : "")      # sin coma tras la última clave
        end
        print(io, "    "^level, "}")
    elseif x isa AbstractVector
        print(io, "[")
        for (j, v) in enumerate(x)
            j > 1 && print(io, ", ")
            write_scalar(io, v)
        end
        print(io, "]")
    else
        write_scalar(io, x)
    end
end

"""
    write_config(path, cfg) -> String

Escribe el escenario completo como JSON en disco, creando las carpetas necesarias.

# Argumentos
- `path::AbstractString`: ruta del archivo de salida.
- `cfg::AbstractDict`: escenario completo.

# Devuelve
- `String`: la ruta escrita.

# Excepciones
- `ErrorException`: si `cfg` contiene un decimal no finito.
- `SystemError`: si no se puede crear la carpeta o escribir el archivo.

# Ejemplo
```julia
cfg = generate_config(spec)
write_config("config/generated/mi_escenario.json", cfg)
```
"""
function write_config(path::AbstractString, cfg::AbstractDict)
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        write_value(io, cfg, 0)
        println(io)
    end
    return path
end

# -----------------------------------------------------------------------------
# Validación
# -----------------------------------------------------------------------------

"""
    validate_elements(name, el, ctx)

Comprueba que los elementos de un miembro son físicamente razonables.

# Argumentos
- `name::AbstractString`: nombre del miembro, para los mensajes de error.
- `el::AbstractDict`: elementos devueltos por el plugin de órbita.
- `ctx`: contexto del Builder (usa `ctx.R`).

# Devuelve
- `nothing`.

# Excepciones
- `ErrorException`: si falta algún elemento, `SMA <= 0`, `ECC` fuera de [0,1),
  `INC` fuera de [-180,180] o el perigeo queda bajo la superficie terrestre.
- Emite un aviso (no un error) si la altitud del perigeo es menor de 150 km.

# Ejemplo
```julia
el = Dict("SMA" => 7000.0, "ECC" => 0.001, "INC" => 90.0, "RAAN" => 0.0, "AOP" => 0.0, "TA" => 0.0)
validate_elements("cam1", el, ctx)        # correcto, devuelve nothing
el["SMA"] = 6000.0
validate_elements("cam1", el, ctx)        # error: perigee radius ... is below the Earth radius
```
"""
function validate_elements(name::AbstractString, el::AbstractDict, ctx)
    for k in ELEMENT_KEYS
        haskey(el, k) || error("'$name': element '$k' missing (the orbit plugin must return all of $(ELEMENT_KEYS)).")
    end

    a, e, i = el["SMA"], el["ECC"], el["INC"]
    a > 0            || error("'$name': SMA must be positive (got $a).")
    0 <= e < 1       || error("'$name': ECC must be in [0,1) (got $e).")
    -180 <= i <= 180 || error("'$name': INC must be in [-180,180] deg (got $i).")

    rp = a * (1 - e)                                # radio del perigeo
    rp > ctx.R || error("'$name': perigee radius $(round(rp, digits=1)) km is below the Earth radius.")
    rp < ctx.R + 150 && @warn "'$name': perigee altitude < 150 km, the orbit decays very fast."
    return nothing
end

# -----------------------------------------------------------------------------
# Construcción
# -----------------------------------------------------------------------------

"""
    resolve_attitude(group, name, ctx; role="Objective", camera_mount=nothing) -> Dict{String,Any}

Obtiene el bloque `attitude` de un objetivo u observador a partir de su grupo de la
spec y lo valida con el mismo código que usa el simulador (`Attitude.parse_attitude`
y `Attitude.bind_attitude`).

Reglas:
- El grupo debe tener un bloque `attitude` (mismas reglas que el simulador,
  ver `Attitude.attitude_block`).
- Modo `random`: cada miembro recibe su propia semilla, sacada de un flujo
  aleatorio de la spec separado del de las órbitas (cambiar la actitud no altera
  las órbitas aleatorias). Por eso la spec no admite `seed` dentro del bloque.
- Modo `tracking` (solo observadores): el objetivo debe existir en `ctx.objectives` y
  `roll.body_axis` no puede ser paralelo al boresight de la cámara.

# Argumentos
- `group::AbstractDict`: grupo de la spec al que pertenece el miembro.
- `name::AbstractString`: nombre del miembro, para los mensajes de error.
- `ctx`: contexto del Builder (usa `ctx.rng_attitude` y, si existe, `ctx.objectives`).
- `role::AbstractString`: `"Objective"` u `"Observer"`.
- `camera_mount`: C_cb del observador (de `Attitude.parse_camera_mount`), o `nothing` en los objetivos.

# Devuelve
- `Dict{String,Any}`: bloque `attitude` listo para el JSON (copia; no modifica la spec).

# Excepciones
- `ErrorException`: si el grupo no tiene bloque `attitude` o pone `seed` en un bloque `random`.
- Cualquier error de validación de `Attitude.parse_attitude` o `Attitude.bind_attitude`.

# Ejemplo
```julia
resolve_attitude(Dict("attitude" => Dict("type" => "spin", "w_deg_s" => 0)), "deb", ctx)
# Dict("type" => "spin", "w_deg_s" => 0)
resolve_attitude(Dict("attitude" => Dict("type" => "random")), "deb1", ctx)
# Dict("type" => "random", "seed" => 2861592718)
```
"""
function resolve_attitude(group::AbstractDict, name::AbstractString, ctx;
                          role::AbstractString = "Objective", camera_mount = nothing)
    # Copia del bloque (el mismo grupo da varios miembros); error si falta
    block = attitude_block(group, name; role = role)

    # random: una semilla distinta por miembro, reproducible con la "seed" de la spec
    if get(block, "type", nothing) == "random"
        haskey(block, "seed") && error(
            "$role '$name': do not put 'seed' in a 'random' attitude of a spec; " *
            "each member gets its own seed from the spec's top-level 'seed'.")
        block["seed"] = Int(rand(ctx.rng_attitude, UInt32))
    end

    # Solo valida; el simulador lo volverá a leer del JSON. bind_attitude comprueba, p. ej.,
    # que el objetivo de "tracking" existe (sin trayectorias: aún no se ha propagado nada)
    spec = parse_attitude(block, name; role = role)
    names = haskey(ctx, :objectives) ? keys(ctx.objectives) : nothing
    bind_attitude(spec, (camera_mount = camera_mount, objective_names = names, trajectories = nothing))
    return block
end

"""
    resolve_camera_mount(group, name) -> Dict{String,Any}

Obtiene el bloque `camera_mount` de un observador a partir de su grupo de la spec
y lo valida con el mismo código que usa el simulador (`Attitude.parse_camera_mount`).
Si el grupo no lo tiene, se usa el montaje por defecto (boresight = +z cuerpo,
arriba de la imagen = -y cuerpo) y se avisa; el bloque se escribe en el JSON para
que siempre quede claro cómo está la cámara.

# Argumentos
- `group::AbstractDict`: grupo de la spec al que pertenece el observador.
- `name::AbstractString`: nombre del observador, para los mensajes.

# Devuelve
- `Dict{String,Any}`: bloque `camera_mount` listo para el JSON (copia; no modifica la spec).

# Excepciones
- Cualquier error de `Attitude.camera_mount_block` o `Attitude.parse_camera_mount`.

# Ejemplo
```julia
resolve_camera_mount(Dict("camera_mount" => Dict("boresight" => [1, 0, 0], "up" => [0, 0, 1])), "cam1")
resolve_camera_mount(Dict{String,Any}(), "cam1")     # aviso + montaje por defecto
```
"""
function resolve_camera_mount(group::AbstractDict, name::AbstractString)
    block = deepcopy(camera_mount_block(group, name))   # copia: el mismo grupo da varios miembros
    parse_camera_mount(block, name)                       # solo valida
    return block
end

"""
    resolve_member_shape(group, name, ctx) -> Dict{String,Any}

Obtiene el bloque `shape` de un objetivo a partir de su grupo de la spec y lo
resuelve con el mismo código que usa el simulador (`Geometry.resolve_shape`): lo que
no se dé (forma con `"random"` o medidas) se sortea con el modelo de población.

Reglas:
- El grupo debe tener un bloque `shape` (ver `Geometry.shape_block`).
- Sin `seed` en el bloque, cada miembro recibe su propia semilla, sacada de un flujo
  aleatorio de la spec separado del de las órbitas y del de las actitudes.
- Con `seed`, todos los miembros del grupo la usan: misma malla y mismas ópticas.
  Sirve para experimentos controlados (p. ej. el mismo objeto con dos actitudes).
  La semilla del flujo se saca igual, para no cambiar la del resto de objetivos.
- `class` no se admite en la spec: solo la escribe el generador.
- Con medidas sorteadas se imprime la forma y la L_c de cada miembro.

# Argumentos
- `group::AbstractDict`: grupo de la spec al que pertenece el objetivo.
- `name::AbstractString`: nombre del objetivo, para los mensajes.
- `ctx`: contexto del Builder (usa `ctx.rng_shape`).

# Devuelve
- `Dict{String,Any}`: bloque `shape` con todas las medidas y `seed`, listo para el JSON.

# Excepciones
- `ErrorException`: si el grupo no tiene bloque `shape`, pone `class` en él o la
  `seed` no es un entero ≥ 0.
- Cualquier error de `Geometry.resolve_shape`.

# Ejemplo
```julia
resolve_member_shape(Dict("shape" => Dict("type" => "random")), "deb1", ctx)
# Dict("type" => "fragment", "class" => "fragment", "lc_m" => 0.137, "seed" => 3518...)
```
"""
function resolve_member_shape(group::AbstractDict, name::AbstractString, ctx)
    block = shape_block(group, name)

    # La clase solo la escribe el generador, cuando sortea la forma
    haskey(block, "class") && error("Objective '$name': do not put 'class' in the 'shape' block " *
        "of a spec; the generator writes it when it draws the shape.")

    # Se saca siempre del flujo, para que una semilla dada no cambie la de los demás miembros
    drawn = Int(rand(ctx.rng_shape, UInt32))
    seed = haskey(block, "seed") ? get_or_draw_seed(block, "Objective '$name' (shape)";
                                                    hint = "to its 'shape' block") : drawn
    out = resolve_shape(block, name; seed = seed)

    # Si algo se ha sorteado, se muestra para saber qué objeto se va a simular
    n_written = length(block) + !haskey(block, "seed")     # lo dado en la spec más la seed
    if length(out) > n_written || block["type"] == "random"
        lc = char_length(parse_shape(out, name))
        println("  $name: $(out["type"])", haskey(out, "class") ? " ($(out["class"]))" : "",
                ", L_c = $(round(lc; sigdigits = 3)) m")
    end
    return out
end

"""
    build_section(groups, ctx, role) -> Dict{String,Any}

Construye la sección `objectives` u `observers` del escenario: expande cada
grupo con su patrón, valida los miembros y añade los campos propios del rol.

# Argumentos
- `groups::AbstractDict`: grupos de la spec (nombre del grupo -> definición).
- `ctx`: contexto del Builder (incluye `ctx.member_fields`).
- `role::Symbol`: `:observer` (añade `camera_mount`, `attitude` y sigmas) u otro valor, que se trata como
  objetivo (añade `attitude` y `shape`).

# Devuelve
- `Dict{String,Any}`: nombre del miembro -> entrada lista para el JSON.
  Nombres: `grupo_etiqueta` si el patrón da `_label` (p. ej. NORAD de un TLE),
  `grupo` si hay un solo miembro y `grupo1..grupoN` si hay varios.

# Excepciones
- `ErrorException`: si el patrón no existe o no devuelve miembros.
- `ErrorException`: si hay nombres duplicados o un miembro no supera la validación.
- `ErrorException`: si un observador tiene un `camera_mount` no válido (ver `resolve_camera_mount`).
- `ErrorException`: si un miembro no tiene una actitud válida (ver `resolve_attitude`).
- `ErrorException`: si un objetivo no tiene una forma válida (ver `resolve_member_shape`).

# Ejemplo
```julia
groups = Dict("cam" => Dict(
    "orbit"    => Dict("type" => "GEO", "longitude_deg" => 0.0),
    "attitude" => Dict("type" => "fixed", "frame" => "ECI", "q" => [1, 0, 0, 0])))
observers = build_section(groups, ctx, :observer)     # Dict con la clave "cam"
```
"""
function build_section(groups::AbstractDict, ctx, role::Symbol)
    out = Dict{String,Any}()

    # Grupos en orden alfabético: con órbitas aleatorias, la misma semilla da el mismo escenario
    for gname in sort!(collect(keys(groups)))
        group = groups[gname]
        pattern = String(get(group, "pattern", "single"))      # "single" si no se indica
        members = lookup(PATTERNS, "pattern", pattern)(group, ctx)
        isempty(members) && error("Group '$gname': pattern '$pattern' returned no members.")

        for (idx, el) in enumerate(members)
            name = member_name(gname, el, idx, length(members))
            haskey(out, name) && error("Duplicate name '$name'.")
            validate_elements(name, el, ctx)
            out[name] = build_member(group, name, el, ctx, role)
        end
    end

    return out
end

# Nombre de un miembro: grupo_etiqueta si el patrón da una (p. ej. NORAD de un TLE: deb_25544);
# si no, el del grupo si es el único miembro, o grupo + índice (cam1, cam2, ...)
member_name(gname, el, idx, n) = haskey(el, "_label") ? string(gname, "_", el["_label"]) :
                                 n == 1 ? String(gname) : string(gname, idx)

"""
    build_member(group, name, el, ctx, role) -> Dict{String,Any}

Entrada de un miembro en el JSON completo: sus elementos orbitales y, según el
papel, los bloques ya resueltos. Observadores: `camera_mount`, `attitude` y
errores de navegación (el valor del grupo gana al general). Objetivos:
`attitude` y `shape`.

Por qué existe: separa lo que se escribe de cada miembro del recorrido de los
grupos y patrones en `build_section`.

# Argumentos
- `group::AbstractDict`: grupo de la spec al que pertenece el miembro.
- `name::AbstractString`: nombre del miembro (`member_name`).
- `el::AbstractDict`: elementos orbitales devueltos por el patrón (ya validados).
- `ctx`: contexto del generador (`generate_config`).
- `role::Symbol`: `:objective` u `:observer`.

# Devuelve
- `Dict{String,Any}` con `SMA`…`TA` y los bloques del miembro.

# Excepciones
- Las de `resolve_attitude`, `resolve_camera_mount` y `resolve_member_shape`.
"""
function build_member(group::AbstractDict, name::AbstractString, el::AbstractDict, ctx, role::Symbol)
    entry = Dict{String,Any}(k => el[k] for k in ELEMENT_KEYS)

    if role === :observer
        entry["camera_mount"] = resolve_camera_mount(group, name)
        C_cb = parse_camera_mount(entry["camera_mount"], name)     # tracking necesita el boresight
        entry["attitude"] = resolve_attitude(group, name, ctx; role = "Observer", camera_mount = C_cb)
        entry["position_sigma_km"]   = get(group, "position_sigma_km",   ctx.member_fields["position_sigma_km"])
        entry["velocity_sigma_km_s"] = get(group, "velocity_sigma_km_s", ctx.member_fields["velocity_sigma_km_s"])
    else
        entry["attitude"] = resolve_attitude(group, name, ctx)
        entry["shape"]    = resolve_member_shape(group, name, ctx)
    end
    return entry
end

"""
    check_known_keys(block, ref, who)

Comprueba, de forma recursiva, que todas las claves de `block` existen en el
diccionario de referencia `ref` (p. ej. `DEFAULT_TEMPLATE`).

Por qué existe: una errata en `scenario` o `member_fields` (p. ej.
`"image_generation_flg"`) se copiaría al JSON sin efecto y el simulador usaría
el valor por defecto sin avisar. La lista de claves válidas está en
`config/specs/plantilla.json`.

# Argumentos
- `block::AbstractDict`: bloque a comprobar.
- `ref::AbstractDict`: bloque de referencia con todas las claves admitidas.
- `who::AbstractString`: nombre del bloque, para los mensajes de error.

# Devuelve
- `nothing`.

# Excepciones
- `ErrorException`: si aparece una clave que no está en `ref` (el mensaje lista las admitidas).

# Ejemplo
```julia
check_known_keys(Dict("image_generation_flg" => true), DEFAULT_TEMPLATE, "scenario")
# error: 'scenario': unknown parameter 'image_generation_flg'. Allowed: ...
```
"""
function check_known_keys(block::AbstractDict, ref::AbstractDict, who::AbstractString)
    check_keys(block, keys(ref); who = who)

    # Se baja a los sub-bloques (camera_config, photometry_config...), salvo los de nombres libres
    for (k, v) in block
        kk = String(k)
        (v isa AbstractDict && ref[kk] isa AbstractDict && !(kk in FREE_KEY_BLOCKS)) || continue
        check_known_keys(v, ref[kk], "$who.$kk")
    end
    return nothing
end

"""
    generate_config(spec; spec_dir=pwd()) -> Dict{String,Any}

Convierte una spec en el diccionario completo de escenario. Mezcla los
valores de fábrica, el archivo `template` (opcional) y el bloque `scenario`,
y construye `objectives` y `observers`.

# Argumentos
- `spec::AbstractDict`: spec ya leída (`template`, `scenario`, `member_fields`, `seed`, `objectives`, `observers`).
- `spec_dir::AbstractString`: carpeta de la spec; resuelve rutas relativas de `template`.

# Devuelve
- `Dict{String,Any}` con el escenario completo, en el esquema de Environment.load_config.

# Excepciones
- `ErrorException`: si la spec, `scenario`, el `template` o `member_fields` tienen una clave desconocida.
- `ErrorException`: si el `template` no existe o no se puede leer.
- `ErrorException`: si la spec no tiene al menos un objetivo y un observador.
- `ErrorException`: cualquiera de los errores de `build_section` y de los plugins.

# Ejemplo
```julia
spec = read_json("config/specs/ejemplo_sso_geo.json")
cfg = generate_config(spec)
cfg["observers"]["cam1"]["INC"]        # ≈ 98.19 (SSO a 700 km)
```
"""
function generate_config(spec::AbstractDict; spec_dir::AbstractString = pwd())
    check_keys(spec, SPEC_KEYS; who = "spec")             # p. ej. "scenarios" por "scenario"

    cfg, member_fields = scenario_defaults(spec, spec_dir)
    seed = get_or_draw_seed(spec, "spec"; hint = "to the spec")
    ctx = generator_context(cfg, member_fields, spec_dir, seed)

    objectives = build_section(get(spec, "objectives", Dict{String,Any}()), ctx, :objective)
    isempty(objectives) && error("The spec needs at least one objective.")

    # La actitud "tracking" de los observadores necesita conocer los objetivos
    ctx_obs = merge(ctx, (objectives = objectives,))
    observers = build_section(get(spec, "observers", Dict{String,Any}()), ctx_obs, :observer)
    isempty(observers) && error("The spec needs at least one observer.")

    cfg["objectives"] = objectives
    cfg["observers"]  = observers
    cfg["noise_seed"] = seed + 3                          # ruido de la simulación (seed, +1 y +2: ver generator_context)

    return cfg
end

"""
    scenario_defaults(spec, spec_dir) -> (Dict{String,Any}, Dict{String,Any})

Parte común del escenario y campos por defecto de los miembros: valores de
fábrica, encima el `template` (si lo hay, sin sus miembros) y encima los bloques
`scenario` y `member_fields` de la spec. Comprueba que no hay claves desconocidas.

Por qué existe: separa la mezcla de valores por defecto de la construcción de los
miembros en `generate_config`.

# Argumentos
- `spec::AbstractDict`: spec leída con `read_json`.
- `spec_dir::AbstractString`: carpeta de la spec, para rutas relativas del `template`.

# Devuelve
- `(cfg, member_fields)`.

# Excepciones
- `ErrorException`: si el `template` no se puede leer o hay claves desconocidas.
"""
function scenario_defaults(spec::AbstractDict, spec_dir::AbstractString)
    cfg = deepcopy(DEFAULT_TEMPLATE)                      # valores de fábrica del escenario
    member_fields = deepcopy(DEFAULT_MEMBER_FIELDS)       # valores de fábrica de cada miembro

    if haskey(spec, "template")
        tpath = String(spec["template"])
        isabspath(tpath) || (tpath = normpath(joinpath(spec_dir, tpath)))
        deep_merge!(cfg, read_json(tpath))
        # Del template solo interesa lo común; los miembros los define la spec
        delete!(cfg, "objectives")
        delete!(cfg, "observers")
        delete!(cfg, "noise_seed")                        # el ruido sale de la semilla de la spec
    end

    haskey(spec, "scenario") && deep_merge!(cfg, spec["scenario"])
    haskey(spec, "member_fields") && deep_merge!(member_fields, spec["member_fields"])

    # Erratas en el template, en "scenario" o en "member_fields" darían valores por defecto sin avisar
    check_known_keys(cfg, DEFAULT_TEMPLATE, "scenario")
    check_known_keys(member_fields, DEFAULT_MEMBER_FIELDS, "member_fields")
    return cfg, member_fields
end

"""
    generator_context(cfg, member_fields, spec_dir, seed) -> NamedTuple

Contexto que reciben todos los plugins del generador: época, μ y R, campos por
defecto de los miembros, carpeta de la spec y los generadores aleatorios.

`rng` es el común de los plugins (p. ej. `random_LEO`); `rng_attitude` da las
semillas de las actitudes `random` y `rng_shape` las de las formas. Van aparte para
que cambiar una no altere las órbitas ni la otra.

Por qué existe: reúne en un sitio cómo se derivan los generadores aleatorios de la
semilla de la spec.

# Argumentos
- `cfg`, `member_fields`: salida de `scenario_defaults`.
- `spec_dir::AbstractString`: carpeta de la spec (rutas relativas, p. ej. archivos TLE).
- `seed::Int`: semilla de la spec (`get_or_draw_seed`).

# Devuelve
- `NamedTuple` `(epoch, mu, R, member_fields, spec_dir, rng, rng_attitude, rng_shape)`.

# Excepciones
- `ArgumentError`: si `init_epoch` no es una fecha válida.
"""
function generator_context(cfg::AbstractDict, member_fields::AbstractDict, spec_dir::AbstractString, seed::Int)
    return (epoch = DateTime(String(cfg["init_epoch"])), mu = MU_EARTH, R = R_EARTH,
            member_fields = member_fields, spec_dir = spec_dir, rng = MersenneTwister(seed),
            rng_attitude = MersenneTwister(seed + 1), rng_shape = MersenneTwister(seed + 2))
end

"""
    generate_config_file(spec_path, out_path) -> String

Lee una spec desde disco, genera el escenario completo y lo escribe como
JSON. Imprime los nombres de los objetivos y observadores generados.

# Argumentos
- `spec_path::AbstractString`: ruta de la spec.
- `out_path::AbstractString`: ruta del JSON de salida.

# Devuelve
- `String`: la ruta del JSON escrito.

# Excepciones
- `ErrorException`: si la spec no existe, no se puede leer o no es válida.
- `SystemError`: si no se puede escribir el archivo de salida.

# Ejemplo
```julia
generate_config_file("config/specs/ejemplo_sso_geo.json", "config/generated/ejemplo_sso_geo.json")
```
"""
function generate_config_file(spec_path::AbstractString, out_path::AbstractString)
    spec_path = abspath(spec_path)
    spec = read_json(spec_path)
    cfg = generate_config(spec; spec_dir = dirname(spec_path))
    write_config(out_path, cfg)

    println("Config generated: $out_path")
    println("  objectives: ", join(sort!(collect(keys(cfg["objectives"])); by = sortkey), ", "))
    println("  observers:  ", join(sort!(collect(keys(cfg["observers"]));  by = sortkey), ", "))
    return out_path
end
