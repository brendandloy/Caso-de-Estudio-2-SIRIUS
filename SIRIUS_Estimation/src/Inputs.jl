# =============================================================================
# Inputs.jl
#
# Lectura de las salidas de SIRIUS que usa el filtro de Kalman: estados medidos
# (con error de navegación) y verdaderos de cada observador, medidas LOS de un
# RSO y estados verdaderos del RSO para validar. Trasladado de
# scripts/Kalman_RSO.jl de SIRIUS sin cambiar su comportamiento.
#
# Tipos: StateTrack, LosTrack, LosDatum, KalmanInputs, ValidationData
# Funciones:
#   parse_float_value, read_semicolon_csv, require_columns,
#   vector3_from_row, normalize_los            : utilidades de lectura
#   push_state!                                : añade un estado a un StateTrack
#   parse_observer_state_file, parse_los_file,
#   parse_target_truth_file                       : lectores de cada CSV
#   find_observer_dirs,
#   build_measurement_time_index               : carpetas de observadores e índice por instante
#   load_kalman_inputs                         : todo lo anterior a partir de la configuración
#   observer_time_index                        : posición de un instante en la malla de un observador
#   get_observer_position_at_time              : posición medida de un observador en un instante
#   print_inputs_summary                       : resumen en la terminal
#
# Entrada: la carpeta de resultados de una simulación (output/<spec>/), con
# observers/<cámara>/observer_states.csv, observers/<cámara>/los_measurements.csv y
# target_states.csv, separados por ';' (ver ?export_data_csvs! en SIRIUS).
# Unidades: km, km/s, s; direcciones LOS unitarias en ECI.
# Dependencias: SIRIUS (nombres de los archivos de resultados), CSV, DataFrames,
# StaticArrays, LinearAlgebra, Printf.
# =============================================================================

module Inputs

export StateTrack, LosTrack, LosDatum, KalmanInputs, ValidationData
export parse_float_value, read_semicolon_csv, require_columns, vector3_from_row, normalize_los
export push_state!, parse_observer_state_file, parse_los_file, parse_target_truth_file
export find_observer_dirs, build_measurement_time_index, load_kalman_inputs
export observer_time_index, get_observer_position_at_time, print_inputs_summary

using CSV
using DataFrames
using LinearAlgebra
using Printf
using StaticArrays
using SIRIUS.ResultFiles: TARGET_STATES_FILE, OBSERVER_STATES_FILE, LOS_MEASUREMENTS_FILE, observer_results_dir

"""
    StateTrack(t, r, v)

Serie temporal de estados: instantes `t` (s), posiciones `r` (km) y velocidades `v`
(km/s) en ECI, con la misma longitud.
"""
struct StateTrack
    t::Vector{Float64}
    r::Vector{SVector{3,Float64}}
    v::Vector{SVector{3,Float64}}
end

"""
    LosTrack(t, rho, vmag)

Medidas LOS de un observador a un RSO: instantes `t` (s), direcciones unitarias
medidas `rho` (ECI) y magnitud `vmag`.
"""
struct LosTrack
    t::Vector{Float64}
    rho::Vector{SVector{3,Float64}}
    vmag::Vector{Float64}
end

"""
    LosDatum(t, observer_name, target_name, rho, vmag)

Una medida LOS suelta (instante, observador, objetivo, dirección unitaria en ECI y
magnitud), la unidad del índice por instante `KalmanInputs.measurements_by_time`.
"""
struct LosDatum
    t::Float64
    observer_name::Symbol
    target_name::Symbol
    rho::SVector{3,Float64}
    vmag::Float64
end

"""
    KalmanInputs(observer_tracks, los_tracks, measurements_by_time)

Lo que el filtro conoce: estados medidos de cada observador (con error de
navegación), medidas LOS por (observador, objetivo) y las mismas medidas agrupadas
por instante.
"""
struct KalmanInputs
    observer_tracks::Dict{Symbol,StateTrack}
    los_tracks::Dict{Tuple{Symbol,Symbol},LosTrack}
    measurements_by_time::Dict{Float64,Vector{LosDatum}}
end

"""
    ValidationData(observer_truth, target_truth)

Estados verdaderos de los observadores y del RSO; solo sirven para validar el
filtro, que no los usa.
"""
struct ValidationData
    observer_truth::Dict{Symbol,StateTrack}
    target_truth::Dict{Symbol,StateTrack}
end

"""
    parse_float_value(x) -> Float64

Convierte un valor leído de un CSV en `Float64`: `missing` da `NaN`, un número se
convierte y un texto se lee admitiendo coma decimal (`"1,5"` -> 1.5).

# Excepciones
- `ArgumentError`: si el texto no es un número.
"""
function parse_float_value(x)
    if x isa Missing
        return NaN
    elseif x isa Number
        return Float64(x)
    else
        s = strip(String(x))
        s = replace(s, "," => ".")
        return parse(Float64, s)
    end
end

"""
    push_state!(track, t, x) -> track

Añade al final de `track` el estado `x = [r; v]` (km, km/s) en el instante `t` (s).
"""
function push_state!(track::StateTrack, t::Float64, x::Vector{Float64})
    r = SVector{3,Float64}(x[1], x[2], x[3])
    v = SVector{3,Float64}(x[4], x[5], x[6])

    push!(track.t, t)
    push!(track.r, r)
    push!(track.v, v)
end

"""
    read_semicolon_csv(path) -> DataFrame

Lee un CSV de SIRIUS (separador `;`).

# Excepciones
- `ErrorException`: si el archivo no existe.
"""
function read_semicolon_csv(path::AbstractString)
    isfile(path) || error("File not found: $path")
    return CSV.read(path, DataFrame; delim=';')
end

"""
    require_columns(df, cols, path) -> nothing

Comprueba que `df` tiene todas las columnas `cols`.

# Excepciones
- `ErrorException`: con las columnas que faltan y el archivo `path`.
"""
function require_columns(df::DataFrame, cols::Vector{Symbol}, path::AbstractString)
    missing_cols = setdiff(cols, Symbol.(names(df)))
    isempty(missing_cols) || error("Missing columns in $path: $missing_cols")
    return nothing
end

# Vector de 3 componentes a partir de tres columnas de una fila
function vector3_from_row(row, cx::Symbol, cy::Symbol, cz::Symbol)
    return SVector{3,Float64}(
        parse_float_value(row[cx]),
        parse_float_value(row[cy]),
        parse_float_value(row[cz])
    )
end

"""
    normalize_los(v) -> SVector{3,Float64}

Dirección LOS unitaria.

# Excepciones
- `ErrorException`: si `v` tiene norma nula.
"""
function normalize_los(v::SVector{3,Float64})
    n = norm(v)
    n > 0.0 || error("LOS vector with zero norm found.")
    return v / n
end

"""
    parse_observer_state_file(path) -> (measured, truth)

Lee `observer_states.csv` de un observador y devuelve dos `StateTrack` ordenados
por tiempo: el estado medido (columnas `*_meas`, con error de navegación), que es lo
que conoce el filtro, y el verdadero (`*_true`), para validar.

# Excepciones
- `ErrorException`: si el archivo no existe o le faltan columnas.
"""
function parse_observer_state_file(path::AbstractString)
    df = read_semicolon_csv(path)

    meas_cols = [
        :t_s,
        :r_x_km_meas, :r_y_km_meas, :r_z_km_meas,
        :v_x_km_s_meas, :v_y_km_s_meas, :v_z_km_s_meas
    ]

    true_cols = [
        :t_s,
        :r_x_km_true, :r_y_km_true, :r_z_km_true,
        :v_x_km_s_true, :v_y_km_s_true, :v_z_km_s_true
    ]

    require_columns(df, meas_cols, path)
    require_columns(df, true_cols, path)

    sort!(df, :t_s)

    t = parse_float_value.(df.t_s)

    r_meas = SVector{3,Float64}[]
    v_meas = SVector{3,Float64}[]

    r_true = SVector{3,Float64}[]
    v_true = SVector{3,Float64}[]

    for row in eachrow(df)
        push!(r_meas, vector3_from_row(row, :r_x_km_meas, :r_y_km_meas, :r_z_km_meas))
        push!(v_meas, vector3_from_row(row, :v_x_km_s_meas, :v_y_km_s_meas, :v_z_km_s_meas))

        push!(r_true, vector3_from_row(row, :r_x_km_true, :r_y_km_true, :r_z_km_true))
        push!(v_true, vector3_from_row(row, :v_x_km_s_true, :v_y_km_s_true, :v_z_km_s_true))
    end

    measured_track = StateTrack(t, r_meas, v_meas)
    truth_track = StateTrack(t, r_true, v_true)

    return measured_track, truth_track
end

"""
    parse_los_file(path, target_name, vmag_limit) -> Dict{Symbol,LosTrack}

Lee `los_measurements.csv` de un observador y se queda con las medidas del RSO
`target_name` con `vmag ≤ vmag_limit`, ordenadas por tiempo y con
la dirección medida normalizada.

# Devuelve
- `Dict(:<target_name> => LosTrack)`, o un `Dict` vacío (con aviso) si no queda ninguna medida.

# Excepciones
- `ErrorException`: si el archivo no existe o le faltan columnas.
"""
function parse_los_file(path::AbstractString, target_name::AbstractString, vmag_limit::Real)
    df = read_semicolon_csv(path)
    require_columns(df, [:t_s, :target_name, :los_eci_x_meas, :los_eci_y_meas, :los_eci_z_meas, :vmag], path)

    # Medidas del RSO pedido con brillo suficiente
    target_name = strip(target_name)
    df = df[String.(df.target_name) .== target_name, :]
    df.vmag = parse_float_value.(df.vmag)
    df = df[isfinite.(df.vmag) .& (df.vmag .<= vmag_limit), :]
    if nrow(df) == 0
        println("No LOS measurements found for RSO '$target_name' with vmag <= $vmag_limit in $path. " *
                "This observer will be skipped.")
        return Dict{Symbol,LosTrack}()
    end

    sort!(df, :t_s)
    t = Float64[parse_float_value(value) for value in df.t_s]
    rho = SVector{3,Float64}[normalize_los(vector3_from_row(row, :los_eci_x_meas, :los_eci_y_meas, :los_eci_z_meas)) for row in eachrow(df)]
    return Dict(Symbol(target_name) => LosTrack(t, rho, Float64.(df.vmag)))
end

"""
    parse_target_truth_file(path, target_name) -> Dict{Symbol,StateTrack}

Lee de `target_states.csv` los estados verdaderos del RSO `target_name`, ordenados por
tiempo, para validar el filtro.

# Devuelve
- `Dict(:<target_name> => StateTrack)`, o un `Dict` vacío (con aviso) si el archivo no existe.

# Excepciones
- `ErrorException`: si le faltan columnas o no tiene filas de ese RSO.
"""
function parse_target_truth_file(path::AbstractString, target_name::AbstractString)
    if !isfile(path)
        @warn "RSO truth file not found. Validation truth will be empty." path
        return Dict{Symbol,StateTrack}()
    end

    df = read_semicolon_csv(path)

    required_cols = [
        :t_s, :target_name,
        :r_x_km, :r_y_km, :r_z_km,
        :v_x_km_s, :v_y_km_s, :v_z_km_s
    ]

    require_columns(df, required_cols, path)

    target_name = strip(target_name)

    mask = String.(df.target_name) .== target_name
    df = df[mask, :]

    if nrow(df) == 0
        error("No truth states found for RSO '$target_name' in $path")
    end

    sort!(df, :t_s)

    t = Float64[]
    r = SVector{3,Float64}[]
    v = SVector{3,Float64}[]

    for row in eachrow(df)
        push!(t, parse_float_value(row[:t_s]))
        push!(r, vector3_from_row(row, :r_x_km, :r_y_km, :r_z_km))
        push!(v, vector3_from_row(row, :v_x_km_s, :v_y_km_s, :v_z_km_s))
    end

    return Dict(Symbol(target_name) => StateTrack(t, r, v))
end

"""
    find_observer_dirs(results_dir, observer_names) -> Vector{String}

Carpetas de los observadores pedidos (`?observer_results_dir` en SIRIUS).

# Excepciones
- `ErrorException`: si falta la carpeta de alguno.
"""
function find_observer_dirs(results_dir::AbstractString, observer_names)
    observer_dirs = String[]

    for observer_name in observer_names
        observer_dir = observer_results_dir(results_dir, strip(observer_name))

        isdir(observer_dir) || error("Observer folder not found: $observer_dir")

        push!(observer_dirs, observer_dir)
    end

    return observer_dirs
end

"""
    build_measurement_time_index(los_tracks) -> Dict{Float64,Vector{LosDatum}}

Agrupa por instante las medidas LOS de todos los observadores, porque el filtro
actualiza una vez por instante con todas las medidas de ese instante. Dentro de cada
instante van en orden alfabético de observador.
"""
function build_measurement_time_index(los_tracks::Dict{Tuple{Symbol,Symbol},LosTrack})
    by_time = Dict{Float64,Vector{LosDatum}}()

    # Se ordena porque el orden del Dict depende del nombre del RSO, y sumar las cámaras en
    # otro orden cambia los redondeos: 0.1 + 0.2 + 0.3 ≠ 0.3 + 0.2 + 0.1
    for ((observer_name, target_name), track) in sort!(collect(los_tracks); by = first)
        for k in eachindex(track.t)
            datum = LosDatum(
                track.t[k],
                observer_name,
                target_name,
                track.rho[k],
                track.vmag[k]
            )

            push!(get!(by_time, track.t[k], LosDatum[]), datum)
        end
    end

    return by_time
end

"""
    load_kalman_inputs(cfg, input_dir) -> (KalmanInputs, ValidationData)

Lee de la carpeta de resultados `input_dir` todo lo que necesita el filtro para
el RSO `cfg.target` y los observadores `cfg.observers`.

Por qué existe: separa lo que conoce el filtro (estados medidos y LOS) de la
verdad, que solo se carga con `cfg.load_truth` y sirve para validar.

# Argumentos
- `cfg`: configuración del filtro; usa `observers`, `load_truth`, `target` y `vmag_limit`.
- `input_dir::AbstractString`: carpeta de resultados de SIRIUS (`output/<spec>/`).

# Devuelve
- `(KalmanInputs, ValidationData)`; objetivos y observadores se llaman como en el JSON (`:cam1`).

# Excepciones
- Las de `find_observer_dirs` y de los lectores de cada CSV.
"""
function load_kalman_inputs(cfg, input_dir::AbstractString)

    observer_tracks = Dict{Symbol,StateTrack}()
    observer_truth = Dict{Symbol,StateTrack}()
    los_tracks = Dict{Tuple{Symbol,Symbol},LosTrack}()

    observer_dirs = find_observer_dirs(input_dir, cfg.observers)

    for observer_dir in observer_dirs
        observer_name = Symbol(basename(observer_dir))

        state_path = joinpath(observer_dir, OBSERVER_STATES_FILE)
        los_path = joinpath(observer_dir, LOS_MEASUREMENTS_FILE)

        measured_state, truth_state = parse_observer_state_file(state_path)
        observer_tracks[observer_name] = measured_state

        if cfg.load_truth
            observer_truth[observer_name] = truth_state
        end

        target_los_tracks = parse_los_file(los_path, cfg.target, cfg.vmag_limit)

        for (target_name, track) in target_los_tracks
            los_tracks[(observer_name, target_name)] = track
        end
    end

    measurements_by_time = build_measurement_time_index(los_tracks)

    target_truth = cfg.load_truth ? parse_target_truth_file(joinpath(input_dir, TARGET_STATES_FILE), cfg.target) :
                             Dict{Symbol,StateTrack}()

    inputs = KalmanInputs(
        observer_tracks,
        los_tracks,
        measurements_by_time
    )

    truth = ValidationData(
        observer_truth,
        target_truth
    )

    return inputs, truth
end

"""
    observer_time_index(inputs, observer_name, t) -> Int

Posición del instante `t` (s) en la malla de tiempos del observador `observer_name`.

# Excepciones
- `ErrorException`: si `t` no está exactamente en la malla.
"""
function observer_time_index(inputs::KalmanInputs, observer_name::Symbol, t::Float64)
    idx = findfirst(ti -> ti == t, inputs.observer_tracks[observer_name].t)
    idx === nothing && error("Epoch $t not found for observer $observer_name.")
    return idx
end

"""
    get_observer_position_at_time(inputs, observer_name, t) -> SVector{3,Float64}

Posición medida (km, ECI) del observador `observer_name` en el instante `t` (s), que
debe estar exactamente en su malla de tiempos (`?observer_time_index`).
"""
function get_observer_position_at_time(inputs::KalmanInputs, observer_name::Symbol, t::Float64)
    return inputs.observer_tracks[observer_name].r[observer_time_index(inputs, observer_name, t)]
end

"""
    print_inputs_summary(inputs, truth) -> nothing

Imprime cuántos estados y medidas LOS se han leído de cada observador, el
intervalo de tiempo y cuántas trayectorias verdaderas hay.
"""
function print_inputs_summary(inputs::KalmanInputs, truth::ValidationData)
    println("\n================ KALMAN INPUT SUMMARY ================")

    println("\nObserver measured tracks:")
    for (observer_name, track) in sort(collect(inputs.observer_tracks); by=x -> string(x[1]))
        @printf("  %-12s  epochs = %d  t = [%.3f, %.3f] s\n",
                string(observer_name), length(track.t), first(track.t), last(track.t))
    end

    println("\nLOS measurement tracks:")
    for ((observer_name, target_name), track) in sort(collect(inputs.los_tracks); by=x -> string(x[1]))
        @printf("  %-12s -> %-12s  measurements = %d  t = [%.3f, %.3f] s\n",
                string(observer_name), string(target_name), length(track.t), first(track.t), last(track.t))
    end

    println("\nMeasurement epochs:")
    epochs = sort(collect(keys(inputs.measurements_by_time)))
    @printf("  total epochs with LOS = %d\n", length(epochs))
    if !isempty(epochs)
        @printf("  first epoch = %.3f s, last epoch = %.3f s\n", first(epochs), last(epochs))
    end

    println("\nTruth data loaded only for validation:")
    @printf("  observer truth tracks = %d\n", length(truth.observer_truth))
    @printf("  RSO truth tracks      = %d\n", length(truth.target_truth))

    println("======================================================\n")
end

end # module Inputs
