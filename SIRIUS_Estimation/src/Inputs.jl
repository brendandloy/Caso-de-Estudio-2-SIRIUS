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
#   parse_rso_truth_file                       : lectores de cada CSV
#   find_observer_dirs,
#   build_measurement_time_index               : carpetas de observadores e índice por instante
#   load_kalman_inputs                         : todo lo anterior a partir de la configuración
#   observer_time_index                        : posición de un instante en la malla de un observador
#   get_observer_position_at_time              : posición medida de un observador en un instante
#   print_inputs_summary                       : resumen en la terminal
#
# Entrada: la carpeta de resultados de una simulación (output/<spec>/), con
# obs_<cámara>/state_measurements.csv, obs_<cámara>/los_measurements.csv y
# rso_states.csv, separados por ';' (ver ?export_data_csvs! en SIRIUS).
# Unidades: km, km/s, s; direcciones LOS unitarias en ECI.
# Dependencias: CSV, DataFrames, StaticArrays, LinearAlgebra, Printf.
# =============================================================================

module Inputs

export StateTrack, LosTrack, LosDatum, KalmanInputs, ValidationData
export parse_float_value, read_semicolon_csv, require_columns, vector3_from_row, normalize_los
export push_state!, parse_observer_state_file, parse_los_file, parse_rso_truth_file
export find_observer_dirs, build_measurement_time_index, load_kalman_inputs
export observer_time_index, get_observer_position_at_time, print_inputs_summary

using CSV
using DataFrames
using LinearAlgebra
using Printf
using StaticArrays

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
    LosTrack(t, rho, Vmag)

Medidas LOS de un observador a un RSO: instantes `t` (s), direcciones unitarias
medidas `rho` (ECI) y magnitud `Vmag`.
"""
struct LosTrack
    t::Vector{Float64}
    rho::Vector{SVector{3,Float64}}
    Vmag::Vector{Float64}
end

"""
    LosDatum(t, obs_name, obj_name, rho, Vmag)

Una medida LOS suelta (instante, observador, objetivo, dirección unitaria en ECI y
magnitud), la unidad del índice por instante `KalmanInputs.measurements_by_time`.
"""
struct LosDatum
    t::Float64
    obs_name::Symbol
    obj_name::Symbol
    rho::SVector{3,Float64}
    Vmag::Float64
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
    ValidationData(observer_truth, rso_truth)

Estados verdaderos de los observadores y del RSO; solo sirven para validar el
filtro, que no los usa.
"""
struct ValidationData
    observer_truth::Dict{Symbol,StateTrack}
    rso_truth::Dict{Symbol,StateTrack}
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

Lee `state_measurements.csv` de un observador y devuelve dos `StateTrack` ordenados
por tiempo: el estado medido (columnas `*_meas`, con error de navegación), que es lo
que conoce el filtro, y el verdadero (`*_true`), para validar.

# Excepciones
- `ErrorException`: si el archivo no existe o le faltan columnas.
"""
function parse_observer_state_file(path::AbstractString)
    df = read_semicolon_csv(path)

    meas_cols = [
        :t,
        :r_x_meas, :r_y_meas, :r_z_meas,
        :v_x_meas, :v_y_meas, :v_z_meas
    ]

    true_cols = [
        :t,
        :r_x_true, :r_y_true, :r_z_true,
        :v_x_true, :v_y_true, :v_z_true
    ]

    require_columns(df, meas_cols, path)
    require_columns(df, true_cols, path)

    sort!(df, :t)

    t = parse_float_value.(df.t)

    r_meas = SVector{3,Float64}[]
    v_meas = SVector{3,Float64}[]

    r_true = SVector{3,Float64}[]
    v_true = SVector{3,Float64}[]

    for row in eachrow(df)
        push!(r_meas, vector3_from_row(row, :r_x_meas, :r_y_meas, :r_z_meas))
        push!(v_meas, vector3_from_row(row, :v_x_meas, :v_y_meas, :v_z_meas))

        push!(r_true, vector3_from_row(row, :r_x_true, :r_y_true, :r_z_true))
        push!(v_true, vector3_from_row(row, :v_x_true, :v_y_true, :v_z_true))
    end

    measured_track = StateTrack(t, r_meas, v_meas)
    truth_track = StateTrack(t, r_true, v_true)

    return measured_track, truth_track
end

"""
    parse_los_file(path, rso_name, max_vmag) -> Dict{Symbol,LosTrack}

Lee `los_measurements.csv` de un observador y se queda con las medidas del RSO
`rso_name` (fila `obj_<rso_name>`) con `Vmag ≤ max_vmag`, ordenadas por tiempo y con
la dirección medida normalizada.

# Devuelve
- `Dict(:obj_<rso_name> => LosTrack)`, o un `Dict` vacío (con aviso) si no queda ninguna medida.

# Excepciones
- `ErrorException`: si el archivo no existe o le faltan columnas.
"""
function parse_los_file(
    path::AbstractString,
    rso_name::AbstractString,
    max_vmag::Real
)
    df = read_semicolon_csv(path)

    required_cols = [
        :t, :obj_name,
        :dir_x_meas, :dir_y_meas, :dir_z_meas,
        :Vmag
    ]

    require_columns(df, required_cols, path)

    target_obj_name = "obj_" * strip(rso_name)

    df = df[String.(df.obj_name) .== target_obj_name, :]

    df.Vmag = parse_float_value.(df.Vmag)

    mask_vmag = isfinite.(df.Vmag) .& (df.Vmag .<= max_vmag)
    df = df[mask_vmag, :]

    if nrow(df) == 0
        println(
            "No LOS measurements found for RSO '$target_obj_name' " *
            "with Vmag <= $max_vmag in $path. This observer will be skipped."
        )

        return Dict{Symbol,LosTrack}()
    end

    sort!(df, :t)

    obj_key = Symbol(target_obj_name)

    t = Float64[]
    rho = SVector{3,Float64}[]
    Vmag = Float64[]

    for row in eachrow(df)
        rho_raw = vector3_from_row(
            row,
            :dir_x_meas,
            :dir_y_meas,
            :dir_z_meas
        )

        push!(t, parse_float_value(row[:t]))
        push!(rho, normalize_los(rho_raw))
        push!(Vmag, row[:Vmag])
    end

    return Dict(obj_key => LosTrack(t, rho, Vmag))
end

"""
    parse_rso_truth_file(path, rso_name) -> Dict{Symbol,StateTrack}

Lee de `rso_states.csv` los estados verdaderos del RSO `rso_name`, ordenados por
tiempo, para validar el filtro.

# Devuelve
- `Dict(:obj_<rso_name> => StateTrack)`, o un `Dict` vacío (con aviso) si el archivo no existe.

# Excepciones
- `ErrorException`: si le faltan columnas o no tiene filas de ese RSO.
"""
function parse_rso_truth_file(path::AbstractString, rso_name::AbstractString)
    if !isfile(path)
        @warn "RSO truth file not found. Validation truth will be empty." path
        return Dict{Symbol,StateTrack}()
    end

    df = read_semicolon_csv(path)

    required_cols = [
        :t, :obj_name,
        :r_x, :r_y, :r_z,
        :v_x, :v_y, :v_z
    ]

    require_columns(df, required_cols, path)

    target_obj_name = "obj_" * strip(rso_name)

    mask = String.(df.obj_name) .== target_obj_name
    df = df[mask, :]

    if nrow(df) == 0
        error("No truth states found for RSO '$target_obj_name' in $path")
    end

    sort!(df, :t)

    obj_key = Symbol(target_obj_name)

    t = Float64[]
    r = SVector{3,Float64}[]
    v = SVector{3,Float64}[]

    for row in eachrow(df)
        push!(t, parse_float_value(row[:t]))
        push!(r, vector3_from_row(row, :r_x, :r_y, :r_z))
        push!(v, vector3_from_row(row, :v_x, :v_y, :v_z))
    end

    return Dict(obj_key => StateTrack(t, r, v))
end

"""
    find_observer_dirs(output_dir, obs_prefix, observer_names) -> Vector{String}

Carpetas `<output_dir>/<obs_prefix><nombre>` de los observadores pedidos.

# Excepciones
- `ErrorException`: si falta la carpeta de alguno.
"""
function find_observer_dirs(output_dir::AbstractString, obs_prefix::AbstractString, observer_names)
    obs_dirs = String[]

    for observer_name in observer_names
        obs_dir = joinpath(output_dir, obs_prefix * strip(observer_name))

        isdir(obs_dir) || error("Observer folder not found: $obs_dir")

        push!(obs_dirs, obs_dir)
    end

    return obs_dirs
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
    for ((obs_name, obj_name), track) in sort!(collect(los_tracks); by = first)
        for k in eachindex(track.t)
            datum = LosDatum(
                track.t[k],
                obs_name,
                obj_name,
                track.rho[k],
                track.Vmag[k]
            )

            push!(get!(by_time, track.t[k], LosDatum[]), datum)
        end
    end

    return by_time
end

"""
    load_kalman_inputs(cfg, input_dir) -> (KalmanInputs, ValidationData)

Lee de la carpeta de resultados `input_dir` todo lo que necesita el filtro para
el RSO `cfg.target_rso` y los observadores `cfg.filter_observers`.

Por qué existe: separa lo que conoce el filtro (estados medidos y LOS) de la
verdad, que solo se carga con `cfg.load_truth` y sirve para validar.

# Argumentos
- `cfg`: configuración del filtro; usa `obs_dir_prefix`, `filter_observers`,
  `state_file`, `los_file`, `rso_truth_file`, `load_truth`, `target_rso` y `max_vmag`.
- `input_dir::AbstractString`: carpeta de resultados de SIRIUS (`output/<spec>/`).

# Devuelve
- `(KalmanInputs, ValidationData)`; los observadores se llaman como su carpeta (`:obs_cam1`).

# Excepciones
- Las de `find_observer_dirs` y de los lectores de cada CSV.
"""
function load_kalman_inputs(cfg, input_dir::AbstractString)

    observer_tracks = Dict{Symbol,StateTrack}()
    observer_truth = Dict{Symbol,StateTrack}()
    los_tracks = Dict{Tuple{Symbol,Symbol},LosTrack}()

    obs_dirs = find_observer_dirs(input_dir, cfg.obs_dir_prefix, cfg.filter_observers)

    for obs_dir in obs_dirs
        obs_name = Symbol(basename(obs_dir))

        state_path = joinpath(obs_dir, cfg.state_file)
        los_path = joinpath(obs_dir, cfg.los_file)

        measured_state, truth_state = parse_observer_state_file(state_path)
        observer_tracks[obs_name] = measured_state

        if cfg.load_truth
            observer_truth[obs_name] = truth_state
        end

        obj_los_tracks = parse_los_file(los_path, cfg.target_rso, cfg.max_vmag)

        for (obj_name, track) in obj_los_tracks
            los_tracks[(obs_name, obj_name)] = track
        end
    end

    measurements_by_time = build_measurement_time_index(los_tracks)

    rso_truth = cfg.load_truth ? parse_rso_truth_file(joinpath(input_dir, cfg.rso_truth_file), cfg.target_rso) :
                             Dict{Symbol,StateTrack}()

    inputs = KalmanInputs(
        observer_tracks,
        los_tracks,
        measurements_by_time
    )

    truth = ValidationData(
        observer_truth,
        rso_truth
    )

    return inputs, truth
end

"""
    observer_time_index(inputs, obs_name, t) -> Int

Posición del instante `t` (s) en la malla de tiempos del observador `obs_name`.

# Excepciones
- `ErrorException`: si `t` no está exactamente en la malla.
"""
function observer_time_index(inputs::KalmanInputs, obs_name::Symbol, t::Float64)
    idx = findfirst(ti -> ti == t, inputs.observer_tracks[obs_name].t)
    idx === nothing && error("Epoch $t not found for observer $obs_name.")
    return idx
end

"""
    get_observer_position_at_time(inputs, obs_name, t) -> SVector{3,Float64}

Posición medida (km, ECI) del observador `obs_name` en el instante `t` (s), que
debe estar exactamente en su malla de tiempos (`?observer_time_index`).
"""
function get_observer_position_at_time(inputs::KalmanInputs, obs_name::Symbol, t::Float64)
    return inputs.observer_tracks[obs_name].r[observer_time_index(inputs, obs_name, t)]
end

"""
    print_inputs_summary(inputs, truth) -> nothing

Imprime cuántos estados y medidas LOS se han leído de cada observador, el
intervalo de tiempo y cuántas trayectorias verdaderas hay.
"""
function print_inputs_summary(inputs::KalmanInputs, truth::ValidationData)
    println("\n================ KALMAN INPUT SUMMARY ================")

    println("\nObserver measured tracks:")
    for (obs_name, track) in sort(collect(inputs.observer_tracks); by=x -> string(x[1]))
        @printf("  %-12s  epochs = %d  t = [%.3f, %.3f] s\n",
                string(obs_name), length(track.t), first(track.t), last(track.t))
    end

    println("\nLOS measurement tracks:")
    for ((obs_name, obj_name), track) in sort(collect(inputs.los_tracks); by=x -> string(x[1]))
        @printf("  %-12s -> %-12s  measurements = %d  t = [%.3f, %.3f] s\n",
                string(obs_name), string(obj_name), length(track.t), first(track.t), last(track.t))
    end

    println("\nMeasurement epochs:")
    epochs = sort(collect(keys(inputs.measurements_by_time)))
    @printf("  total epochs with LOS = %d\n", length(epochs))
    if !isempty(epochs)
        @printf("  first epoch = %.3f s, last epoch = %.3f s\n", first(epochs), last(epochs))
    end

    println("\nTruth data loaded only for validation:")
    @printf("  observer truth tracks = %d\n", length(truth.observer_truth))
    @printf("  RSO truth tracks      = %d\n", length(truth.rso_truth))

    println("======================================================\n")
end

end # module Inputs
