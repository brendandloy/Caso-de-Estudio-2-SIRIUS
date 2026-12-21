# =============================================================================
# MonteCarloStats.jl
#
# Tablas del Monte Carlo del filtro: una fila de mc_summary.csv por ejecución y
# caso de observadores (leída del summary.csv del filtro) y las estadísticas por
# número de observadores de mc_statistics.csv. Trasladado de scripts/MonteCarlo.jl
# de SIRIUS sin cambiar las columnas ni las fórmulas.
#
# Funciones:
#   empty_summary_dataframe : tabla vacía con las columnas de mc_summary.csv
#   append_summary_row!     : añade la fila de un caso
#   finite_values, safe_mean, safe_std, convergence_rate : estadísticos que ignoran missing y NaN
#   build_mc_statistics     : estadísticas por número de observadores
#
# Unidades: m, m/s, s; porcentajes en %.
# Dependencias: CSV, DataFrames, Statistics.
# =============================================================================

module MonteCarloStats

export empty_summary_dataframe, append_summary_row!, finite_values, safe_mean, safe_std
export convergence_rate, build_mc_statistics

using CSV
using DataFrames
using Statistics

"""
    empty_summary_dataframe() -> DataFrame

Tabla vacía de `mc_summary.csv`: identificación del caso (ejecución, semilla,
etiqueta y observadores), estado del simulador y del filtro, y convergencia, RMS
y DOP de posición (m) y velocidad (m/s) leídos del `summary.csv` del filtro.
"""
function empty_summary_dataframe()
    return DataFrame(
        run = Int[],
        seed = Int[],
        case_tag = String[],
        n_observers = Int[],
        observers = String[],
        sim_status = String[],
        ukf_status = String[],
        position_converged = Union{Missing,Bool}[],
        position_convergence_time_s = Union{Missing,Float64}[],
        position_post_mean_m = Union{Missing,Float64}[],
        position_post_std_m = Union{Missing,Float64}[],
        position_post_rms_m = Union{Missing,Float64}[],
        velocity_converged = Union{Missing,Bool}[],
        velocity_convergence_time_s = Union{Missing,Float64}[],
        velocity_post_mean_m_s = Union{Missing,Float64}[],
        velocity_post_std_m_s = Union{Missing,Float64}[],
        velocity_post_rms_m_s = Union{Missing,Float64}[],
        mean_dop_km = Union{Missing,Float64}[]
    )
end

# Fila de summary.csv con metric == name (nothing si no está)
find_metric_row(df::DataFrame, name::AbstractString) = findfirst(==(name), String.(df.metric))

# Valor de una celda, o missing si no hay fila o columna
function get_value(df::DataFrame, row_idx, column::Symbol)
    row_idx === nothing && return missing
    column ∈ propertynames(df) || return missing
    return df[row_idx, column]
end

"""
    append_summary_row!(summary_df; run_id, seed, case_tag, observers, sim_status, ukf_status, summary_csv) -> nothing

Añade a `summary_df` la fila de un caso. Si el filtro terminó (`ukf_status ==
"ok"`) y existe `summary_csv`, copia de él la convergencia y las estadísticas de
posición y velocidad; si no, quedan `missing`.
"""
function append_summary_row!(summary_df::DataFrame; run_id::Int, seed::Int, case_tag::String,
                             observers::Vector{String}, sim_status::String, ukf_status::String,
                             summary_csv::AbstractString)
    position_idx = nothing
    velocity_idx = nothing
    conv_df = DataFrame()

    if ukf_status == "ok" && isfile(summary_csv)
        conv_df = CSV.read(summary_csv, DataFrame; delim=';')
        if :metric ∈ propertynames(conv_df)
            position_idx = find_metric_row(conv_df, "position")
            velocity_idx = find_metric_row(conv_df, "velocity")
        end
    end

    push!(summary_df, (
        run = run_id,
        seed = seed,
        case_tag = case_tag,
        n_observers = length(observers),
        observers = join(observers, ","),
        sim_status = sim_status,
        ukf_status = ukf_status,
        position_converged = get_value(conv_df, position_idx, :converged_within_5_min),
        position_convergence_time_s = get_value(conv_df, position_idx, :convergence_time_s),
        position_post_mean_m = get_value(conv_df, position_idx, :post_convergence_mean),
        position_post_std_m = get_value(conv_df, position_idx, :post_convergence_std),
        position_post_rms_m = get_value(conv_df, position_idx, :post_convergence_rms),
        velocity_converged = get_value(conv_df, velocity_idx, :converged_within_5_min),
        velocity_convergence_time_s = get_value(conv_df, velocity_idx, :convergence_time_s),
        velocity_post_mean_m_s = get_value(conv_df, velocity_idx, :post_convergence_mean),
        velocity_post_std_m_s = get_value(conv_df, velocity_idx, :post_convergence_std),
        velocity_post_rms_m_s = get_value(conv_df, velocity_idx, :post_convergence_rms),
        mean_dop_km = get_value(conv_df, position_idx, :mean_dop_km)
    ))

    return nothing
end

"""
    finite_values(column) -> Vector{Float64}

Valores de `column` que no son `missing` ni `NaN`/`Inf`.
"""
finite_values(column) = Float64[x for x in (Float64(v) for v in column if !ismissing(v)) if isfinite(x)]

"""
    safe_mean(values), safe_std(values)

Media y desviación típica muestral, `missing` sin valores; con un solo valor la
desviación típica es 0.
"""
safe_mean(values::Vector{Float64}) = isempty(values) ? missing : mean(values)
safe_std(values::Vector{Float64}) = isempty(values) ? missing : length(values) == 1 ? 0.0 : std(values)

"""
    convergence_rate(column) -> Union{Missing,Float64}

Porcentaje de `true` entre los valores no `missing` de `column` (`missing` si no hay ninguno).
"""
function convergence_rate(column)
    values = Bool[v for v in column if !ismissing(v)]
    return isempty(values) ? missing : 100.0 * count(identity, values) / length(values)
end

"""
    build_mc_statistics(summary_df) -> DataFrame

Estadísticas por número de observadores (filas ordenadas): casos y filtros
terminados, media y desviación típica del RMS tras la convergencia (m, m/s) y del
tiempo de convergencia (s), y porcentaje de casos que convergen.
"""
function build_mc_statistics(summary_df::DataFrame)
    stats_df = DataFrame(
        n_observers = Int[],
        n_cases = Int[],
        n_ukf_ok = Int[],
        position_rms_mean_m = Union{Missing,Float64}[],
        position_rms_std_m = Union{Missing,Float64}[],
        velocity_rms_mean_m_s = Union{Missing,Float64}[],
        velocity_rms_std_m_s = Union{Missing,Float64}[],
        position_tconv_mean_s = Union{Missing,Float64}[],
        position_tconv_std_s = Union{Missing,Float64}[],
        velocity_tconv_mean_s = Union{Missing,Float64}[],
        velocity_tconv_std_s = Union{Missing,Float64}[],
        position_convergence_rate_pct = Union{Missing,Float64}[],
        velocity_convergence_rate_pct = Union{Missing,Float64}[]
    )

    for group in groupby(summary_df, :n_observers)
        position_rms = finite_values(group.position_post_rms_m)
        velocity_rms = finite_values(group.velocity_post_rms_m_s)
        position_tconv = finite_values(group.position_convergence_time_s)
        velocity_tconv = finite_values(group.velocity_convergence_time_s)

        push!(stats_df, (
            n_observers = Int(first(group.n_observers)),
            n_cases = nrow(group),
            n_ukf_ok = count(==("ok"), group.ukf_status),
            position_rms_mean_m = safe_mean(position_rms),
            position_rms_std_m = safe_std(position_rms),
            velocity_rms_mean_m_s = safe_mean(velocity_rms),
            velocity_rms_std_m_s = safe_std(velocity_rms),
            position_tconv_mean_s = safe_mean(position_tconv),
            position_tconv_std_s = safe_std(position_tconv),
            velocity_tconv_mean_s = safe_mean(velocity_tconv),
            velocity_tconv_std_s = safe_std(velocity_tconv),
            position_convergence_rate_pct = convergence_rate(group.position_converged),
            velocity_convergence_rate_pct = convergence_rate(group.velocity_converged)
        ))
    end

    return sort!(stats_df, :n_observers)
end

end # module MonteCarloStats
