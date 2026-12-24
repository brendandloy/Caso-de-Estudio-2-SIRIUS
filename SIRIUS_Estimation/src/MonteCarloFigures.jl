# =============================================================================
# MonteCarloFigures.jl
#
# Gráficas del Monte Carlo (PNG y PDF, con CairoMakie) en función del número de
# observadores: media y dispersión del RMS tras la convergencia y del tiempo de
# convergencia, y porcentaje de casos que convergen. Trasladado de
# scripts/MonteCarlo.jl de SIRIUS (antes con GLMakie), con los mismos títulos.
#
# Funciones:
#   save_metric_grid            : figura 2x2 de cuatro columnas de mc_statistics.csv
#   save_convergence_rate_plot  : mc_convergence_rate
#   save_mc_figures             : las tres figuras
#
# Dependencias: Figures (format_decimal_2, save_figure), CairoMakie, DataFrames.
# =============================================================================

module MonteCarloFigures

export save_metric_grid, save_convergence_rate_plot, save_mc_figures

using CairoMakie
using DataFrames
using ..Figures: format_decimal_2, save_figure

# Paneles de las dos figuras 2x2: (columna, título, etiqueta del eje y)
const EFFECTIVENESS_PANELS = [
    (:position_rms_mean_m, "RMS medio de posición tras la convergencia", "RMS medio [m]"),
    (:velocity_rms_mean_m_s, "RMS medio de velocidad tras la convergencia", "RMS medio [m/s]"),
    (:position_tconv_mean_s, "Tiempo medio de convergencia en posición", "Tiempo medio [s]"),
    (:velocity_tconv_mean_s, "Tiempo medio de convergencia en velocidad", "Tiempo medio [s]"),
]
const DISPERSION_PANELS = [
    (:position_rms_std_m, "Dispersión del RMS del error de posición", "Desviación estándar [m]"),
    (:velocity_rms_std_m_s, "Dispersión del RMS del error de velocidad", "Desviación estándar [m/s]"),
    (:position_tconv_std_s, "Dispersión del tiempo de convergencia de posición", "Desviación estándar [s]"),
    (:velocity_tconv_std_s, "Dispersión del tiempo de convergencia de velocidad", "Desviación estándar [s]"),
]

# Puntos (número de observadores, valor) de una columna, sin missing ni NaN
function metric_points(stats_df::DataFrame, column::Symbol)
    rows = [row for row in eachrow(stats_df) if !ismissing(row[column]) && isfinite(Float64(row[column]))]
    return Int[row.n_observers for row in rows], Float64[row[column] for row in rows]
end

"""
    save_metric_grid(path, stats_df, panels) -> nothing

Guarda en `path` una figura 2×2 con una línea por panel de `panels`
(`(columna, título, etiqueta y)`), frente al número de observadores.
"""
function save_metric_grid(path, stats_df::DataFrame, panels)
    fig = Figure(size = (1200, 900))

    for (k, (column, title, ylabel)) in enumerate(panels)
        ax = Axis(fig[cld(k, 2), mod1(k, 2)]; title = title, xlabel = "Número de observadores", ylabel = ylabel,
                  xticks = Int.(stats_df.n_observers), ytickformat = v -> format_decimal_2.(v))
        x, y = metric_points(stats_df, column)
        if !isempty(x)
            lines!(ax, x, y)
            scatter!(ax, x, y)
        end
    end

    save_figure(path, fig)
    return nothing
end

"""
    save_convergence_rate_plot(path, stats_df) -> nothing

Guarda en `path` el porcentaje de casos que convergen en posición y en velocidad
frente al número de observadores.
"""
function save_convergence_rate_plot(path, stats_df::DataFrame)
    fig = Figure(size = (800, 500))
    ax = Axis(fig[1, 1]; title = "Tasa de convergencia del UKF", xlabel = "Número de observadores",
              ylabel = "Ejecuciones convergidas [%]", limits = (nothing, (0.0, 100.0)),
              xticks = Int.(stats_df.n_observers))

    for (column, label) in ((:position_convergence_rate_pct, "Posición"), (:velocity_convergence_rate_pct, "Velocidad"))
        x, y = metric_points(stats_df, column)
        if !isempty(x)
            lines!(ax, x, y; label = label)
            scatter!(ax, x, y)
        end
    end
    axislegend(ax)

    save_figure(path, fig)
    return nothing
end

"""
    save_mc_figures(output_dir, stats_df) -> nothing

Guarda en `output_dir` `mc_observer_effectiveness` (medias), `mc_observer_dispersion`
(desviaciones típicas) y `mc_convergence_rate`, en PNG y PDF, con el tema claro de Makie.
"""
function save_mc_figures(output_dir, stats_df::DataFrame)
    with_theme(theme_light()) do
        save_metric_grid(joinpath(output_dir, "mc_observer_effectiveness"), stats_df, EFFECTIVENESS_PANELS)
        save_metric_grid(joinpath(output_dir, "mc_observer_dispersion"), stats_df, DISPERSION_PANELS)
        save_convergence_rate_plot(joinpath(output_dir, "mc_convergence_rate"), stats_df)
    end
    return nothing
end

end # module MonteCarloFigures
