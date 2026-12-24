# =============================================================================
# Figures.jl
#
# Gráficas del filtro de Kalman (PNG y PDF, con CairoMakie): error por componente con
# su banda de ±3σ, módulo del error con el umbral de convergencia, DOP y número
# de observadores con medida. Las de error y módulo se guardan en tres ventanas:
# mientras hay medidas, desde la convergencia hasta la última medida (zoom) y
# desde la convergencia hasta el final (propagación sin medidas).
#
# Funciones:
#   save_figure                   : guarda una figura en PNG y en PDF
#   format_decimal_2              : número con dos decimales y coma
#   zoom_start_index              : inicio de las ventanas de zoom y propagación
#   save_component_plot           : figura de error por componente (x, y, z) con ±3σ
#   save_error_magnitude_plot     : figura de módulo del error con umbral
#   plot_component_errors         : las seis figuras de error por componente
#   plot_error_magnitudes         : las seis figuras de módulo
#   plot_dop, plot_observer_count : DOP y observadores por instante
#   plot_filter_results           : todas las anteriores (la llama run_kalman)
#
# Tiempos en minutos desde el primer instante evaluado; posiciones en km o m y
# velocidades en km/s o m/s, según la figura (indicado en el eje).
# Dependencias: Inputs, Filter (FilterHistory), Diagnostics, CairoMakie, Printf, Statistics.
# =============================================================================

module Figures

export save_figure, format_decimal_2, zoom_start_index, save_component_plot, save_error_magnitude_plot
export plot_component_errors, plot_error_magnitudes, plot_dop, plot_observer_count, plot_filter_results

using CairoMakie
using Printf
using Statistics
using ..Inputs
using ..Filter
using ..Diagnostics

# Número con dos decimales y coma decimal, para ejes y leyendas
format_decimal_2(value::Real) = replace(@sprintf("%.2f", Float64(value)), "." => ",")

# Formato común de los ejes de tiempo
axis_style() = (xtickformat = v -> format_decimal_2.(v), ytickformat = v -> format_decimal_2.(v),
                xautolimitmargin = (0.0, 0.0), yautolimitmargin = (0.0, 0.0))

"""
    zoom_start_index(t, convergence) -> Int

Primer índice de las ventanas de zoom y propagación: el de convergencia o, si no
hay, el del primer instante tras el 10 % inicial de `t`.
"""
function zoom_start_index(t::AbstractVector, convergence)
    isempty(t) && error("Time vector cannot be empty.")
    convergence.index !== nothing && return convergence.index

    t_zoom = first(t) + 0.10 * (last(t) - first(t))
    idx = findfirst(ti -> ti >= t_zoom, t)
    return idx === nothing ? 1 : idx
end

# Líneas verticales de convergencia y de última medida, si las hay
function add_time_markers!(ax, convergence, last_measurement_min)
    if convergence.index !== nothing
        vlines!(ax, [convergence.time_min]; color = :red, linewidth = 1.0, linestyle = :dash,
                label = "t_conv = $(format_decimal_2(convergence.time_min)) min")
    end
    if last_measurement_min !== nothing
        vlines!(ax, [last_measurement_min]; linewidth = 1.0, linestyle = :dot, label = "última medida")
    end
end

"""
    save_figure(path, fig) -> nothing

Guarda `fig` en `<path>.png`, para verla rápido, y en `<path>.pdf`, vectorial, para los
informes en LaTeX. `path` va sin extensión; crea la carpeta si no existe.
"""
function save_figure(path::AbstractString, fig)
    mkpath(dirname(path))
    save(path * ".png", fig)
    save(path * ".pdf", fig)
    return nothing
end

"""
    save_component_plot(path, t_min, err, sigma, idx, convergence; symbol, quantity, units, scale, title_suffix = "", last_measurement_min = nothing)

Guarda en `path` una figura de tres paneles (x, y, z) con el error `err` y la
banda ±3`sigma` del filtro en los índices `idx`, multiplicados por `scale`
(p. ej. 1000 para pasar de km a m); `symbol` ("r", "v") y `quantity`
("posición", "velocidad") van en los ejes y el título.
"""
function save_component_plot(path, t_min, err, sigma, idx, convergence; symbol, quantity, units, scale,
                             title_suffix = "", last_measurement_min = nothing)
    fig = Figure(size = (900, 700))

    for (j, axis_name) in enumerate(("x", "y", "z"))
        ax = Axis(fig[j, 1]; xlabel = j == 3 ? "Tiempo [min]" : "",
                  ylabel = "δ$(symbol)_$(axis_name) [$(units)]",
                  title = "Error de $(quantity), componente $(axis_name)$(title_suffix)", axis_style()...)

        lines!(ax, t_min[idx], scale .* err[idx, j]; label = "error")
        lines!(ax, t_min[idx], 3.0 * scale .* sigma[idx, j]; linestyle = :dash, label = "+3σ")
        lines!(ax, t_min[idx], -3.0 * scale .* sigma[idx, j]; linestyle = :dash, label = "−3σ")
        add_time_markers!(ax, convergence, last_measurement_min)
        axislegend(ax; position = :rb)
    end

    save_figure(path, fig)
    return nothing
end

"""
    save_error_magnitude_plot(path, t_min, values, idx, convergence, threshold; ylabel, title, threshold_units, scale = 1.0, last_measurement_min = nothing)

Guarda en `path` el módulo del error `values` en los índices `idx`, multiplicado
por `scale`, con el umbral de convergencia (`threshold`, en las unidades de
`values`; ≤ 0 si está desactivado) y el instante de convergencia.
"""
function save_error_magnitude_plot(path, t_min, values, idx, convergence, threshold; ylabel, title, threshold_units,
                          scale = 1.0, last_measurement_min = nothing)
    fig = Figure(size = (900, 500))
    ax = Axis(fig[1, 1]; xlabel = "Tiempo [min]", ylabel = ylabel, title = title,
              yticks = LinearTicks(10), axis_style()...)

    lines!(ax, t_min[idx], scale .* values[idx]; label = "error")

    if threshold > 0.0
        hlines!(ax, [scale * threshold]; color = :red, linewidth = 1.0,
                label = "umbral = $(format_decimal_2(scale * threshold)) $(threshold_units)")
    end
    add_time_markers!(ax, threshold > 0.0 ? convergence : (index = nothing,), last_measurement_min)
    axislegend(ax; position = :rt)

    save_figure(path, fig)
    return nothing
end

# Las tres ventanas de las figuras de error: (índices, sufijo del título y del
# archivo, ¿en m o m/s?, ¿marca de última medida?)
function plot_windows(evaluation, convergence)
    t, last_idx = evaluation.t, evaluation.last_measurement_idx
    zoom_idx = zoom_start_index(t[1:last_idx], convergence)
    zoom_suffix = convergence.index === nothing ? " (tras el 10 % inicial)" : " (tras la convergencia)"

    return [
        (idx = 1:last_idx, title = "", file = "", in_meters = false, marks_last = false),
        (idx = zoom_idx:last_idx, title = zoom_suffix, file = "_zoom", in_meters = true, marks_last = false),
        (idx = zoom_idx:length(t), title = " (propagación)", file = "_propagation", in_meters = true, marks_last = true),
    ]
end

"""
    plot_component_errors(output_dir, evaluation, P_est) -> nothing

Guarda `position/position_component_errors*` y `velocity/velocity_component_errors*` en las
tres ventanas (completa, `_zoom` y `_propagation`), con la σ de `P_est`.
`evaluation` es la NamedTuple de `evaluate_filter`.
"""
function plot_component_errors(output_dir, evaluation, P_est)
    t_min = (evaluation.t .- first(evaluation.t)) ./ 60.0
    sigma_r, sigma_v = extract_component_sigmas(P_est, evaluation.valid_idx)
    last_min = t_min[evaluation.last_measurement_idx]

    quantities = [
        (name = "position", symbol = "r", quantity = "posición", err = evaluation.err_r, sigma = sigma_r,
         units = ("km", "m"), convergence = evaluation.position_convergence),
        (name = "velocity", symbol = "v", quantity = "velocidad", err = evaluation.err_v, sigma = sigma_v,
         units = ("km/s", "m/s"), convergence = evaluation.velocity_convergence),
    ]

    for q in quantities, w in plot_windows(evaluation, q.convergence)
        save_component_plot(joinpath(output_dir, q.name, "$(q.name)_component_errors$(w.file)"),
                            t_min, q.err, q.sigma, w.idx, q.convergence;
                            symbol = q.symbol, quantity = q.quantity,
                            units = w.in_meters ? q.units[2] : q.units[1], scale = w.in_meters ? 1000.0 : 1.0,
                            title_suffix = w.title, last_measurement_min = w.marks_last ? last_min : nothing)
    end
    return nothing
end

"""
    plot_error_magnitudes(output_dir, evaluation, thresholds) -> nothing

Guarda `position/position_error*` (km en la ventana completa, m en las demás) y
`velocity/velocity_error*` (m/s) en las tres ventanas, con los umbrales
`(position_km, velocity_m_s)`.
"""
function plot_error_magnitudes(output_dir, evaluation, thresholds)
    t_min = (evaluation.t .- first(evaluation.t)) ./ 60.0
    last_min = t_min[evaluation.last_measurement_idx]

    quantities = [
        (name = "position", quantity = "posición", values = evaluation.position_error_km,
         threshold = thresholds.position_km, units = ("km", "m"), scales = (1.0, 1000.0),
         convergence = evaluation.position_convergence),
        (name = "velocity", quantity = "velocidad", values = evaluation.velocity_error_m_s,
         threshold = thresholds.velocity_m_s, units = ("m/s", "m/s"), scales = (1.0, 1.0),
         convergence = evaluation.velocity_convergence),
    ]

    for q in quantities, w in plot_windows(evaluation, q.convergence)
        units = w.in_meters ? q.units[2] : q.units[1]
        save_error_magnitude_plot(joinpath(output_dir, q.name, "$(q.name)_error$(w.file)"),
                         t_min, q.values, w.idx, q.convergence, q.threshold;
                         ylabel = "Error [$(units)]", title = "Módulo del error de $(q.quantity)$(w.title)",
                         threshold_units = units, scale = w.in_meters ? q.scales[2] : q.scales[1],
                         last_measurement_min = w.marks_last ? last_min : nothing)
    end
    return nothing
end

"""
    plot_dop(output_dir, epochs, dop) -> nothing

Guarda `geometry/dop`: DOP de posición (km) en cada instante del filtro y su media
(sin los `NaN`).
"""
function plot_dop(output_dir, epochs, dop)
    isempty(epochs) && return nothing
    length(epochs) == length(dop) || error("Time and DOP vectors have different lengths.")

    t_min = (epochs .- first(epochs)) ./ 60.0
    valid = isfinite.(dop)

    fig = Figure(size = (900, 500))
    ax = Axis(fig[1, 1]; xlabel = "Tiempo [min]", ylabel = "DOP [km]", title = "DOP geométrico", axis_style()...)
    lines!(ax, t_min, dop; label = "DOP")
    if any(valid)
        mean_dop = mean(dop[valid])
        hlines!(ax, [mean_dop]; linestyle = :dash, linewidth = 1.0, label = "media = $(format_decimal_2(mean_dop)) km")
    end
    axislegend(ax; position = :rt)

    save_figure(joinpath(output_dir, "geometry", "dop"), fig)
    return nothing
end

"""
    plot_observer_count(output_dir, inputs, epochs) -> nothing

Guarda `geometry/observer_count`: número de observadores con medida LOS del RSO en
cada instante del filtro.
"""
function plot_observer_count(output_dir, inputs::KalmanInputs, epochs)
    t_min = (epochs .- first(epochs)) ./ 60.0
    n_observers = [length(get(inputs.measurements_by_time, t, LosDatum[])) for t in epochs]
    n_max = max(length(inputs.observer_tracks), 1)

    fig = Figure(size = (900, 400))
    ax = Axis(fig[1, 1]; xlabel = "Tiempo [min]", ylabel = "Número de observadores",
              title = "Observadores con medida", yticks = 0:n_max,
              xtickformat = v -> format_decimal_2.(v))
    stairs!(ax, t_min, n_observers)
    xlims!(ax, t_min[1], t_min[end])
    ylims!(ax, 0, n_max + 1)

    save_figure(joinpath(output_dir, "geometry", "observer_count"), fig)
    return nothing
end

"""
    plot_filter_results(output_dir, evaluation, history, inputs, thresholds) -> nothing

Guarda en `output_dir` las 14 figuras del filtro (`plot_component_errors`,
`plot_error_magnitudes`, `plot_dop`, `plot_observer_count`), cada una en PNG y PDF, con el
tema claro de Makie y repartidas en `position/`, `velocity/` y `geometry/`.
"""
function plot_filter_results(output_dir, evaluation, history::FilterHistory, inputs::KalmanInputs, thresholds)
    with_theme(theme_light()) do
        plot_component_errors(output_dir, evaluation, history.P_est)
        plot_error_magnitudes(output_dir, evaluation, thresholds)
        plot_dop(output_dir, history.epochs, history.dop)
        plot_observer_count(output_dir, inputs, history.epochs)
    end
    return nothing
end

end # module Figures
