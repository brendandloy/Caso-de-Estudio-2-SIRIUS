# =============================================================================
# test_figures.jl
#
# Pruebas de las gráficas del filtro: formato de los números, inicio de las
# ventanas de zoom y que plot_filter_results escribe las 14 PNG con un
# historial y una evaluación escritos a mano (no se comprueba el dibujo).
# =============================================================================

using Test
using LinearAlgebra
using StaticArrays
using SIRIUS_Estimation.Inputs
using SIRIUS_Estimation.Filter
using SIRIUS_Estimation.Figures

const NO_CONVERGENCE = (index = nothing, time_s = NaN, time_min = NaN, value = NaN)

@testset "Figures" begin
    @test format_decimal_2(1.234) == "1,23"
    @test format_decimal_2(-0.5) == "-0,50"

    t = collect(0.0:10.0:100.0)
    @test zoom_start_index(t, (index = 4,)) == 4                 # desde la convergencia
    @test zoom_start_index(t, NO_CONVERGENCE) == 2               # tras el 10 % inicial (t ≥ 10 s)
    @test_throws ErrorException zoom_start_index(Float64[], NO_CONVERGENCE)

    mktempdir() do dir
        n = 6
        epochs = collect(0.0:10.0:50.0)
        zero_track = StateTrack(copy(epochs), fill(SVector(0.0, 0.0, 0.0), n), fill(SVector(0.0, 0.0, 0.0), n))
        P = [Matrix(Diagonal(fill(1.0 / k, 6))) for k in 1:n]
        history = FilterHistory(epochs, zero_track, zero_track, P, P, [NaN, 3.0, 2.5, 2.0, NaN, NaN])
        inputs = KalmanInputs(Dict(:obs_a => zero_track), Dict{Tuple{Symbol,Symbol},LosTrack}(),
                              Dict(10.0 => LosDatum[], 20.0 => LosDatum[]))
        module_km = [5.0, 3.0, 1.0, 0.5, 0.8, 1.2]
        evaluation = (t = epochs, err_r = repeat(module_km, 1, 3) ./ sqrt(3), err_v = fill(0.001, n, 3),
                      valid_idx = collect(1:n), position_module_km = module_km,
                      velocity_module_m_s = fill(sqrt(3.0), n), last_measurement_idx = 4,
                      position_convergence = (index = 3, time_s = 20.0, time_min = 1 / 3, value = 1.0),
                      velocity_convergence = NO_CONVERGENCE)

        plot_filter_results(dir, evaluation, history, inputs, (position_km = 2.0, velocity_m_s = 10.0))

        expected = vcat(["$(q)_$(kind)$(w).png" for q in ("position", "velocity"),
                         kind in ("component_errors", "module"), w in ("", "_zoom", "_propagation")] |> vec,
                        ["dop.png", "observer_count.png"])
        @test length(expected) == 14
        @test all(f -> isfile(joinpath(dir, f)) && filesize(joinpath(dir, f)) > 0, expected)
    end
end
