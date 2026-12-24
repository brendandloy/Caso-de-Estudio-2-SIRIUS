# =============================================================================
# test_measurements.jl
#
# Pruebas del modelo de medida LOS con casos calculados a mano: h(x) con
# distancias 3-4-5, orden de apilado de varias medidas y estructura de R
# (perpendicular a la LOS, más el error del observador escalado con 1/d²).
# =============================================================================

using Test
using LinearAlgebra
using StaticArrays
using SIRIUS_Estimation.Inputs
using SIRIUS_Estimation.Measurements

const ZERO3 = SVector(0.0, 0.0, 0.0)

# Dos observadores quietos: obs_a en el origen y obs_b en (10, 0, 0) km
function toy_inputs()
    obs = Dict(
        :obs_a => StateTrack([0.0], [ZERO3], [ZERO3]),
        :obs_b => StateTrack([0.0], [SVector(10.0, 0.0, 0.0)], [ZERO3]),
    )
    return KalmanInputs(obs, Dict{Tuple{Symbol,Symbol},LosTrack}(), Dict{Float64,Vector{LosDatum}}())
end

los(obs, rho) = LosDatum(0.0, obs, :obj_target, SVector{3,Float64}(rho), 8.0)

@testset "Measurements" begin
    @testset "Medida prevista h(x) y vector de medidas" begin
        inputs = toy_inputs()
        x = [3.0, 4.0, 0.0, 0.0, 0.0, 0.0]
        meas = [los(:obs_a, (1.0, 0.0, 0.0)), los(:obs_b, (0.0, 1.0, 0.0))]

        y_pred = measurement_model(x, inputs, meas, 0.0)
        @test length(y_pred) == 6
        @test y_pred[1:3] ≈ [0.6, 0.8, 0.0]          # (3, 4, 0) desde el origen
        @test y_pred[4:6] ≈ [-0.7, 0.4, 0.0] / sqrt(0.65)  # (3, 4, 0) − (10, 0, 0) = (−7, 4, 0)
        @test build_measurement_vector(meas) == [1.0, 0.0, 0.0, 0.0, 1.0, 0.0]
        @test isempty(measurement_model(x, inputs, LosDatum[], 0.0))
        @test isempty(build_measurement_vector(LosDatum[]))
    end

    @testset "Covarianza de una LOS" begin
        d, σ, σ_obs, ε = 1000.0, 1e-5, 0.01, 1e-12
        R = build_single_los_covariance(SVector(0.0, 0.0, d), ZERO3;
                                        los_sigma_rad = σ, P_obs = Matrix(Diagonal(fill(σ_obs^2, 3))),
                                        jitter = ε)
        ρ = [0.0, 0.0, 1.0]
        @test R == R'
        @test R * ρ ≈ ε * ρ rtol = 1e-9                      # sin varianza a lo largo de la LOS
        @test R[1, 1] ≈ σ^2 + σ_obs^2 / d^2 + ε rtol = 1e-12  # perpendicular: LOS + observador
        @test R[2, 2] ≈ R[1, 1]
        @test abs(R[1, 2]) < 1e-30
    end

    @testset "R por bloques de un instante" begin
        inputs = toy_inputs()
        x = [3.0, 4.0, 0.0, 0.0, 0.0, 0.0]
        meas = [los(:obs_a, (1.0, 0.0, 0.0)), los(:obs_b, (0.0, 1.0, 0.0))]
        kw = (los_sigma_rad = 1e-4, jitter = 1e-12)
        P_a, P_b = Matrix(Diagonal([1e-4, 4e-4, 9e-4])), Matrix(Diagonal([1e-2, 1e-2, 1e-2]))   # km²
        observer_covariances = Dict(:obs_a => [P_a], :obs_b => [P_b])

        R = build_measurement_noise_covariance(x, inputs, meas, 0.0; observer_covariances, kw...)
        @test size(R) == (6, 6)
        @test R[1:3, 1:3] == build_single_los_covariance(SVector(3.0, 4.0, 0.0), ZERO3; P_obs = P_a, kw...)
        @test R[4:6, 4:6] == build_single_los_covariance(SVector(3.0, 4.0, 0.0), SVector(10.0, 0.0, 0.0);
                                                                P_obs = P_b, kw...)   # cada LOS, la de su observador
        @test all(R[1:3, 4:6] .== 0.0)
        @test size(build_measurement_noise_covariance(x, inputs, LosDatum[], 0.0; observer_covariances, kw...)) == (0, 0)
    end
end
