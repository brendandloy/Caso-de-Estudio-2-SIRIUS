# =============================================================================
# test_environment.jl
#
# Pruebas de las tablas de salida de Environment con casos calculados a mano:
# geometría relativa observador-objetivo (vector en ECI y en ejes cámara, distancia,
# ángulo de fase, cuaterniones del objetivo y de la cámara) y relative_vectors.csv (instante de cada
# medida, dirección medida en ejes cámara, columnas con y sin error de medida). También los
# dos tipos de error de navegación ("propagated" y "gnss").
#
# Uso (desde la raíz del repositorio):
#   julia --project=. test/test_environment.jl
#
# Carga los módulos de los que depende Environment (Attitude, Geometry, CameraSim...),
# así que tarda algo más que las pruebas ligeras. Distancias en km.
#
# Funciones: ninguna (solo pruebas)
# =============================================================================

using Test
using LinearAlgebra
using Statistics
using StaticArrays
using DataFrames

# Raíz del repositorio (este script vive en test/)
const ROOT = normpath(joinpath(@__DIR__, ".."))

isdefined(Main, :Types)           || include(joinpath(ROOT, "src", "Types.jl"))
isdefined(Main, :Constants)       || include(joinpath(ROOT, "src", "Constants.jl"))
isdefined(Main, :Parameters)      || include(joinpath(ROOT, "src", "Parameters.jl"))
isdefined(Main, :Integrators)     || include(joinpath(ROOT, "src", "Integrators.jl"))
isdefined(Main, :JSONUtils)       || include(joinpath(ROOT, "src", "JSON_utils.jl"))
isdefined(Main, :Transformations) || include(joinpath(ROOT, "src", "Transformations.jl"))
isdefined(Main, :Attitude)        || include(joinpath(ROOT, "src", "Attitude", "Attitude.jl"))
isdefined(Main, :Geometry)        || include(joinpath(ROOT, "src", "Geometry", "Geometry.jl"))
isdefined(Main, :Visibility)      || include(joinpath(ROOT, "src", "Visibility.jl"))
isdefined(Main, :CameraSim)       || include(joinpath(ROOT, "src", "Camera_sim.jl"))
isdefined(Main, :Environment)     || include(joinpath(ROOT, "src", "Environment.jl"))

using .Types
const E = Environment
const I3 = SMatrix{3,3,Float64,9}(I)
const C_Y = @SMatrix [1.0 0 0; 0 0 -1; 0 1 0]          # cámara con el eje óptico en +y ECI (det = +1)

@testset "Environment" begin

    @testset "Geometría relativa" begin
        # Objetivo 100 km en +y del observador, cámara mirándolo, Sol en +x y objetivo sin girar
        r_obs, r_obj = SVector(7000.0, 0, 0), SVector(7000.0, 100, 0)
        g = E.relative_geometry(r_obs, r_obj, C_Y, I3, SVector(1.0, 0, 0))
        @test g.rho_eci == SVector(0.0, 100, 0)
        @test g.rho_cam ≈ SVector(0.0, 0, 100)              # en el eje óptico
        @test g.range_km ≈ 100.0
        @test g.phase_angle_deg ≈ 90.0                      # Sol en +x, observador en -y desde el objetivo
        @test g.q_bi ≈ SVector(1.0, 0, 0, 0)
        @test g.q_ci ≈ SVector(cosd(45), -sind(45), 0, 0)    # C_Y = C_x(-90°)

        # Objetivo girado 90° alrededor de z (C_bi = C_z(90°), C_ib = C_biᵀ) y Sol detrás del observador
        g = E.relative_geometry(r_obs, r_obj, C_Y, Attitude.elementary_dcm(3, π/2)', SVector(0.0, -1, 0))
        @test g.q_bi ≈ SVector(cosd(45), 0, 0, sind(45))
        @test g.phase_angle_deg ≈ 0.0 atol = 1e-6
    end

    @testset "relative_vectors.csv" begin
        # Dos instantes (0 y 120 s); el objetivo pasa de 100 a 200 km y hay una medida en t = 120 s
        v0 = SVector(0.0, 0, 0)
        data = Dict(:obs   => TrajectoryData([SVector(7000.0, 0, 0), SVector(7000.0, 0, 0)], [v0, v0], [0.0, 120.0]),
                    :obj_a => TrajectoryData([SVector(7000.0, 100, 0), SVector(7000.0, 200, 0)], [v0, v0], [0.0, 120.0]))
        u = SVector(0.0, 1, 0)
        los = Dict(:obs => Dict(:obj_a => [LOSMeasurement(120.0, u, u, 5.0)]))
        geometry = (sun_dir = [SVector(1.0, 0, 0), SVector(1.0, 0, 0)], C_ci = Dict(:obs => [C_Y, C_Y]),
                    attitude_b2i = Dict(:obj_a => [I3, I3]))

        df = E.build_relative_vectors_df(los, :obs, data, geometry; has_nav_error = true)
        @test nrow(df) == 1 && df.t == [120.0] && df.obj_name == ["obj_a"]
        @test [df.los_cam_x_meas[1], df.los_cam_y_meas[1], df.los_cam_z_meas[1]] ≈ [0.0, 0, 1]   # medida en el eje óptico
        @test df.range_km_true[1] ≈ 200.0                   # el instante de la medida, no el primero

        # Sin error de medida no hay columnas *_meas; sin medidas, tabla vacía con sus columnas
        df = E.build_relative_vectors_df(los, :obs, data, geometry; has_nav_error = false)
        @test !hasproperty(df, :los_cam_x_meas) && hasproperty(df, :rho_cam_z_true)
        df_empty = E.build_relative_vectors_df(Dict{Symbol, Dict{Symbol, Vector{LOSMeasurement}}}(), :obs, data, geometry;
                                            has_nav_error = true)
        @test nrow(df_empty) == 0 && hasproperty(df_empty, :q_ci_eta_true)

        # Un instante que no está en la malla da error
        @test_throws ErrorException E.time_index([0.0, 120.0], 60.0)
    end

    @testset "Semilla del ruido" begin
        draws(rngs, key) = [rand(getfield(rngs[key], f)) for f in fieldnames(typeof(rngs[key]))]
        first_draws = draws(E.observer_noise_rngs(7, [:a, :b]), :a)
        @test draws(E.observer_noise_rngs(7, [:a, :b]), :a) == first_draws     # misma semilla: mismo ruido
        @test draws(E.observer_noise_rngs(8, [:a, :b]), :a) != first_draws     # otra semilla: otro ruido
        # Navegación, LOS e imagen de dos cámaras: seis series distintas
        rngs = E.observer_noise_rngs(7, [:a, :b])
        @test allunique(vcat(draws(rngs, :a), draws(rngs, :b)))
    end

    @testset "Error de navegación" begin
        σr, σv = Dict(:obs => SVector(0.015, 0, 0.03)), Dict(:obs => SVector(2e-5, 0, 0))
        r0, v0 = SVector(7000.0, 0, 0), SVector(0.0, 7.5, 0)

        # "propagated": un solo error, en el estado inicial; el estado verdadero no cambia
        objects = Dict(:obs => State(r0, v0))
        E.nav_err!(objects, [:obs], σr, σv, E.observer_noise_rngs(1, [:obs]))
        @test objects[:obs].r == r0 && objects[:obs].v == v0
        @test objects[:nav_obs].r != r0 && objects[:nav_obs].r[2] == 0    # σ = 0 en y: sin error

        # "gnss": un error nuevo en cada instante, con la σ de cada eje y sin crecer
        n = 20_000
        data = Dict(:obs => TrajectoryData(fill(r0, n), fill(v0, n), collect(0.0:n-1)))
        E.gnss_nav_err!(data, [:obs], σr, σv, E.observer_noise_rngs(1, [:obs]))
        nav = data[:nav_obs]
        x_error = [r[1] - r0[1] for r in nav.r]
        @test all(==(r0), data[:obs].r) && nav.t == data[:obs].t
        @test all(r -> r[2] == 0, nav.r)
        @test abs(mean(x_error)) < 5 * 0.015 / sqrt(n)
        @test std(x_error[1:n÷2]) ≈ 0.015 rtol = 0.05
        @test std(x_error[n÷2+1:end]) ≈ 0.015 rtol = 0.05                 # al final, igual que al principio
        @test std([r[3] for r in nav.r]) ≈ 0.03 rtol = 0.05
        @test std([v[1] for v in nav.v]) ≈ 2e-5 rtol = 0.05
        @test abs(cor(x_error[1:end-1], x_error[2:end])) < 5 / sqrt(n)    # independiente del instante anterior

        # Misma semilla, mismo error
        E.gnss_nav_err!(data, [:obs], σr, σv, E.observer_noise_rngs(1, [:obs]))
        @test data[:nav_obs].r == nav.r

        # Solo se admiten los dos tipos
        @test E.check_navigation_error_type("gnss") == "gnss"
        @test_throws ErrorException E.check_navigation_error_type("gps")
    end
end
