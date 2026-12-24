# =============================================================================
# test_navigation_error.jl
#
# Pruebas del módulo NavigationError: semilla del ruido de cada observador y los dos tipos
# de error de navegación ("propagated" y "gnss").
#
# Uso (desde la raíz del repositorio):
#   julia --project=. test/test_navigation_error.jl
#
# Distancias en km.
#
# Funciones: ninguna (solo pruebas)
# =============================================================================

using Test
using StaticArrays
using Statistics

using SIRIUS
using SIRIUS.Types, SIRIUS.NavigationError

@testset "NavigationError" begin
    @testset "Semilla del ruido" begin
        draws(rngs, key) = [rand(getfield(rngs[key], f)) for f in fieldnames(typeof(rngs[key]))]
        first_draws = draws(observer_noise_rngs(7, [:a, :b]), :a)
        @test draws(observer_noise_rngs(7, [:a, :b]), :a) == first_draws     # misma semilla: mismo ruido
        @test draws(observer_noise_rngs(8, [:a, :b]), :a) != first_draws     # otra semilla: otro ruido
        # Navegación, LOS e imagen de dos cámaras: seis series distintas
        rngs = observer_noise_rngs(7, [:a, :b])
        @test allunique(vcat(draws(rngs, :a), draws(rngs, :b)))
    end

    @testset "Error de navegación" begin
        σr, σv = Dict(:obs => SVector(0.015, 0, 0.03)), Dict(:obs => SVector(2e-5, 0, 0))
        r0, v0 = SVector(7000.0, 0, 0), SVector(0.0, 7.5, 0)

        # "propagated": un solo error, en el estado inicial; el estado verdadero no cambia
        objects = Dict(:obs => State(r0, v0))
        add_propagated_nav_error!(objects, [:obs], σr, σv, observer_noise_rngs(1, [:obs]))
        @test objects[:obs].r == r0 && objects[:obs].v == v0
        @test objects[:nav_obs].r != r0 && objects[:nav_obs].r[2] == 0    # σ = 0 en y: sin error

        # "gnss": un error nuevo en cada instante, con la σ de cada eje y sin crecer
        n = 20_000
        data = Dict(:obs => TrajectoryData(fill(r0, n), fill(v0, n), collect(0.0:n-1)))
        add_gnss_nav_error!(data, [:obs], σr, σv, observer_noise_rngs(1, [:obs]))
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
        add_gnss_nav_error!(data, [:obs], σr, σv, observer_noise_rngs(1, [:obs]))
        @test data[:nav_obs].r == nav.r

        # Solo se admiten los dos tipos
        @test check_navigation_error_type("gnss") == "gnss"
        @test_throws ErrorException check_navigation_error_type("gps")
    end
end
