# =============================================================================
# test_json_utils.jl
#
# Pruebas del módulo JSONUtils: lectura de un archivo JSON y fusión recursiva de
# diccionarios.
#
# Uso (desde la raíz del repositorio):
#   julia --project=. test/test_json_utils.jl
#
# Funciones: ninguna (solo pruebas)
# =============================================================================

using Test

using SIRIUS
using SIRIUS.JSONUtils

@testset "JSONUtils" begin
    @testset "read_json" begin
        mktempdir() do dir
            path = joinpath(dir, "a.json")
            write(path, "{\"n\": 2, \"v\": [1, 2]}")
            @test read_json(path) == Dict{String,Any}("n" => 2, "v" => [1, 2])

            write(path, "{\"n\": 2")                       # falta la llave final
            @test_throws ErrorException read_json(path)
            @test_throws ErrorException read_json(joinpath(dir, "no_existe.json"))
        end
    end

    @testset "deep_merge!" begin
        base = Dict{String,Any}("a" => 1, "nested" => Dict{String,Any}("x" => 1, "y" => 2))
        over = Dict{String,Any}("b" => 3, "nested" => Dict{String,Any}("y" => 5))
        deep_merge!(base, over)
        @test base == Dict{String,Any}("a" => 1, "b" => 3, "nested" => Dict{String,Any}("x" => 1, "y" => 5))
    end
end
