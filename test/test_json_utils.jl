# =============================================================================
# test_json_utils.jl
#
# Pruebas del módulo JSONUtils: lectura de un archivo JSON, fusión recursiva de
# diccionarios y lectura de valores sueltos, con el error que da cada dato mal escrito.
#
# Uso (desde la raíz del repositorio):
#   julia --project=. test/test_json_utils.jl
#
# Funciones: ninguna (solo pruebas)
# =============================================================================

using Test
using JSON3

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

    @testset "to_dict" begin
        parsed = JSON3.read("{\"a\": {\"b\": [1, {\"c\": 2}]}}")     # claves Symbol, solo lectura
        @test to_dict(parsed) == Dict("a" => Dict("b" => [1, Dict("c" => 2)]))
        @test to_dict(parsed)["a"] isa Dict{String,Any}
    end

    @testset "check_keys" begin
        block = Dict("type" => "x", "TA" => 1)
        @test check_keys(block, ("type", "TA", "INC"); who = "cam1") === nothing
        @test_throws "cam1: unknown key(s) TA. Allowed: type" check_keys(block, ("type",); who = "cam1")
        # Una clave que calcula el propio tipo tiene su mensaje, con la alternativa
        @test_throws "TA fixed/computed" check_keys(block, ("type",); who = "cam1", computed = ("TA",))
    end

    @testset "Números y vectores" begin
        block = Dict{String,Any}("n" => 2, "text" => "2", "flag" => true, "inf" => Inf,
                                 "v" => [0, 3, 4], "zero" => [0, 0, 0], "mixed" => [1, "2", 3])
        @test get_number(block, "n", "cam1") === 2.0              # siempre Float64
        @test_throws "cam1: missing 'x'" get_number(block, "x", "cam1")
        @test_throws "must be a number" get_number(block, "text", "cam1")
        @test_throws "must be a number" get_number(block, "flag", "cam1")   # true no cuenta como 1
        @test_throws "must be finite" get_number(block, "inf", "cam1")

        @test get_vector(block, "v", 3, "cam1") == [0.0, 3.0, 4.0]
        @test_throws "list of 2 numbers" get_vector(block, "v", 2, "cam1")
        @test_throws "list of 3 numbers" get_vector(block, "mixed", 3, "cam1")
        @test_throws "list of 3 numbers" get_vector(block, "n", 3, "cam1")

        @test get_unit_vector(block, "v", "cam1") ≈ [0.0, 0.6, 0.8]         # norma 5
        @test_throws "zero norm" get_unit_vector(block, "zero", "cam1")
    end

    @testset "get_or_draw_seed" begin
        @test get_or_draw_seed(Dict("seed" => 7), "spec"; hint = "") === 7
        for bad in (-1, 1.5, "7", true)
            @test_throws "integer >= 0" get_or_draw_seed(Dict{String,Any}("seed" => bad), "spec"; hint = "")
        end
        # Sin semilla se sortea una que cabe en 32 bits (se imprime para poder repetir)
        seed = redirect_stdout(() -> get_or_draw_seed(Dict{String,Any}(), "spec"; hint = ""), devnull)
        @test 0 <= seed <= typemax(UInt32)
    end
end
