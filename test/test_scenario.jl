# =============================================================================
# test_scenario.jl
#
# Pruebas del generador de escenarios (módulo Scenario): reproducibilidad (misma
# spec y semilla -> mismo JSON; otra semilla -> otro escenario), semilla de la
# forma escrita en la spec, ida y vuelta
# elementos -> r, v (kepler_to_cartesian) -> elementos e inclinación de una órbita heliosíncrona.
#
# Uso (desde la raíz del repositorio):
#   julia --project=. test/test_scenario.jl
#
# El generador imprime las formas sorteadas; es normal.
#
# Funciones: spec, prism_spec
# =============================================================================

using Test
using LinearAlgebra
using Random

using SIRIUS
using SIRIUS.Constants, SIRIUS.Transformations, SIRIUS.Scenario
const S = Scenario                     # acceso corto a las funciones internas

# Spec mínima: un objetivo con órbita, actitud y forma aleatorias y una cámara en LEO
spec(seed) = Dict{String,Any}(
    "seed" => seed,
    "targets" => Dict{String,Any}("target" => Dict{String,Any}(
        "orbit"    => Dict{String,Any}("type" => "random_LEO"),
        "attitude" => Dict{String,Any}("type" => "random"),
        "shape"    => Dict{String,Any}("type" => "random"))),
    "observers" => Dict{String,Any}("cam" => Dict{String,Any}(
        "orbit"    => Dict{String,Any}("type" => "LEO", "altitude_km" => 600, "INC" => 97.0, "RAAN" => 0.0, "TA" => 0.0),
        "attitude" => Dict{String,Any}("type" => "fixed", "frame" => "ECI", "q" => [1, 0, 0, 0]))))

# La spec mínima con un prisma de medidas dadas; `extra` se añade al bloque shape
function prism_spec(seed; extra...)
    s = spec(seed)
    shape = Dict{String,Any}("type" => "prism", "x_m" => 2.0, "y_m" => 2.0, "z_m" => 6.0)
    for (k, v) in extra
        shape[String(k)] = v
    end
    s["targets"]["target"]["shape"] = shape
    return s
end

@testset "Scenario" begin

    @testset "Reproducibilidad" begin
        cfg = generate_config(spec(7))
        @test generate_config(spec(7)) == cfg                    # misma semilla: mismo escenario
        @test cfg["noise_seed"] == 7 + 3                         # semilla del ruido, tras órbitas, actitud y forma
        other = generate_config(spec(8))
        @test other["targets"]["target"]["SMA"] != cfg["targets"]["target"]["SMA"]         # otra semilla: otra órbita
        @test other["targets"]["target"]["shape"]["seed"] != cfg["targets"]["target"]["shape"]["seed"]
    end

    @testset "Semilla de la forma en la spec" begin
        # Dada en la spec: se usa tal cual (misma malla y ópticas en todos los miembros)
        @test generate_config(prism_spec(7; seed = 2026))["targets"]["target"]["shape"]["seed"] == 2026
        # Sin ella: la primera del flujo de formas, MersenneTwister(seed + 2), como antes
        @test generate_config(prism_spec(7))["targets"]["target"]["shape"]["seed"] ==
              Int(rand(MersenneTwister(7 + 2), UInt32))
        # Semilla no válida o clase escrita a mano: error
        @test_throws ErrorException generate_config(prism_spec(7; seed = -1))
        @test_throws ErrorException generate_config(prism_spec(7; class = "payload"))
    end

    @testset "Elementos <-> r, v" begin
        el = Dict{String,Any}("SMA" => 12000.0, "ECC" => 0.25, "INC" => 63.4,
                              "RAAN" => 40.0, "AOP" => 270.0, "TA" => 123.0)
        s = kepler_to_cartesian(el)
        back = S.cartesian_to_kepler(s.r, s.v, MU_EARTH)
        for k in keys(el)
            @test back[k] ≈ el[k]
        end

        # Mismo estado con los elementos en un NamedTuple (como los bloques del JSON)
        @test kepler_to_cartesian((SMA = 12000.0, ECC = 0.25, INC = 63.4, RAAN = 40.0, AOP = 270.0, TA = 123.0)) == s
    end

    @testset "Órbita heliosíncrona" begin
        # A 700 km, la precesión nodal por J2 sigue al Sol medio con i ≈ 98,19° (circular)
        @test S.sso_inclination_deg(R_EARTH + 700, 0.0, (mu = MU_EARTH, R = R_EARTH)) ≈ 98.19 atol = 0.01
    end
end
