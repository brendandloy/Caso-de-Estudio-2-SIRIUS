# =============================================================================
# test_orbit_states.jl
#
# Pruebas de las variables del estado orbital. Conversiones: órbitas con
# elementos equinocciales calculados a mano e ida y vuelta. Ecuaciones de
# movimiento: valores conocidos sin perturbación y regla de la cadena con una
# aceleración cualquiera (detecta la errata de Walker et al., 1985, en dg/dt).
# Covarianzas: jacobiano calculado a mano en una órbita circular e ida y vuelta.
# La propagación en los dos juegos de variables se prueba en test_dynamics.jl.
# =============================================================================

using Test
using LinearAlgebra
using SIRIUS.Constants: MU_EARTH
using SIRIUS_Estimation.OrbitStates

const CART = Cartesian()
const MEE = ModifiedEquinoctial()
const A_PERT = [1.0e-5, -2.0e-5, 3.0e-5]    # km/s², ECI, sin ninguna simetría

# Estados cartesianos de órbitas variadas (km, km/s)
const SAMPLE_ORBITS = (
    leo_excentrica = [7000.0, 0.0, 0.0, 0.0, 6.0, 4.5],
    polar          = [1000.0, 200.0, 7000.0, 7.0, 0.5, -1.0],
    retrograda     = [-3000.0, 6500.0, 500.0, 5.0, 2.5, 5.0],
    hiperbolica    = [7000.0, 100.0, -300.0, 1.0, 11.0, 3.0],
)

# Diferencia máxima entre dos estados equinocciales, con p en relativo
mee_difference(s, s_ref) = maximum(abs.(s - s_ref) ./ [s_ref[1], 1.0, 1.0, 1.0, 1.0, 1.0])

# Derivada numérica de s(x(t)) = from_cartesian(x + ẋ t) en t = 0
function numerical_derivative(x, dx; dt = 0.01)
    return (from_cartesian(MEE, x + dx * dt) - from_cartesian(MEE, x - dx * dt)) / (2.0 * dt)
end

@testset "OrbitStates" begin
    @testset "Cartesianas" begin
        x = SAMPLE_ORBITS.leo_excentrica
        @test from_cartesian(CART, x) == x
        @test to_cartesian(CART, x) == x
        ds = state_derivative(CART, x, A_PERT)
        @test ds[1:3] == x[4:6]
        @test ds[4:6] ≈ [-MU_EARTH / 7000.0^2, 0.0, 0.0] + A_PERT rtol = 1e-14
    end

    @testset "Elementos equinocciales calculados a mano" begin
        a = 7000.0
        v_c = sqrt(MU_EARTH / a)
        # Circular ecuatorial, sobre el eje x: todo cero salvo p = a
        @test mee_difference(from_cartesian(MEE, [a, 0, 0, 0, v_c, 0]), [a, 0, 0, 0, 0, 0]) < 1e-14
        # Circular polar con Ω = 90°, en el nodo: k = tan(45°) = 1, L = 90°
        @test mee_difference(from_cartesian(MEE, [0, a, 0, 0, 0, v_c]), [a, 0, 0, 0, 1, π / 2]) < 1e-14
        # Ecuatorial con e = 0,2 y ω = 90°, en el perigeo (r = a(1−e), sobre el eje y)
        e = 0.2
        v_p = v_c * sqrt((1 + e) / (1 - e))
        s = from_cartesian(MEE, [0, a * (1 - e), 0, -v_p, 0, 0])
        @test mee_difference(s, [a * (1 - e^2), 0, e, 0, 0, π / 2]) < 1e-14
    end

    @testset "Ida y vuelta: $name" for (name, x) in pairs(SAMPLE_ORBITS)
        s = from_cartesian(MEE, x)
        x_back = to_cartesian(MEE, s)
        @test x_back[1:3] ≈ x[1:3] rtol = 1e-13
        @test x_back[4:6] ≈ x[4:6] rtol = 1e-13
        # Sumar vueltas completas a L no cambia el estado
        @test to_cartesian(MEE, s + [0, 0, 0, 0, 0, 20π]) ≈ x_back rtol = 1e-12
    end

    @testset "Singularidad en i = 180°" begin
        @test_throws ErrorException from_cartesian(MEE, [7000.0, 0.0, 0.0, 0.0, -7.5, 0.0])
    end

    @testset "Sin perturbación solo avanza L" begin
        # Circular: L̇ es el movimiento medio √(μ/a³)
        a = 7000.0
        ds = state_derivative(MEE, [a, 0.0, 0.0, 0.3, 0.4, 1.0], zeros(3))
        @test ds[1:5] == zeros(5)
        @test ds[6] ≈ sqrt(MU_EARTH / a^3) rtol = 1e-14
    end

    @testset "Jacobiano calculado a mano" begin
        # Circular ecuatorial en el eje x: r = p/w·f̂ y v = √(μ/p)·ĝ alrededor de s = [a, 0, 0, 0, 0, 0]
        a = 7000.0
        v_c = sqrt(MU_EARTH / a)
        J_ref = [1.0              -a    0.0   0.0       0.0    0.0;
                 0.0              0.0   0.0   0.0       0.0    a;
                 0.0              0.0   0.0   0.0       -2a    0.0;
                 0.0              0.0   -v_c  0.0       0.0    -v_c;
                 -v_c / (2a)      v_c   0.0   0.0       0.0    0.0;
                 0.0              0.0   0.0   2v_c      0.0    0.0]
        @test cartesian_jacobian(MEE, [a, 0.0, 0.0, 0.0, 0.0, 0.0]) ≈ J_ref rtol = 1e-9
        @test cartesian_jacobian(CART, SAMPLE_ORBITS.polar) ≈ I(6) atol = 1e-8
    end

    @testset "Covarianzas" begin
        sigmas = [0.03, 0.5, 0.02, 1e-4, 1e-3, 1e-4]    # km y km/s, como en el filtro
        P = Diagonal(sigmas .^ 2) + 0.3 * (sigmas * sigmas')
        x_l180 = [-7000.0, 0.0, 0.0, 0.0, -7.5, 0.5]    # L = 180°, donde from_cartesian salta
        for x in (SAMPLE_ORBITS..., x_l180)
            s = from_cartesian(MEE, x)
            P_s = covariance_from_cartesian(MEE, s, P)
            P_back = covariance_to_cartesian(MEE, s, P_s)
            @test P_s == P_s' && isposdef(P_s)
            @test maximum(abs.(P_back - P) ./ (sigmas * sigmas')) < 1e-6
        end
        x = SAMPLE_ORBITS.polar
        @test covariance_from_cartesian(CART, x, P) === covariance_to_cartesian(CART, x, P) === P
    end

    @testset "Nombre en el JSON" begin
        @test find_orbit_state_type("cartesian") === CART
        @test find_orbit_state_type("modified_equinoctial") === MEE
        @test_throws ErrorException find_orbit_state_type("keplerian")
    end

    @testset "Regla de la cadena: $name" for (name, x) in pairs(SAMPLE_ORBITS)
        # ds/dt con las ecuaciones de Walker = derivada de la conversión a lo largo de ẋ
        s = from_cartesian(MEE, x)
        ds = state_derivative(MEE, s, A_PERT)
        ds_ref = numerical_derivative(x, state_derivative(CART, x, A_PERT))
        @test mee_difference([ds[1] + s[1]; ds[2:6]], [ds_ref[1] + s[1]; ds_ref[2:6]]) < 1e-10
    end
end
