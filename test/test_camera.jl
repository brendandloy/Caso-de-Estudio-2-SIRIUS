# =============================================================================
# test_camera.jl
#
# Pruebas del módulo CameraSim con casos calculados a mano: conversión RA/Dec ->
# vector y vuelta, intrínsecos (lectura, punto principal por defecto, errores, FOV del
# sensor), proyección pinhole con K (centro, 100 px a la derecha y abajo, detrás de la
# cámara, cámara girada, punto principal desplazado, skew), distorsión de Brown-Conrady
# (radial, tangencial, inversa, en píxeles, dominio de validez, prefiltro, lectura), selección por sensor (FOV
# rectangular: esquina dentro, fuera del sensor no), PSF gaussiana (suma 1, mitad del
# máximo a FWHM/2, elíptica con f_x ≠ f_y, conserva el flujo), escala de magnitudes,
# filtro del cono, exclusión solar (lectura y condiciones de cada instante) y la Tierra
# en la imagen (fracción ocupada y de día, borde del sensor, estrellas tapadas, brillo de
# Lambert: factor, magnitud por píxel, rayos de la cámara y Tierra pintada de día y de noche).
#
# Uso (desde la raíz del repositorio):
#   julia --project=. test/test_camera.jl
#
# Carga Types, Constants, Parameters, JSON_utils, Visibility y Camera_sim (FITSIO, Images... tardan
# en cargar la primera vez). No lee el catálogo Hipparcos ni escribe imágenes.
#
# Funciones: ninguna (solo pruebas)
# =============================================================================

using Test
using LinearAlgebra
using Random: Xoshiro
using Statistics: mean, var
using StaticArrays
using DataFrames

# Raíz del repositorio (este script vive en test/)
const ROOT = normpath(joinpath(@__DIR__, ".."))

isdefined(Main, :Types)     || include(joinpath(ROOT, "src", "Types.jl"))
isdefined(Main, :Constants) || include(joinpath(ROOT, "src", "Constants.jl"))
isdefined(Main, :Parameters) || include(joinpath(ROOT, "src", "Parameters.jl"))
isdefined(Main, :JSONUtils) || include(joinpath(ROOT, "src", "JSON_utils.jl"))
isdefined(Main, :Visibility) || include(joinpath(ROOT, "src", "Visibility.jl"))
isdefined(Main, :CameraSim) || include(joinpath(ROOT, "src", "Camera_sim.jl"))

using .Types, .Constants, .Parameters
const C = CameraSim                    # acceso corto a las funciones internas

@testset "Camera" begin

    @testset "RA/Dec <-> vector" begin
        for (ra, dec) in ((0.0, 0.0), (123.4, -56.7), (359.0, 89.0))
            @test collect(C.vec_to_radec(C.radec_to_vec(ra, dec))) ≈ [ra, dec]
        end
    end

    @testset "Intrínsecos" begin
        b = Dict("resolution_x" => 1024, "resolution_y" => 768, "fx_px" => 2000.0, "fy_px" => 2000.0)
        cam = C.camera_intrinsics(b)
        @test (cam.u0_px, cam.v0_px, cam.skew_px) == (512.5, 384.5, 0.0)     # centro y skew por defecto
        @test C.camera_intrinsics(merge(b, Dict("u0_px" => nothing))).u0_px == 512.5   # null = centro
        @test C.camera_intrinsics(merge(b, Dict("u0_px" => 500.0))).u0_px == 500.0
        @test_throws ErrorException C.camera_intrinsics(Dict("resolution_x" => 1024, "resolution_y" => 768, "fx_px" => 2000.0))
        @test_throws ErrorException C.camera_intrinsics(merge(b, Dict("fy_px" => -1.0)))
        @test_throws ErrorException C.camera_intrinsics(merge(b, Dict("resolution_x" => 10.5)))

        # FOV del sensor: con el punto principal centrado, 2 atan(N/2f); 27° con f = 512/tan(13.5°)
        f27 = 512 / tand(13.5)
        fx, fy = C.sensor_fov_deg(C.CameraIntrinsics(1024, 1024, f27, f27, 512.5, 512.5, 0.0))
        @test fx ≈ 27.0 && fy ≈ 27.0
        @test C.sensor_fov_deg(cam)[2] ≈ 2atand(384 / 2000)                   # vertical, 768 px
        # Cono de prefiltro: esquina del sensor (√2 · 512 px de un sensor cuadrado) por el margen
        cam27 = C.CameraIntrinsics(1024, 1024, f27, f27, 512.5, 512.5, 0.0)
        @test C.prefilter_cone_deg(cam27) ≈ 2 * C.FOV_PREFILTER_MARGIN * atand(sqrt(2) * 512 / f27)
    end

    @testset "Proyección pinhole" begin
        # Imagen de 1001 × 1001: centro en el píxel 501; una dirección con tan α = 100 / f cae 100 px más allá
        nx = ny = 1001
        f = 0.5 * nx / tand(10.0)                        # focal en píxeles (FOV de 20°)
        cam = C.CameraIntrinsics(nx, ny, f, f, 501.0, 501.0, 0.0)
        t = 100 / f
        dirs = [SVector(0.0, 0, 1), SVector(t, 0, 1), SVector(0, t, 1), SVector(0.0, 0, -1)]
        radec = [C.vec_to_radec(normalize(d)) for d in dirs]
        x = zeros(Int, 4); y = zeros(Int, 4)

        # Cámara alineada con ECI: x_c = x, y_c = y (abajo en la imagen), boresight = z
        C.radec_to_pixels!(x, y, first.(radec), last.(radec), SMatrix{3,3,Float64,9}(I), cam)
        @test (x[1], y[1]) == (501, 501)                 # boresight
        @test (x[2], y[2]) == (601, 501)                 # +x_c: a la derecha
        @test (x[3], y[3]) == (501, 601)                 # +y_c: hacia abajo
        @test x[4] == C.OFF_IMAGE                        # detrás de la cámara

        # Punto principal desplazado (+30, -20 px): toda la imagen se desplaza lo mismo
        cam_pp = C.CameraIntrinsics(nx, ny, f, f, 531.0, 481.0, 0.0)
        C.radec_to_pixels!(x, y, first.(radec), last.(radec), SMatrix{3,3,Float64,9}(I), cam_pp)
        @test (x[1], y[1]) == (531, 481) && (x[2], y[2]) == (631, 481)

        # Focales distintas y skew: u = f_x x' + α y' + u0, v = f_y y' + v0
        cam_k = C.CameraIntrinsics(nx, ny, f, 2f, 501.0, 501.0, 50.0)
        C.radec_to_pixels!(x, y, first.(radec), last.(radec), SMatrix{3,3,Float64,9}(I), cam_k)
        @test (x[3], y[3]) == (501 + round(Int, 50 * t), 701)    # y' = t: 200 px abajo y α t a la derecha

        # Cámara girada con el boresight hacia +x ECI (filas de C_ci = ejes cámara en ECI)
        C_ci = @SMatrix [0.0 1.0 0.0; 0.0 0.0 1.0; 1.0 0.0 0.0]
        @test C.boresight_eci(C_ci) == SVector(1.0, 0, 0)
        xb = zeros(Int, 1); yb = zeros(Int, 1)
        C.radec_to_pixels!(xb, yb, [0.0], [0.0], C_ci, cam)
        @test (xb[1], yb[1]) == (501, 501)
    end

    @testset "Distorsión de Brown-Conrady" begin
        cam0 = C.CameraIntrinsics(1001, 1001, 1000.0, 1000.0, 501.0, 501.0, 0.0)
        cam_k1 = C.CameraIntrinsics(1001, 1001, 1000.0, 1000.0, 501.0, 501.0, 0.0, 0.1, 0.0, 0.0, 0.0, 0.0)
        cam_p1 = C.CameraIntrinsics(1001, 1001, 1000.0, 1000.0, 501.0, 501.0, 0.0, 0.0, 0.0, 0.0, 0.01, 0.0)
        cam_p2 = C.CameraIntrinsics(1001, 1001, 1000.0, 1000.0, 501.0, 501.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.01)

        # Sin coeficientes no cambia nada; radial: x_d = x (1 + k1 r²) = 0.2 · 1.004
        @test C.distort(cam0, 0.2, -0.1) == (0.2, -0.1)
        @test all(C.distort(cam_k1, 0.2, 0.0) .≈ (0.2008, 0.0))
        # Tangenciales en (0.1, 0.1), r² = 0.02: p1 da (+2 p1 x y, + p1 (r² + 2y²)), p2 al revés
        @test all(C.distort(cam_p1, 0.1, 0.1) .≈ (0.1002, 0.1004))
        @test all(C.distort(cam_p2, 0.1, 0.1) .≈ (0.1004, 0.1002))
        # La inversa recupera el punto
        cam_all = C.CameraIntrinsics(1001, 1001, 1000.0, 1000.0, 501.0, 501.0, 0.0, -0.2, 0.05, 0.0, 0.001, -0.002)
        @test all(C.undistort(cam_all, C.distort(cam_all, 0.25, -0.15)...) .≈ (0.25, -0.15))

        # En píxeles: con k1 = 0.1 la dirección x' = 0.2 cae en u = 1000 · 0.2008 + 501 = 701.8 -> 702
        d = normalize(SVector(0.2, 0.0, 1.0)); ra, dec = C.vec_to_radec(d)
        x = zeros(Int, 1); y = zeros(Int, 1)
        C.radec_to_pixels!(x, y, [ra], [dec], SMatrix{3,3,Float64,9}(I), cam0)
        @test x[1] == 701
        C.radec_to_pixels!(x, y, [ra], [dec], SMatrix{3,3,Float64,9}(I), cam_k1)
        @test (x[1], y[1]) == (702, 501)

        # Fuera del dominio de validez (k1 = -0.5: d(r R)/dr = 1 - 1.5 r² < 0 para r = 1) no hay imagen
        cam_fold = C.CameraIntrinsics(1001, 1001, 1000.0, 1000.0, 501.0, 501.0, 0.0, -0.5, 0.0, 0.0, 0.0, 0.0)
        d = normalize(SVector(1.0, 0.0, 1.0)); ra, dec = C.vec_to_radec(d)
        C.radec_to_pixels!(x, y, [ra], [dec], SMatrix{3,3,Float64,9}(I), cam_fold)
        @test x[1] == C.OFF_IMAGE

        # Barril (k1 < 0): la esquina del sensor ve más lejos, así que el cono de prefiltro crece
        cam_barrel = C.CameraIntrinsics(1001, 1001, 1000.0, 1000.0, 501.0, 501.0, 0.0, -0.2, 0.0, 0.0, 0.0, 0.0)
        @test C.prefilter_cone_deg(cam_barrel) > C.prefilter_cone_deg(cam0)

        # Lectura del bloque: coeficientes que faltan = 0; clave desconocida = error
        b = Dict("resolution_x" => 1024, "resolution_y" => 1024, "fx_px" => 2000.0, "fy_px" => 2000.0,
                 "distortion" => Dict("k1" => -0.1, "p2" => 0.001))
        cam = C.camera_intrinsics(b)
        @test (cam.k1, cam.k2, cam.k3, cam.p1, cam.p2) == (-0.1, 0.0, 0.0, 0.0, 0.001)
        @test_throws ErrorException C.camera_intrinsics(merge(b, Dict("distortion" => Dict("k4" => 0.1))))
    end

    @testset "Selección por sensor (FOV rectangular)" begin
        # Sensor 1001 × 1001 con FOV de 20° (semiángulo 10°). Una estrella cerca de la esquina,
        # a 12.6° del boresight, entra (fuera del antiguo cono de 10°); otra a 11° en x, no
        nx = ny = 1001
        f = 0.5 * nx / tand(10.0)
        cam = C.CameraIntrinsics(nx, ny, f, f, 501.0, 501.0, 0.0)
        corner = normalize(SVector(450 / f, 450 / f, 1.0))       # 450 px en x e y: dentro del sensor
        outside = normalize(SVector(tand(11.0), 0.0, 1.0))       # 11° en x: fuera del sensor
        radec = [C.vec_to_radec(corner), C.vec_to_radec(outside)]
        stars = DataFrame(ra = first.(radec), dec = last.(radec), mag = [5.0, 5.0])
        config = (intrinsics = cam, mag0 = 8.0, flux0 = 20000.0)
        kept, render = C.sources_in_view(stars, SMatrix{3,3,Float64,9}(I), config)
        @test acosd(corner[3]) > 10                               # fuera del antiguo cono
        @test nrow(kept) == 1 && (render.x[1], render.y[1]) == (951, 951)
        @test C.in_sensor(1, 1001, cam) && !C.in_sensor(0, 500, cam) && !C.in_sensor(C.OFF_IMAGE, 500, cam)
    end

    @testset "PSF gaussiana y flujo" begin
        # Núcleo normalizado; a FWHM/2 = 2 px del centro vale la mitad del máximo
        K, rx, ry = C.gaussian_kernel(4.0, 4.0)
        @test sum(K) ≈ 1 && rx == ry
        @test K[ry + 1, rx + 3] / K[ry + 1, rx + 1] ≈ 0.5

        # Elíptica (FWHM 4 px en x y 8 px en y): mitad del máximo a 2 px en x y a 4 px en y
        K, rx, ry = C.gaussian_kernel(4.0, 8.0)
        @test size(K) == (2ry + 1, 2rx + 1) && ry > rx
        @test K[ry + 1, rx + 3] / K[ry + 1, rx + 1] ≈ 0.5
        @test K[ry + 5, rx + 1] / K[ry + 1, rx + 1] ≈ 0.5

        # Una fuente en el centro de la imagen conserva todo su flujo (FWHM = f · fwhm = 3 px)
        img = zeros(101, 101)
        cam = C.CameraIntrinsics(101, 101, 1000.0, 1000.0, 51.0, 51.0, 0.0)
        C.render_psf_gaussian!(img, (x = [51], y = [51], flux = [1000.0]), cam, rad2deg(3 / 1000))
        @test sum(img) ≈ 1000.0

        # 5 magnitudes más débil = 100 veces menos flujo
        @test C.mag_to_flux(13.0, 8.0, 20000.0) ≈ 200.0
    end

    @testset "Cono del FOV" begin
        # Boresight +x y FOV de 20°: una estrella a 0° entra y otra a 15° (> 10°) no
        stars = DataFrame(ra = [0.0, 0.0], dec = [0.0, 15.0], mag = [5.0, 5.0])
        kept = C.filter_cone(stars, SVector(1.0, 0, 0), 20.0)
        @test nrow(kept) == 1 && kept.dec[1] == 0.0
    end

    @testset "Magnitud límite de los RSOs" begin
        # Dos objetivos visibles con V = 9 y V = 11 y límite de 10: solo se detecta el primero;
        # con límite de 12, los dos (el mismo corte que a las estrellas del catálogo)
        traj(r) = TrajectoryData([r], [SVector(0.0, 0.0, 0.0)], [0.0])
        names = [:obj_a, :obj_b]
        trajs = [traj(SVector(8000.0, 0.0, 0.0)), traj(SVector(0.0, 8000.0, 0.0))]
        phot = Dict((:obs, :obj_a) => (is_visible = [true], Vmag = [9.0]),
                    (:obs, :obj_b) => (is_visible = [true], Vmag = [11.0]))
        r_obs = SVector(7000.0, 0.0, 0.0)
        cat = C.build_debris_catalog(names, trajs, phot, :obs, r_obs, 1, 10.0)
        @test cat.obj_name == [:obj_a] && cat.mag == [9.0]
        @test nrow(C.build_debris_catalog(names, trajs, phot, :obs, r_obs, 1, 12.0)) == 2
    end

    @testset "Exclusión solar" begin
        # Lectura: 30° vale; 180° y la clave ausente dan error
        @test C.sun_exclusion_deg(Dict("sun_exclusion_deg" => 30.0)) == 30.0
        @test_throws ErrorException C.sun_exclusion_deg(Dict("sun_exclusion_deg" => 180.0))
        @test_throws ErrorException C.sun_exclusion_deg(Dict{String,Any}())

        # Eje óptico en +z ECI (C_ci = I), observador en +z (la Tierra queda detrás) y exclusión
        # de 30°: el Sol a 20° deslumbra y a 40° no; la Tierra, a 180° del eje óptico, no sale
        cam = C.CameraIntrinsics(1024, 1024, 2132.6334822862937, 2132.6334822862937, 512.5, 512.5, 0.0)
        config = (sun_exclusion_deg = 30.0, intrinsics = cam)
        rays = C.earth_coverage_rays(cam)
        Id = Matrix{Float64}(I, 3, 3)
        r_obs = SVector(0.0, 0.0, 7000.0)
        st = C.frame_conditions(Id, r_obs, SVector(sind(20), 0.0, cosd(20)), config, rays)
        @test st.is_sun_blinded && st.sun_angle_deg ≈ 20.0
        st = C.frame_conditions(Id, r_obs, SVector(sind(40), 0.0, cosd(40)), config, rays)
        @test !st.is_sun_blinded && st.sun_angle_deg ≈ 40.0
        @test !st.is_earth_in_view && st.earth_fraction == 0.0
    end

    @testset "Rayos para buscar la Tierra" begin
        # Cámara de 8 × 6 px con distorsión: malla de 64 × 64 rayos y 2·8 + 2·4 = 24 píxeles de borde
        cam = C.CameraIntrinsics(8, 6, 10.0, 10.0, 4.5, 3.5, 0.0, 0.1, 0.0, 0.0, 0.0, 0.0)
        rays = C.earth_coverage_rays(cam)
        @test length(rays.grid) == 64^2 && length(rays.border) == 24
        @test all(ray -> norm(ray) ≈ 1, rays.grid) && rays.border[1] ≈ C.camera_rays(cam)[1, 1]
        # Volver a proyectar el rayo del píxel (8, 6) da ese píxel: 10 x'' + 4,5 = 8 y 10 y'' + 3,5 = 6
        ray = C.camera_ray(cam, 8, 6)
        @test all(C.distort(cam, ray[1] / ray[3], ray[2] / ray[3]) .≈ (0.35, 0.25))
    end

    @testset "Tierra en la imagen" begin
        cam = C.CameraIntrinsics(1024, 1024, 2132.6334822862937, 2132.6334822862937, 512.5, 512.5, 0.0)
        rays = C.earth_coverage_rays(cam)
        R_atm = R_EARTH + EARTH_ATMOSPHERE_ALTITUDE_KM
        C_nadir = [1.0 0 0; 0 -1 0; 0 0 -1]       # eje óptico en -z (filas x_c = +x, y_c = -y, z_c = -z; det = +1)

        # Desde 7000 km del centro, mirando al nadir, la Tierra (ρ⊕ = 67,7°) llena la imagen: toda
        # de día con el Sol detrás del observador y toda de noche con el Sol detrás de la Tierra
        r_leo = SVector(0.0, 0, 7000.0)
        e = C.earth_coverage(C_nadir, r_leo, SVector(0.0, 0, 1), cam, rays)
        @test e.is_earth_in_view && e.earth_fraction == 1.0 && e.earth_daylight_fraction == 1.0
        @test C.earth_coverage(C_nadir, r_leo, SVector(0.0, 0, -1), cam, rays).earth_daylight_fraction == 0.0

        # Desde lejos, un disco de f tan ρ⊕ = 300 px de radio en el centro: fracción π·300²/1024² ≈ 0,270;
        # con el Sol en +x, la mitad de día (la malla es simétrica respecto a x = 0)
        r_far = SVector(0.0, 0, R_atm / sin(atan(300 / cam.fx_px)))
        e = C.earth_coverage(C_nadir, r_far, SVector(1.0, 0, 0), cam, rays)
        @test e.is_earth_in_view
        @test e.earth_fraction ≈ π * 300^2 / 1024^2 atol = 0.005
        @test e.earth_daylight_fraction ≈ e.earth_fraction / 2

        # Disco de 5 px de radio centrado fuera de la esquina, en el píxel (-2, -2): no lo toca ningún
        # rayo de la malla (el primero está en (8,5; 8,5)), pero sí el borde del sensor
        d = normalize(SVector((-2 - 512.5) / cam.fx_px, (-2 - 512.5) / cam.fy_px, 1.0))   # C_ci = I: ejes cámara = ECI
        r_corner = -(R_atm / sin(5 / cam.fx_px)) * d           # la Tierra queda en la dirección d
        e = C.earth_coverage(Matrix{Float64}(I, 3, 3), r_corner, SVector(1.0, 0, 0), cam, rays)
        @test e.is_earth_in_view && e.earth_fraction == 0.0

        # Estrellas cerca del polo sur (-z): las tapa la Tierra vista desde +z; mirando al otro lado
        # desde -z la Tierra queda detrás y el campo se devuelve sin copiar
        field = (stars = DataFrame(ra = [0.0, 90.0], dec = [-89.0, -88.0], mag = [5.0, 6.0]),
                 render = (x = [1, 2], y = [3, 4], flux = [1.0, 2.0]))
        hidden = C.hide_stars_behind_earth(field, r_leo, C_nadir, cam)
        @test nrow(hidden.stars) == 0 && isempty(hidden.render.x)
        @test C.hide_stars_behind_earth(field, SVector(0.0, 0, -7000.0), C_nadir, cam) === field
    end

    @testset "Ruido con semilla" begin
        u = SVector(0.0, 0, 1)
        @test C.perturb_los(Xoshiro(1), u, 1e-4) == C.perturb_los(Xoshiro(1), u, 1e-4) != u
        @test C.perturb_los(Xoshiro(1), u, 0.0) == u                 # σ = 0: sin error

        # Misma semilla, misma imagen; otra semilla, otra. Media 100 y varianza 100 + 5² = 125
        function noisy_image(seed)
            rng, noisy = Xoshiro(seed), fill(100.0, 200, 200)
            C.add_poisson_noise!(rng, noisy)
            C.add_read_noise!(rng, noisy, 5.0)
            return noisy
        end
        img = noisy_image(1)
        @test noisy_image(1) == img && noisy_image(2) != img
        @test mean(img) ≈ 100 rtol = 0.01
        @test var(img) ≈ 125 rtol = 0.05
    end

    @testset "Brillo de la Tierra" begin
        # Factor de Lambert: Sol en la normal (1), a 60° (0,5) y en el lado de noche (0)
        P = SVector(0.0, 0, R_EARTH)
        @test C.earth_lambert_factor(P, SVector(0.0, 0, 1)) ≈ 1.0
        @test C.earth_lambert_factor(P, SVector(sind(60), 0, cosd(60))) ≈ 0.5
        @test C.earth_lambert_factor(P, SVector(0.0, 0, -1)) == 0.0

        # Magnitud de un píxel: con Ω = 1e-6 π / A y el Sol en la normal, F_pix / F☉ = 1e-6, 15 mag
        # más débil que el Sol; con cos θ☉ = 0,01, 5 mag más; de noche no hay luz
        Ω = 1e-6π / EARTH_ALBEDO
        @test C.earth_pixel_vmag(1.0, Ω) ≈ SUN_VMAG + 15
        @test C.earth_pixel_vmag(0.01, Ω) ≈ SUN_VMAG + 20
        @test C.earth_pixel_vmag(0.0, Ω) == Inf

        # Rayos de una cámara de 65 × 65 px con el punto principal en el píxel 33: el central es el eje
        # óptico y el de la esquina (1, 1) va hacia [(1 - 33)/f, (1 - 33)/f, 1]
        f = 2132.6334822862937
        cam = C.CameraIntrinsics(65, 65, f, f, 33.0, 33.0, 0.0)
        rays = C.camera_rays(cam)
        @test size(rays) == (65, 65)
        @test rays[33, 33] ≈ SVector(0.0, 0, 1)
        @test rays[1, 1] ≈ normalize(SVector(-32 / f, -32 / f, 1.0))

        # Desde 7000 km mirando al nadir con el Sol detrás del observador: el píxel central ve el punto
        # subsolar (Lambert = 1) con Ω = 1/f², V = V☉ - 2,5 log10(A / (π f²)) ≈ -7,6; el de la esquina,
        # más oblicuo, recibe menos. Con el Sol detrás de la Tierra, todo es de noche y no se suma nada
        config = (intrinsics = cam, mag0 = 8.0, flux0 = 20_000.0)
        C_nadir = SMatrix{3,3,Float64,9}(1.0, 0, 0, 0, -1, 0, 0, 0, -1)
        r_leo = SVector(0.0, 0, 7000.0)
        img = zeros(65, 65)
        C.paint_earth!(img, rays, C_nadir, r_leo, SVector(0.0, 0, 1), config)
        V_center = SUN_VMAG - 2.5 * log10(EARTH_ALBEDO / (π * f^2))
        @test img[33, 33] ≈ 20_000.0 * 10^(-0.4 * (V_center - 8.0))
        @test 0 < img[1, 1] < img[33, 33]
        img_night = zeros(65, 65)
        C.paint_earth!(img_night, rays, C_nadir, r_leo, SVector(0.0, 0, -1), config)
        @test all(iszero, img_night)
        @test_throws ErrorException C.paint_earth!(zeros(10, 10), rays, C_nadir, r_leo, SVector(0.0, 0, 1), config)
    end
end
