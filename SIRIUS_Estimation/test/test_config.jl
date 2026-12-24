# =============================================================================
# test_config.jl
#
# Pruebas de la lectura de kalman_config.json con un JSON escrito a mano: tipos
# y valores de KalmanConfig, claves con la unidad en el nombre y errores.
# =============================================================================

using Test
using Dates
using SIRIUS_Estimation.Config

const CONFIG_JSON = """
{
    "obs_dir_prefix": "obs_", "state_file": "state_measurements.csv",
    "los_file": "los_measurements.csv", "rso_truth_file": "rso_states.csv",
    "load_truth": true, "target": "target", "vmag_limit": 10,
    "observers": ["cam1", "cam2"], "init_epoch": "2000-01-01T11:59:28",
    "orbit_state_type": "modified_equinoctial",
    "ukf_alpha": 0.01, "ukf_beta": 2.0, "ukf_kappa": 0,
    "initial_position_sigma_km": [100, 100, 100], "initial_velocity_sigma_km_s": [0.1, 0.1, 0.1],
    "navigation_error_type": "propagated",
    "observer_position_sigma_km": [0.015, 0.015, 0.015],
    "observer_velocity_sigma_km_s": [0.00002, 0.00002, 0.00002],
    "los_sigma_arcsec": 3600,
    "process_noise_enabled": false, "process_accel_sigma_km_s2": [1e-8, 1e-8, 1e-8],
    "covariance_jitter": 1e-12, "position_threshold_km": 5, "velocity_threshold_m_s": 10,
    "plot_results": false, "save_detailed_csv": true, "save_summary_csv": true
}
"""

@testset "Config" begin
    @test arcsec_to_rad(3600.0) ≈ deg2rad(1.0)

    mktempdir() do dir
        path = joinpath(dir, "kalman_config.json")
        write(path, CONFIG_JSON)
        cfg = load_kalman_config(path)

        @test cfg isa KalmanConfig
        @test cfg.vmag_limit === 10.0                   # entero del JSON pasado a Float64
        @test cfg.ukf_kappa === 0.0
        @test cfg.observers == ["cam1", "cam2"]
        @test cfg.init_epoch == DateTime(2000, 1, 1, 11, 59, 28)
        @test cfg.orbit_state_type == "modified_equinoctial"
        @test cfg.initial_position_sigma_km == [100.0, 100.0, 100.0]
        @test cfg.navigation_error_type == "propagated"
        @test cfg.observer_velocity_sigma_km_s == [2e-5, 2e-5, 2e-5]
        @test cfg.position_threshold_km == 5.0
        @test cfg.velocity_threshold_m_s == 10.0
        @test !cfg.process_noise_enabled && !cfg.plot_results

        write(path, replace(CONFIG_JSON, "\"vmag_limit\": 10," => ""))
        @test_throws KeyError load_kalman_config(path)
        write(path, replace(CONFIG_JSON, "\"propagated\"" => "\"gps\""))
        @test_throws ErrorException load_kalman_config(path)           # tipo de error de navegación no admitido
        @test_throws ErrorException load_kalman_config(joinpath(dir, "no.json"))
    end
end
