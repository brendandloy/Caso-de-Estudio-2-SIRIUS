# Changelog

Cambios relevantes de SIRIUS en el Caso de Estudio 2. Formato basado en [Keep a Changelog](https://keepachangelog.com/es-ES/1.1.0/); lo más reciente, arriba.

## [Sin publicar]

### 2026-12-24 (Monte Carlo con la configuración actual)
#### Cambiado
- Resultados del Monte Carlo en `SIRIUS_Estimation/README.md` y su gráfica, repetidos con el código actual: estado en equinocciales y ruido con `noise_seed`. El filtro converge en 79 de 80 ejecuciones y el RMS de posición va de 1009 m con dos cámaras a 346 m con cinco. Los anteriores eran con posición y velocidad y otros ruidos.

### 2026-12-24 (limpieza del código, bloque 4)
#### Añadido
- Docstring o comentario en las funciones y tipos que no tenían (consultables con `?nombre`), y cabecera en todos los módulos.
- `test/test_config.jl` y `test/test_simulation.jl`: pruebas de la lectura del escenario y de una simulación completa, con el escenario pequeño `test/mini_spec.json`. `test/test_json_utils.jl` comprueba ahora todos los lectores del JSON.

#### Cambiado
- Docstrings de SIRIUS y SIRIUS_Estimation más cortos (casi la mitad de líneas), con el estilo del manual de Julia: qué hace la función en una frase, los detalles del modelo y sus unidades, y sin apartados vacíos.
- En el código, los apuntes de la asignatura y los informes se citan por autor y título, no por su número de tema.
- `scripts/compare_dcm_to_quat.jl`: la columna `err_t6_max_rad` pasa a `err_classic_max_rad`.
- El error de un JSON mal escrito está entero en inglés, como los demás.

### 2026-12-24 (limpieza del código, bloque 3)
#### Cambiado
- Variables internas con nombres completos en lugar de abreviaturas, y funciones y tipos con nombres que dicen lo que hacen. Los que se usan desde otros archivos o desde la terminal:

  | Antes | Ahora |
  |---|---|
  | `generate_debris`, `DebrisModel` | `generate_target_model`, `TargetModel` |
  | `calculateNormals` | `facet_normals` |
  | `losECI` | `has_line_of_sight` |
  | `θ_g`, `theta0_from_utc` | `earth_rotation_angle`, `initial_earth_rotation_angle` |
  | `load_coefs_n4` | `load_gravity_coefficients` |
  | `gs_positions` | `ground_station_positions_eci` |
  | `nav_err!`, `gnss_nav_err!` | `add_propagated_nav_error!`, `add_gnss_nav_error!` |
  | `err_meas!`, `perturb_los` | `add_los_measurements!`, `add_los_noise` |
  | `sources_in_view`, `debris_in_view` | `light_sources_in_view`, `targets_in_view` |
  | `build_debris_catalog`, `log_debris!` | `detected_targets_table`, `log_target_pixels!` |
  | `prepare_render_dict`, `prefilter_box` | `compute_pixels_and_flux`, `filter_declination_band` |
  | `getnum`, `getvec`, `getunit`, `getint`, `getreq`, `getopt`, `todict` | `get_number`, `get_vector`, `get_unit_vector`, `get_integer`, `get_required`, `get_optional`, `to_dict` |
  | `triangulate_rso_position`, `compute_module` | `triangulate_target_position`, `error_magnitudes` |
- El objeto observado se llama siempre `target` y quien lo observa, `observer`, en el código, el JSON y los CSV (antes había `objective`, `obj`, `debris` y `rso`, y `obs`). `r_obs` y `v_obs` se quedan, porque son símbolos de las ecuaciones.
- Claves del JSON. Una spec con las claves antiguas da error hasta que se cambian:

  | Archivo | Antes | Ahora |
  |---|---|---|
  | Spec | `objectives`; `objective` (en `tracking`) | `targets`; `target` |
  | Spec | `Duration_hours`, `Data_time_step_seconds` | `duration_hours`, `time_step_s` |
  | Spec | `Vmag_lim`, `sigma_read_noise` | `vmag_limit`, `read_noise_sigma` |
  | `kalman_config.json` | `target_rso`, `filter_observers`, `max_vmag`, `init_date` | `target`, `observers`, `vmag_limit`, `init_epoch` |
  | `kalman_config.json` | `accuracy_threshold_km`, `velocity_threshold_ms` | `position_threshold_km`, `velocity_threshold_m_s` |
  | `mc_config.json` | `ukf_base_config`, `ukf_overrides`, `make_plots` | `kalman_config`, `kalman_overrides`, `plot_results` |

- Los objetivos de las specs de ejemplo se llaman `target…` en lugar de `deb…` o `rso_…`. Las que tienen `seed` conservan las mismas formas y actitudes. En `ejemplo_kalman.json` cambia el orden de los objetivos y, con él, el ruido de cada medida.
- Carpeta de resultados. Los datos son los mismos; cambian los nombres:

  | Antes | Ahora |
  |---|---|
  | `config/generated/<spec>.json` | `run_config.json`, en la carpeta de resultados |
  | `rso_states.csv` | `target_states.csv` |
  | `obs_cam1/` | `observers/cam1/` |
  | `state_measurements.csv` | `observer_states.csv` |
  | `debris_positions.csv` | `target_pixels.csv` |
  | `observed_star_catalog.csv` | `star_pixels.csv` |
  | `18.0.png` | `images/frame_0010_t18.0s.png` |
  | `kalman/position_module*`, `velocity_module*` | `kalman/position_error*`, `velocity_error*` |

- Columnas de los CSV con la unidad en el nombre: `t` → `t_s`, `r_x_true` → `r_x_km_true`, `v_x_true` → `v_x_km_s_true`, `rho_eci_x_true` → `rho_eci_x_km_true`; además, `dir_x_*` → `los_eci_x_*`, `Vmag` → `vmag` y `x`, `y` → `x_pix`, `y_pix`. Los objetivos y observadores se llaman como en la spec, sin `obj_` ni `obs_`. Todos los CSV usan `;` y punto decimal (`frame_status.csv` y las estrellas usaban `,`, y la magnitud de `debris_positions.csv`, coma decimal). `target_pixels.csv` y, con actitud variable, `star_pixels.csv` tienen además la columna `t_s`.
- En `los_measurements.csv` y `relative_vectors.csv`, los objetivos van en orden alfabético.
- Las gráficas del filtro se guardan en `kalman/figures/`, por temas, y las del Monte Carlo en `figures/`; todas en PNG y en PDF.

#### Eliminado

- La carpeta `config/generated/`, que ya no se usa. Si está en tu copia, se puede borrar.
- `obs_dir_prefix`, `state_file`, `los_file` y `rso_truth_file` de `kalman_config.json`: los nombres de los archivos los fija SIRIUS (`src/Result_files.jl`).

### 2026-12-24 (limpieza del código, bloque 2)
#### Cambiado
- Las pruebas y `scripts/generate_config.jl` cargan el paquete entero con `using SIRIUS`, en lugar de incluir a mano los archivos de `src/` que necesitaban. Se ejecutan igual que antes.
- Funciones repetidas en varios módulos, ahora escritas una sola vez: `read_json` y `deep_merge!` en `JSONUtils` (las usan el generador y el Monte Carlo), `elementary_dcm`, `angle_between_deg` y `boresight_eci` en `Transformations`, y `kepler_to_cartesian`, que admite también los elementos en un diccionario. En las formaciones de Clohessy-Wiltshire, los elementos del JSON generado pueden cambiar en la última cifra decimal por el redondeo.
- `src/Camera_sim.jl` (unas 1.500 líneas) dividido en la carpeta `src/Camera/`: `Camera_sim.jl` (el bucle de la simulación), `Intrinsics.jl`, `Projection.jl`, `Stars.jl`, `Earth.jl`, `Image.jl` y `Measurements.jl`. El módulo sigue siendo `CameraSim` y sus funciones son las mismas.
- `src/Environment.jl` dividido en cuatro módulos según lo que hace cada función: `Config` (leer el JSON completo), `Ephemeris` (Sol y estaciones de tierra), `NavigationError` (semillas del ruido y error de navegación) y `Outputs` (tablas y CSV). El módulo `Environment` ya no existe. Sus pruebas se reparten en `test_navigation_error.jl` y `test_outputs.jl`.
- Funciones largas divididas en pasos con nombre: `propagate` y `accel_earth_perturbations` en el propagador, `camera_sim!` en la cámara, y `run_filter`, `compute_dop`, `parse_los_file` y `run_montecarlo` en `SIRIUS_Estimation`. Las órbitas solo cambian en el redondeo: menos de 10⁻⁸ km (centésimas de milímetro) en posición.
- Los pasos del integrador orbital (inicial, mínimo y máximo) son ahora parámetros en `Parameters.jl` (`PROPAGATOR_*_STEP_S`), comunes a la simulación y al filtro.

#### Eliminado
- Código sin uso de la cámara: los límites en ascensión recta del primer filtro de estrellas, el gradiente del fondo del cielo, la opción de recortar a cero el ruido de lectura y `star_frame`, que repetía `sources_in_view`. Los resultados no cambian.
- `elements_to_rv`, `Rz` y `load_json_dict`, que repetían `kepler_to_cartesian`, `elementary_dcm` y `read_json`.

### 2026-12-24 (limpieza del código, bloque 1)
#### Añadido
- `docs/pendientes.md`: todo lo que falta por hacer y las posibles ampliaciones, con el motivo y por dónde empezar.

#### Cambiado
- `config/generated/` ya no se sube a git: 12 de sus 13 JSON eran de versiones anteriores y daban error al simularlos directamente. `main.jl` los sigue creando en cada ejecución.
- Simulaciones largas mucho más rápidas, con los mismos resultados: las direcciones de los píxeles con las que se busca la Tierra en la imagen se calculan una vez por cámara y no en cada instante (`?earth_coverage_rays`).
- El Monte Carlo fija el ruido de cada repetición con `noise_seed`, en lugar de con la semilla global de Julia. Las cifras de un Monte Carlo con la misma `base_seed` no coinciden con las de versiones anteriores, porque los números aleatorios son otros.
- `SIRIUS_Estimation/Manifest.toml` al día con las dependencias: desaparece el aviso de Julia al arrancar.

#### Corregido
- La misma spec con la misma `seed` da ahora las mismas imágenes y medidas. Antes, el error de navegación, el de las medidas LOS y el ruido de la imagen cambiaban en cada ejecución. Su semilla, `noise_seed`, sale de la de la spec y se guarda en el JSON completo; cada observador tiene una serie aleatoria propia para cada tipo de ruido (`?observer_noise_rngs`). Los valores verdaderos no cambian.

### 2026-12-24 (documentación)
#### Añadido
- Carpeta `docs/`, con la documentación que antes estaba en el README, por temas: `uso.md`, `configuracion.md`, `arquitectura.md` (esquemas de los pasos de una simulación y de las conexiones entre módulos), `modelos.md` y `validacion.md`, con figuras en `docs/images/`.
- `docs/referencias.md`: fuentes de los modelos, con enlaces. Los apuntes de la asignatura se citan por su título y no por su número de tema.
- `SIRIUS_Estimation/README.md`: uso, configuración, modelo y resultados del filtro de Kalman y del Monte Carlo.

#### Cambiado
- El README queda como puerta de entrada: contexto, objetivos con lo que falta de cada uno, instalación, un ejemplo, enlaces, y esquema y estructura por carpetas. Las entradas anteriores de este archivo que remiten al README se refieren a su versión de entonces.

#### Eliminado
- La lista de casos de cada archivo de pruebas (están en `test/`) y las comparaciones con versiones anteriores del código que repetían este archivo.

### 2026-12-23 (error de navegación)
#### Añadido
- Clave `navigation_error_type` en el bloque `scenario` de las specs: tipo de error de navegación de los observadores, `"propagated"` (el valor por defecto y el comportamiento de siempre: un error inicial que se propaga y crece) o `"gnss"` (un error independiente en cada instante, que no crece, como con un receptor GNSS; `gnss_nav_err!`). Solo se aplica con `navigation_error_flag: true`.
- Claves obligatorias `navigation_error_type` y `observer_velocity_sigma_km_s` en `kalman_config.json`: el filtro supone el mismo tipo de error de navegación que la simulación. Con `"propagated"` (el valor por defecto), la incertidumbre de cada observador se propaga con su órbita y crece (`SIRIUS_Estimation.ObserverErrors`); con `"gnss"` es constante, como hasta ahora.

#### Cambiado
- El error de navegación se añade en `propagate_scenario` (antes, en `run_simulation`). Con `"propagated"` los resultados no cambian. Los JSON completos de `config/generated/` anteriores no tienen la clave nueva: hay que volver a generarlos (al ejecutar la spec se hace solo).
- Filtro de Kalman con el error `"propagated"`: antes suponía 15 m constantes aunque el error creciera. Con `ejemplo_kalman.json` los resultados cambian menos de 1 m; con `ejemplo_kalman_largo.json` el error tras 6 h sin medidas baja un poco y la covarianza se acerca más al error real, aunque sigue siendo pequeña (ver README). Los `kalman_config.json` propios necesitan las dos claves nuevas.
- `build_single_los_covariance` recibe la covarianza 3×3 del observador (`P_obs`) y `build_measurement_noise_covariance`, las de todos los observadores (`observer_covariances`), en lugar de `observer_position_sigma_km`.

### 2026-12-23 (elementos equinocciales en el filtro)
#### Añadido
- `SIRIUS_Estimation.OrbitStates`: variables con las que se describe el estado orbital, posición y velocidad (`Cartesian`) o elementos equinocciales modificados p, f, g, h, k, L (`ModifiedEquinoctial`), con su conversión desde y hacia cartesianas (`from_cartesian`, `to_cartesian`) y sus ecuaciones de movimiento (`state_derivative`). Las ecuaciones son las de Walker et al. (1985) con su errata de 1986, que corrige dg/dt.
- Clave obligatoria `orbit_state_type` en `kalman_config.json`: variables con las que el filtro estima la órbita, `"modified_equinoctial"` (el valor por defecto) o `"cartesian"` (como hasta ahora). Con equinocciales, la covarianza inicial y el ruido de proceso se convierten con el jacobiano (`covariance_from_cartesian`), y los CSV y las gráficas siguen en posición y velocidad. Con `ejemplo_kalman.json` las dos opciones dan resultados equivalentes; tras 6 h sin medidas, las equinocciales reducen el error (mediana de 20 repeticiones: de 273 a 151 m y de 1,8 a 0,23 m/s) (README, *Validación y resultados*).
- `config/specs/ejemplo_kalman_largo.json`: las cinco cámaras de `ejemplo_kalman.json` siguen a `filter_target` durante 6,4 h (modo `tracking`), con dos pasos separados por 6 h sin medidas, para comparar los dos juegos de variables.

#### Cambiado
- `propagate_state` recibe el juego de variables como primer argumento, `propagate_state(state_type, s, t_current, dt, model)`, y propaga el estado en cartesianas o en equinocciales con el mismo modelo de fuerzas y el mismo integrador. `run_filter` la llama con las variables que diga `orbit_state_type`.
- `ejemplo_kalman.json`: el objetivo `deb_cross` pasa a llamarse `filter_target` (es el objeto cuya órbita estima el filtro), también en `kalman_config.json` y `mc_config.json`. Sus medidas (4,09 × 1,79 × 4,26 m) y la semilla de sus propiedades ópticas quedan escritas en la spec, con los valores que se sorteaban antes, porque el sorteo depende del orden alfabético de los nombres. Las simulaciones anteriores conservan el nombre antiguo en sus CSV: para usarlas con el filtro hay que poner ese nombre en `target_rso`.

#### Corregido
- `build_measurement_time_index`: el orden de las cámaras dentro de cada instante dependía del nombre del objeto, y con él los redondeos del filtro (diferencias de centímetros). Ahora siempre es el alfabético.

### 2026-12-19 (paquete de estimación)
#### Añadido
- `SIRIUS_Estimation/`: paquete aparte para el filtro de Kalman y el Monte Carlo, que dependerá de SIRIUS y leerá sus salidas (SIRIUS no depende de él). De momento solo el esqueleto: `Project.toml` con SIRIUS por ruta, módulo raíz y `test/runtests.jl`. `scripts/Kalman_RSO.jl` y `scripts/MonteCarlo.jl` siguen funcionando como antes mientras se trasladan.
- `SIRIUS_Estimation.Inputs`: estructuras de datos del filtro (`StateTrack`, `LosTrack`, `LosDatum`, `KalmanInputs`, `ValidationData`) y lectores de los CSV de salida de SIRIUS (`load_kalman_inputs` y los lectores de cada archivo), trasladados de `scripts/Kalman_RSO.jl` sin cambiar su comportamiento, con pruebas sobre CSV escritos a mano.
- `SIRIUS_Estimation.UKF`: núcleo del filtro de Kalman unscented (`build_ukf_parameters`, `generate_sigma_points`, `ukf_predict`, `build_measurement_update_matrices`, `ukf_update`), trasladado de `scripts/Kalman_RSO.jl` con las mismas fórmulas. Recibe la dinámica y el modelo de medida como funciones, y α, β, κ y el jitter como números, en lugar de la configuración completa. Las pruebas comprueban que, con dinámica y medida lineales, da lo mismo que el Kalman lineal.
- `SIRIUS_Estimation.Measurements` (`measurement_model`, `build_measurement_vector`, `build_single_los_covariance`, `build_measurement_noise_covariance`) y `SIRIUS_Estimation.Initialization` (`triangulate_rso_position`, `init_state_guess`, `build_initial_covariance`): modelo de medida LOS y arranque del filtro, trasladados de `scripts/Kalman_RSO.jl` con las mismas fórmulas. Reciben los σ y el jitter como argumentos en lugar de la configuración completa, y `init_state_guess` devuelve solo x₀ (P₀ sale de `build_initial_covariance`).
- `SIRIUS_Estimation.Dynamics` (`PropagationModel`, `build_propagation_model`, `propagate_state`, `build_process_noise_covariance`): dinámica del filtro y ruido de proceso, trasladados de `scripts/Kalman_RSO.jl` con las mismas fórmulas. Usan `MU_EARTH`, `theta0_from_utc`, `load_coefs_n4`, `accel_earth_perturbations` y las tolerancias `PROPAGATOR_RELTOL`/`PROPAGATOR_ABSTOL` de SIRIUS en lugar de copias propias.
- `SIRIUS_Estimation/scripts/kalman.jl` y los módulos `Config` (`KalmanConfig`, `load_kalman_config`), `Diagnostics` (errores, σ, DOP y convergencia), `Filter` (`run_filter`), `Outputs` (CSV) y `KalmanRun` (`run_kalman`): el filtro completo en el paquete de estimación, con el mismo algoritmo, los mismos CSV y las mismas 14 gráficas que `scripts/Kalman_RSO.jl`. Las gráficas (módulo `Figures`) se dibujan con CairoMakie en lugar de GLMakie, en PNG y con todos los títulos en español. La carpeta de resultados es obligatoria; la configuración por defecto es `config/kalman_config.json` y la salida, `<resultados>/kalman`.
- `SIRIUS_Estimation/scripts/montecarlo.jl` y los módulos `MonteCarloStats`, `MonteCarloFigures` y `MonteCarloRun` (`run_montecarlo`): el Monte Carlo del filtro en el paquete de estimación, con el mismo proceso, las mismas semillas y las mismas tablas que `scripts/MonteCarlo.jl`. Llama directamente a `run_simulation` de SIRIUS y a `run_kalman`, en lugar de cargar los scripts con `include`, por lo que ignora las claves `sim_script` y `ukf_script` de `mc_config.json`; las gráficas usan CairoMakie.

#### Cambiado
- El filtro de Kalman propaga los puntos sigma con la misma dinámica que la simulación (dos cuerpos más armónicos EGM2008 hasta grado 4), en lugar de solo dos cuerpos, para que no haya error de modelo frente a la verdad. Con `ejemplo_kalman.json`, los errores perpendiculares a la línea de visión al final del arco bajan de unos 160 m (6–7σ) a menos de 20 m (dentro de 1σ), y en el Monte Carlo el RMS de velocidad baja unos 0,4 m/s con 3, 4 y 5 cámaras; el RMS de posición no cambia de forma significativa (ver *Validación y resultados* en el README).
- `Propagator` exporta `load_coefs_n4` y `accel_earth_perturbations`, que también usa `SIRIUS_Estimation`. Su código no cambia.
- `kalman_config.json` y `mc_config.json` pasan de `config/` a `SIRIUS_Estimation/config/`, y son la configuración por defecto de `kalman.jl` y `montecarlo.jl`. En `mc_config.json`, `sim_spec` y `output_root` apuntan ahora a `../../config/specs/ejemplo_kalman.json` y `../../output` (las rutas siguen siendo relativas a su carpeta); los resultados no cambian.
- El lanzador de VS Code del filtro pasa a `SIRIUS_Estimation/scripts/run_kalman_vscode.jl`: activa el entorno del paquete y filtra la carpeta indicada en `results_dir` (por defecto, `output/ejemplo_kalman`).

#### Corregido
- El filtro de Kalman saca puntos sigma nuevos de (x⁻, P⁻) antes de cada actualización. Antes reutilizaba los propagados, que no contienen el ruido de proceso Q, y la ganancia salía algo menor de la debida. `ukf_predict` ya no devuelve los puntos propagados. Con `ejemplo_kalman.json` el efecto es despreciable (menos de 2 mm en posición y 0,01 mm/s en velocidad), porque σₐ = 1e-8 km/s² es muy pequeña; crece con σₐ y con el tiempo entre medidas.
- `make_positive_definite` suma `covariance_jitter` a la covarianza solo si falla la factorización de Cholesky. Antes lo sumaba en cada paso, y con 1e-12 y pasos de 2 s equivalía a un ruido de proceso de 5e-7 km/s² en velocidad, 50 veces el configurado en `process_accel_sigma_km_s2`. Con `ejemplo_kalman.json`, la estimación cambia menos de 0,2 m en posición y 0,3 mm/s en velocidad, y las σ del filtro bajan como máximo un 0,8 %.

#### Eliminado
- `scripts/Kalman_RSO.jl`, `scripts/MonteCarlo.jl` y `scripts/run_kalman_vscode.jl`: sustituidos por `SIRIUS_Estimation` (`kalman.jl`, `montecarlo.jl` y su `run_kalman_vscode.jl`), que dan los mismos CSV.
- Claves sin uso: `observer_velocity_sigma_km_s` de `kalman_config.json` (el filtro solo usa el error de posición de los observadores) y `sim_script` y `ukf_script` de `mc_config.json`.

### 2026-12-19 (escenario de curva de luz)
#### Añadido
- `config/specs/ejemplo_curva_luz.json`: dos prismas iguales de 2 × 2 × 6 m a 800 km (misma `seed` de forma), uno en `spin` a 2 °/s y otro fijo respecto a ECI, seguidos por una cámara en `tracking`; 0,2 h con paso de 2 s y sin imágenes. Sirve para ver la curva de luz y comprobar `relative_vectors.csv` frente a la fotometría (ver *Validación y resultados* en el README).

### 2026-12-19 (semilla de la forma en la spec)
#### Cambiado
- El bloque `shape` de una spec admite `seed`: todos los miembros del grupo usan esa semilla y comparten malla y propiedades ópticas, para comparar el mismo objeto con una sola diferencia (p. ej. la actitud). Antes daba error y cada miembro sacaba siempre su propia semilla de la `seed` de la spec. Sin `seed` en el bloque todo sigue igual y las specs existentes dan los mismos resultados. `class` sigue sin admitirse en la spec.

### 2026-12-12 (Tierra iluminada en la imagen)
#### Añadido
- `paint_earth!` (con `camera_rays`, `earth_lambert_factor` y `earth_pixel_vmag`): la Tierra se pinta en las imágenes como una superficie lambertiana de albedo `EARTH_ALBEDO = 0.34` (`Parameters.jl`), con brillo máximo en el punto subsolar y nulo de noche o con el observador en eclipse, en la misma escala de flujo que estrellas y RSOs. Antes el disco de la Tierra quedaba negro también de día.
- `SUN_VMAG = -26.7` en `Constants.jl`.

#### Cambiado
- Las imágenes con la Tierra de día en el campo de visión cambian: la Tierra es lo más brillante y el estiramiento al guardar el PNG deja el resto de la imagen casi negro. Las medidas LOS, `debris_positions.csv` y `frame_status.csv` no cambian.

### 2026-12-12 (comparación DCM → cuaternión)
#### Añadido
- `scripts/compare_dcm_to_quat.jl`: compara la precisión de la fórmula del T6 (diap. 36) y del algoritmo de Markley (`dcm_to_quat`) al pasar de DCM a cuaternión, en función del ángulo de giro y con un error añadido a la DCM. Escribe `output/compare_dcm_to_quat/dcm_to_quat_error.csv` y un resumen.

### 2026-12-12 (magnitud límite de los RSOs y salida del Monte Carlo)
#### Cambiado
- `scripts/MonteCarlo.jl`: lo que escriben el simulador y el filtro en cada ejecución va a `simulation.log` y `kalman.log`, en su carpeta de la ejecución; la terminal solo muestra el progreso del Monte Carlo.
- `Vmag_lim` de `camera_config` se aplica también a los RSOs (`build_debris_catalog`): un objetivo más débil que la magnitud límite de la cámara no se dibuja ni sale en `debris_positions.csv`, en las medidas LOS ni en `relative_vectors.csv`. Antes solo se aplicaba a las estrellas, y salían medidas de RSOs hasta V ≈ 11. Cambian los resultados de los escenarios con objetivos débiles (en `ejemplo_actitud`, 5 de las 12 medidas de cada cámara).

### 2026-12-03 (filtro de Kalman)
#### Añadido
- `config/specs/ejemplo_kalman.json`: el escenario del antiguo `config/legacy/config _cross_e.json` (cinco cámaras en LEO polar apuntando a +y de ECI y cuatro objetivos en órbitas keplerianas) en formato de spec, para el filtro de Kalman y el Monte Carlo.

#### Cambiado
- `scripts/MonteCarlo.jl` y `config/mc_config.json`: el escenario se define con una spec (`"sim_spec"`, en lugar de `"sim_base_config"` con un JSON del formato antiguo, que ya no se podía simular); el JSON completo se genera una vez y se guarda con los resultados. 20 ejecuciones por defecto (antes 100). Los resultados van a `output/montecarlo/<spec>/`, que se reescribe en cada Monte Carlo (antes, una carpeta `output/MC-<n>/` nueva cada vez), con una subcarpeta por ejecución (`runs/run-001/sim`, `runs/run-001/kalman_obs-02`…).
- `config/kalman_config.json`: objetivo `deb_cross` (`deb_perp` solo se ve 26 s), medidas con V ≤ 10 (el límite de la cámara; con 8 el arco se queda en 2 min) y σ de navegación de los observadores de 15 m y 0,02 m/s, la misma que usa la simulación por defecto. Con 0,5 km el filtro no converge: el error de navegación es un sesgo y el filtro lo trata como ruido independiente en cada medida.

#### Eliminado
- `config/legacy/`: configuraciones del formato anterior. El Monte Carlo era lo último que las usaba; el escenario que se sigue usando está traducido en `ejemplo_kalman.json`.

### 2026-12-01 (vectores relativos observador-objetivo)
#### Añadido
- `relative_vectors.csv` por observador: la salida sin imágenes para estimar la actitud. Por cada medida LOS, la dirección medida en ejes cámara y en ECI, la magnitud V, la dirección del Sol y, como referencia verdadera, el vector relativo en ECI y en ejes cámara, la distancia, el ángulo de fase, la actitud del RSO y la orientación de la cámara como cuaterniones (con las dos se obtiene la actitud del RSO respecto a la cámara). Con `image_generation_flag = false` es el resultado principal.
- `Environment.build_relative_vectors_df`, `relative_geometry` y `time_index`.
- `test/test_environment.jl`.

#### Cambiado
- `compute_targets_photometry` devuelve también la actitud de los objetivos y `simulate_observers!` la orientación C_ci de cada cámara; `export_data_csvs!` recibe esa geometría.
- `dcm_to_quat` usa el algoritmo de Markley (Markley y Crassidis, 2014, ec. 2.135) en lugar de la fórmula del T6, que divide por q_η = cos(φ/2) y fallaba cerca de 180°. Vale para cualquier actitud y devuelve el cuaternión con q_η ≥ 0. En `spin`, la actitud inicial con ángulos de Euler ya no da error en giros de 180°. Los resultados solo cambian por redondeo (~1e-16).

#### Eliminado
- `QUAT_ETA_MIN` (umbral de error de la fórmula del T6), que ya no hace falta.

### 2026-11-18 (penumbra con la función de sombra)
#### Añadido
- `Visibility.shadow_function`: función de sombra ν de Montenbruck y Gill (2000, sec. 3.4.2), fracción del disco solar que ve el objetivo.
- `compute_apparent_magnitude` devuelve también `shadow_fraction` (ν por instante).

#### Cambiado
- En penumbra el objetivo ya no desaparece: su flujo se multiplica por ν y la magnitud aumenta en −2,5 log₁₀ ν. `is_eclipsed` indica ahora solo umbra (ν = 0).

#### Eliminado
- `Visibility.eclipseEarthECI` (conos de umbra y penumbra del CE2 de Ortiz), sustituida por `shadow_function`.

### 2026-11-18 (la Tierra delante de la cámara)
#### Añadido
- Las estrellas que tapa la Tierra ya no se pintan (`CameraSim.hide_stars_behind_earth`). El disco de la Tierra queda negro, también de día.
- `Visibility`: `earth_occulting_radius`, `earth_angular_radius_deg`, `earth_ray_hit` e `is_earth_occulted`.
- Parámetros maestros `EARTH_ATMOSPHERE_ALTITUDE_KM = 100` (la Tierra tapa como una esfera de radio R⊕ + 100 km) y `EARTH_COVERAGE_GRID_SIZE = 64`.
- Columnas de `frame_status.csv`: `is_earth_in_view`, `earth_fraction` y `earth_daylight_fraction` (`CameraSim.earth_coverage`).

#### Cambiado
- `losECI` usa la esfera de radio R⊕ + 100 km si los dos extremos están por encima de esa altura: un RSO cuya línea de visión roza la Tierra a menos de 100 km de altura deja de verse.
- `frame_star_field!` recibe la posición del observador; con actitud constante, la imagen de fondo precalculada se vuelve a pintar en los instantes en que la Tierra tapa estrellas.

#### Eliminado
- `CameraSim.check_sun_exclusion!`, sustituida por `frame_conditions`, que devuelve también la Tierra en la imagen.

### 2026-11-17 (exclusión solar de la cámara)
#### Añadido
- Exclusión solar de la cámara: clave `camera_config.sun_exclusion_deg` (semiángulo del parasol, por defecto 30°). Si el Sol está a menos de ese ángulo del eje óptico, la cámara no observa en ese instante: no hay PNG, estrellas, posiciones de RSOs ni medidas LOS.
- `Visibility.sun_boresight_angle_deg`: ángulo entre el eje óptico (fila 3 de `C_ci`) y el Sol.
- `CameraSim.sun_exclusion_deg` (lectura y validación de la clave) y `check_sun_exclusion!`.
- `frame_status.csv` por observador: ángulo Sol-eje óptico (°) y si la cámara está deslumbrada en cada instante.

#### Cambiado
- `camera_sim!` recibe la dirección del Sol (`sun_dir`) tras `C_ci`.
- `compute_apparent_magnitude` ya no devuelve `is_blinded`: el deslumbramiento es de la cámara, no del objetivo.
- El resumen de la configuración imprime la exclusión solar.

#### Eliminado
- `photometry_config.glare_angle_deg` y `Visibility.sunGlareConeECI` (cono de deslumbramiento por objetivo del CE2 de Ortiz). Una spec que ponga `glare_angle_deg` da ahora error de clave desconocida.

### 2026-11-16 (ejemplo de distorsión)
#### Añadido
- `config/specs/ejemplo_distorsion.json`: el escenario de `ejemplo_actitud.json` con distorsión de barril (`camera_config.distortion.k1 = -0.2`) y el CSV de estrellas activado, para comparar con el ejemplo sin distorsión. `ejemplo_actitud.json` no cambia y sigue siendo la referencia de las regresiones.

### 2026-11-16 (distorsión de la cámara)
#### Añadido
- Distorsión de Brown–Conrady en la cámara (Brown, 1966 y 1971; mismo modelo que OpenCV y `cameraIntrinsics` de MATLAB): bloque `distortion` de `camera_config` con `k1`, `k2`, `k3` (radiales) y `p1`, `p2` (tangenciales), todos opcionales y por defecto 0. Nuevos `CameraSim.distort` y `undistort` (inversa por punto fijo, para el cono de prefiltro).
- Las direcciones fuera del dominio de validez de la distorsión radial (donde `r R(r)` deja de crecer) no se proyectan (`OFF_IMAGE`).

#### Cambiado
- `radec_to_pixels!` aplica la distorsión entre las coordenadas normalizadas y K. `prefilter_cone_deg` pasa las esquinas del sensor a dirección deshaciendo también la distorsión. Sin coeficientes, los resultados no cambian.
- `CameraIntrinsics` lleva los cinco coeficientes; el constructor de 7 argumentos los deja a 0.

### 2026-11-15 (intrínsecos de la cámara)
#### Añadido
- `CameraSim.CameraIntrinsics` y `camera_intrinsics`: intrínsecos de la cámara pinhole (*Memoria Nagoya*, ec. 2.5), leídos y validados de `camera_config` al cargar el JSON. Claves nuevas: `fx_px`, `fy_px` (obligatorias), `u0_px`, `v0_px` (`null` = centro del sensor) y `skew_px` (por defecto 0). Píxeles desde 1.
- `sensor_fov_deg`: FOV horizontal y vertical del sensor; se imprime en el resumen de la configuración.
- `sources_in_view`, `in_sensor` y `prefilter_cone_deg`: selección de estrellas y RSOs por el sensor, con un cono de prefiltro que contiene todo el sensor.
- `Parameters.FOV_PREFILTER_MARGIN = 1.25`: margen del cono de prefiltro.

#### Cambiado
- `radec_to_pixels!` y `prepare_render_dict` proyectan con los intrínsecos (`u = f_x x' + α y' + u0`, `v = f_y y' + v0`) en lugar de con la focal deducida de `fov_deg`.
- El FOV pasa a ser rectangular (el del sensor): aparecen las fuentes de las esquinas, que antes quedaban fuera del cono de semiángulo FOV/2. Con los valores por defecto (`f_x = f_y = 512/tan(13,5°)`, punto principal en el centro), las fuentes que ya se veían caen en los mismos píxeles.
- PSF: la FWHM se pasa a píxeles con `f_x · fwhm` y `f_y · fwhm` (escala del centro de la imagen) en lugar de con la escala media `N_x/FOV`, y el núcleo es elíptico si `f_x ≠ f_y` (`gaussian_kernel(fwhm_x, fwhm_y)`). Con los valores por defecto la mancha es un 1,9 % más estrecha y los PNG cambian ligeramente.
- `Camera_sim.jl` se carga antes que `Environment.jl` (Environment lee los intrínsecos); `test_camera.jl` carga `Parameters.jl` y `JSON_utils.jl`.
- `debris_in_view` devuelve también los píxeles de los RSOs del sensor, que antes se recalculaban en `camera_sim!`.

#### Eliminado
- Clave `fov_deg` de `camera_config` (plantilla, valores por defecto del generador y orden de claves): el FOV se deduce de los intrínsecos. Un JSON con `fov_deg` y sin `fx_px` da error.

### 2026-11-15
#### Cambiado
- Pasan a parámetros maestros (`Parameters.jl`) valores que cambian el modelo o los resultados y estaban repartidos por el código: `OPTICS_BODY`, `OPTICS_TOP` y `OPTICS_PANEL` (antes en `Geometry.jl`), `CW_MAX_ECC` y `CW_MAX_RATIO` (antes en `Relative_utils.jl`), `TLE_MAX_DAYS` (antes en `tle.jl`) y, antes escritos dentro de las funciones, `RANDOM_LEO_ALTITUDE_RANGE_KM`, `PROPAGATOR_RELTOL`, `PROPAGATOR_ABSTOL`, `SPHERE_MESH_DIVISIONS`, `CYLINDER_MESH_DIVISIONS`, `CONE_MESH_DIVISIONS` y `FRAGMENT_NUM_POINTS_RANGE`. Mismos valores: los resultados no cambian.
- `TROPICAL_YEAR_DAYS` pasa de `Orbital_utils.jl` a `Constants.jl` (es una constante física).
- `test_propagator.jl` carga también `Parameters.jl` (lo usa Propagator).
- `CLAUDE.md`: criterio para decidir qué va en `Parameters.jl` y qué se queda junto a su función.

### 2026-11-14
#### Añadido
- `src/Integrators.jl` (módulo `Integrators`): `runge_kutta_4(f, x, t, h)`, un paso de Runge-Kutta 4 de paso fijo para cualquier estado (número, `SVector`…). Ver `?runge_kutta_4`.
- `Parameters.ATTITUDE_MAX_STEP_DEG = 1.0`: ángulo máximo (°) que gira el cuerpo en un subpaso del RK4 de la actitud.
- `test/test_integrators.jl`: exactitud con polinomios, orden 4 y estado vectorial.

#### Cambiado
- La actitud de los modos `spin` y `random` se propaga con RK4 (`quat_step`) en lugar de la solución exacta `exp(½ Ω Δt)`, como se acordó con el tutor, para que sirva también con ω variable. Cada intervalo de salida se divide en ⌈|ω|Δt/θ_max⌉ subpasos (`attitude_substeps`), así la precisión no depende de `Data_time_step_seconds`; el error es ≈ 3e-10 rad por vuelta, y los resultados cambian en ese orden.
- `test_attitude.jl`, `test_geometry.jl`, `test_scenario.jl` y `scripts/generate_config.jl` cargan también `Integrators.jl` (lo usa Attitude).
- `dcm_to_quat` usa la fórmula del T6 (diap. 36) en lugar del método de Shepperd, como se acordó con el tutor. Como divide por q_η = cos(φ/2), da un error claro si q_η < `QUAT_ETA_MIN` = 1e-3 (giro a menos de ≈ 0,1° de 180°). Solo afecta a la actitud inicial del modo `spin` escrita con ángulos de Euler: si se da como `q`, ahora se usa tal cual (`initial_quaternion`), sin pasar por la DCM. Los resultados no cambian.
- `register_attitude!` admite `roles` para indicar si un modo vale para objetivos, observadores o ambos (por defecto, ambos); `parse_attitude` da error si el modo no está disponible para el rol. `tracking` se registra solo para observadores: el error en un objetivo sale ahora al leer el bloque, en lugar de en `bind_attitude`.

#### Eliminado
- Modo de actitud `random` en los observadores, como pidió el tutor: un satélite observador no gira al azar y tiene direcciones de referencia (Tierra, Sol, órbita) para definir su actitud. Sigue disponible para los objetivos.

### 2026-11-06
#### Añadido
- `test/runtests.jl`: ejecuta todas las pruebas, cada archivo en su propio módulo; `Test` añadido como dependencia de pruebas en `Project.toml`, así que funciona `] test`.
- Pruebas nuevas con casos calculados a mano: `test_transformations.jl` (Kepler, ERA, ECEF ↔ ECI, WGS84), `test_photometry.jl` (placa de una faceta, ley 1/d², sombra), `test_camera.jl` (proyección pinhole, PSF, flujo, cono del FOV) y `test_scenario.jl` (reproducibilidad del generador, elementos ↔ r-v, SSO).
- `src/Simulation.jl` (módulo `Simulation`): `run_spec` y `run_simulation` (antes en `scripts/main.jl`). `run_simulation` se divide en `propagate_scenario`, `show_orbits`, `compute_targets_photometry` y `simulate_observers!`, un paso del flujo cada una, y carga los kernels SPICE por sí misma.
- `scripts/benchmark.jl`: mide con `@time` la propagación y la simulación completa de una spec (sin la compilación), para comparar el rendimiento antes y después de un cambio.
- `Geometry.DebrisModel`: tipo con los campos del modelo fotométrico de un objetivo (ver `?DebrisModel`).
- `src/Visibility.jl` (módulo `Visibility`): eclipse por la Tierra, línea de visión y cono de deslumbramiento solar, con el modelo y las ecuaciones en sus docstrings (`?eclipseEarthECI`, `?losECI`, `?sunGlareConeECI`).
- `test/test_visibility.jl`: pruebas geométricas calculadas a mano de las tres funciones.
- `src/JSON_utils.jl` (módulo `JSONUtils`): lectores y validadores comunes de los bloques del JSON (`todict`, `check_keys`, `getnum`, `getvec`, `getunit`), que antes estaban en Attitude y los importaba Geometry, y `get_or_draw_seed` (ver `?get_or_draw_seed`), que lee la semilla de un bloque o sortea una nueva y la imprime. Se carga antes que Attitude; `test_attitude.jl`, `test_geometry.jl` y `generate_config.jl` lo incluyen.
- `test/test_propagator.jl`: comprueba que la trayectoria propagada tiene los mismos instantes que la malla 0:Δt:T de `scripts/main.jl`.
- `Constants.DATA_DIR`: ruta única a la carpeta `data/` de la raíz; la usan `scripts/main.jl` (kernels SPICE) y `Camera_sim.jl` (catálogo Hipparcos) en lugar de escribirla cada uno.

#### Cambiado
- Variables y campos booleanos con prefijo `is_`/`has_`: los campos del resultado de `compute_apparent_magnitude` pasan a `is_eclipsed`, `is_occluded`, `is_blinded` e `is_visible` (antes `in_eclipse`, `occluded`, `blinded`, `visible`); el argumento `nav_flag` de `build_state_df` y `build_los_df` pasa a `has_nav_error`, y `meas_flag` de `err_meas!` a `has_meas_error`. Las claves del JSON (`*_flag`, `include_chief`) no cambian.
- Constantes físicas en mayúsculas (`UPPER_SNAKE_CASE`): `μ` → `MU_EARTH`, `R` → `R_EARTH`, `ω_earth` → `OMEGA_EARTH`, `jd_J2000` → `JD_J2000`, `R_sun` → `R_SUN`, `D_sun` → `D_SUN`, `WGS84_f` → `WGS84_F`. En las ecuaciones de los docstrings se mantienen los símbolos (μ, R, ω⊕).
- `J2_EARTH` pasa de `Orbital_utils.jl` a `Constants.jl` con el valor de la tabla del propagador (−C20 de EGM2008, 1.0826261739e-3; antes 1.08262668e-3). La inclinación de las órbitas SSO cambia en ~4e-6°; `test_propagator.jl` comprueba que los dos valores coinciden.
- El paquete pasa a llamarse `SIRIUS` (antes `Project`): `name` de `Project.toml` y módulo raíz `src/SIRIUS.jl` (antes `src/Project.jl`). Se usa con `using SIRIUS`; `scripts/main.jl` ya no añade la raíz al `LOAD_PATH`, porque con `--project=.` el paquete activo es el propio repositorio.
- Funciones largas divididas en pasos con su docstring, sin cambiar resultados: `camera_sim!` (en `setup_star_field`, `frame_star_field!`, `start_frame!`, `paint_star_field!`, `sky_background`, `debris_in_view`, `log_debris!`, `finish_frame!`, `frame_name` y `star_catalog_rows`), `load_config` (en `parse_objectives!`, `parse_observers!`, `camera_settings` y `print_config_summary`), `build_section` (en `member_name` y `build_member`) y `generate_config` (en `scenario_defaults` y `generator_context`).
- `build_rso_state_df`, `build_state_df` y `build_los_df` construyen las tablas por columnas en lugar de fila a fila; mismas columnas y mismo orden en los CSV.
- `scripts/main.jl` queda como lanzador: carga el paquete y, desde la terminal, lee los argumentos y llama a `run_spec`. `include("scripts/main.jl")` sigue dejando disponibles `run_spec` y `run_simulation` (lanzador de VS Code, REPL, `benchmark.jl`, `MonteCarlo.jl`).
- `generate_debris` devuelve un `DebrisModel` en lugar de un `Dict{Symbol,Any}`: los campos se leen como `debris.normals` en vez de `debris[:normals]`. `compute_apparent_magnitude` y `_phong_model` lo reciben entero en lugar de cinco valores sueltos.
- `_phong_model` suma el flujo faceta a faceta en un bucle, sin arrays temporales; misma ecuación y mismo resultado (la dirección especular ya era unitaria, así que se quita su normalización).
- `accel_earth_perturbations`: el grado máximo por defecto es el de la tabla de coeficientes (`size(C, 1) - 1`), en lugar de 4 fijo.
- `eclipseEarthECI`, `losECI` y `sunGlareConeECI` pasan de `Environment.jl` a `Visibility.jl`; Photometry las toma de ahí. El resultado no cambia, solo lo que devuelven: `eclipseEarthECI` → `(en_sombra, region)`, `losECI` → `Bool`, `sunGlareConeECI` → `(deslumbrado, angulo_deg)`. `Environment.jl` queda con la lectura de la configuración, SPICE, la dirección del Sol, el error de navegación y la exportación de CSV.
- Un único `check_keys(b, allowed; who, computed=())` para Attitude, Geometry y Scenario (antes había uno en Attitude con `who` posicional y otro en `Orbital_utils.jl`). Lista todas las claves no admitidas a la vez; el mensaje de las órbitas cambia ligeramente de formato.
- La semilla de la actitud `random`, de la forma de los objetivos y de la spec se lee con `get_or_draw_seed`; los avisos de semilla sorteada tienen ahora el mismo formato en los tres casos.
- Las configuraciones heredadas escritas a mano (`config/config*.json`) pasan a `config/legacy/`. `mc_config.json` apunta a `legacy/config _cross_e.json`.
- `axis_angle_rotation` (fórmula de Rodrigues) pasa de `Transformations.jl` a `test/test_attitude.jl`: solo la usan esas pruebas, como solución de referencia independiente de los cuaterniones.
- Docstring de `accel_earth_perturbations` colocado encima de la función (antes estaba dentro y `?accel_earth_perturbations` no lo mostraba) y con las unidades reales (km, km/s²).

#### Corregido
- `propagate` devolvía un instante de más (el final T) cuando la duración no era múltiplo del paso de salida, y la trayectoria quedaba con una muestra más que la dirección del Sol; la fotometría leía entonces fuera de `sun_dir` sin dar error. Ahora la salida es exactamente 0:Δt:T. Las simulaciones con T múltiplo de Δt no cambian.

#### Eliminado
- Constante `DCM_I` sin uso en `Photometry.jl`.
- Opción `return_details` de las tres funciones (tupla de diagnóstico con el motivo del bloqueo y las distancias intermedias). No se usaba en ningún sitio; se puede recuperar del historial de git anterior a este cambio.
- Dependencias sin uso `AstroTime` y `QHull` (la envolvente convexa es propia desde el 2026-11-01).
- Código sin uso: `wrap_pi` y `add_bias!` (`Camera_sim.jl`), el tipo `StationTrack` (`Types.jl`), `Constants.data_path` (apuntaba a `src/data`, que no existe) y `phi_sun` comentado en `Constants.jl` (la irradiancia se lee de `photometry_config.phi_sun`).

### 2026-11-04
#### Añadido
- Actitud de los observadores: bloque `attitude` obligatorio en cada observador (spec y JSON del simulador), con los mismos modos que los objetivos. Describe la actitud del satélite.
- Modo de actitud `tracking` (`src/Attitude/modes/tracking.jl`, solo observadores): el boresight de la cámara apunta en cada instante a un objetivo (`objective`, nombre del miembro en el JSON) y `roll` (`body_axis` + `direction`) fija el giro del satélite alrededor de ese eje.
- Bloque `camera_mount` de los observadores (`src/Attitude/Mount.jl`): `boresight` y `up` en ejes cuerpo definen el montaje de la cámara, C_cb. Sin bloque se usa boresight = +z cuerpo y arriba = −y cuerpo (C_cb = I) y se avisa; el generador lo escribe en el JSON.
- `bind_attitude`: paso opcional de los modos que necesitan datos externos (montaje de la cámara, trayectorias de los objetivos); `camera_dcm_history` calcula C_ci = C_cb · C_bi.
- Pruebas de `camera_mount`, `tracking` y orientación de la imagen en `test/test_attitude.jl`.

#### Cambiado
- La cámara recibe su orientación C_ci (ECI → cámara) en cada instante en lugar de una dirección fija. Proyección pinhole con ejes cámara dextrógiros (x derecha, y abajo, z boresight), con la misma focal que antes; con actitud variable el campo estelar se recalcula en cada imagen. Corrige el espejo de las imágenes anteriores: con el norte arriba, el este sale ahora a la izquierda, así que los píxeles de `debris_positions.csv` cambian. Con actitud variable, `observed_star_catalog.csv` añade la columna `image_name`.
- Modo `pointing`: la clave `target` pasa a llamarse `direction` (también en `Frames.jl`: `parse_direction`, `direction_vector`).
- Specs de ejemplo y `plantilla.json`: el apuntado fijo se escribe como `attitude` `pointing` hacia el mismo vector ECI, con el norte celeste arriba, y `camera_mount` explícito. `ejemplo_actitud.json` añade una cámara en `tracking`.

#### Eliminado
- Bloque `pointing` de los observadores, `obs_dir` en el JSON del simulador y los plugins de apuntado del generador (`src/Scenario/Pointing/`, `register_pointing!`).
- Mensaje específico para las claves antiguas `w_deg_s`/`w_dir` y `legacy_to_spin`: ahora dan el error general de bloque `attitude` ausente.

### 2026-11-01
#### Añadido
- Bloque `shape` obligatorio en cada objetivo (spec y JSON del simulador): `type` (`sphere`, `prism`, `plate`, `cylinder`, `cone`, `trunk`, `fragment` o `random`) y, opcionalmente, todas sus medidas en metros. Sin medidas se sortean; con `random` se sortean también la clase de objeto y la forma. El generador escribe el bloque ya resuelto, con una `seed` por miembro.
- Modelo de población para las formas sorteadas (`src/Geometry/Population.jl`), con datos del informe de entorno espacial de ESA de 2026: clases de objeto de la tabla 3.1, ley de potencias por tramos de MASTER 2026 y del NASA SBM para los fragmentos, e histogramas de área de satélites y etapas.
- Parámetros maestros de la forma en `src/Parameters.jl`, entre ellos `SHAPE_LC_MIN_M = 0.10` m. Con medidas concretas por debajo de ese valor se avisa de que el objetivo probablemente no se verá.
- Ejes cuerpo y longitud característica documentados para cada forma (cabecera de `src/Geometry/Geometry.jl` y README).
- Registro de formas (`register_shape!`): para añadir una basta con un archivo en `src/Geometry/shapes/`.

#### Cambiado
- `Geometry` pasa a la carpeta `src/Geometry/` (`Geometry.jl`, mallas, población y una forma por archivo), como `Attitude` y `Scenario`, y se carga antes de `Scenario`, que lo usa para resolver las formas. El antiguo `src/Geometry.jl` se elimina.
- `generate_debris(spec::ShapeSpec)` sustituye a `generate_debris(sat_size, sub_cat; deploy_panels, shape_type)`. Malla del fragmento, coeficientes ópticos y `alpha` usan la semilla del objetivo: la misma spec da siempre el mismo objeto.
- Tronco de cono: el radio superior es una medida (`top_radius_m`) en lugar de sortearse dentro de la malla.
- Prisma sorteado: el eje z es la dirección longitudinal (z ≥ x ≥ y), de modo que las caras ±z (tapas, con su propio material) son los extremos.
- Fragmento: la malla se expresa en sus ejes principales (x la dimensión mayor) y la envolvente convexa se calcula sin QHull (comparada con `scipy.spatial.ConvexHull`). QHull sigue en `Project.toml`, pero ya no se usa.
- Specs de ejemplo y `plantilla.json` con su bloque `shape`. `ejemplo_leo.json` conserva la caja de 4,1 × 4,1 × 12,8 m que se simulaba antes.
- `test/test_geometry.jl` reescrito para el nuevo módulo (602 comprobaciones).

#### Eliminado
- `sat_size`, `sub_cat` y las funciones `_dims_*` (catálogo de medidas heredado); `deploy_panels` y la caja fija de 4,1 × 4,1 × 12,8 m escrita a mano en `generate_debris`; `generateRandomShape`. Los paneles solares se modelarán más adelante.

### 2026-10-30
#### Añadido
- `src/Parameters.jl`: parámetros maestros del programa (configuración que no elige el usuario). Primer parámetro: `RANDOM_W_RANGE_DEG_S = (0.5, 5.0)`, rango de |ω| del modo de actitud `random`.
- `dcm_to_quat` (método de Shepperd), `omega_matrix` y `quat_step` en `Attitude/Quaternions.jl`.

#### Cambiado
- Modos `spin` y `random`: la actitud se propaga como cuaternión con la cinemática del T6 (`q̇ = ½ Ω(ω) q`), paso a paso con la exponencial exacta para ω constante y renormalización. Los resultados coinciden con la versión anterior (diferencia del orden del redondeo).
- Modo `random`: el rango de |ω| ya no se da en el JSON (`w_range_deg_s` da error); se toma de `RANDOM_W_RANGE_DEG_S`. Ejemplo `ejemplo_actitud.json` actualizado.

### 2026-10-29
#### Añadido
- Pruebas `test/test_geometry.jl`.

#### Cambiado
- Carpeta de resultados por defecto de `main.jl`/`run_spec`: `output/<nombre de la spec>/` en lugar de `output/`. En `run_simulation_vscode.jl`, `output = nothing` usa esa carpeta.

#### Corregido
- Fragmento irregular (forma 7): daba error siempre, porque llamaba a una función `qhull` que QHull.jl no exporta; ahora usa `chull`. Además, la longitud característica se usaba como si fuera un volumen (un fragmento de 0.1 m salía con ≈ 29 m de radio); ahora la malla se escala para que L_c = (X + Y + Z)/3 sea la pedida.
- Conos y troncos con el área duplicada: las caras interiores repetían las exteriores. Ahora son ≈ 0.75 mag más débiles, el valor correcto para su tamaño. Se mantienen sin bases (superficies abiertas).
- Dimensiones aleatorias negativas en prismas, conos y troncos (≈ 2 % de los conos pequeños): ahora se sortean de una normal truncada a valores positivos.
- Esfera: los polos ya no se representan con anillos de puntos casi coincidentes, sino con un vértice y un abanico de triángulos.
- `calculateNormals` descarta, con un aviso, los triángulos degenerados (área nula) en lugar de devolver normales NaN.

### 2026-10-27
#### Añadido
- `config/specs/plantilla.json`: spec con todas las opciones del escenario (`scenario`, `member_fields`, `seed`) y su valor por defecto, para copiarla al crear un escenario nuevo.
- El generador rechaza claves desconocidas en la spec, en `scenario` (incluidos `camera_config` y `photometry_config`), en el `template` y en `member_fields`.

#### Cambiado
- `debris_positions.csv` se escribe siempre, aunque no se generen imágenes; `image_generation_flag` solo controla los PNG.
- README: tabla con las tres formas de ejecutar la simulación y aviso de que el REPL abierto no recoge cambios en `src/`.

#### Eliminado
- Comprobación específica de `w_deg_s`/`w_dir` en `member_fields` (la cubre la comprobación general de claves).

### 2026-10-26
#### Añadido
- Módulo `Attitude` (`src/Attitude/`): actitud de los objetivos con cuatro modos, `spin` (ω constante), `random` (orientación, eje y |ω| aleatorios con semilla), `fixed` (orientación constante respecto a ECI o LVLH) y `pointing` (eje primario y secundario hacia nadir, Sol, velocidad, normal orbital o un vector ECI; método TRIAD). Orientaciones como cuaternión o ángulos de Euler, con las convenciones del tema T6.
- Bloque `attitude` obligatorio en los objetivos de las specs del generador. En `random`, cada miembro recibe su propia semilla a partir de la `seed` de la spec.
- Ejemplo `config/specs/ejemplo_actitud.json` con los cuatro modos.
- Pruebas `test/test_attitude.jl`.

#### Cambiado
- `scripts/main.jl` recibe una spec (obligatoria) y la carpeta de resultados (opcional, `output/` por defecto): genera el JSON completo en `config/generated/` y simula con él. Ya no tiene valor por defecto `config/config.json`. `run_simulation(json, output)` sigue disponible para JSON completos (lo usa `MonteCarlo.jl`).
- `run_simulation_vscode.jl`: la spec a simular se elige con la variable `spec`.
- El módulo `Scenario` forma parte del módulo `Project`.
- El simulador y el generador exigen el bloque `attitude` en cada objetivo; `w_deg_s`/`w_dir` dan un error con el bloque equivalente. Los JSON heredados de `config/` siguen en el formato antiguo.
- Specs de ejemplo migradas al bloque `attitude` y `config/generated/` regenerado.
- La spec ya no admite `w_deg_s`/`w_dir` en `member_fields`: la actitud se define en cada grupo de objetivos.

#### Corregido
- El eje de giro `w_dir` se normaliza; antes un eje no unitario (p. ej. `[1, 1, 0]`) daba una rotación incorrecta.
- `load_config` lee el JSON en memoria en vez de mapearlo (mmap). En Windows, el mapeo impedía sobrescribir el JSON de `config/generated/` mientras siguiera abierta la sesión de Julia que lo había leído (error `Invalid argument`).

#### Eliminado
- `Propagator.propagate_attitude`, sustituido por `Attitude.compute_attitude`.

### 2026-10-23
#### Añadido
- Tipo de órbita `random_LEO`: LEO circular aleatoria. Admite rangos o valores fijos para la altitud, INC, RAAN y TA, con INC isótropa (cos INC uniforme).
- Semilla `seed` en la spec para que los escenarios aleatorios sean reproducibles.
- Ejemplo `config/specs/ejemplo_random.json`.

### 2026-10-22
#### Añadido
- Patrón `tle`: un miembro por cada TLE de un archivo, propagado con SGP4 hasta `init_epoch` y convertido de TEME a J2000. Admite selección por NORAD ID, por nombre o por rango.
- Dependencias `SatelliteToolboxTle`, `SatelliteToolboxSgp4` y `SatelliteToolboxTransformations`.
- Patrón `formation` con las disposiciones `along_track`, `element_offsets`, `cw_state`, `cw_ellipse` y `pco` (Clohessy-Wiltshire).
- Patrón `walker`: constelaciones Walker T/P/F (*delta* y *star*).
- `Relative_utils.jl`: paso de estado relativo LVLH a elementos keplerianos, con avisos de validez de CW.
- `CLAUDE.md` con las normas de documentación del código.
- Ejemplos `ejemplo_tle`, `ejemplo_formacion`, `ejemplo_cw` y `ejemplo_walker`.

### 2026-10-18
#### Añadido
- Tipos de órbita `SSO` (INC por J2 y RAAN a partir de la LTAN) y `GEO` (a partir de la longitud subsatélite).
- `Orbital_utils.jl`: utilidades orbitales compartidas (SSO, LTAN, ERA, Kepler, conversión r-v ↔ elementos).
- Ejemplo `ejemplo_sso_geo`.

#### Cambiado
- Refactorización de `Builder.jl` y mejora de los comentarios y docstrings de todo el módulo `Scenario`.

### 2026-10-17
#### Añadido
- Módulo `Scenario`: generador que convierte una spec corta en el JSON completo de escenario, con arquitectura de *plugins* (órbitas, patrones, disposiciones y apuntado).
- Órbitas `keplerian` y `LEO`, patrón `single` y apuntado `fixed`.
- Script `scripts/generate_config.jl` y ejemplo `ejemplo_leo`.

## [0.1.0] – 2026-10-13 – Versión heredada

Código de las iteraciones anteriores de SIRIUS (CE2 de I. R. Ferrando Magdalena y A. Ortiz Tello; CE3 de I. R. Ferrando Magdalena), subido como punto de partida:

- Propagación orbital (EGM2008 4×4) y de actitud (rotación uniforme).
- Entorno: SPICE, eclipses, línea de visión y deslumbramiento solar.
- Geometría de los objetos y fotometría de Phong.
- Simulación de la cámara: catálogo Hipparcos, PSF, fondo y ruido.
- Scripts de filtro de Kalman y Monte Carlo, y configuraciones escritas a mano.
