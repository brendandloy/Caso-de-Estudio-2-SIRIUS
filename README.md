# SIRIUS – Simulador de imágenes de objetos residentes en el espacio

**SIRIUS** (*Space Imaging for Relative Identification of Uncooperative targetS*) es una herramienta en Julia que simula las imágenes de objetos residentes en el espacio (RSOs) captadas por cámaras. Propaga observadores y objetivos, calcula la magnitud aparente de los objetivos y genera imágenes con campo estelar, PSF y ruido de sensor.

**Estado:** en desarrollo.

## Contexto

Este repositorio continúa SIRIUS dentro del **Caso de Estudio 2** del Máster Universitario en Sistemas Espaciales (MUSE, UPM). Parte del trabajo de casos de estudio anteriores:

- *Herramienta de simulación orbital para el estudio de basura espacial*: Ignacio Ricardo Ferrando Magdalena, CE2, enero de 2026. Arquitectura modular, propagación orbital y entorno.
- *Simulador fotométrico de basura espacial basado en el modelo de reflexión de Phong*: Alejandro Ortiz Tello, CE2, enero de 2026. Modelo fotométrico.
- *Simulación de cámara orbital para observación de RSOs*: Ignacio Ricardo Ferrando Magdalena, CE3, julio de 2026. Simulación de cámara.

El código heredado se subió en el commit `Inicialización Repositorio`.

Objetivos de esta iteración:

- **Definición de escenarios:** generador automático de configuraciones (módulo `Scenario`). En curso.
- **Dinámica de actitud de los objetos:** modos de actitud de los objetivos y de los satélites observadores, seguimiento de un RSO y montaje de la cámara (módulo `Attitude`). En curso.
- **Forma de los objetivos:** bloque `shape` con medidas concretas o sorteadas según la población real (módulo `Geometry`). Completado; paneles solares e importación de modelos STP/STL/OBJ, pendientes.
- **Mayor realismo en la magnitud relativa de los objetos de la imagen.** No iniciado.
- **Filtro de Kalman y Monte Carlo:** vuelven a funcionar con el escenario `ejemplo_kalman.json` y están separados de SIRIUS en el paquete `SIRIUS_Estimation/`, que lee sus salidas. Completado.
- **Elementos equinocciales modificados en el filtro de Kalman:** poder elegir las variables con las que el filtro describe la órbita (módulo `OrbitStates`). Completado: con horas sin medidas estiman mejor que posición y velocidad, y son el valor por defecto (clave `orbit_state_type`). El simulador sigue propagando en posición y velocidad.

El detalle de lo añadido está en [CHANGELOG.md](CHANGELOG.md).

## Requisitos e instalación

- Julia 1.13 (el `Manifest.toml` está generado con 1.13.1).
- Kernels SPICE y catálogo estelar en `data/`:
  - `de440s.bsp` (efemérides planetarias)
  - `naif0012.tls.txt` (segundos intercalares)
  - `I_239_vmag10_reduced.fits` (catálogo Hipparcos reducido a V ≤ 10)

Instalación de dependencias, desde la raíz del repositorio:

```julia
julia --project=.
] instantiate
```

Para comprobar la instalación, todas las pruebas de `test/` se ejecutan con `julia --project=. test/runtests.jl` (o `] test` en el REPL con el entorno activo).

El paquete de estimación `SIRIUS_Estimation/` tiene su propio entorno, que encuentra SIRIUS en la carpeta de arriba. Se instala una vez, desde la raíz del repositorio, con `julia --project=SIRIUS_Estimation -e "import Pkg; Pkg.resolve(); Pkg.instantiate()"`, y sus pruebas se ejecutan con `julia --project=SIRIUS_Estimation SIRIUS_Estimation/test/runtests.jl`. Tras cambiar las dependencias de SIRIUS hay que repetir `Pkg.resolve()` en los dos entornos.

El catálogo reducido se genera a partir del Hipparcos completo con `scripts/reduce_hipparcos_catalog.py` (Python + `astropy`).

## Uso rápido

El escenario se escribe a mano como una *spec* corta en `config/specs/`. `main.jl` genera primero el JSON completo en `config/generated/<nombre de la spec>.json` (lo sobrescribe si existe) y después lanza la simulación con él. La spec es obligatoria; la carpeta de resultados es opcional (por defecto, `output/<nombre de la spec>/`, p. ej. `output/ejemplo_leo/`, para no mezclar resultados de escenarios distintos). El JSON generado guarda las semillas usadas, así que una ejecución con elementos aleatorios se puede repetir.

Hay tres formas de ejecutarlo (desde la raíz del repositorio):

| Forma | Cómo | Velocidad |
|---|---|---|
| Terminal | `julia --project=. scripts/main.jl config/specs/ejemplo_leo.json [carpeta_resultados]` | Cada ejecución arranca un Julia nuevo y vuelve a cargar todos los paquetes |
| Lanzador de VS Code | Cambiar la variable `spec` (y, si se quiere, `output`) de `scripts/run_simulation_vscode.jl` y ejecutarlo con *Julia: Execute active File in REPL* (activa solo el entorno del repositorio) | La primera vez carga todo; las siguientes, en la misma sesión, van directas a la simulación |
| REPL a mano | `include("scripts/main.jl")` una vez y después `run_spec("config/specs/ejemplo_leo.json")` (o con una carpeta como segundo argumento) | Igual que el lanzador |

Para varias ejecuciones seguidas conviene el REPL (lanzador o `run_spec`); para una ejecución suelta, la terminal.

> **Aviso:** una sesión de REPL abierta sigue usando el código de `src/` que cargó al principio. Si se modifica algún archivo de `src/`, hay que cerrar el REPL (`exit()` o la papelera del terminal de Julia) y abrir uno nuevo; si no, se ejecuta el código antiguo.

La primera ejecución tras clonar el repositorio o cambiar `src/` tarda más porque Julia precompila (`julia --project=. -e "import Pkg; Pkg.precompile()"` lo hace por adelantado). Otros usos: simular directamente un JSON completo (lo hace el Monte Carlo de `SIRIUS_Estimation`) con `include("scripts/main.jl"); run_simulation("config/generated/ejemplo_leo.json", "output")`, y generar el JSON sin simular con `julia --project=. scripts/generate_config.jl <spec.json>`.

Filtro de Kalman (UKF) sobre las medidas LOS de una simulación ya hecha, con el paquete de estimación: `julia --project=SIRIUS_Estimation SIRIUS_Estimation/scripts/kalman.jl output/ejemplo_kalman [<config>] [<salida>]`. Por defecto usa `SIRIUS_Estimation/config/kalman_config.json` y escribe en `output/ejemplo_kalman/kalman` los CSV del filtro y 14 gráficas en PNG (CairoMakie, títulos en español). Desde VS Code, `SIRIUS_Estimation/scripts/run_kalman_vscode.jl` hace lo mismo con la carpeta de resultados indicada en `results_dir`. `kalman_config.json` está preparado para `ejemplo_kalman.json` y `ejemplo_kalman_largo.json`: objetivo `filter_target` (el objeto cuya órbita estima el filtro), cámaras `cam1`–`cam5`, medidas con V ≤ 10 y el mismo error de navegación de los observadores que la simulación (`navigation_error_type`: `"propagated"`, con σ de 15 m y 0,02 m/s por eje, los valores por defecto de `DEFAULT_MEMBER_FIELDS`). Si se cambian el tipo o las σ en la spec, hay que cambiarlos también aquí. La clave `orbit_state_type` elige las variables con las que el filtro describe la órbita: `"modified_equinoctial"` (elementos equinocciales modificados, el valor por defecto) o `"cartesian"` (posición y velocidad); los CSV y las gráficas salen siempre en posición y velocidad.

Monte Carlo del filtro: `julia --project=SIRIUS_Estimation SIRIUS_Estimation/scripts/montecarlo.jl [<mc_config.json>]` (por defecto, `SIRIUS_Estimation/config/mc_config.json`, cuyas rutas son relativas a su carpeta). Genera una vez el escenario de la spec `sim_spec` (`ejemplo_kalman.json`) y repite `n_runs` veces (20 por defecto) la simulación y el filtro con 2, 3, 4 y 5 cámaras; cada ejecución cambia solo el ruido de navegación y de las medidas LOS (semilla `base_seed + run_id − 1`). Los resultados se escriben en `output/montecarlo/<spec>/`, que se vacía y se reescribe en cada Monte Carlo: `mc_summary.csv`, `mc_statistics.csv` y gráficas de convergencia por número de cámaras, y en `runs/run-001/` … la simulación (`sim/`) y el filtro de cada caso (`kalman_obs-02/` …) de cada ejecución. La terminal solo muestra el progreso; lo que escriben el simulador y el filtro queda en `sim/simulation.log` y `kalman_obs-XX/kalman.log`.

Ejemplo de *spec* (observador en LEO polar, objetivo en órbita kepleriana):

```json
{
  "scenario":   {"init_epoch": "2000-01-01T11:59:28", "Duration_hours": 0.2, "Data_time_step_seconds": 2},
  "objectives": {"deb":  {"orbit": {"type": "keplerian", "SMA": 8800, "ECC": 0.2, "INC": 90, "RAAN": 10, "AOP": 0, "TA": 357.5},
                          "attitude": {"type": "spin", "w_deg_s": 0},
                          "shape":    {"type": "cylinder", "radius_m": 1.5, "height_m": 8.0}}},
  "observers":  {"cam1": {"orbit": {"type": "LEO", "altitude_km": 620, "INC": 90, "RAAN": 0, "TA": 0},
                          "attitude": {"type": "pointing",
                                       "primary":   {"body_axis": [0, 0, 1],  "direction": [0, 1, 0]},
                                       "secondary": {"body_axis": [0, -1, 0], "direction": [0, 0, 1]}},
                          "camera_mount": {"boresight": [0, 0, 1], "up": [0, -1, 0]}}}
}
```

Hay más ejemplos en `config/specs/` (SSO + GEO, formaciones, CW, Walker, TLE, órbitas aleatorias y modos de actitud, formas y una cámara en `tracking` en `ejemplo_actitud.json`; el mismo escenario con distorsión de barril, `k1 = -0.2`, en `ejemplo_distorsion.json`; cinco cámaras y cuatro objetivos para el filtro de Kalman en `ejemplo_kalman.json`; las mismas cámaras siguiendo a `filter_target` durante 6,4 h, con dos pasos separados por 6 h sin medidas, en `ejemplo_kalman_largo.json` (unos 4 min de simulación); dos prismas iguales, uno en `spin` y otro fijo, seguidos por una cámara con paso de 2 s y sin imágenes, para la curva de luz, en `ejemplo_curva_luz.json`).

### Crear una spec nueva: `config/specs/plantilla.json`

La plantilla contiene **todas** las opciones que admite una spec, escritas con su valor por defecto: el bloque `scenario` completo (tiempos, *flags*, `camera_config`, `photometry_config`, `stations_llh`), el bloque `member_fields` (σ del error de navegación de los observadores), la `seed` y un objetivo y un observador de ejemplo. Para un escenario nuevo:

1. Copiar `plantilla.json` en `config/specs/` con otro nombre.
2. Cambiar solo lo necesario. Por ejemplo, para guardar las imágenes: `"image_generation_flag": true` (conviene subir `Data_time_step_seconds`, porque se genera un PNG por paso y por cámara). Con `false` no se generan imágenes y el resultado son los vectores relativos observador–objetivo de `relative_vectors.csv`, que se escriben siempre.
3. Las claves que no se cambien pueden borrarse: el generador usa el mismo valor por defecto.

Una clave mal escrita en la spec, en `scenario` o en `member_fields` (p. ej. `"image_generation_flg"`) da un error que lista las claves admitidas. Sin `seed`, cada ejecución sortea una nueva y la imprime.

## Estructura del repositorio

```
├── config/
│   ├── specs/         # Specs de escenario escritas a mano; plantilla.json lista todas las opciones
│   ├── generated/     # Configuraciones completas generadas a partir de las specs
│   └── tle/           # Archivos TLE de ejemplo
├── data/              # Kernels SPICE y catálogo Hipparcos
├── SIRIUS_Estimation/ # Paquete aparte de estimación (Kalman y Monte Carlo) que lee las salidas de SIRIUS
│   ├── Project.toml     # Depende de SIRIUS por ruta ([sources], carpeta de arriba); Manifest.toml propio
│   ├── config/
│   │   ├── kalman_config.json    # Configuración del filtro (preparada para ejemplo_kalman.json y ejemplo_kalman_largo.json)
│   │   └── mc_config.json        # Configuración del Monte Carlo (rutas relativas a esta carpeta)
│   ├── src/
│   │   ├── SIRIUS_Estimation.jl  # Módulo raíz del paquete
│   │   ├── Inputs.jl             # Estructuras de datos y lectores de los CSV de salida de SIRIUS (estados de observadores, LOS, verdad del RSO)
│   │   ├── UKF.jl                # Núcleo genérico del filtro de Kalman unscented: puntos sigma, predicción y actualización con f y h como funciones
│   │   ├── Measurements.jl       # Modelo de medida LOS: dirección prevista h(x), vector de medidas y covarianza R (LOS + error del observador)
│   │   ├── Initialization.jl     # Arranque del filtro: triangulación de las primeras LOS, velocidad por interpolación cuadrática y P0
│   │   ├── OrbitStates/          # Variables del estado orbital: conversión desde y hacia cartesianas y ecuaciones de movimiento
│   │   │   ├── OrbitStates.jl         # Módulo: tipo OrbitStateType, funciones que define cada juego de variables, registro y conversión de covarianzas
│   │   │   ├── cartesian.jl           # Posición y velocidad (Cartesian)
│   │   │   └── modified_equinoctial.jl # Elementos equinocciales modificados p, f, g, h, k, L (ModifiedEquinoctial)
│   │   ├── Dynamics.jl           # Dinámica del filtro: propagación de un estado en cualquier juego de variables (dos cuerpos y armónicos, como SIRIUS) y ruido de proceso Q
│   │   ├── Config.jl             # Lectura de kalman_config.json en el struct KalmanConfig
│   │   ├── ObserverErrors.jl     # Incertidumbre de la posición de los observadores según el tipo de error de navegación (constante o propagada con la órbita)
│   │   ├── Diagnostics.jl        # Errores frente a la verdad, σ del filtro, DOP de la geometría y tiempo de convergencia
│   │   ├── Filter.jl             # Bucle del UKF sobre las LOS (run_filter), con su historial
│   │   ├── Outputs.jl            # CSV del filtro (errores por componente, módulos y summary.csv)
│   │   ├── Figures.jl            # Gráficas del filtro en PNG con CairoMakie (error ±3σ, módulo, DOP, observadores)
│   │   ├── KalmanRun.jl          # Proceso completo sobre una carpeta de resultados de SIRIUS (run_kalman)
│   │   ├── MonteCarloStats.jl    # Tablas del Monte Carlo (mc_summary.csv y estadísticas por número de observadores)
│   │   ├── MonteCarloFigures.jl  # Gráficas del Monte Carlo en PNG con CairoMakie
│   │   └── MonteCarloRun.jl      # Monte Carlo completo a partir de mc_config.json (run_montecarlo)
│   ├── scripts/
│   │   ├── kalman.jl             # Lanzador de terminal del filtro
│   │   ├── montecarlo.jl         # Lanzador de terminal del Monte Carlo
│   │   └── run_kalman_vscode.jl  # Lanzador del filtro para VS Code (se elige la carpeta de resultados)
│   └── test/
│       ├── runtests.jl           # Pruebas del paquete (cada archivo en su propio módulo)
│       ├── test_inputs.jl        # Pruebas de Inputs con CSV escritos a mano
│       ├── test_ukf.jl           # Pruebas del UKF, con la equivalencia con el Kalman lineal
│       ├── test_measurements.jl  # Pruebas del modelo de medida LOS (h y estructura de R)
│       ├── test_initialization.jl # Pruebas del arranque (triangulación y velocidad exactas con una parábola)
│       ├── test_dynamics.jl      # Pruebas de la dinámica en los dos juegos de variables (órbita circular, conservación de energía y momento angular, armónicos) y de Q
│       ├── test_orbit_states.jl  # Pruebas de OrbitStates (elementos y jacobiano a mano, ida y vuelta, ecuaciones de movimiento, covarianzas)
│       ├── test_config.jl        # Pruebas de la lectura de la configuración
│       ├── test_observer_errors.jl # Pruebas de la incertidumbre de los observadores (constante, y creciente frente a Clohessy-Wiltshire)
│       ├── test_diagnostics.jl   # Pruebas de errores, σ, DOP (dos LOS perpendiculares) y convergencia
│       ├── test_outputs.jl       # Pruebas de los CSV del filtro
│       ├── test_filter.jl        # Prueba del filtro completo con un escenario sintético sin ruido, en los dos juegos de variables
│       ├── test_figures.jl       # Pruebas de las gráficas (se escriben las 14 PNG)
│       └── test_montecarlo.jl    # Pruebas del Monte Carlo sin simular (utilidades, tablas y estadísticas)
├── output/            # Resultados de simulación (ignorado por git)
├── test/
│   ├── runtests.jl                 # Ejecuta todas las pruebas (cada archivo en su propio módulo)
│   ├── test_attitude.jl            # Pruebas del módulo Attitude (convenciones del T6 y modos)
│   ├── test_camera.jl              # Pruebas de CameraSim (intrínsecos, proyección pinhole, FOV del sensor, PSF, flujo, exclusión solar, Tierra en la imagen y su brillo)
│   ├── test_environment.jl         # Pruebas de las tablas de salida de Environment (geometría relativa, relative_vectors.csv)
│   ├── test_geometry.jl            # Pruebas de Geometry (mallas, L_c, ejes, bloque shape, sorteos)
│   ├── test_integrators.jl         # Pruebas de Integrators (Simpson exacto, orden 4, estado vectorial)
│   ├── test_photometry.jl          # Pruebas de Photometry (placa de una faceta, ley 1/d², sombra)
│   ├── test_propagator.jl          # Pruebas de Propagator (instantes de salida = malla 0:Δt:T)
│   ├── test_scenario.jl            # Pruebas del generador (reproducibilidad, elementos ↔ r-v, SSO)
│   ├── test_transformations.jl     # Pruebas de Transformations (Kepler, ERA, ECEF ↔ ECI, WGS84)
│   └── test_visibility.jl          # Pruebas de Visibility (función de sombra, línea de visión, ángulo Sol-boresight, Tierra vista desde el observador)
├── scripts/
│   ├── main.jl                     # Lanzador de terminal: lee los argumentos y llama a run_spec (src/Simulation.jl)
│   ├── generate_config.jl          # Spec → JSON de escenario
│   ├── benchmark.jl                # Tiempo y memoria de la propagación y de la simulación completa de una spec
│   ├── compare_dcm_to_quat.jl      # Precisión de la fórmula del T6 frente a Markley (DCM → cuaternión) cerca de 180°
│   ├── run_simulation_vscode.jl    # Lanzador de la simulación para VS Code (se elige la spec)
│   └── reduce_hipparcos_catalog.py # Reducción del catálogo Hipparcos
└── src/
    ├── SIRIUS.jl           # Módulo raíz del paquete SIRIUS: incluye todos los submódulos
    ├── Types.jl            # Tipos de datos (State, TrajectoryData, AttitudeData…)
    ├── Constants.jl        # Constantes físicas (MU_EARTH, R_EARTH, J2_EARTH, OMEGA_EARTH, WGS84, SUN_VMAG…)
    ├── Parameters.jl       # Parámetros maestros del programa (no los elige el usuario; ver abajo)
    ├── Integrators.jl      # Integradores de paso fijo (runge_kutta_4), genéricos para cualquier estado
    ├── JSON_utils.jl       # Lectores y validadores comunes de los bloques del JSON (claves, números, semillas)
    ├── Transformations.jl  # Rotaciones y conversiones de sistemas de referencia
    ├── Attitude/           # Actitud de objetivos y observadores y montaje de la cámara (ver abajo)
    │   ├── Attitude.jl       # Tipo base, registro de modos, lectura del bloque "attitude", bind_attitude
    │   ├── Quaternions.jl    # Cuaternión, Euler, DCM elementales, sorteo uniforme y propagación con RK4 (T6)
    │   ├── Frames.jl         # LVLH, direcciones de apuntado y método TRIAD
    │   ├── Mount.jl          # Bloque "camera_mount" (C_cb) y orientación de la cámara C_ci
    │   └── modes/            # spin, random, fixed, pointing, tracking
    ├── Visibility.jl       # Función de sombra de la Tierra (umbra/penumbra), línea de visión, ángulo Sol-eje óptico y Tierra que tapa el cielo
    ├── Environment.jl      # Lectura de configuración, SPICE, dirección del Sol, error de navegación, exportación CSV (también los vectores relativos)
    ├── Propagator.jl       # Propagación orbital (load_coefs_n4 y accel_earth_perturbations también los usa SIRIUS_Estimation)
    ├── Geometry/           # Forma de los objetivos (ver abajo)
    │   ├── Geometry.jl       # Bloque "shape", registro de formas, sorteo, ópticas y generate_debris
    │   ├── Meshes.jl         # Mallas, normales y áreas; envolvente convexa del fragmento
    │   ├── Population.jl     # Modelo de población (clases y tamaños de ESA) para los sorteos
    │   └── shapes/           # sphere, prism, plate, cylinder, cone, trunk, fragment
    ├── Photometry.jl       # Magnitud aparente (modelo de Phong por facetas)
    ├── Camera_sim.jl       # Generación de imagen con la orientación de la cámara: estrellas, PSF, fondo, ruido
    ├── Visualization.jl    # Visualización 3D de órbitas (GLMakie)
    ├── Simulation.jl       # Flujo completo: run_spec (spec → JSON → simulación) y run_simulation, por pasos
    └── Scenario/           # Generador de escenarios (ver abajo)
        ├── Scenario.jl       # Registros de plugins y autocarga
        ├── Builder.jl        # Valores por defecto, validación y escritura del JSON
        ├── Orbital_utils.jl  # Utilidades orbitales (SSO, LTAN, Kepler, r-v ↔ elementos)
        ├── Relative_utils.jl # Movimiento relativo (LVLH → elementos)
        ├── Orbits/           # keplerian, LEO, SSO, GEO, random_LEO
        ├── Patterns/         # single, formation, walker, tle
        └── Layouts/          # along_track, element_offsets, cw_state, cw_ellipse, pco
```

### Generador de escenarios (`Scenario`)

Convierte una *spec* corta en el JSON completo que lee `Environment.load_config`. Los valores que la spec no indica se toman de `DEFAULT_TEMPLATE` y `DEFAULT_MEMBER_FIELDS` (`Builder.jl`), los mismos que lista `config/specs/plantilla.json`. Se basa en tres tipos de *plugin*, cada uno en su carpeta:

| Tipo | Qué define | Tipos disponibles |
|---|---|---|
| `Orbits/` | Elementos keplerianos de un objeto | `keplerian`, `LEO`, `SSO`, `GEO`, `random_LEO` |
| `Patterns/` | Cómo se generan los miembros de un grupo | `single`, `formation`, `walker`, `tle` |
| `Layouts/` | Disposición de una formación respecto al *chief* | `along_track`, `element_offsets`, `cw_state`, `cw_ellipse`, `pco` |

Para añadir un tipo nuevo basta con crear un archivo en la carpeta correspondiente y registrarlo con `register_orbit!`, `register_pattern!` o `register_layout!`. No hay que modificar nada más.

Cada grupo de objetivos debe definir su actitud con un bloque `attitude` y su forma con un bloque `shape`; cada grupo de observadores, su actitud con `attitude` y, opcionalmente, el montaje de su cámara con `camera_mount`. Se aplican a todos los miembros del grupo. En el modo de actitud `random` y en las formas, cada miembro recibe su propia semilla a partir de la `seed` de la spec; lo que la forma no indica se sortea por miembro y se escribe ya resuelto (medidas concretas y `seed`) en el JSON generado. Una forma puede llevar su propia `seed` en la spec: entonces todos los miembros del grupo la comparten (misma malla y mismas propiedades ópticas), útil para comparar el mismo objeto con actitudes distintas.

### Actitud de objetivos y observadores (`Attitude`)

Cada objetivo y cada observador del JSON del simulador lleva un bloque `attitude` obligatorio con un modo (`type`). En los observadores describe la actitud del satélite, no la de la cámara. El módulo lo valida y calcula la DCM cuerpo → ECI en cada instante:

| Modo | Parámetros | Comportamiento |
|---|---|---|
| `spin` | `w_deg_s`, `w_dir` (ejes cuerpo), orientación inicial opcional | Giro con ω constante alrededor de un eje fijo en el cuerpo |
| `random` (solo objetivos) | `seed` (opcional; el generador pone una por miembro) | Orientación inicial uniforme, eje uniforme y \|ω\| uniforme en el rango del parámetro maestro `RANDOM_W_RANGE_DEG_S`; luego como `spin` |
| `fixed` | `frame` (`ECI` o `LVLH`), orientación | Orientación constante respecto a ECI o a la órbita |
| `pointing` | `primary` y `secondary`: `body_axis` + `direction` | Eje primario hacia `nadir`, `zenith`, `velocity`, `orbit_normal`, `sun` (con `-` para invertir) o un vector ECI; el secundario fija el giro (TRIAD) |
| `tracking` (solo observadores) | `objective`; `roll`: `body_axis` + `direction` | El boresight de la cámara apunta en cada instante al objetivo indicado; `roll` fija el giro del satélite alrededor de ese eje (TRIAD) |

La orientación se da como cuaternión `q` o como `euler_deg` + `sequence`. Para añadir un modo basta con crear un archivo en `src/Attitude/modes/` y registrarlo con `register_attitude!` (con `roles` si solo vale para objetivos u observadores). Detalle de cada modo: `?parse_spin`, `?parse_random`, `?parse_fixed`, `?parse_pointing`, `?parse_tracking`.

**Montaje de la cámara (`camera_mount`, observadores):** `boresight` (eje de visión) y `up` (dirección que sale arriba en la imagen), ambos en ejes cuerpo del satélite; `up` no puede ser paralelo a `boresight`. Sin bloque se usa `boresight = [0, 0, 1]`, `up = [0, -1, 0]` (ejes cámara = ejes cuerpo) y se avisa; el generador escribe el bloque en el JSON. Detalle: `?parse_camera_mount`, `?camera_dcm_history`. Los intrínsecos de la cámara no cambian: siguen saliendo de `fov_deg` y la resolución de `camera_config`.

### Forma de los objetivos (`Geometry`)

Cada objetivo lleva un bloque `shape` obligatorio con `type` y, opcionalmente, sus medidas en metros (todas o ninguna):

| `type` | Medidas | L_c = (X + Y + Z)/3 | Ejes cuerpo | Sin medidas, tamaño de |
|---|---|---|---|---|
| `sphere` | `radius_m` | 2r | Origen en el centro | objetos de misión |
| `prism` | `x_m`, `y_m`, `z_m` | (x + y + z)/3 | Origen en el centro, aristas según x, y, z; z longitudinal (sorteado: z ≥ x ≥ y) | satélites |
| `plate` | `x_m`, `y_m`, `thickness_m` | (x + y + t)/3 | Origen en el centro, z normal a la placa | objetos de misión |
| `cylinder` | `radius_m`, `height_m` | (4r + h)/3 | Origen en el centro, z eje de revolución | etapas de cohete |
| `cone` | `radius_m`, `height_m` | (4r + h)/3 | Origen en la base, z hacia el vértice | objetos de misión |
| `trunk` | `radius_m`, `top_radius_m`, `height_m` | (4R + h)/3 | Origen en la base mayor, z hacia la menor | objetos de misión |
| `fragment` | `lc_m` | `lc_m` | Origen en el centroide, ejes principales (x mayor) | fragmentos |

- **Medidas concretas:** se usan tal cual, sin mínimo. Si L_c < `SHAPE_LC_MIN_M` se avisa de que el objetivo probablemente no se verá en la imagen.
- **Sin medidas** (`{"type": "cylinder"}`): se sortean las proporciones de la forma y el tamaño de la clase indicada en la tabla.
- **`{"type": "random"}`:** se sortean la clase de objeto, la forma y las medidas según la población real (ver *Modelos físicos*); el JSON generado añade la `class` sorteada.
- **`seed`:** semilla de la malla del fragmento y de las propiedades ópticas. Si la spec no la da, el generador pone una por miembro; si la da, la usan todos los miembros del grupo, también los de una formación o constelación. `class` no se escribe en la spec.

Para añadir una forma basta con crear un archivo en `src/Geometry/shapes/` y registrarlo con `register_shape!` (contrato en la cabecera de `src/Geometry/Geometry.jl`). Detalle: `?parse_shape`, `?resolve_shape`, `?generate_debris`. Los paneles solares y la importación de modelos STP/STL/OBJ quedan para más adelante.

### Parámetros maestros (`Parameters`)

`src/Parameters.jl` reúne los parámetros de configuración del programa que fijamos los desarrolladores y que **no** se eligen en el JSON (a diferencia de `Constants.jl`, que solo tiene constantes físicas). Cambiarlos afecta a todos los escenarios. Contiene:

- `RANDOM_W_RANGE_DEG_S = (0.5, 5.0)`: rango de |ω| (°/s) del modo de actitud `random`.
- `ATTITUDE_MAX_STEP_DEG = 1.0`: ángulo máximo (°) que gira el cuerpo en un subpaso del RK4 de la actitud (ver Modelos físicos).
- `SHAPE_LC_MIN_M = 0.10`: L_c mínima (m) de los objetivos con medidas sorteadas.
- Modelo de población de las formas sorteadas: `SHAPE_CLASS_COUNTS`, `SHAPE_WEIGHTS_BY_CLASS`, `FRAGMENT_LC_BREAKS_M`, `FRAGMENT_LC_BETAS`, `PAYLOAD_AREA_BINS_M2`, `ROCKET_BODY_AREA_BINS_M2`, `MISSION_RELATED_LC_RANGE_M` y los rangos de proporciones de cada forma (`PRISM_RATIO_RANGE` … `TRUNK_RADIUS_RATIO_RANGE`). Cada uno indica su fuente en el archivo.
- Coeficientes ópticos de cada material: `OPTICS_BODY`, `OPTICS_TOP`, `OPTICS_PANEL` (medias y σ de absorción y reflexión especular, CE2 de Ortiz).
- Resolución de las mallas: `SPHERE_MESH_DIVISIONS = (20, 20)`, `CYLINDER_MESH_DIVISIONS = 20`, `CONE_MESH_DIVISIONS = 50` y `FRAGMENT_NUM_POINTS_RANGE = (10, 30)`.
- Escenarios: `RANDOM_LEO_ALTITUDE_RANGE_KM = (400, 2000)` (altura por defecto de `random_LEO`), `CW_MAX_ECC = 0.01` y `CW_MAX_RATIO = 1e-3` (avisos de validez de Clohessy–Wiltshire) y `TLE_MAX_DAYS = 3` (aviso por TLE antiguo).
- Propagación orbital: `PROPAGATOR_RELTOL = PROPAGATOR_ABSTOL = 1e-11` (tolerancias de `Vern9`).
- Cámara: `FOV_PREFILTER_MARGIN = 1.25` (margen del cono de prefiltro sobre la esquina del sensor), `EARTH_COVERAGE_GRID_SIZE = 64` (rayos por lado de la malla que mide la Tierra en la imagen) y `EARTH_ALBEDO = 0.34` (albedo medio de la Tierra, Montenbruck y Gill, 2000, sec. 3.7.1).
- Visibilidad: `EARTH_ATMOSPHERE_ALTITUDE_KM = 100` (altura de la atmósfera que tapa la línea de visión; línea de Kármán).

Criterio: aquí van los valores que cambian el modelo o los resultados y que se podrían querer ajustar; las tolerancias que solo protegen un cálculo se quedan junto a su función.

## Modelos físicos

- **Propagación orbital:** gravedad central más armónicos zonales y teserales EGM2008 hasta grado y orden 4 (Montenbruck & Gill, 2000), integrada con `Vern9` (tolerancias `PROPAGATOR_RELTOL`/`PROPAGATOR_ABSTOL` = 1e-11). Unidades: km, km/s; sistema inercial ECI (J2000).
- **Variables del estado en el filtro de Kalman (`SIRIUS_Estimation.OrbitStates`):** posición y velocidad, o elementos equinocciales modificados p = a(1 − e²), f = e cos(ω+Ω), g = e sin(ω+Ω), h = tan(i/2) cos Ω, k = tan(i/2) sin Ω y L = Ω + ω + ν (Walker et al., 1985, ec. 2 y 9, con la errata de 1986; mismas ecuaciones en Pontani, 2021), respecto a ECI, con p en km y L en rad. Sin perturbaciones solo cambia L. Las fuerzas y el integrador son los mismos en los dos casos. La covarianza inicial y Q se definen en posición y velocidad y se convierten con el jacobiano J = ∂[r; v]/∂s (`?covariance_from_cartesian`), una aproximación lineal. Límites: i = 180° es singular; L se acumula sin reducirse a 0–360°; tras horas sin medidas, la σ de los CSV y las gráficas (convertida a posición y velocidad con J) es orientativa, porque la región de incertidumbre real es curva; y a mitad de órbita, sin medidas, la covarianza del filtro es demasiado pequeña en alguna combinación de elementos.
- **Actitud de los objetivos:** convenciones del tema T6 (*Attitude Kinematics*). Cuaternión escalar primero, `C(q) = (q_η² − q_vᵀq_v) I + 2 q_v q_vᵀ − 2 q_η [q_v×]` como DCM referencia → cuerpo; Euler con secuencia `abc` y `C = C_c(θ3) C_b(θ2) C_a(θ1)`. El simulador usa la DCM cuerpo → ECI (`AttitudeData.DCM_b2i`, la transpuesta).
  - `spin`/`random`: se propaga el cuaternión con la cinemática del T6, `q̇ = ½ Ω(ω) q`, integrada con Runge-Kutta 4 (`?runge_kutta_4`, `?quat_step`). Cada intervalo de salida Δt se divide en `n = ⌈|ω| Δt / θ_max⌉` subpasos, con θ_max = `ATTITUDE_MAX_STEP_DEG`, porque el error del RK4 depende del ángulo girado por paso y no del tiempo; con 1° el error de fase es ≈ 8e-13 rad por subpaso (≈ 3e-10 rad por vuelta). El cuaternión se renormaliza tras cada subpaso, porque el RK4 no conserva |q| = 1. Se usa RK4 y no la solución exacta para ω constante, `exp(½ Ω Δt)`, porque sirve igual cuando ω varíe (dinámica con inercia). La DCM cuerpo → ECI de cada instante es `C(q)ᵀ`. Sin inercia: el giro con ω constante solo es dinámicamente consistente si ê es un eje principal de inercia (hipótesis aceptada con el tutor, porque los objetos se ven como puntos).
  - DCM → cuaternión (actitud inicial con ángulos de Euler y salida `relative_vectors.csv`): algoritmo de Markley (Markley y Crassidis, 2014, sec. 2.9.3, ec. 2.135). Con C se forman cuatro vectores iguales a 4 q_k q y se normaliza el de mayor |q_k| (el de q_η si tr C es el mayor de tr C y C_ii); vale para cualquier giro, también de 180°, donde la fórmula del T6 (diap. 36) divide por q_η = cos(φ/2) = 0. Se devuelve el cuaternión con q_η ≥ 0 (q y −q son la misma actitud) (`?dcm_to_quat`). Un `q` escrito en el JSON se usa sin convertir.
  - `random`: orientación uniforme (cuaternión a partir de cuatro normales), eje uniforme en la esfera y |ω| uniforme en `RANDOM_W_RANGE_DEG_S` (0,5–5 °/s).
  - LVLH (igual que en `Relative_utils.jl`): x radial, z normal al plano orbital (r × v), y = z × x.
  - `pointing`: método TRIAD con r, v (ECI) y la dirección del Sol (geocéntrica, SPICE). Error si las dos direcciones son paralelas en algún instante.
  - `tracking`: TRIAD con el boresight de la cámara en ejes cuerpo hacia la línea de visión û = (r_obj − r_obs)/|r_obj − r_obs| y `roll.body_axis` hacia `roll.direction`. Supuestos: posiciones reales (no las de navegación `nav_`), sin tiempo de luz ni aberración (≈ 5″ en LEO, frente a ≈ 95″ por píxel con 27° y 1024 px); se apunta al objetivo aunque esté eclipsado u oculto.
- **Entorno:** dirección del Sol con SPICE (DE440s), sombra de la Tierra y línea de visión entre observador y objetivo. La sombra es la función de sombra ν de Montenbruck y Gill (2000, sec. 3.4.2): fracción del disco solar que ve el objetivo, del solape de los discos aparentes del Sol y de la Tierra (radio R⊕, sin atmósfera); ν = 1 iluminado, 0 en umbra y entre 0 y 1 en penumbra (`?shadow_function`). La Tierra tapa la línea de visión como una esfera de radio R⊕ + `EARTH_ATMOSPHERE_ALTITUDE_KM` (100 km, la línea de Kármán: cerca del limbo la atmósfera absorbe y desvía la luz), salvo que un extremo esté por debajo de esa altura, como una estación en tierra; entonces se usa R⊕ (`?earth_occulting_radius`).
- **Geometría de los objetos:** cuerpos triangulados (prismas, esferas, placas, cilindros, conos, troncos y fragmentos) en ejes cuerpo, con medidas en m y mallas en km (áreas en km², las de la fotometría). Conos y troncos: solo superficie lateral exterior, sin bases (superficies abiertas). Fragmentos: envolvente convexa de 10–30 puntos aleatorios, en sus ejes principales y escalada a la longitud característica del NASA Standard Breakup Model, L_c = (X + Y + Z)/3. Sin paneles solares (pendiente).
  - **Ópticas:** coeficientes C_abs, C_spec, C_diff con normales truncadas alrededor de valores nominales (CE2 de Ortiz); el prisma pondera cuerpo y tapas ±z por área, la placa usa el material de panel. Todo lo aleatorio de un objetivo usa su `seed`.
  - **Modelo de población** (formas sorteadas), con datos de ESA's Annual Space Environment Report, issue 10.1 (2026): la clase de objeto se sortea en proporción a los objetos catalogados en LEO (tabla 3.1: 59,5 % satélites, 33,9 % fragmentos, 3,8 % etapas, 2,8 % objetos de misión con L_c ≥ 10 cm); los fragmentos siguen N(>L_c) ∝ L_c^−β por tramos (β = 2,17 de 1 mm a 1 cm y 1,36 de 1 a 10 cm, de MASTER 2026; β = 1,6 de 10 cm a 1 m, NASA SBM) y, si L_min < 10 cm, su peso crece con esa ley; el área media de satélites y etapas sale de los histogramas de las figuras 3.1b y 3.2b (lectura aproximada) y se convierte en tamaño con el teorema de Cauchy (área proyectada media = superficie/4, cuerpo convexo); los objetos de misión tienen L_c log-uniforme en 0,1–3 m (supuesto). Las proporciones de cada forma son uniformes en rangos aproximados de objetos reales. Supuestos: clase → forma (satélite → prisma, etapa → cilindro, fragmento → fragmento, objeto de misión → placa, cono o tronco) y clase independiente del tamaño por encima de 10 cm; el área de los satélites incluye paneles, así que el prisma equivalente sale mayor que el cuerpo real.
- **Fotometría:** modelo de Phong por facetas (componentes difusa y especular) para obtener la magnitud aparente V. El flujo se multiplica por la función de sombra ν, así que en penumbra V = V_Phong − 2,5 log₁₀ ν (con ν = 0,5, 0,75 mag más débil); en umbra el objetivo no se ve.
- **Orientación de la cámara:** ejes cámara dextrógiros (x_c derecha de la imagen, y_c abajo, z_c = boresight), coherentes con el T6 (triedros dextrógiros, det C = +1). `C_cb` sale de `camera_mount` (filas: x_c, y_c, z_c en ejes cuerpo) y `C_ci = C_cb · C_bi` en cada instante; su fila 3 es el boresight en ECI. Proyección pinhole (= gnomónica TAN, CE3 de I. Ferrando) con los intrínsecos de `camera_config` y la matriz K de la *Memoria Nagoya* (ec. 2.5): coordenadas normalizadas `x' = x_c/z_c`, `y' = y_c/z_c`, distorsión de Brown–Conrady (Brown, 1966 y 1971; el modelo de OpenCV y de `cameraIntrinsics` de MATLAB) `x'' = x' R + 2p1 x'y' + p2 (r² + 2x'²)`, `y'' = y' R + p1 (r² + 2y'²) + 2p2 x'y'`, con `R = 1 + k1 r² + k2 r⁴ + k3 r⁶` (`?distort`), y píxeles `u = f_x x'' + α y'' + u0`, `v = f_y y'' + v0` (`?radec_to_pixels!`). Las direcciones fuera del dominio de validez de la distorsión radial (donde `r R(r)` deja de crecer y la imagen se doblaría) no se proyectan. Claves: `resolution_x`, `resolution_y`, `fx_px`, `fy_px` (focales en px por radián; obligatorias), `u0_px`, `v0_px` (punto principal; `null` u omitidos = centro, (N + 1)/2) y `skew_px` (α, por defecto 0), y el bloque `distortion` con `k1`, `k2`, `k3`, `p1`, `p2` (cada uno por defecto 0; los mismos que `RadialDistortion` y `TangentialDistortion` de MATLAB). Píxeles desde 1 (el píxel k ocupa [k − ½, k + ½]), como en MATLAB; para intrínsecos de OpenCV, que cuenta desde 0, hay que sumar 1 a u0 y v0. El FOV ya no es una entrada: una fuente se ve si su píxel cae dentro del sensor (FOV rectangular, con las esquinas) y el FOV se calcula e imprime (`?sensor_fov_deg`); con el punto principal centrado, `FOV_x = 2 atan(N_x/2f_x)`. Los valores por defecto (`f_x = f_y = 512/tan(13,5°)`) dan el FOV de 27° del antiguo `fov_deg`. Antes de proyectar, el catálogo se filtra con un cono que contiene todo el sensor, con las esquinas pasadas a dirección deshaciendo K y la distorsión (`?prefilter_cone_deg`, `?undistort`). El FOV impreso es el nominal de K, sin distorsión. La PSF es una gaussiana con FWHM `fwhm_deg` pasada a píxeles con la escala del centro de la imagen en cada eje (`f_x · fwhm`, `f_y · fwhm`): circular con píxeles cuadrados y elíptica si `f_x ≠ f_y`. Con actitud constante en ECI el campo estelar se calcula una vez; si cambia, en cada imagen. La proyección anterior (RA/Dec con el norte arriba y el este a la derecha) daba la imagen en espejo (det = −1); ahora, con el norte arriba, el este sale a la izquierda, como en un sensor real, y los píxeles de `debris_positions.csv` cambian respecto a versiones anteriores.
- **Cámara:** catálogo Hipparcos dentro del campo de visión, PSF gaussiana, fondo, ruido Poisson, ruido de lectura y *bias*. Las medidas LOS se exportan con error. Por cada observador se escriben siempre `los_measurements.csv`, `state_measurements.csv`, `relative_vectors.csv` (ver abajo), `debris_positions.csv` (RSOs en el campo de visión con su posición en píxeles y su magnitud V en cada instante) y `frame_status.csv` (en cada instante: ángulo entre el Sol y el eje óptico, en °; si la cámara está deslumbrada; si la Tierra está en la imagen; fracción de la imagen que ocupa la Tierra y fracción que es Tierra de día); los PNG solo con `image_generation_flag = true`.
- **Vectores relativos (`relative_vectors.csv`):** la salida sin imágenes, para estimar la actitud. Una fila por medida LOS (instante y RSO visible) con:
  - medidas (si `navigation_error_flag`): dirección observador→RSO con ruido en ejes cámara (`los_cam_*_meas`, la que da la cámara) y en ECI (`los_eci_*_meas`);
  - `Vmag` (sin ruido) y dirección del Sol en ECI (`sun_eci_*`);
  - referencia verdadera (solo para validar): ρ = r_obj − r_obs en ECI y en ejes cámara, ρ_c = C_ci ρ (km; `rho_eci_*_true`, `rho_cam_*_true`), distancia, ángulo de fase Sol-objetivo-observador y actitud del RSO como cuaternión C_bi, escalar primero (`q_bi_*_true`) y orientación de la cámara como cuaternión C_ci (`q_ci_*_true`), con q_η ≥ 0 (`?dcm_to_quat`); con las dos se obtiene la actitud del RSO respecto a la cámara (pose), C_cb = C_ci C_ib = C(q_ci) C(q_bi)ᵀ; al comparar con una estimación, el signo no cuenta: el error de actitud es 2 acos|q_est · q_true|.
  Sigue la Memoria Nagoya (ec. 2.27 y 3.9: posición relativa en ejes cámara) y sirve tanto para la actitud del RSO (pose o curva de luz) como para la del observador (`?build_relative_vectors_df`).
- **Tierra delante de la cámara:** las estrellas que tapa la Tierra no se pintan (`?hide_stars_behind_earth`): el rayo desde el observador en su dirección choca con la esfera de radio R⊕ + h_atm (`?earth_ray_hit`); los RSOs tapados ya los quita la línea de visión. Si se generan imágenes, la Tierra se pinta como una superficie lambertiana de albedo uniforme `EARTH_ALBEDO` (`?paint_earth!`): cada píxel cuyo rayo choca con ella en un punto P recibe un flujo de magnitud V = V☉ − 2,5 log₁₀(A cos θ☉ Ω_pix / π), con cos θ☉ = máx(0, P̂ · û☉) y Ω_pix = cos³γ/(f_x f_y) el ángulo sólido del píxel (Montenbruck y Gill, 2000, ec. 3.137; V☉ = −26,7 como en el CE2 de Ortiz), que pasa por el mismo ruido y estiramiento que estrellas y RSOs. A pleno Sol un píxel de 97″ tiene V ≈ −7,6, así que la Tierra de día es lo más brillante de la imagen y un RSO puntual delante de ella (V ≤ 10) no destaca; de noche o con el observador en eclipse no aporta luz. Supuestos: albedo igual en toda la Tierra, sin nubes ni brillo especular del océano, superficie en la esfera de radio R⊕ + h_atm y ángulo sólido del píxel sin la distorsión. Los RSOs delante de la Tierra iluminada siguen en las medidas LOS y en `debris_positions.csv` (decidir si se detectan corresponde al objetivo de magnitud). En `frame_status.csv`, `earth_fraction` y `earth_daylight_fraction` se miden con una malla de 64 × 64 rayos (un punto de la Tierra es de día si P · û☉ > 0, sin crepúsculo), e `is_earth_in_view` además con los píxeles del borde del sensor, para no perder una Tierra que solo asoma por una esquina (`?earth_coverage`). Si el disco de la Tierra (semiángulo sin ρ⊕ = (R⊕ + h_atm)/|r_obs|) no toca el cono de prefiltro, no se lanza ningún rayo. Con actitud constante, `observed_star_catalog.csv` es el del campo estelar sin descontar la Tierra.
- **Exclusión solar:** si el Sol está a menos de `camera_config.sun_exclusion_deg` (semiángulo del parasol; por defecto 30°, típico de sensores estelares) del eje óptico, θ☉ = arccos(b̂ · û☉) con b̂ la fila 3 de `C_ci` (`?sun_boresight_angle_deg`), la luz solar satura la imagen: en ese instante no hay PNG, estrellas, posiciones de RSOs ni medidas LOS, y queda marcado en `frame_status.csv`. Sustituye al cono de deslumbramiento por objetivo del CE2 de Ortiz (`photometry_config.glare_angle_deg`, eliminado), porque lo que se satura es la cámara, no el objetivo.
- **Magnitud límite:** `camera_config.Vmag_lim` (por defecto 10) es la magnitud más débil que detecta la cámara: se aplica a las estrellas del catálogo y a los RSOs. Un RSO con V > `Vmag_lim` no se dibuja ni sale en `debris_positions.csv`, en las medidas LOS ni en `relative_vectors.csv` (`?build_debris_catalog`).
- **Error de navegación de los observadores** (si `navigation_error_flag`): diferencia entre la posición y velocidad verdaderas de un observador (`*_true` en `state_measurements.csv`) y las que cree tener (`*_meas`, las que usa el filtro de Kalman). Es gaussiano, con σ por eje ECI `position_sigma_km` (por defecto 0,015 km) y `velocity_sigma_km_s` (2e-5 km/s). Se elige con `navigation_error_type`:
  - `"propagated"` (por defecto): un solo error en el instante inicial, que se propaga con la órbita y crece (hasta 1–3 km en 6 h). Representa un observador que solo conoce su órbita al principio (`?nav_err!`).
  - `"gnss"`: un error nuevo en cada instante, que no crece. Representa un observador con receptor GNSS, como NEOSSat, que lleva dos receptores GPS (Abbasi et al., NEO and Debris Detection Conference, ESA, 2019, sec. 2); el orden de magnitud es el de una solución cinemática a bordo, unos 10 m (DLR, *Real-Time Onboard Navigation*). Supuesto: errores independientes entre instantes; en un receptor real, los de instantes cercanos se parecen (`?gnss_nav_err!`).
- **Incertidumbre de los observadores en el filtro (`SIRIUS_Estimation.ObserverErrors`):** entra en R de cada medida LOS (`?build_single_los_covariance`) y depende de `navigation_error_type` de `kalman_config.json`. Con `"gnss"`, la covarianza de la posición es constante, diag(σ_r²). Con `"propagated"`, es P(t) = Φ P₀ Φᵀ (Montenbruck y Gill, 2000, cap. 7), con P₀ = diag(σ_r², σ_v²) y Φ por diferencias finitas: se propagan la órbita medida y otras seis, cada una con una componente del estado inicial desplazada 1σ. Límite: el filtro trata el error de cada medida como independiente, pero con `"propagated"` es siempre el mismo sesgo, así que al promediar muchas medidas su covarianza sigue saliendo pequeña.
- **Escenarios:**
  - Órbitas SSO con inclinación calculada por J2 y RAAN a partir de la LTAN.
  - Formaciones con condiciones iniciales de Clohessy-Wiltshire, válidas para un *chief* casi circular (e < 0.01) y separaciones ≪ SMA. Después se propagan con la dinámica completa.
  - Constelaciones Walker T/P/F (*delta* y *star*).
  - TLE propagados con SGP4 y convertidos de TEME a J2000 (IAU-76/FK5, sin EOP).

## Validación y resultados

- `test/test_attitude.jl` (112 comprobaciones superadas con Julia 1.13.1): matrices de Euler 3-2-1 y 3-1-3 y cuaternión frente a las expresiones del T6; conversión DCM → cuaternión con el algoritmo de Markley (1000 actitudes al azar, ida y vuelta < 1e-12 y q_η ≥ 0; identidad y 180° alrededor de x, y, z, una por rama; a 1e-9 de 180°; en `spin`, un giro de 180° dado como `q` o con ángulos de Euler); la propagación con RK4 coincide con la solución analítica `C_ib(0) R(ê, ωt)` durante un día con paso de 2 s a 4 °/s (diferencia < 1e-6; ≈ 1,5e-7 según el análisis de error) y en un solo intervalo de 120 s a 2 °/s, 240 subpasos (< 1e-9), el número de subpasos es ⌈|ω|Δt/θ_max⌉ y se mantiene |q| = 1 tras 10⁵ pasos; el modo `spin` reproduce el antiguo `propagate_attitude` (diferencia < 1e-7; ≈ 2e-8 esperado) y cumple `dC_ib/dt = C_ib [ω×]`; |ω| de `random` dentro del rango maestro y `random` rechazado en los observadores y `tracking` en los objetivos; media de las DCM aleatorias ≈ 0 (orientación uniforme); `fixed` en LVLH y `pointing` alinean los ejes pedidos; `camera_mount` da C_cb ortogonal con det = +1 (identidad por defecto); en `tracking` el boresight apunta al objetivo (con la cámara en +z y en +x cuerpo) y `roll` queda en el plano pedido; con el norte arriba, el este sale a la izquierda de la imagen. Se ejecuta con `julia --project=. test/test_attitude.jl`.
- `test/test_geometry.jl` (602 comprobaciones superadas con Julia 1.12.7): área de la esfera ≈ 4πr² (−1,2 % por ser un poliedro inscrito), del prisma, y lateral del cono y del tronco frente a la analítica (< 1 %); envolvente convexa y L_c del fragmento igual a la pedida, con los ejes principales ordenados; L_c de las fórmulas frente a la malla de cada forma (< 2 %) y orientación de los ejes de cilindro y cono; errores de validación del bloque `shape` y aviso por debajo de `SHAPE_LC_MIN_M`; sorteos reproducibles, proporciones dentro de los rangos maestros, L_c ≥ 0,1 m y proporción de fragmentos y ley de potencias en 4000 objetivos `random`; `generate_debris` sin normales NaN para todas las formas. La envolvente convexa propia se comparó con `scipy.spatial.ConvexHull` en 50 fragmentos (misma área, volumen y número de caras). Se ejecuta con `julia --project=. test/test_geometry.jl`.
- `test/test_propagator.jl` (4 comprobaciones superadas con Julia 1.13.1): la trayectoria propagada tiene exactamente los instantes de la malla 0:Δt:T que usa `scripts/main.jl` para la dirección del Sol, también cuando T no es múltiplo de Δt (900 s con paso de 120 s → 8 instantes). Antes de la corrección del 2026-11-06 fallaba (9 instantes frente a 8). Se ejecuta con `julia --project=. test/test_propagator.jl`.
- `test/test_visibility.jl` (30 comprobaciones superadas con Julia 1.13.1): casos geométricos calculados a mano. Función de sombra: en el eje de la sombra, ν = 0; en el lado del Sol y sobre el polo, ν = 1; a 7000 km detrás de la Tierra, puntos a ±1 km de los radios analíticos de los conos de umbra (≈ 6345,9 km) y penumbra (≈ 6411,0 km) dan ν = 0, 0 < ν < 1 y ν = 1 donde corresponde; con el limbo de la Tierra sobre el centro del Sol, ν ≈ 1/2. LOS: bloqueada con la Tierra en medio, con el segmento 10 km por debajo del límite de la atmósfera o 10 km bajo la superficie, visible 10 km por encima de la atmósfera; un extremo 50 m bajo la superficie se proyecta y uno 200 km bajo ella no tiene LOS. Ángulo Sol-boresight: 0°, 90° y 180° con la cámara alineada con ECI y 20° con el eje óptico girado a +y. Tierra vista desde el observador: radio con la atmósfera o sin ella si un punto está dentro; semiángulo de 30° a 2R; un rayo hacia el centro choca en R y hacia fuera o en perpendicular no; direcciones a ρ⊕ ∓ 0,01° del nadir, tapada y visible. Se ejecuta con `julia --project=. test/test_visibility.jl`.
- `test/test_transformations.jl` (15 comprobaciones superadas con Julia 1.13.1): Kepler → cartesianas en órbita circular (r y v sobre los ejes), en perigeo y apogeo (a(1 ∓ e) y velocidad en el perigeo) y en una órbita general (energía −μ/2a, |h| = √(μa(1−e²)), inclinación y RAAN a partir de h); ERA en J2000 (280,46061837504°) y avance diario; rotación ECEF → ECI; WGS84 en el ecuador y en el polo (b = a(1 − f)).
- `test/test_photometry.jl` (8 comprobaciones superadas con Julia 1.13.1): placa de una faceta de 1 m² de frente al Sol y al observador, F = Φ (C_diff + C_spec) A / d²; al duplicar la distancia la magnitud aumenta 5·log10(2) ≈ 1,505; la normal girada con la DCM da el mismo resultado; faceta de espaldas y objetivo en umbra sin magnitud; en penumbra (GEO, en el borde geométrico de la sombra) se ve con 0 < ν < 1 y su magnitud es la de iluminado − 2,5 log₁₀ ν.
- `test/test_camera.jl` (71 comprobaciones superadas con Julia 1.13.1): RA/Dec ↔ vector; magnitud límite de los RSOs (con V = 9 y V = 11 y límite de 10 solo se detecta el primero); intrínsecos (punto principal por defecto en el centro, `null` = centro, errores si falta una focal, una focal no es positiva o la resolución no es entera; FOV del sensor de 27° con `f = 512/tan(13,5°)` y vertical con 768 px; cono de prefiltro); proyección pinhole en una imagen de 1001 × 1001 (boresight en el píxel 501, una dirección con tan α = 100/f a 100 px a la derecha y hacia abajo, detrás de la cámara fuera de la imagen, punto principal desplazado, `f_y = 2 f_x` y skew, cámara girada); distorsión (sin coeficientes no cambia nada; radial con k1 = 0,1 en x' = 0,2 da 0,2008, y en píxeles 702 en lugar de 701; tangenciales p1 y p2 en (0,1, 0,1) calculados a mano; `undistort` recupera el punto; fuera del dominio de validez no hay imagen; con barril el cono de prefiltro crece; lectura del bloque y error con una clave desconocida); selección por sensor (una estrella cerca de la esquina, fuera del antiguo cono, entra; otra fuera del sensor no); núcleo de la PSF normalizado y a mitad de altura a FWHM/2, también elíptico; una fuente conserva su flujo; 5 mag = factor 100; cono del FOV; exclusión solar (lectura de `sun_exclusion_deg` con sus errores; con 30°, el Sol a 20° del eje óptico deslumbra y a 40° no); Tierra en la imagen (desde 7000 km mirando al nadir la llena, toda de día o de noche según el Sol; desde lejos, un disco de 300 px ocupa π·300²/1024² ≈ 0,270 y con el Sol de lado la mitad es de día; un disco de 5 px fuera de la esquina no lo toca la malla pero sí el borde; las estrellas detrás de la Tierra se quitan y, con la Tierra detrás de la cámara, el campo no se copia); brillo de la Tierra (factor de Lambert 1, 0,5 y 0 con el Sol en la normal, a 60° y de noche; V = V☉ + 15 cuando F_pix/F☉ = 10⁻⁶; rayos del centro y de la esquina de una cámara de 65 × 65 px; mirando al nadir con el Sol detrás del observador el píxel central recibe el flujo de V = V☉ − 2,5 log₁₀(A/(π f²)) y la esquina menos, de noche nada).
- `test/test_scenario.jl` (15 comprobaciones superadas con Julia 1.13.1): la misma spec con la misma semilla da el mismo JSON y otra semilla, otra órbita y otra forma; la `seed` de una forma escrita en la spec se usa tal cual, sin ella sale la del flujo de formas, y una semilla negativa o una `class` escrita a mano dan error; elementos → r, v → elementos; el generador y `kepler_to_cartesian` dan el mismo estado; inclinación SSO a 700 km ≈ 98,19°.
- `test/test_integrators.jl` (6 comprobaciones superadas con Julia 1.13.1): un paso con ẋ = 4t³ es exacto (regla de Simpson); con ẋ = −x, al dividir el paso entre 2 el error en t = 1 baja entre 15 y 18 veces (orden 4); el oscilador armónico vuelve a [1, 0] tras un periodo con 1000 pasos (< 1e-9) y el estado sigue siendo un `SVector`. Se ejecuta con `julia --project=. test/test_integrators.jl`.
- `test/test_environment.jl` (27 comprobaciones superadas con Julia 1.13.1): geometría relativa (objetivo a 100 km en el eje óptico: ρ_c = [0, 0, 100], fase de 90° con el Sol de lado y 0° detrás del observador; cuaternión del objetivo sin girar y girado 90° en z; cuaternión de la cámara, giro de −90° en x) y `relative_vectors.csv` (la medida toma la distancia de su instante; dirección medida en ejes cámara; columnas `*_meas` solo con error de medida; tabla vacía con columnas; instante fuera de la malla, error). Error de navegación: `"propagated"` solo cambia el estado inicial de `nav_*`; `"gnss"` (20 000 instantes) da la σ pedida en cada eje, igual al principio que al final, sin correlación entre instantes seguidos y repetible con la misma semilla; un tipo no admitido da error.
- `test/runtests.jl` ejecuta todas: 891 comprobaciones superadas con Julia 1.13.1, también con `] test`.
- Rendimiento (`scripts/benchmark.jl`, Julia 1.13.1, sin contar la compilación), 2026-11-06: `ejemplo_actitud.json` (0,2 h, paso de 120 s, 6 objetivos, 2 cámaras, con imágenes) tarda 0,75 s (502 MiB reservados, 32 % en el recolector de basura); la propagación supone 1,2 ms. Según el perfil (`Profile`), ≈ 75 % del tiempo es guardar los PNG (copia de la imagen, percentil para el contraste y codificación) y ≈ 7 % el campo estelar con actitud variable; la fotometría queda por debajo del 5 %. `ejemplo_leo.json` (0,2 h, paso de 2 s, sin imágenes) tarda 14 ms. Tras pasar la fotometría a `DebrisModel` y al bucle por facetas, las reservas no cambian (3,51 M, 501 MiB) y el tiempo de una ejecución a otra varía entre 0,75 y 1,26 s por la escritura de los PNG; la diferencia no se debe al cambio. Con la Tierra iluminada (2026-12-13, `main` y la rama medidas seguidas): 0,82 s antes y 0,89 s después, con las mismas reservas (6,13 M, 564 MiB); la diferencia está dentro de esa variación, porque en `ejemplo_actitud` la Tierra no entra en la imagen y los rayos de los píxeles solo se calculan cuando entra.
- Simulación completa de `config/specs/ejemplo_actitud.json` sin errores (≈ 10 s): seis objetivos con los cuatro modos de actitud y formas con medidas concretas, sorteadas y `random`.
- Orientación de la cámara, con `ejemplo_actitud.json` y propagación a dos cuerpos (sin `DifferentialEquations` ni PNG): `cam1` (apuntado fijo a ECI +y, norte arriba) da las 657 posiciones de RSOs y las 1818 estrellas de la versión anterior, con la misma fila y magnitud y la columna reflejada (x → 1025 − x, ±1 px por redondeo); `cam_track` (`tracking` a `sat_nadir`) ve a su objetivo en los 361 instantes, siempre en el píxel central (512–513, 512). Las 9 specs de `config/specs/` se generan sin errores.
- DCM → cuaternión, fórmula del T6 frente a Markley (`scripts/compare_dcm_to_quat.jl`, 1000 ejes por ángulo, semilla 2026; 2026-12-12): con la DCM exacta, el error de Markley es ≤ 5e-16 rad para cualquier giro φ, y el del T6 crece como ε/(π − φ), de 1e-15 rad lejos de 180° a 3e-8 rad a 3e-8 rad de 180°; más cerca, 1 + tr C se redondea a cero y el T6 da `NaN`, también a 180° exactos. Con un error de 1e-10 en cada elemento de la DCM, Markley se queda en ≈ 2e-10 rad y el T6 crece como 4e-10/(π − φ) hasta dar `NaN` a menos de 2e-5 rad de 180°. Confirma el cambio de la fórmula del T6 por el algoritmo de Markley en `dcm_to_quat`.
- Filtro de Kalman con `ejemplo_kalman.json` (`filter_target`, 5 cámaras, V ≤ 10, unas 180 medidas por cámara en 6 min) y la σ de navegación por defecto (15 m): converge en posición desde el primer instante (umbral de 5 km) y en velocidad a los 40 s (umbral de 10 m/s); tras la convergencia, error medio de 313 m y 1,8 m/s (RMS 350 m y 2,3 m/s; resultados del 22/12/2026, con los armónicos en la dinámica del filtro y el estado en posición y velocidad; con `"modified_equinoctial"` son equivalentes: 330 m y 1,8 m/s, RMS 375 m y 2,0 m/s). En las componentes de posición x y z, casi perpendiculares a la línea de visión, el error al final del arco es de 11 y 17 m (σ de 26 y 21 m), y durante las medidas solo supera 3σ en 2 de 182 instantes (3,1σ como máximo). El error se concentra en y, cercana a la línea de visión y peor observada: 440 m con σ = 464 m. Tras la última medida, el error de las seis componentes crece al ritmo de σ (1,02σ como máximo). Con dinámica de dos cuerpos (versión anterior), los errores en x y z llegaban a 161 y 153 m al final del arco (6–7σ) y a 630 y 1198 m a los 702 s (hasta 21σ), con el mismo error de navegación: la causa era la aceleración de J2 sin modelar, unas mil veces mayor que el ruido de proceso (1e-8 km/s²). El RMS de posición era menor (237 m) porque en esa realización el error en y era menor. Los dos casos siguientes se ejecutaron con la dinámica de dos cuerpos. Con el error de navegación de 0,5 km del escenario antiguo no converge (error de posición de 10 km y creciendo, de 7σ en la dirección de la línea de visión): el error de navegación es un sesgo (la órbita de navegación se propaga desde un estado inicial con error) y el filtro lo trata como ruido independiente en cada medida; sin error de navegación converge (0,27 km y 2,3 m/s de media tras la convergencia, errores dentro de 1,6σ mientras hay medidas). Estos dos casos se ejecutaron antes de aplicar la magnitud límite a los RSOs; como el filtro ya descartaba las medidas con V > 10, solo cambia la realización del ruido.
- Posición y velocidad frente a elementos equinocciales con `ejemplo_kalman_largo.json` (2026-12-23): `filter_target` se ve de 0 a 6,3 min y, tras 6 h sin medidas, de 6,12 a 6,15 h. Se repiten 20 veces el error de navegación (inicial de 15 m y 0,02 m/s por eje, propagado como en SIRIUS) y el ruido de las LOS sobre una misma simulación, con un script que no está en el repositorio. Justo antes del segundo paso los dos juegos de variables tienen un error parecido (mediana de unos 145 km). Mediana del error en la última medida (22 148 s):

  | Error de navegación | Variables del estado | Posición (peor caso) | Velocidad (peor caso) |
  |---|---|---|---|
  | `"propagated"` | Posición y velocidad | 277 m (2150 m) | 1,9 m/s (18 m/s) |
  | `"propagated"` | Equinocciales | 126 m (237 m) | 0,18 m/s (0,30 m/s) |
  | `"gnss"` | Posición y velocidad | 128 m (407 m) | 1,7 m/s (5,2 m/s) |
  | `"gnss"` | Equinocciales | 27 m (82 m) | 0,10 m/s (0,30 m/s) |

  Con el error de navegación `"propagated"`, las equinocciales dan menos error en 17 de los 20 casos en posición y en 19 en velocidad, pero en una ejecución suelta puede no notarse: en una de ellas, 293 m y 0,26 m/s frente a 295 m y 0,44 m/s. Causa de la mejora: el filtro corrige la velocidad con una relación lineal entre posición y velocidad, y tras horas sin medidas esa relación es curva en ECI y casi recta en equinocciales. Límite común: el error inicial de velocidad de navegación crece a lo largo de la órbita del observador (hasta 2,9 km a las 6 h) y, aunque el filtro propaga esa incertidumbre, trata cada medida como un error nuevo cuando es siempre el mismo, así que su covarianza sigue siendo demasiado pequeña (error fuera de la región del 99,73 % en 19 de los 20 casos con posición y velocidad y en 10 con equinocciales; suponiendo 15 m constantes, como antes del 23/12/2026, en 20 y 19, con 151 m de error mediano en equinocciales; con el error `"gnss"`, en 19 y 3).
- Monte Carlo del filtro con `ejemplo_kalman.json` (20 ejecuciones, `base_seed = 20260819`): el filtro converge en las 80 ejecuciones (2, 3, 4 y 5 cámaras). RMS medio de posición tras la convergencia de 1079, 483, 464 y 364 m (desviación de 489, 274, 278 y 241 m entre ejecuciones), de velocidad de 4,9, 2,6, 2,5 y 2,3 m/s, y tiempo medio de convergencia en velocidad de 74, 44, 43 y 29 s (resultados del 22/12/2026, con los armónicos en la dinámica del filtro y el estado en posición y velocidad); la posición converge desde el primer instante en todas. Frente a la dinámica de dos cuerpos con las mismas semillas (posición: 1025, 484, 487 y 377 m; velocidad: 5,0, 3,1, 2,9 y 2,7 m/s), el RMS de velocidad baja 0,4 m/s con 3, 4 y 5 cámaras (entre 3 y 6 veces el error típico de la diferencia); el de posición, y los dos con 2 cámaras, no cambian de forma significativa, porque los domina el error a lo largo de la línea de visión. La diferencia entre 3 y 4 cámaras está dentro de la dispersión entre ejecuciones.
- Curva de luz y vectores relativos con `ejemplo_curva_luz.json` (dos prismas de 2 × 2 × 6 m a 800 km con la misma semilla de forma, a 335–433 km de la cámara; 2026-12-19): el prisma en `spin` (2 °/s alrededor de x cuerpo) tiene un pico de brillo cada 44–46 s, cuatro por vuelta de 180 s, alternando caras laterales ±y (V ≈ 6,7–7,1) y tapas ±z (V ≈ 7,9–8,3); la diferencia, ≈ 1,2 mag, es la de su área, 2,5 log₁₀ 3 ≈ 1,19. Con `relative_vectors.csv`, el bisector Sol-cámara pasado a ejes cuerpo con `q_bi` queda a 6–11° de la normal de la cara que brilla en cada pico, así que la actitud escrita es coherente con la fotometría. El prisma fijo varía de forma suave (V de 7,43 a 6,94), casi solo por la distancia; en t = 0, con la misma orientación, los dos dan V ≈ 7,43.
- Resto de la herramienta: [PENDIENTE]

## Créditos

- Autor de esta iteración: Brendan de la Oliva Yanguas.
- Autores de iteraciones anteriores: Ignacio Ricardo Ferrando Magdalena y Alejandro Ortiz Tello.
- Tutor: Ángel Luis Porras Hermoso.
- Máster Universitario en Sistemas Espaciales (MUSE), ETSIAE – Universidad Politécnica de Madrid.
