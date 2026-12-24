# Arquitectura del código

Cómo está organizado SIRIUS por dentro: qué pasa al lanzar una simulación, qué módulo usa a cuál y dónde está cada cosa. Los esquemas muestran lo principal; el detalle de cada función está en su docstring (`?nombre_funcion`).

- [Pasos de una simulación](#pasos-de-una-simulación)
- [Conexiones entre módulos](#conexiones-entre-módulos)
- [Módulos](#módulos)
- [Paquete de estimación](#paquete-de-estimación)

## Pasos de una simulación

`run_spec` (`src/Simulation.jl`) genera el JSON completo y llama a `run_simulation`, que ejecuta el resto en orden. Cada caja es una función y, debajo, lo que hace.

```mermaid
%%{init: {"flowchart": {"wrappingWidth": 500}}}%%
flowchart TD
    spec[/"Spec"/] --> gen["generate_config_file<br/>Completa la spec con los valores por defecto"]
    gen --> json[/"JSON completo<br/>run_config.json"/]
    json --> load["load_config<br/>Lee y comprueba el escenario"]
    load --> prop["propagate_scenario<br/>Órbitas, Sol y error de navegación"]
    prop --> targets["compute_targets_photometry<br/>Forma, actitud y magnitud de cada objetivo"]
    targets --> observers["simulate_observers!<br/>Actitud, cámara, imágenes y medidas"]
    observers --> export["export_data_csvs!<br/>Escribe los CSV de estados y medidas"]
    observers --> png[/"PNG y CSV de cada cámara"/]
    export --> csv[/"CSV"/]

    classDef file fill:#fff3cd,stroke:#b8860b,color:#1f1f1f
    classDef sirius fill:#d6e8fb,stroke:#2b6cb0,color:#1f1f1f
    class spec,json,png,csv file
    class gen,load,prop,targets,observers,export sirius
```

*Azul: funciones. Amarillo: archivos.*

Dentro de los tres pasos centrales, estas son las funciones de otros módulos que hacen el trabajo:

| Paso | Llama a | Módulo |
|---|---|---|
| `propagate_scenario` | `propagate` | `Propagator` |
| | `sun_dir_eci`, `ground_station_positions_eci` | `Ephemeris` |
| | `add_propagated_nav_error!`, `add_gnss_nav_error!` | `NavigationError` |
| `compute_targets_photometry` | `generate_target_model` | `Geometry` |
| | `compute_attitude` | `Attitude` |
| | `compute_apparent_magnitude` | `Photometry` |
| `simulate_observers!` | `compute_attitude`, `camera_dcm_history` | `Attitude` |
| | `camera_sim!` | `CameraSim` |

## Conexiones entre módulos

Una flecha de A a B significa que A usa funciones o tipos de B.

```mermaid
%%{init: {"flowchart": {"wrappingWidth": 500}}}%%
flowchart TD
    Scenario --> Attitude
    Scenario --> Geometry
    Config --> Attitude
    Config --> Geometry
    Config --> CameraSim
    Config --> NavigationError
    Outputs --> Attitude
    Photometry --> Geometry
    Photometry --> Visibility
    CameraSim --> Visibility

    classDef config fill:#fff3cd,stroke:#b8860b,color:#1f1f1f
    classDef physics fill:#d6e8fb,stroke:#2b6cb0,color:#1f1f1f
    classDef image fill:#f8dcd3,stroke:#c05621,color:#1f1f1f
    class Scenario,Config,Outputs config
    class Attitude,Geometry,Photometry,Visibility,NavigationError physics
    class CameraSim image
```

*Amarillo: configuración y resultados. Azul: modelos físicos. Naranja: cámara e imagen.*

Para que se lea bien, el esquema deja fuera:

- **`Simulation`**, que usa todos los módulos del esquema menos `Visibility`, además de los del punto siguiente.
- **`Propagator`, `Ephemeris` y `Visualization`**, que solo dependen de los módulos de base.
- **Los módulos de base**, que usan casi todos: `Types`, `Constants`, `Parameters`, `ResultFiles`, `Integrators`, `JSONUtils` y `Transformations`.

No hay dependencias circulares: `src/SIRIUS.jl` incluye los módulos en orden y cada uno solo usa los anteriores.

## Módulos

| Módulo | Dónde | Qué hace | Funciones principales |
|---|---|---|---|
| `Simulation` | [`Simulation.jl`](../src/Simulation.jl) | Encadena todos los pasos | `run_spec`, `run_simulation` |
| `Scenario` | [`Scenario/`](../src/Scenario) | Convierte la spec en el JSON completo | `generate_config_file` |
| `Config` | [`Config.jl`](../src/Config.jl) | Lee y comprueba el JSON completo | `load_config` |
| `Ephemeris` | [`Ephemeris.jl`](../src/Ephemeris.jl) | Dirección del Sol y posición de las estaciones de tierra | `sun_dir_eci`, `ground_station_positions_eci` |
| `NavigationError` | [`Navigation_error.jl`](../src/Navigation_error.jl) | Semillas del ruido y error con el que cada observador conoce su órbita | `add_propagated_nav_error!`, `add_gnss_nav_error!` |
| `Outputs` | [`Outputs.jl`](../src/Outputs.jl) | Tablas de resultados y CSV | `export_data_csvs!` |
| `Propagator` | [`Propagator.jl`](../src/Propagator.jl) | Propaga las órbitas | `propagate` |
| `Attitude` | [`Attitude/`](../src/Attitude) | Orientación de objetivos, observadores y cámaras | `compute_attitude`, `camera_dcm_history` |
| `Geometry` | [`Geometry/`](../src/Geometry) | Forma, malla y propiedades ópticas de los objetivos | `generate_target_model` |
| `Visibility` | [`Visibility.jl`](../src/Visibility.jl) | Sombra, línea de visión y posición aparente del Sol y la Tierra | `shadow_function`, `has_line_of_sight` |
| `Photometry` | [`Photometry.jl`](../src/Photometry.jl) | Magnitud de cada objetivo | `compute_apparent_magnitude` |
| `CameraSim` | [`Camera/`](../src/Camera) | Proyección, estrellas, ruido, imagen y medidas LOS | `camera_sim!` |
| `Visualization` | [`Visualization.jl`](../src/Visualization.jl) | Órbitas en 3D | `setup_scene`, `add_orbit!` |
| `Transformations` | [`Transformations.jl`](../src/Transformations.jl) | Cambios de sistema de referencia y elementos orbitales | `kepler_to_cartesian` |
| `Integrators` | [`Integrators.jl`](../src/Integrators.jl) | Integrador de paso fijo | `runge_kutta_4` |
| `JSONUtils` | [`JSON_utils.jl`](../src/JSON_utils.jl) | Lectura de archivos JSON y comprobación de sus bloques | `read_json`, `check_keys`, `get_or_draw_seed` |
| `ResultFiles` | [`Result_files.jl`](../src/Result_files.jl) | Nombres de los archivos y carpetas de resultados | `observer_results_dir` |
| `Types`, `Constants`, `Parameters` | [`src/`](../src) | Tipos de datos, constantes físicas y parámetros del programa | – |

`Scenario`, `Attitude` y `Geometry` se amplían añadiendo un archivo, sin tocar el resto: ver [Añadir un tipo nuevo](configuracion.md#añadir-un-tipo-nuevo).

## Paquete de estimación

`SIRIUS_Estimation` lee los CSV de una simulación. De SIRIUS usa el modelo de fuerzas (`Propagator`), los nombres de los archivos (`ResultFiles`), algunas utilidades y, en el Monte Carlo, el generador y el simulador.

```mermaid
%%{init: {"flowchart": {"wrappingWidth": 500}}}%%
flowchart TD
    mc["run_montecarlo<br/>Repite todo con ruido distinto"] --> sim["run_simulation (SIRIUS)"]
    mc --> kalman["run_kalman<br/>Un filtro completo"]
    sim --> csv[/"CSV de la simulación"/]
    csv --> inputs["load_kalman_inputs<br/>Lee medidas, observadores y verdad"]
    kalman --> inputs
    inputs --> filter["run_filter<br/>Predice y corrige en cada instante"]
    filter --> eval["evaluate_filter<br/>Compara con la órbita verdadera"]
    eval --> result[/"CSV y gráficas"/]

    classDef file fill:#fff3cd,stroke:#b8860b,color:#1f1f1f
    classDef sirius fill:#d6e8fb,stroke:#2b6cb0,color:#1f1f1f
    classDef est fill:#d9f2e0,stroke:#2f855a,color:#1f1f1f
    class csv,result file
    class sim sirius
    class mc,kalman,inputs,filter,eval est
```

*Verde: funciones del paquete de estimación. Azul: SIRIUS. Amarillo: archivos.*

Uso, modelo y resultados: [SIRIUS_Estimation/README.md](../SIRIUS_Estimation/README.md).
