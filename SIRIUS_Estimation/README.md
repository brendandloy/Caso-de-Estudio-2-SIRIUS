# SIRIUS_Estimation – Filtro de Kalman y Monte Carlo

Paquete de Julia que estima la órbita de un RSO a partir de las direcciones de visión (LOS) que escribe [SIRIUS](../README.md). Contiene un filtro de Kalman *unscented* (UKF) y un Monte Carlo que lo evalúa con distinto número de cámaras. Depende de SIRIUS; SIRIUS no depende de él.

Todas las órdenes se ejecutan desde la raíz del repositorio.

## Instalación

```
julia --project=SIRIUS_Estimation -e "import Pkg; Pkg.resolve(); Pkg.instantiate()"
julia --project=SIRIUS_Estimation SIRIUS_Estimation/test/runtests.jl
```

La primera orden instala el paquete y la segunda lo comprueba. Si cambian las dependencias de SIRIUS, hay que repetir `Pkg.resolve()` en los dos entornos.

## Uso

### Filtro de Kalman

Trabaja sobre una simulación ya hecha:

```
julia --project=. scripts/main.jl config/specs/ejemplo_kalman.json
julia --project=SIRIUS_Estimation SIRIUS_Estimation/scripts/kalman.jl output/ejemplo_kalman
```

Escribe los CSV en `output/ejemplo_kalman/kalman/` y 14 gráficas en su carpeta `figures/`: `position/`, `velocity/` y `geometry/` (DOP y número de cámaras). Cada una sale en PNG, para verla rápido, y en PDF, para los informes. Admite dos argumentos más, la configuración y la carpeta de salida. Desde VS Code, `scripts/run_kalman_vscode.jl` hace lo mismo con la carpeta indicada en `results_dir`.

### Monte Carlo

```
julia --project=SIRIUS_Estimation SIRIUS_Estimation/scripts/montecarlo.jl [<mc_config.json>]
```

Genera una vez el escenario de `sim_spec` y repite `n_runs` veces la simulación y el filtro con 2, 3, 4 y 5 cámaras. Entre ejecuciones solo cambia el ruido (`noise_seed = base_seed + run_id − 1`). Las rutas de `mc_config.json` son relativas a su carpeta.

Los resultados van a `output/montecarlo/<spec>/`, que **se vacía en cada Monte Carlo**:

- `mc_summary.csv` y `mc_statistics.csv`, y en `figures/` las gráficas por número de cámaras (PNG y PDF);
- `runs/run-001/`…: la simulación (`sim/`) y el filtro de cada caso (`kalman_obs-02/`…), con sus registros `simulation.log` y `kalman.log`.

## Configuración del filtro

`config/kalman_config.json` está preparado para `ejemplo_kalman.json` y `ejemplo_kalman_largo.json`. Las claves que más se cambian:

| Clave | Significado |
|---|---|
| `target` | Objeto cuya órbita se estima |
| `observers` | Cámaras que se usan |
| `vmag_limit` | Magnitud máxima de las medidas que se aceptan |
| `orbit_state_type` | Variables del estado: `"modified_equinoctial"` (por defecto) o `"cartesian"` |
| `navigation_error_type`, `observer_position_sigma_km`, `observer_velocity_sigma_km_s` | Error de navegación de los observadores |

El error de navegación debe coincidir con el de la spec: si se cambia allí, hay que cambiarlo también aquí. Los CSV y las gráficas salen siempre en posición y velocidad.

## Modelo

Las fuentes que se citan están en [referencias.md](../docs/referencias.md).

### Qué hace el filtro

Cada cámara mide solo una dirección: sabe hacia dónde está el objeto, pero no a qué distancia. El filtro junta las direcciones de varias cámaras y repite dos pasos: predice dónde estará el objeto según las leyes de la órbita y corrige la predicción con la medida nueva. Además del resultado da una σ, el error que cree tener. Si la σ es mucho menor que el error real, el filtro se confía demasiado.

El algoritmo es el *unscented Kalman filter* de Van der Merwe (2004), también en Porras, *Attitude Determination*.

![Dos líneas de visión que se cruzan en el objeto](../docs/images/triangulacion.png)

*Por qué la distancia es lo más difícil: dos cámaras cercanas ven el objeto casi en la misma dirección, y un error angular pequeño mueve mucho el cruce a lo largo de la línea de visión.*

### Variables del estado

Posición y velocidad, o elementos equinocciales modificados respecto a ECI, con p en km y L en rad (Walker et al., 1985, ec. 2 y 9, con la errata de 1986; Pontani, 2021):

- p = a(1 − e²)
- f = e cos(ω + Ω), g = e sin(ω + Ω)
- h = tan(i/2) cos Ω, k = tan(i/2) sin Ω
- L = Ω + ω + ν

Las fuerzas y el integrador son los de SIRIUS en los dos casos. La covarianza inicial y el ruido de proceso Q se definen en posición y velocidad y se convierten con el jacobiano ∂[r; v]/∂s, una aproximación lineal (`?covariance_from_cartesian`).

### Incertidumbre de los observadores

Entra en la covarianza R de cada medida LOS (`?build_single_los_covariance`):

- **`"gnss"`:** constante, diag(σ_r²).
- **`"propagated"`:** P(t) = Φ P₀ Φᵀ (Montenbruck y Gill, 2000, cap. 7), con P₀ = diag(σ_r², σ_v²) y Φ por diferencias finitas: se propagan la órbita medida y otras seis, cada una con una componente inicial desplazada 1σ.

### Límites

Las mejoras posibles están en [pendientes.md](../docs/pendientes.md#filtro-de-kalman-y-monte-carlo).

- i = 180° es singular en equinocciales, y L se acumula sin reducirse a 0–360°.
- Tras horas sin medidas, la σ de los CSV y las gráficas es orientativa, porque la región de incertidumbre real es curva.
- A mitad de órbita, sin medidas, la covarianza es demasiado pequeña en alguna combinación de elementos.
- Con `"propagated"`, el error de navegación es siempre el mismo sesgo, pero el filtro lo trata como independiente en cada medida. Al promediar muchas, su covarianza sale demasiado pequeña.

## Resultados

### Escenario corto: `ejemplo_kalman.json`

Cinco cámaras, V ≤ 10, unas 180 medidas por cámara en 6 min y σ de navegación de 15 m (22/12/2026). Tras la convergencia:

| Variables del estado | Error medio | RMS |
|---|---|---|
| Posición y velocidad | 313 m y 1,8 m/s | 350 m y 2,3 m/s |
| Equinocciales | 330 m y 1,8 m/s | 375 m y 2,0 m/s |

Con posición y velocidad:

- Converge en posición desde el primer instante (umbral de 5 km) y en velocidad a los 40 s (umbral de 10 m/s).
- El error se concentra en y, cercana a la línea de visión y peor observada: 440 m, con σ = 464 m. En x y z es de 11 y 17 m al final del arco.
- Durante las medidas, x y z solo superan 3σ en 2 de 182 instantes.
- **El error de navegación también:** con σ de 0,5 km y dinámica de dos cuerpos, el filtro no converge.

El filtro necesita el mismo modelo de gravedad que el simulador. Si supone una Tierra esférica (dos cuerpos), el error crece hasta 6–7 veces su σ al final de las medidas:

![Error del filtro con dinámica de dos cuerpos y con armónicos](../docs/images/kalman_dinamica.png)

*(a) Error perpendicular a la línea de visión con dinámica de dos cuerpos (rojo) y con armónicos (azul), que es la actual. (b) El mismo error dividido entre la σ del filtro. En la zona gris ya no hay medidas.*

### Seis horas sin medidas: `ejemplo_kalman_largo.json`

El objetivo se ve de 0 a 6,3 min y de 6,12 a 6,15 h. Mediana del error en la última medida, con 20 repeticiones del ruido (23/12/2026, con un script que no está en el repositorio):

| Error de navegación | Variables del estado | Posición (peor caso) | Velocidad (peor caso) |
|---|---|---|---|
| `"propagated"` | Posición y velocidad | 277 m (2150 m) | 1,9 m/s (18 m/s) |
| `"propagated"` | Equinocciales | 126 m (237 m) | 0,18 m/s (0,30 m/s) |
| `"gnss"` | Posición y velocidad | 128 m (407 m) | 1,7 m/s (5,2 m/s) |
| `"gnss"` | Equinocciales | 27 m (82 m) | 0,10 m/s (0,30 m/s) |

Las equinocciales mejoran porque el filtro corrige la velocidad con una relación lineal entre posición y velocidad: tras horas sin medidas, esa relación es curva en ECI y casi recta en equinocciales.

![Estados posibles del objeto en posición y en equinocciales](../docs/images/nube_equinocciales.png)

*Los mismos estados posibles tras horas sin medidas. (a) En posición forman un arco que la elipse del filtro no describe. (b) En equinocciales son casi una recta y la elipse encaja.*

Con `"propagated"`, dan menos error en 17 de los 20 casos en posición y en 19 en velocidad; en una ejecución suelta puede no notarse.

La covarianza sigue siendo demasiado pequeña. El error queda fuera de la región del 99,73 % en estos casos, de 20:

| Error de navegación | Posición y velocidad | Equinocciales |
|---|---|---|
| `"propagated"` | 19 | 10 |
| `"gnss"` | 19 | 3 |

### Monte Carlo

`ejemplo_kalman.json` con 20 ejecuciones, `base_seed = 20260819` y la configuración por defecto, con el estado en equinocciales (24/12/2026). El filtro converge en 79 de las 80 ejecuciones; la que falla usa dos cámaras. Media de las que convergen:

| Cámaras | RMS de posición (desviación) | RMS de velocidad | Convergencia en velocidad |
|---|---|---|---|
| 2 | 1009 m (508 m) | 4,8 m/s | 75 s |
| 3 | 687 m (399 m) | 3,7 m/s | 51 s |
| 4 | 635 m (374 m) | 3,5 m/s | 53 s |
| 5 | 346 m (202 m) | 2,5 m/s | 30 s |

El error baja sobre todo al pasar de 2 a 3 cámaras y de 4 a 5, cuando se duplica la separación entre los extremos (de 36 a 71 km a lo largo de la traza y de 34 a 68 km en dirección radial). La diferencia entre 3 y 4 no es significativa.

Con el estado en posición y velocidad y los mismos ruidos, el resultado es el mismo con cinco cámaras (350 m). Con dos, el error es unos 150 m menor (2,5 veces el error típico de la diferencia). Las equinocciales no mejoran un arco corto como este: su ventaja está en los [huecos largos sin medidas](#seis-horas-sin-medidas-ejemplo_kalman_largojson).

![Error de posición y velocidad según el número de cámaras](../docs/images/montecarlo.png)

*Media y desviación típica del error en las ejecuciones que convergen.*

## Estructura

Cada archivo empieza con una cabecera que explica qué hace.

```
├── config/    # kalman_config.json y mc_config.json
├── scripts/   # Lanzadores: kalman.jl, montecarlo.jl y run_kalman_vscode.jl
├── src/
│   ├── KalmanRun.jl, MonteCarloRun.jl     # Procesos completos (run_kalman, run_montecarlo)
│   ├── Filter.jl, UKF.jl                  # Bucle del filtro y núcleo genérico del UKF
│   ├── Dynamics.jl, OrbitStates/          # Dinámica y variables del estado
│   ├── Measurements.jl, ObserverErrors.jl # Modelo de medida e incertidumbre de los observadores
│   ├── Initialization.jl                  # Arranque por triangulación
│   └── *.jl                               # Lectura de datos, configuración, diagnósticos, CSV y gráficas
└── test/      # Pruebas, un archivo por módulo
```
