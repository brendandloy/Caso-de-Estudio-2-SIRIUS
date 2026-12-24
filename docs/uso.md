# Uso de SIRIUS

Cómo ejecutar el simulador, qué archivos escribe y cómo pasar las pruebas. Para escribir un escenario, ver [configuracion.md](configuracion.md). Qué ocurre por dentro: [arquitectura.md](arquitectura.md). Todas las órdenes se ejecutan desde la raíz del repositorio.

## Formas de ejecutar

| Forma | Cómo | Cuándo conviene |
|---|---|---|
| Terminal | `julia --project=. scripts/main.jl <spec.json> [carpeta_resultados]` | Una ejecución suelta: cada vez arranca Julia y carga los paquetes |
| VS Code | Cambiar `spec` (y, si se quiere, `output`) en `scripts/run_simulation_vscode.jl` y usar *Julia: Execute active File in REPL* | Varias seguidas: solo la primera carga los paquetes |
| REPL | `include("scripts/main.jl")` una vez y después `run_spec("config/specs/ejemplo_leo.json")` | Igual que VS Code |

`main.jl` genera primero el JSON completo, `run_config.json`, en la carpeta de resultados (lo sobrescribe si existe) y simula con él. Sin carpeta de resultados, usa `output/<spec>/`. El JSON generado guarda las semillas del escenario y del ruido: al simularlo otra vez se obtienen los mismos resultados.

> **Aviso:** un REPL abierto sigue usando el código de `src/` que cargó al principio. Si se modifica `src/`, hay que cerrarlo y abrir uno nuevo.

La primera ejecución tras clonar el repositorio o cambiar `src/` tarda más, porque Julia precompila.

Otros usos:

- Generar solo `run_config.json`, sin simular: `julia --project=. scripts/generate_config.jl <spec.json>`.
- Simular un JSON ya completo: `include("scripts/main.jl"); run_simulation("output/ejemplo_leo/run_config.json", "output/repeticion")`.
- Reducir el catálogo Hipparcos completo a V ≤ 10: `scripts/reduce_hipparcos_catalog.py` (Python con `astropy`).

## Archivos de salida

Cada spec tiene su carpeta en `output/`:

```
output/ejemplo_kalman/
├── run_config.json          JSON completo con el que se simuló, con las semillas
├── target_states.csv        estados verdaderos de los objetivos
├── observers/
│   └── cam1/                una carpeta por observador
│       ├── observer_states.csv, los_measurements.csv, relative_vectors.csv
│       ├── target_pixels.csv, star_pixels.csv, frame_status.csv
│       └── images/          frame_0001_t0.0s.png, frame_0002_t2.0s.png…
└── kalman/                  si se ejecuta el filtro: CSV y figures/
```

Archivos de cada observador:

| Archivo | Contenido |
|---|---|
| `observer_states.csv` | Estado del observador: verdadero (`*_true`) y, con `navigation_error_flag: true`, el que cree tener (`*_meas`) |
| `los_measurements.csv` | Direcciones observador → RSO (LOS); el error de medida se añade con `navigation_error_flag: true` |
| `relative_vectors.csv` | Vectores relativos observador–objetivo, para estimar la actitud (ver abajo) |
| `target_pixels.csv` | RSOs dentro de la imagen: posición en píxeles y magnitud V en cada instante |
| `frame_status.csv` | En cada instante: ángulo entre el Sol y el eje óptico (°), si la cámara está deslumbrada, si la Tierra está en la imagen y qué fracción ocupa, en total y de día |
| `star_pixels.csv` | Estrellas dentro de la imagen: posición en píxeles y magnitud V, en cada instante o una sola vez si la cámara no gira; solo con `star_csv_flag: true` |
| `images/` | Un PNG por instante, con su número de orden y su tiempo en segundos; solo con `image_generation_flag: true` |

Todos los CSV usan `;` como separador y punto decimal. La unidad va en el nombre de la columna: `t_s` (s desde la época inicial), `r_x_km`, `v_x_km_s`. Los vectores están en ECI salvo los que llevan `_cam`, y `*_true` es el valor verdadero y `*_meas`, el medido. Excel en español espera coma decimal: en lugar de abrirlos con doble clic, impórtalos con Datos → De texto/CSV → Transformar datos y cambia el tipo de las columnas usando la configuración regional Inglés.

### Columnas de `relative_vectors.csv`

Una fila por medida LOS (instante y RSO visible).

![Geometría entre observador, objetivo, Sol y Tierra](images/geometria_relativa.png)

*Vectores del archivo: posición relativa ρ, dirección medida û con ruido, dirección del Sol ŝ y ángulo de fase α_f.*

- **Medidas** (con `navigation_error_flag: true`): dirección al RSO con ruido, en ejes cámara (`los_cam_*_meas`) y en ECI (`los_eci_*_meas`).
- **Datos conocidos:** `vmag` (sin ruido) y dirección del Sol en ECI (`sun_eci_*`).
- **Referencia verdadera**, solo para validar: posición relativa ρ = r_target − r_obs en ECI y en ejes cámara (km; `rho_eci_*_km_true`, `rho_cam_*_km_true`), distancia, ángulo de fase Sol–objetivo–observador y los cuaterniones del RSO, C_bi (`q_bi_*_true`), y de la cámara, C_ci (`q_ci_*_true`), con el escalar primero y q_η ≥ 0.

La actitud del RSO respecto a la cámara es C_cb = C(q_ci) C(q_bi)ᵀ. Al comparar con una estimación, el signo del cuaternión no cuenta: el error es 2 acos|q_est · q_true|. Detalle: `?build_relative_vectors_df`.

## Pruebas y rendimiento

- Todas las pruebas: `julia --project=. test/runtests.jl`, o `] test` en el REPL.
- Un módulo: `julia --project=. test/test_<módulo>.jl`.
- Tiempo y memoria de una spec, sin contar la compilación: `julia --project=. scripts/benchmark.jl [<spec>]`.

Qué comprueba cada prueba y qué resultados se han obtenido: [validacion.md](validacion.md).
