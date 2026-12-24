# Configuración de escenarios

Cómo se escribe una *spec*, qué bloques admite y cómo añadir tipos nuevos. La física de cada opción está en [modelos.md](modelos.md).

- [Crear una spec](#crear-una-spec)
- [Órbitas y grupos](#órbitas-y-grupos)
- [Actitud: `attitude`](#actitud-attitude)
- [Montaje de la cámara: `camera_mount`](#montaje-de-la-cámara-camera_mount)
- [Forma de los objetivos: `shape`](#forma-de-los-objetivos-shape)
- [Cámara: `camera_config`](#cámara-camera_config)
- [Error de navegación](#error-de-navegación)
- [Semillas](#semillas)
- [Parámetros del programa](#parámetros-del-programa)
- [Añadir un tipo nuevo](#añadir-un-tipo-nuevo)

## Crear una spec

1. Copiar `config/specs/plantilla.json` con otro nombre. Contiene todas las opciones con su valor por defecto.
2. Cambiar lo necesario. Con `"image_generation_flag": true` conviene subir `Data_time_step_seconds`, porque se genera un PNG por paso y por cámara.
3. Borrar, si se quiere, las claves que no cambien: el generador usa el mismo valor por defecto.

Una clave mal escrita en la spec, en `scenario` o en `member_fields` da un error que lista las claves admitidas.

Ejemplo con un observador en LEO polar y un objetivo en órbita kepleriana:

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

### Ejemplos incluidos

| Spec | Qué muestra |
|---|---|
| `ejemplo_leo.json` | Caso básico en LEO |
| `ejemplo_sso_geo.json` | Órbitas heliosíncrona y geoestacionaria |
| `ejemplo_formacion.json`, `ejemplo_cw.json` | Formaciones, también con Clohessy-Wiltshire |
| `ejemplo_walker.json`, `ejemplo_tle.json`, `ejemplo_random.json` | Constelación, TLE y órbitas aleatorias |
| `ejemplo_actitud.json` | Modos de actitud, formas y una cámara en `tracking` |
| `ejemplo_distorsion.json` | El escenario anterior con distorsión de barril (`k1 = -0.2`) |
| `ejemplo_curva_luz.json` | Dos prismas iguales, uno girando y otro fijo, para la curva de luz |
| `ejemplo_kalman.json` | Cinco cámaras y cuatro objetivos para el filtro de Kalman |
| `ejemplo_kalman_largo.json` | Las mismas cámaras durante 6,4 h, con 6 h sin medidas (unos 4 min de simulación) |

## Órbitas y grupos

Cada entrada de `objectives` y `observers` es un grupo. Su `pattern` dice cuántos miembros tiene y cómo se colocan; su actitud, forma y montaje de cámara se aplican a todos.

| Bloque | Qué define | Tipos |
|---|---|---|
| `orbit` | Elementos keplerianos de un objeto | `keplerian`, `LEO`, `SSO`, `GEO`, `random_LEO` |
| `pattern` | Cómo se generan los miembros | `single` (por defecto), `formation`, `walker`, `tle` |
| *Layout* de una formación | Disposición respecto al *chief* | `along_track`, `element_offsets`, `cw_state`, `cw_ellipse`, `pco` |

## Actitud: `attitude`

Obligatorio en objetivos y observadores. En los observadores describe la actitud del satélite, no la de la cámara.

| Modo | Parámetros | Comportamiento |
|---|---|---|
| `spin` | `w_deg_s`, `w_dir` (ejes cuerpo), orientación inicial opcional | Giro con ω constante alrededor de un eje fijo en el cuerpo |
| `random` (solo objetivos) | `seed` opcional | Orientación, eje y \|ω\| sorteados; luego, como `spin` |
| `fixed` | `frame` (`ECI` o `LVLH`), orientación | Orientación constante respecto a ECI o a la órbita |
| `pointing` | `primary` y `secondary`: `body_axis` + `direction` | El eje primario apunta a `direction`; el secundario fija el giro |
| `tracking` (solo observadores) | `objective`; `roll`: `body_axis` + `direction` | La cámara apunta siempre al objetivo indicado; `roll` fija el giro alrededor de ese eje |

- `direction` es `nadir`, `zenith`, `velocity`, `orbit_normal`, `sun` (con `-` delante para invertir) o un vector ECI.
- La orientación se da como cuaternión `q` (escalar primero) o como `euler_deg` + `sequence`.

Detalle: `?parse_spin`, `?parse_random`, `?parse_fixed`, `?parse_pointing`, `?parse_tracking`.

## Montaje de la cámara: `camera_mount`

Solo en observadores, opcional. `boresight` es el eje de visión y `up` la dirección que sale arriba en la imagen, los dos en ejes cuerpo del satélite y no paralelos ([figura](modelos.md#ejes)). Sin este bloque se usan `[0, 0, 1]` y `[0, -1, 0]` (ejes cámara = ejes cuerpo) y se avisa. Detalle: `?parse_camera_mount`.

## Forma de los objetivos: `shape`

Obligatorio en los objetivos. Lleva `type` y, opcionalmente, sus medidas en metros (todas o ninguna):

| `type` | Medidas | L_c = (X + Y + Z)/3 | Ejes cuerpo | Sin medidas, tamaño de |
|---|---|---|---|---|
| `sphere` | `radius_m` | 2r | Origen en el centro | objetos de misión |
| `prism` | `x_m`, `y_m`, `z_m` | (x + y + z)/3 | Origen en el centro, z longitudinal (sorteado: z ≥ x ≥ y) | satélites |
| `plate` | `x_m`, `y_m`, `thickness_m` | (x + y + t)/3 | Origen en el centro, z normal a la placa | objetos de misión |
| `cylinder` | `radius_m`, `height_m` | (4r + h)/3 | Origen en el centro, z eje de revolución | etapas de cohete |
| `cone` | `radius_m`, `height_m` | (4r + h)/3 | Origen en la base, z hacia el vértice | objetos de misión |
| `trunk` | `radius_m`, `top_radius_m`, `height_m` | (4R + h)/3 | Origen en la base mayor, z hacia la menor | objetos de misión |
| `fragment` | `lc_m` | `lc_m` | Origen en el centroide, ejes principales (x mayor) | fragmentos |

![Las siete formas con sus ejes cuerpo](images/ejes_formas.png)

*Formas disponibles y sus ejes cuerpo.*

- **Con medidas:** se usan tal cual. Si L_c es menor que `SHAPE_LC_MIN_M`, se avisa de que el objetivo probablemente no se verá.
- **Sin medidas** (`{"type": "cylinder"}`): se sortean el tamaño, según la clase de la última columna, y las proporciones.
- **`{"type": "random"}`:** se sortean la clase de objeto, la forma y las medidas según la [población real](modelos.md#modelo-de-población).

El JSON generado contiene las medidas ya sorteadas. Los paneles solares y los modelos STP/STL/OBJ están [pendientes](pendientes.md#forma-de-los-objetivos). Detalle: `?parse_shape`, `?resolve_shape`, `?generate_target_model`.

## Cámara: `camera_config`

Se escribe dentro de `scenario` y vale para todos los observadores.

| Clave | Significado |
|---|---|
| `resolution_x`, `resolution_y` | Tamaño de la imagen (px) |
| `fx_px`, `fy_px` | Focales (px por radián), obligatorias en el JSON completo |
| `u0_px`, `v0_px` | Punto principal; `null` = centro, (N + 1)/2 |
| `skew_px` | Oblicuidad de los ejes, α |
| `distortion` | `k1`, `k2`, `k3` (radial) y `p1`, `p2` (tangencial), como en MATLAB |
| `Vmag_lim` | Magnitud más débil que detecta la cámara, para estrellas y RSOs (por defecto, 10) |
| `sun_exclusion_deg` | Semiángulo de exclusión solar (por defecto, 30°) |
| `fwhm_deg` | Anchura a media altura de la PSF (°) |
| `los_sigma_arcsec` | σ del error de las medidas LOS (″) |

El campo de visión no se escribe: sale de las focales y la resolución, y se imprime al ejecutar. Los valores por defecto dan 27°.

Los píxeles se cuentan desde 1, como en MATLAB. Para intrínsecos de OpenCV, que cuenta desde 0, hay que sumar 1 a `u0_px` y `v0_px`.

## Error de navegación

Con `navigation_error_flag: true`, el observador no conoce su posición exacta y las medidas LOS llevan ruido (`los_sigma_arcsec`). `navigation_error_type` elige cómo es el error:

- `"propagated"` (por defecto): un error inicial que crece con la órbita.
- `"gnss"`: un error nuevo en cada instante, que no crece.

Las σ por eje ECI se dan en `member_fields`: `position_sigma_km` y `velocity_sigma_km_s`. Si se cambian, hay que cambiar también la [configuración del filtro](../SIRIUS_Estimation/README.md#configuración-del-filtro).

## Semillas

- `seed` en la raíz de la spec fija todo lo aleatorio: lo que sortea el generador y el ruido de la simulación. Sin ella, cada ejecución sortea una y la imprime.
- Cada miembro de un grupo recibe su propia semilla para la actitud `random` y para la forma.
- El ruido usa `noise_seed`, que se calcula a partir de `seed` y se guarda en el JSON completo. Navegación, medidas LOS e imagen tienen series aleatorias independientes en cada observador: activar las imágenes no cambia las medidas (`?observer_noise_rngs`).
- Una `seed` dentro de `shape` la comparten todos los miembros del grupo. Sirve para comparar el mismo objeto con actitudes distintas.

## Parámetros del programa

Los valores que fijan los desarrolladores, y no la spec, están en `src/Parameters.jl`, cada uno con su explicación o su fuente. Cambiarlos afecta a todos los escenarios. Incluyen:

- rango de ω del modo `random` y paso del integrador de actitud;
- modelo de población, proporciones y coeficientes ópticos de las formas;
- resolución de las mallas;
- límites de validez de los escenarios (Clohessy-Wiltshire, antigüedad de los TLE);
- tolerancias del propagador;
- atmósfera y albedo de la Tierra.

## Añadir un tipo nuevo

Basta con crear un archivo en la carpeta correspondiente y registrarlo; no hay que modificar nada más.

| Para añadir | Carpeta | Función de registro |
|---|---|---|
| Una órbita | `src/Scenario/Orbits/` | `register_orbit!` |
| Un patrón | `src/Scenario/Patterns/` | `register_pattern!` |
| Una disposición de formación | `src/Scenario/Layouts/` | `register_layout!` |
| Un modo de actitud | `src/Attitude/modes/` | `register_attitude!` (con `roles` si solo vale para objetivos u observadores) |
| Una forma | `src/Geometry/shapes/` | `register_shape!` (contrato en la cabecera de `Geometry.jl`) |
