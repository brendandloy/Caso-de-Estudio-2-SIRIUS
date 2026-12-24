# CLAUDE.md — SIRIUS (Caso de Estudio 2)

Simulador de imágenes de objetos residentes en el espacio (RSOs) captados por cámaras, en Julia. Esta iteración añade dinámica de actitud, mejores escenarios y más realismo en la magnitud de los objetos. Contexto y estructura: `README.md`; modelos físicos: `docs/modelos.md`.

- Julia 1.13 (versiones fijadas en `Manifest.toml`). Paquete `SIRIUS` (`src/SIRIUS.jl`).
- Unidades del código: km, km/s, s, rad (grados solo en el JSON y donde el nombre lo indica, p. ej. `_deg`). Sistema de referencia: ECI (J2000) salvo que se indique.
- Kalman y Monte Carlo están en el paquete `SIRIUS_Estimation/` (depende de SIRIUS; SIRIUS no depende de él).

## Comandos

- Todas las pruebas: `julia --project=. test/runtests.jl` (o `] test`). Una: `julia --project=. test/test_<módulo>.jl`.
- Simulación: `julia --project=. scripts/main.jl config/specs/<spec>.json`.
- Rendimiento: `julia --project=. scripts/benchmark.jl [<spec>]` (tiempo y memoria, sin compilación).
- Pruebas de estimación: `julia --project=SIRIUS_Estimation SIRIUS_Estimation/test/runtests.jl`. Si cambia `src/` de SIRIUS, ejecutar también estas, porque el paquete usa sus funciones.
- Filtro: `julia --project=SIRIUS_Estimation SIRIUS_Estimation/scripts/kalman.jl <resultados> [<config>] [<salida>]` (p. ej. `output/ejemplo_kalman`).
- Monte Carlo: `julia --project=SIRIUS_Estimation SIRIUS_Estimation/scripts/montecarlo.jl [<mc_config.json>]`.
- Dependencias: `] instantiate`; tras renombrar el paquete o cambiar dependencias, `] resolve`.

## Cómo escribir código

### Organización
- `src/`: toda la lógica, sin duplicar. `scripts/`: solo cargan, llaman a funciones de `src/` y guardan resultados; no definen funciones salvo helpers mínimos.
- Antes de escribir una función, busca si ya existe (p. ej. lectores del JSON en `JSON_utils.jl`, conversiones en `Transformations.jl`, constantes en `Constants.jl`, parámetros del programa en `Parameters.jl`).
- Constantes físicas solo en `Constants.jl`; valores que fijamos los desarrolladores, en `Parameters.jl`; lo que elige el usuario, en el JSON.
  - `Parameters.jl`: valores que cambian el modelo o los resultados y que se podrían querer ajustar (rangos de sorteo, límites de validez de un modelo, resolución de mallas, tolerancias o pasos de un integrador).
  - Junto a su función: tolerancias que solo protegen un cálculo (evitar dividir por ≈ 0, aceptar el redondeo de un dato escrito a mano), listas de claves del JSON, registros de plugins y marcadores.
- Rutas siempre relativas a la raíz (`DATA_DIR`, `@__DIR__`), nunca absolutas. Los nombres de los archivos de resultados, solo en `Result_files.jl`.
- CSV de resultados: separador `;`, decimales con punto y la unidad en el nombre de la columna (`t_s`, `r_x_km_true`).
- Las claves del JSON y las columnas de los CSV se pueden renombrar si mejoran, avisando antes. En la misma tanda se corrigen las specs, las pruebas, `SIRIUS_Estimation` y la documentación.
- Ampliaciones con el patrón de registro existente (`register_attitude!`, `register_shape!`, `register_orbit!`...): un archivo nuevo por modo, forma u órbita.

### Funciones
- Una sola tarea por función (si al describirla hace falta "y además", se divide) y un solo nivel de abstracción: las funciones de alto nivel llaman a pasos con nombre, sin bucles de bajo nivel mezclados.
- Orientativo: más de ~30 líneas de código es señal de que conviene dividir, salvo que la geometría o el algoritmo lo pidan (mallas, recursiones).
- Pocos argumentos posicionales; si son muchos, agrúpalos (struct o NamedTuple) o usa keywords.
- `struct` cuando los campos son fijos y se conocen al escribir el código (`TargetModel`), con campos de tipo concreto; `Dict` cuando las claves solo se conocen al ejecutar (trayectorias por nombre de objeto, registros de plugins, JSON recién leído). Nunca un `Dict{Symbol,Any}` con claves fijas.
- Sin código muerto ni comentado: git conserva el historial.

### Nombres
- `snake_case` para funciones y variables; `CamelCase` para módulos y tipos; `UPPER_SNAKE_CASE` para constantes (`MU_EARTH`, `R_EARTH`).
- Booleanos con `is_`/`has_` (`is_visible`, `has_los`); `needs_` también vale.
- Las siglas siguen el estilo del nombre: minúscula en snake_case (`has_los`, `is_pole_in_fov`), mayúscula en CamelCase (`LOSMeasurement`, `JSONUtils`) y en constantes (`JD_J2000`).
- Nombres que expliquen la intención; nada de abreviaturas crípticas (`sf`, `b`). Los símbolos de las ecuaciones (μ, ω, ρ, θ) sí, si coinciden con la documentación.
- Unidades en el nombre cuando no sean las del código (`w_deg_s`, `dims_m`, `area_km2`).

### Documentación
- Cabecera al inicio de cada módulo y script: qué hace, funciones o archivos que contiene, dependencias y cualquier convenio relevante.
- Idioma: nombres del código y mensajes de error, en inglés; docstrings, comentarios y documentación, en español.
- `function ... end`: docstring justo encima de `function`, sin líneas en blanco (para `?nombre`), con el estilo del manual de Julia. Corto: solo lo que no se deduce de la firma, sin apartados vacíos (nada de «Excepciones: Ninguna»). Con:
  1. Firma y una frase que diga qué hace. Los argumentos se nombran en el texto, con su unidad, cuando son pocos.
  2. Si hace falta, otro párrafo con el modelo, los casos especiales, cuándo da error y para qué se usa o por qué es una función aparte (sin apartado propio de «Por qué existe»).
  3. `# Argumentos` y `# Devuelve`, solo si hay varios valores cuyas unidades, sistema de referencia o convenio no son evidentes. Esos datos se indican siempre, en la lista o en el texto. Sin repetir los tipos de la firma.
  4. `# Ejemplo` solo en funciones públicas o con convenios que se puedan confundir (cuaterniones, DCM, signos); máximo 2–3 líneas, salvo que haya que construir un bloque del JSON.
  5. Si aplica: ecuación del modelo y su referencia (p. ej. Montenbruck y Gill, 2000, ec. 3.29; Porras, *Attitude Kinematics*, diap. 49).
  6. Líneas de como mucho 100 caracteres.
- Sintaxis compacta (`f(x) = ...`): comentario de una o dos líneas si es un helper interno y obvio; docstring corto (firma, una o dos frases, unidades) si se usa desde otro archivo o lleva un convenio.
- En las funciones largas o con física, un comentario por paso: qué hace y por qué.
- Comentarios de una o dos líneas que expliquen el porqué, las unidades y los convenios; no repitan lo que el código ya dice.

### Pruebas y reproducibilidad
- Cada módulo de `src/` tiene su `test/test_<módulo>.jl` con casos analíticos calculados a mano (nunca datos reales); se añade a `TEST_FILES` de `runtests.jl`.
- Una corrección de bug va con el test que lo detecta (primero el test, que debe fallar; después el arreglo).
- Todo lo aleatorio con semilla (`get_or_draw_seed` en el generador, `observer_noise_rngs` en la simulación): misma spec y semilla, mismo resultado. Nunca `rand()` ni `randn()` sin su generador.
- Optimizar solo tras medir (`scripts/benchmark.jl`, `Profile`) y sin perder claridad. `@inbounds` solo con longitudes comprobadas.

## Cómo trabajar

- Cambios mínimos y localizados; nada de reescrituras completas sin pedirlo. Lee siempre la versión actual de un archivo antes de editarlo.
- Conserva los finales de línea de cada archivo (la mayoría usan CRLF de Windows).
- Trabajo en ramas (`nombre_tarea`), nunca directamente en `main`, y por tandas: una tanda = un cambio que se resume en una frase = un commit.
- Cada tanda se verifica antes del commit: `runtests.jl` completo y, si el cambio no debe alterar resultados, comparación de `output/ejemplo_actitud/` antes y después (todos los CSV y PNG: con la misma `seed` son idénticos).
- `output/` no se sube a git: lo crea cada ejecución.

## README, docs y CHANGELOG

- Se actualizan en la misma tanda en que se crea, renombra o elimina un módulo, script, plugin o función pública; cambia un modelo físico o un supuesto; cambian dependencias, instalación o forma de ejecutar; o se obtiene un resultado o validación. Si me dices que has hecho commits por tu cuenta, revisa el historial posterior a la última entrada del CHANGELOG y documenta lo que falte.
- Cambios mínimos en las secciones afectadas; no copiar docstrings (resumir y remitir a `?nombre_funcion`); unidades y sistemas de referencia explícitos; no inventar resultados ni funcionalidades; lo que falte, `[PENDIENTE]`.
- La documentación se reparte por temas; cada dato va en un solo sitio y los demás enlazan a él:
  - `README.md`: puerta de entrada, ≤ ~150 líneas. 1) título, descripción en 2–3 líneas y estado; 2) contexto: casos de estudio anteriores y objetivos de esta iteración con su estado (En curso / Completado / No iniciado) y qué falta; 3) requisitos e instalación; 4) uso rápido con un ejemplo ejecutable; 5) tabla de enlaces a la documentación; 6) estructura: esquema del flujo y tabla de carpetas (no archivo a archivo); 7) créditos: autor (Brendan de la Oliva Yanguas), autores anteriores (Ignacio Ricardo Ferrando Magdalena, Alejandro Ortiz Tello), tutor (Ángel Luis Porras Hermoso), MUSE – ETSIAE – UPM. Una sola imagen simulada, al principio. Sin licencia, limitaciones ni rama de trabajo.
  - `docs/uso.md`: formas de ejecutar, archivos de salida, pruebas y rendimiento.
  - `docs/configuracion.md`: bloques y claves de la spec, y cómo añadir tipos nuevos.
  - `docs/arquitectura.md`: pasos de una simulación, conexiones entre módulos y funciones principales. Se actualiza si cambia una función de `Simulation.jl` o un `using` entre módulos.
  - `docs/modelos.md`: modelos físicos, con supuestos, ecuaciones, referencias, sistemas de referencia y unidades.
  - `docs/pendientes.md`: todo lo que falta y las posibles ampliaciones, con por qué está así y por dónde empezar. Lo que se deje sin hacer se añade aquí y, si afecta a una línea del código, con un comentario `[PENDIENTE]` que remita a este archivo. Al terminar algo, se quita.
  - `docs/validacion.md`: resultados del simulador. Cada resultado dice qué se comprueba, cómo y qué significa, mejor con una gráfica que con una lista de cifras. De cada archivo de pruebas, una línea; los casos concretos se leen en `test/`.
  - `SIRIUS_Estimation/README.md`: todo lo del filtro de Kalman y el Monte Carlo (uso, configuración, modelo y resultados).
  - `docs/referencias.md`: todas las fuentes, con la forma de citarlas. Una fuente nueva se añade aquí.
- Citas, en código y documentación: autor y año (`Montenbruck y Gill, 2000, ec. 3.137`). Los apuntes de la asignatura, por su título y nunca por su número de tema, que puede cambiar: `Porras, Attitude Kinematics, diap. 36`. Los PDF no se suben al repositorio.
- Imágenes en `docs/images/`: PNG con fondo blanco, menos de 200 KB, con texto alternativo y pie. Salen del script de figuras del documento técnico en PDF; si allí cambia una, se vuelve a exportar. Los esquemas del código se escriben en Mermaid dentro del `.md`, no como imagen, con un color por tipo de caja y su leyenda debajo.
- En `docs/` se describe el estado actual; cómo era antes va en el CHANGELOG.
- CHANGELOG: formato Keep a Changelog, una sección por fecha (lo más reciente arriba) con Añadido / Cambiado / Corregido / Eliminado. Solo lo que note quien usa o continúa la herramienta, no cada commit.

## Commits

Si Claude trabaja en la nube, hace un commit por tanda con esta plantilla en una rama y abre una pull request por bloque de tandas; Brendan la prueba en Windows y hace el merge. Si trabaja en el ordenador de Brendan, los commits los hace Brendan: el título y la descripción se dan en bloques de código separados, para copiarlos por separado en los dos campos de GitHub Desktop.

Título y descripción para GitHub Desktop:

```
<Verbo en 3.ª persona del presente> <qué cambia>        (≤ 72 caracteres, sin punto)

<Párrafo de 2–3 líneas: qué cambia y por qué; si los resultados cambian o no.>

Añadido:
- <archivo/función>: <qué hace>.

Cambiado:
- ...

Corregido:
- ...

Eliminado:
- ...

Verificación:
- <runtests.jl: número de comprobaciones>.
- <comparación de resultados, simulaciones o specs probadas>.

README, docs y CHANGELOG actualizados.
```

- Solo las secciones que apliquen, en ese orden; líneas de ~72 caracteres. `Verificación:` va siempre: qué se ha comprobado y con qué resultado.
- Ejemplos de título: "Corrige el instante de más en propagate cuando T no es múltiplo de Δt", "Añade bloque shape y modelo de población para los objetivos".
