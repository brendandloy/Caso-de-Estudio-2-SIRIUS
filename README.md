# SIRIUS – Simulador de imágenes de objetos residentes en el espacio

**SIRIUS** (*Space Imaging for Relative Identification of Uncooperative targetS*) es una herramienta en Julia que simula las imágenes de objetos residentes en el espacio (RSOs) captadas por cámaras. Propaga observadores y objetivos, calcula la magnitud aparente de los objetivos y genera imágenes con campo estelar, PSF y ruido de sensor.

![Imagen simulada de un campo de estrellas con dos objetos señalados y ampliados](docs/images/imagen_simulada.png)

*Imagen simulada con `ejemplo_actitud.json`. La cámara gira para mantener un objetivo en el centro; el otro pasa por el campo de visión en ese instante. Los círculos y las ampliaciones, con más contraste, se han añadido para localizar los objetos.*

**Estado:** en desarrollo.

## Contexto

Este repositorio continúa SIRIUS dentro del **Caso de Estudio 2** del Máster Universitario en Sistemas Espaciales (MUSE, UPM). Parte de tres casos de estudio anteriores:

- *Herramienta de simulación orbital para el estudio de basura espacial*: Ignacio Ricardo Ferrando Magdalena, CE2, enero de 2026.
- *Simulador fotométrico de basura espacial basado en el modelo de reflexión de Phong*: Alejandro Ortiz Tello, CE2, enero de 2026.
- *Simulación de cámara orbital para observación de RSOs*: Ignacio Ricardo Ferrando Magdalena, CE3, julio de 2026.

### Objetivos de esta iteración

| Objetivo | Estado | Qué falta |
|---|---|---|
| Definición de escenarios: generador automático de configuraciones | En curso | Comprobar con números que las formaciones mantienen su forma y las órbitas heliosíncronas, su hora local |
| Dinámica de actitud de objetivos y observadores, y montaje de la cámara | En curso | Giro libre con inercia y errores de apuntado de la cámara |
| Mayor realismo en la magnitud relativa de los objetos de la imagen | No iniciado | Revisar la constante del modelo, comparar con satélites reales y dar propiedades ópticas a cada cara |
| Interfaz gráfica para elegir un escenario, simular y ver los resultados | No iniciado | Todo |
| Forma de los objetivos, con medidas concretas o sorteadas según la población real | Completado | Ampliación: paneles solares y modelos STP/STL/OBJ |
| Filtro de Kalman y Monte Carlo en un paquete aparte | Completado | – |
| Elementos equinocciales modificados en el filtro de Kalman | Completado | – |

La lista completa de lo que falta y de las posibles ampliaciones, con por dónde empezar cada una, está en [docs/pendientes.md](docs/pendientes.md).

## Requisitos e instalación

- Julia 1.13 (el `Manifest.toml` está generado con 1.13.1).
- En `data/`: `de440s.bsp` (efemérides), `naif0012.tls.txt` (segundos intercalares) e `I_239_vmag10_reduced.fits` (catálogo Hipparcos reducido a V ≤ 10).

Desde la raíz del repositorio:

```
julia --project=. -e "import Pkg; Pkg.instantiate()"
julia --project=. test/runtests.jl
```

La primera orden instala las dependencias y la segunda comprueba la instalación. El filtro de Kalman y el Monte Carlo se instalan aparte: ver [SIRIUS_Estimation](SIRIUS_Estimation/README.md).

## Uso rápido

Un escenario se describe en un JSON corto, la *spec*, dentro de `config/specs/`. Para simular uno de los ejemplos:

```
julia --project=. scripts/main.jl config/specs/ejemplo_leo.json
```

El programa completa la spec con los valores por defecto, guarda el resultado en `config/generated/ejemplo_leo.json`, simula y escribe los CSV en `output/ejemplo_leo/`.

Para crear un escenario propio, copia `config/specs/plantilla.json`, que contiene todas las opciones con su valor por defecto, y cambia solo lo necesario. Por ejemplo, `"image_generation_flag": true` guarda las imágenes.

## Documentación

| Documento | Contenido |
|---|---|
| [docs/uso.md](docs/uso.md) | Formas de ejecutar (terminal, VS Code, REPL), archivos de salida, pruebas y rendimiento |
| [docs/configuracion.md](docs/configuracion.md) | Cómo se escribe una spec: órbitas, formaciones, actitud, forma y cámara; cómo añadir tipos nuevos |
| [docs/arquitectura.md](docs/arquitectura.md) | Esquemas del código: pasos de una simulación, conexiones entre módulos y funciones principales |
| [docs/modelos.md](docs/modelos.md) | Modelos físicos: supuestos, ecuaciones, sistemas de referencia y unidades |
| [docs/validacion.md](docs/validacion.md) | Qué se ha comprobado del simulador y qué significan los resultados |
| [docs/pendientes.md](docs/pendientes.md) | Qué falta, por qué y por dónde empezar; posibles ampliaciones |
| [docs/referencias.md](docs/referencias.md) | Artículos, libros y apuntes en los que se basan los modelos |
| [SIRIUS_Estimation/README.md](SIRIUS_Estimation/README.md) | Filtro de Kalman y Monte Carlo: uso, modelo y resultados |
| [CHANGELOG.md](CHANGELOG.md) | Historial de cambios |

El detalle de cada función está en su docstring (`?nombre_funcion` en el REPL).

## Estructura del repositorio

```mermaid
%%{init: {"flowchart": {"wrappingWidth": 500}}}%%
flowchart LR
    spec["Spec<br/>config/specs/"] --> scenario["Generador<br/>src/Scenario/"]
    scenario --> json["JSON completo<br/>config/generated/"]
    json --> sim["Simulador<br/>src/"]
    data["Efemérides y estrellas<br/>data/"] --> sim
    sim --> out["CSV e imágenes<br/>output/"]
    out --> est["Kalman y Monte Carlo<br/>SIRIUS_Estimation/"]
    est --> orbit["Órbita estimada<br/>y su error"]

    classDef file fill:#fff3cd,stroke:#b8860b,color:#1f1f1f
    classDef sirius fill:#d6e8fb,stroke:#2b6cb0,color:#1f1f1f
    classDef est fill:#d9f2e0,stroke:#2f855a,color:#1f1f1f
    class spec,json,data,out,orbit file
    class scenario,sim sirius
    class est est
```

*Amarillo: archivos. Azul: SIRIUS. Verde: paquete de estimación.*

| Carpeta | Contenido |
|---|---|
| [`config/`](config) | Escenarios: `specs/` (escritos a mano), `generated/` (completos; se crea al simular y no se sube a git) y `tle/` |
| [`data/`](data) | Efemérides, segundos intercalares y catálogo de estrellas |
| [`src/`](src) | Paquete SIRIUS: el simulador |
| [`scripts/`](scripts) | Lanzadores y utilidades |
| [`test/`](test) | Pruebas de SIRIUS, un archivo por módulo |
| [`SIRIUS_Estimation/`](SIRIUS_Estimation) | Paquete aparte: filtro de Kalman y Monte Carlo |
| [`docs/`](docs) | Documentación por temas |
| `output/` | Resultados; se crea al simular y no se sube a git |

Cómo se conectan los módulos y qué función llama a cuál: [docs/arquitectura.md](docs/arquitectura.md).

## Créditos

- Autor de esta iteración: Brendan de la Oliva Yanguas.
- Autores de iteraciones anteriores: Ignacio Ricardo Ferrando Magdalena y Alejandro Ortiz Tello.
- Tutor: Ángel Luis Porras Hermoso.
- Máster Universitario en Sistemas Espaciales (MUSE), ETSIAE – Universidad Politécnica de Madrid.
