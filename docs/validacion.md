# Validación y resultados del simulador

Qué se ha comprobado de SIRIUS, por qué y qué significa cada resultado. Los resultados del filtro de Kalman y del Monte Carlo están en [SIRIUS_Estimation/README.md](../SIRIUS_Estimation/README.md#resultados).

| Pregunta | Respuesta |
|---|---|
| [¿Cada módulo calcula lo que debe?](#pruebas-automáticas) | Sí, en casos con solución conocida |
| [¿La orientación se guarda bien en cualquier giro?](#orientación-de-los-objetos-como-cuaternión) | Sí, también cerca de 180° |
| [¿El brillo es coherente con la orientación?](#brillo-de-un-objeto-que-gira) | Sí: los picos salen cuando una cara mira hacia donde debe |
| [¿La cámara apunta a donde se le pide?](#orientación-de-la-cámara) | Sí: el objetivo seguido queda siempre en el centro |
| [¿La Tierra aparece bien iluminada?](#la-tierra-en-la-imagen) | Sí: día, noche y terminador donde corresponde |
| [¿Cuánto tarda?](#rendimiento) | Menos de 1 s en los ejemplos cortos |

Falta validar el valor absoluto de la magnitud y, con una simulación larga, las formaciones y las órbitas heliosíncronas (ver [Pendiente](#pendiente)).

## Pruebas automáticas

Cada módulo tiene un archivo de pruebas que compara sus funciones con casos de solución conocida, por ejemplo una órbita circular o una placa de cara al Sol. Si un cambio en el código estropea algo, la prueba correspondiente falla. En total son 977 comprobaciones, todas superadas con Julia 1.13.

| Archivo | Qué comprueba |
|---|---|
| `test_attitude.jl` | Que los giros, los modos de actitud y el montaje de la cámara dan la orientación esperada |
| `test_camera.jl` | Que cada dirección cae en su píxel, que una fuente conserva su brillo, que se detecta al Sol y a la Tierra y que el ruido se repite con la semilla |
| `test_navigation_error.jl` | Los dos tipos de error de navegación y que el ruido se repite con la semilla |
| `test_result_files.jl` | Los nombres de las carpetas y de las imágenes de resultados |
| `test_outputs.jl` | Los vectores relativos entre observador y objetivo |
| `test_geometry.jl` | Áreas y tamaños de cada forma, y que los sorteos siguen la población real |
| `test_integrators.jl` | Que el error del integrador baja al ritmo esperado cuando se reduce el paso |
| `test_photometry.jl` | El brillo de una placa y cómo cambia con la distancia y la penumbra |
| `test_propagator.jl` | Que la órbita se calcula en los instantes pedidos |
| `test_scenario.jl` | Que la misma semilla da el mismo escenario, y la inclinación de una órbita heliosíncrona |
| `test_json_utils.jl` | La lectura de los archivos JSON, la mezcla de dos configuraciones y el error que da un dato mal escrito |
| `test_config.jl` | Que el escenario leído del JSON tiene los estados iniciales, las unidades y las opciones correctas |
| `test_simulation.jl` | Una simulación pequeña de principio a fin: archivos que escribe, distancia y píxel del objetivo, y que la semilla la repite byte a byte |
| `test_transformations.jl` | Los cambios entre elementos orbitales, posición y velocidad, y sistemas de referencia |
| `test_visibility.jl` | Cuándo hay sombra y cuándo la Tierra tapa la vista |

## Orientación de los objetos como cuaternión

**Qué se comprueba.** SIRIUS guarda la orientación como cuaternión, que se obtiene a partir de una matriz de rotación. La fórmula clásica (Porras, *Attitude Kinematics*, diap. 36) divide por un número que se acerca a cero cuando el giro se acerca a 180°. No es un caso raro: un satélite que apunta a nadir puede pasar por ahí una vez por órbita. Por eso SIRIUS usa el algoritmo de Markley, que evita esa división.

**Cómo.** `scripts/compare_dcm_to_quat.jl` convierte la misma matriz con los dos métodos, con 1000 ejes de giro para cada ángulo.

![Error máximo de los dos métodos según lo cerca que esté el giro de 180°](images/dcm_a_cuaternion.png)

*Error de cada método. Hacia la derecha, el giro se acerca a 180°. (a) Matriz exacta; (b) matriz con un pequeño error en cada elemento. Las cruces marcan los casos en los que la fórmula clásica no da resultado.*

**Qué significa.** Lejos de 180° los dos métodos sirven. Al acercarse, el error de la fórmula clásica crece hasta que deja de dar resultado, mientras que el de Markley no cambia: es el redondeo del ordenador (a) o el error que ya traía la matriz (b).

## Brillo de un objeto que gira

**Qué se comprueba.** Que la magnitud, la orientación y las direcciones que escribe SIRIUS cuentan la misma historia. Un objeto plano brilla más cuando una de sus caras apunta a medio camino entre el Sol y la cámara, así que los picos de brillo deben coincidir con esos momentos.

**Cómo.** `ejemplo_curva_luz.json` tiene dos prismas iguales de 2 × 2 × 6 m, seguidos por una cámara a unos 400 km. Uno gira a 2 °/s, es decir, una vuelta cada 180 s; el otro no gira.

![Magnitud de los dos prismas, ángulo de cada cara con la dirección de máximo brillo, y ángulo de fase y distancia](images/curva_luz.png)

*Arriba, la magnitud V; el eje está invertido porque menos magnitud es más brillo. En el centro, el ángulo entre la normal de cada cara y la dirección de máximo brillo. Abajo, el ángulo de fase y la distancia a la cámara.*

**Qué significa.**

- El prisma que gira tiene **cuatro picos por vuelta**, uno por cada cara que pasa por delante. Cada pico coincide con un mínimo del ángulo de la gráfica central.
- Los picos altos son de las caras de 2 × 6 m y los bajos, de las de 2 × 2 m. La diferencia es de unas **1,2 magnitudes**, justo la que corresponde a una cara con el triple de área (2,5 log₁₀ 3 ≈ 1,19).
- El prisma que no gira solo cambia poco a poco, casi todo porque se acerca a la cámara.

Esta prueba valida los *cambios* de brillo, no el valor absoluto de V.

## Orientación de la cámara

**Qué se comprueba.** Que la cámara mira a donde se le pide y que la imagen no sale girada ni en espejo.

**Cómo.** Con dos cámaras de `ejemplo_actitud.json`, propagando a dos cuerpos.

**Qué significa.**

- La cámara en modo `tracking` tiene a su objetivo **en el píxel central en los 361 instantes**.
- La cámara fija ve los mismos RSOs y estrellas que la versión heredada del código, con la imagen reflejada de izquierda a derecha. Es la corrección buscada: antes salía en espejo.

## La Tierra en la imagen

**Qué se comprueba.** Que la Tierra tapa las estrellas que tiene detrás y que su brillo depende de la altura del Sol.

![Cinco imágenes simuladas de la Tierra: limbo de día, en el terminador y de noche, y nadir de día y de noche](images/tierra_iluminada.png)

*Imágenes simuladas con una cámara hacia el limbo (a, b, c) y otra hacia el nadir (d, e).*

**Qué significa.** De día, la Tierra es lo más brillante de la imagen y las estrellas dejan de verse, como en una foto real. En el terminador solo se ilumina una parte. De noche es oscura, y en (c) se ven las estrellas por encima del limbo. La imagen (e) sale gris porque no hay nada que ver: cada PNG ajusta su contraste y lo que se aprecia es el ruido del sensor.

## Rendimiento

Tiempo de simular 0,2 h, medido con `scripts/benchmark.jl` sin contar la compilación de Julia:

| Escenario | Condiciones | Tiempo |
|---|---|---|
| `ejemplo_leo.json` | Paso de 2 s, sin imágenes | 0,014 s |
| `ejemplo_actitud.json` | Paso de 120 s, 6 objetivos, 2 cámaras, con imágenes | 0,9 s |

Casi todo el tiempo del segundo caso, cerca del 75 %, se va en guardar los PNG. Para simulaciones largas conviene desactivarlos si no hacen falta. Medido en noviembre y diciembre de 2026; puede variar unas décimas entre ejecuciones.

## Pendiente

Falta comprobar la magnitud absoluta, que las formaciones conservan su forma con la dinámica completa y que las órbitas heliosíncronas mantienen su hora local durante días. Por dónde empezar: [pendientes.md](pendientes.md).
