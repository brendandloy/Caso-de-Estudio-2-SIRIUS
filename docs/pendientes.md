# Pendientes y ampliaciones

Qué le falta a SIRIUS, por qué no está hecho y por dónde empezar. El estado de cada objetivo de esta iteración está en el [README](../README.md#objetivos-de-esta-iteración). En el código, los puntos que afectan a una línea concreta llevan el comentario `[PENDIENTE]`.

- [Magnitud de los objetos](#magnitud-de-los-objetos)
- [Actitud](#actitud)
- [Escenarios y órbitas](#escenarios-y-órbitas)
- [Forma de los objetivos](#forma-de-los-objetivos)
- [Cámara e imagen](#cámara-e-imagen)
- [Filtro de Kalman y Monte Carlo](#filtro-de-kalman-y-monte-carlo)
- [Herramienta](#herramienta)

## Magnitud de los objetos

Es el objetivo de la iteración que no se ha iniciado. El modelo actual está en [modelos.md](modelos.md#fotometría).

| Qué falta | Por qué está así | Por dónde empezar |
|---|---|---|
| Justificar la constante −12,6988 de la fórmula de la magnitud | Es heredada y su origen no está documentado | Deducirla con la ecuación 4.6 de Ortiz (2026, CE2), que da objetos unas 7,4 magnitudes más brillantes. Está en `_phong_model` (`src/Photometry.jl`) |
| Decidir si el término difuso se divide por π | La ecuación 4.3 de Ortiz lo hace y el código no | Junto con la constante, porque las dos cambian el valor absoluto |
| Usar o quitar `Vref_phong` y `Fref_phong` | Están en la spec, pero ningún cálculo las usa | Decidirlo al fijar la constante |
| Comparar la magnitud absoluta con la de satélites reales | Solo se han validado los cambios de brillo, no el valor absoluto | Buscar un satélite de forma y tamaño conocidos con medidas publicadas |
| Dar propiedades ópticas distintas a cada cara | Todo el objeto comparte los mismos coeficientes | Guardar los coeficientes por faceta en `TargetModel` |
| Calcular la dirección y la distancia al Sol desde el objeto | Se usan las de la Tierra; en órbitas cercanas la diferencia es mínima | Medir la diferencia en GEO antes de cambiarlo |
| Decidir si se detecta un objeto delante de la Tierra iluminada | Hoy sale en las medidas aunque la Tierra sea mucho más brillante | Comparar su flujo con el de los píxeles vecinos |

## Actitud

| Qué falta | Por qué está así | Por dónde empezar |
|---|---|---|
| Giro libre con inercia (ecuaciones de Euler) | El objeto gira con ω constante; se aceptó porque se ve como un punto | Un modo de actitud nuevo que integre ω con `runge_kutta_4` |
| Errores de apuntado de la cámara | Se supone que cada cámara conoce su orientación exacta | Añadir un giro pequeño aleatorio a `C_ci` |
| Estimar la actitud a partir de la curva de luz | `relative_vectors.csv` ya tiene los datos y la solución verdadera; falta el estimador | Después de validar la magnitud, porque depende del brillo |

## Escenarios y órbitas

| Qué falta | Por qué está así | Por dónde empezar |
|---|---|---|
| Comprobar que una formación mantiene su forma | Clohessy–Wiltshire supone gravedad de dos cuerpos y el simulador usa más armónicos | Simular varias órbitas de `ejemplo_cw.json` y medir la elipse |
| Comprobar que una órbita heliosíncrona mantiene su hora local | Solo se ha comprobado la inclinación | Propagar varios días y seguir la hora del nodo |
| Rozamiento atmosférico, atracción del Sol y la Luna y presión de radiación solar | El propagador solo incluye la gravedad de la Tierra | Sumar cada fuerza a la aceleración en `Propagator` |
| Elementos equinocciales en el propagador de SIRIUS | Solo se usan en el filtro, donde sí mejoran el resultado | Medir antes si ahorran tiempo en simulaciones largas |
| Velocidad de las estaciones de tierra en ECI | Vale cero; no influye mientras no haya estaciones que observen | Sumar ω⊕ × r al calcular su posición, en `src/Ephemeris.jl` |

## Forma de los objetivos

| Qué falta | Por qué está así | Por dónde empezar |
|---|---|---|
| Paneles solares | Ahora el área del prisma ya los incluye, repartida por todo el cuerpo | Añadir dos placas a la malla del satélite |
| Importar modelos STP, STL u OBJ | Solo hay formas simples | STL, que ya es una malla de triángulos |

## Cámara e imagen

| Qué falta | Por qué está así | Por dónde empezar |
|---|---|---|
| Exposición fija y saturación | Cada PNG ajusta su contraste, así que el gris no se puede comparar entre imágenes | Una escala de flujo común en `save_frame` |
| Luz parásita y exclusión de la Tierra | Se decidió no modelarla de momento; solo hay ángulo de exclusión para el Sol | Descartar las imágenes con la Tierra de día cerca del campo de visión |
| Campo de visión circular | El sensor es rectangular | Un recorte circular al decidir qué fuentes se ven |
| Tierra con nubes, océanos y continentes | El albedo es uniforme | Un mapa de albedo por latitud y longitud |
| Tiempo de luz y aberración | Unos 5″ en LEO, frente a 95″ por píxel | Solo si se usa una cámara de mucha más resolución |
| Estrellas tapadas por la Tierra en `star_pixels.csv` | Con actitud constante, el archivo se escribe una sola vez y las incluye | Escribirlo por imagen, como con actitud variable |
| Guardar los PNG más deprisa | Es la mayor parte del tiempo cuando hay imágenes, pero casi todo es escritura | Se gana poco; antes conviene desactivar las imágenes que no hagan falta |

## Filtro de Kalman y Monte Carlo

Los límites del filtro están en [SIRIUS_Estimation/README.md](../SIRIUS_Estimation/README.md#límites).

| Qué falta | Por qué está así | Por dónde empezar |
|---|---|---|
| Estimar también el error de posición de cada cámara | Con `"propagated"` ese error es siempre el mismo, pero el filtro lo trata como independiente en cada medida | Con GNSS apenas hace falta. Sin él, ampliar el estado de 6 a 21 variables con cinco cámaras |
| Error de GNSS más realista | El error es independiente en cada instante; el de un receptor real cambia poco a poco | Un ruido correlacionado en `add_gnss_nav_error!` |
| Longitud media en lugar de la verdadera | Mejoraría la σ a mitad de órbita sin medidas, pero puede impedir que el filtro arranque | Solo si interesa la σ durante las horas sin medidas |
| Estimador de mínimos cuadrados | Sería otra forma de estimar la órbita, para comparar | Un módulo nuevo en `SIRIUS_Estimation` |
| Varios objetos a la vez | El filtro sabe de antemano a qué objeto pertenece cada medida | Un algoritmo de asociación entre medidas y objetos |
| Equinocciales con dos cámaras | En el Monte Carlo dan unos 150 m más de error de posición que el estado en posición y velocidad; no se sabe por qué | Comparar los dos estados en los primeros instantes, donde la covarianza inicial (100 km) se convierte con una aproximación lineal |

## Herramienta

| Qué falta | Por qué está así | Por dónde empezar |
|---|---|---|
| Interfaz gráfica para elegir un escenario, simular y ver los resultados | No se ha iniciado | Una ventana con GLMakie, que ya es una dependencia, que llame a `run_spec` |
