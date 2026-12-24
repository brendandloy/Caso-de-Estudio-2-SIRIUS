# Modelos físicos

Supuestos, ecuaciones, sistemas de referencia y unidades del simulador. Los modelos del filtro de Kalman están en [SIRIUS_Estimation/README.md](../SIRIUS_Estimation/README.md#modelo).

Unidades del código: km, km/s, s y rad. Sistema inercial: ECI (J2000), salvo que se indique otro. Las medidas de los objetivos se escriben en m. Las fuentes que se citan están en [referencias.md](referencias.md).

- [Escenarios](#escenarios)
- [Propagación orbital](#propagación-orbital)
- [Error de navegación](#error-de-navegación)
- [Actitud](#actitud)
- [Forma de los objetivos](#forma-de-los-objetivos)
- [Sol, sombra y línea de visión](#sol-sombra-y-línea-de-visión)
- [Fotometría](#fotometría)
- [Cámara](#cámara)
- [La Tierra en la imagen](#la-tierra-en-la-imagen)

## Escenarios

- **SSO:** inclinación calculada con J2 y RAAN a partir de la hora local del nodo ascendente (LTAN).
- **Formaciones:** condiciones iniciales de Clohessy-Wiltshire, válidas para un *chief* casi circular (e < 0,01) y separaciones ≪ SMA. Después se propagan con la dinámica completa. En la figura, dos disposiciones vistas desde el *chief*.
- **Constelaciones:** Walker (1984), T/P/F (*delta* y *star*).
- **TLE:** SGP4 y conversión de TEME a J2000 (IAU-76/FK5, sin EOP).

![Elipse 2:1 en el plano orbital y círculo de radio R en el plano y-z](images/cw_elipse.png)

*Izquierda, elipse 2:1 en el plano de la órbita. Derecha, tres satélites en un círculo de radio R visto de frente.*

## Propagación orbital

Gravedad central más armónicos zonales y teserales EGM2008 hasta grado y orden 4 (Montenbruck y Gill, 2000), integrada con `Vern9` y tolerancias de 1e-11.

## Error de navegación

Diferencia entre el estado verdadero de un observador y el que cree tener. Es gaussiano, con σ por eje ECI de 0,015 km y 2e-5 km/s por defecto.

- **`"propagated"`:** un solo error en el instante inicial, que crece con la órbita (hasta 1–3 km en 6 h). Representa un observador que solo conoce su órbita al principio (`?add_propagated_nav_error!`).
- **`"gnss"`:** un error independiente en cada instante. Representa un observador con receptor GNSS, como NEOSSat (Abbasi et al., NEO and Debris Detection Conference, ESA, 2019, sec. 2). El orden de magnitud es el de una solución cinemática a bordo, unos 10 m (DLR, *Real-Time Onboard Navigation*). En un receptor real, los errores de instantes cercanos se parecen (`?add_gnss_nav_error!`).

![Incertidumbre de la posición de un observador durante 6,4 horas](images/error_navegacion.png)

*Incertidumbre de la posición de un observador. Con `"propagated"` crece sobre todo a lo largo de la órbita, porque un pequeño error de velocidad cambia el periodo; con `"gnss"` se queda en 15 m.*

## Actitud

### Convenios

Los de la asignatura (Porras, *Attitude Kinematics*):

- Cuaternión con el escalar primero; `C(q) = (q_η² − q_vᵀq_v) I + 2 q_v q_vᵀ − 2 q_η [q_v×]` es la DCM referencia → cuerpo.
- Ángulos de Euler con secuencia `abc`: `C = C_c(θ3) C_b(θ2) C_a(θ1)`.
- El simulador guarda la transpuesta, cuerpo → ECI (`AttitudeData.DCM_b2i`).
- LVLH: x radial, z normal al plano orbital (r × v), y = z × x.

![Ejes LVLH de un satélite en órbita](images/lvlh.png)

*Ejes LVLH.*

### Giro: `spin` y `random`

Se integra `q̇ = ½ Ω(ω) q` con Runge-Kutta 4 (`?quat_step`) y se renormaliza q en cada paso, porque el RK4 no conserva |q| = 1.

El error depende del ángulo girado por paso, no del tiempo. Por eso cada intervalo Δt se divide en `n = ⌈|ω| Δt / θ_max⌉` subpasos, con θ_max = `ATTITUDE_MAX_STEP_DEG` = 1°. El error de fase es ≈ 3e-10 rad por vuelta. Se usa RK4, y no la solución exacta para ω constante, porque servirá igual cuando ω varíe.

En `random`, la orientación y el eje son uniformes y |ω| es uniforme entre 0,5 y 5 °/s (`RANDOM_W_RANGE_DEG_S`).

**Supuesto:** no hay inercia. Un giro con ω constante solo es dinámicamente consistente si el eje es principal de inercia. Se acepta porque los objetos se ven como puntos.

### Apuntado: `pointing` y `tracking`

Los dos usan el método TRIAD (Shuster y Oh, 1981): el primer eje se alinea exactamente y el segundo fija el giro. Hay error si las dos direcciones son paralelas en algún instante.

En `tracking`, la cámara apunta según û = (r_target − r_obs)/|r_target − r_obs|. **Supuestos:** posiciones reales, no las de navegación; sin tiempo de luz ni aberración (≈ 5″ en LEO, frente a ≈ 95″ por píxel); se apunta al objetivo aunque esté eclipsado u oculto.

### DCM → cuaternión

Algoritmo de Markley (Markley y Crassidis, 2014, sec. 2.9.3, ec. 2.135): con C se forman cuatro vectores iguales a 4 q_k q y se normaliza el de mayor |q_k|. Vale para cualquier giro, también de 180°, donde la fórmula clásica (Porras, *Attitude Kinematics*, diap. 36) divide por cero. Se devuelve con q_η ≥ 0 (`?dcm_to_quat`). Comparación de las dos: [validacion.md](validacion.md#orientación-de-los-objetos-como-cuaternión).

## Forma de los objetivos

Cuerpos triangulados en ejes cuerpo, con mallas en km y áreas en km².

- Conos y troncos: solo la superficie lateral, sin bases.
- Fragmentos: envolvente convexa de 10–30 puntos aleatorios, en ejes principales y escalada a la longitud característica del NASA Standard Breakup Model, L_c = (X + Y + Z)/3.
- Sin paneles solares ([pendiente](pendientes.md#forma-de-los-objetivos)).

**Propiedades ópticas:** C_abs, C_spec y C_diff salen de normales truncadas alrededor de valores nominales (Ortiz, 2026, CE2). El prisma pondera cuerpo y tapas ±z por área; la placa usa el material de panel.

### Modelo de población

Para las formas sorteadas, con datos de *ESA's Annual Space Environment Report*, issue 10.1 (2026):

- **Clase de objeto:** en proporción a los catalogados en LEO (tabla 3.1): 59,5 % satélites, 33,9 % fragmentos, 3,8 % etapas y 2,8 % objetos de misión, con L_c ≥ 10 cm.
- **Fragmentos:** N(>L_c) ∝ L_c^−β por tramos: β = 2,17 de 1 mm a 1 cm y 1,36 de 1 a 10 cm (MASTER 2026); β = 1,6 de 10 cm a 1 m (NASA SBM). Si el tamaño mínimo baja de 10 cm, su peso crece con esa ley.
- **Satélites y etapas:** área media de los histogramas de las figuras 3.1b y 3.2b (lectura aproximada), convertida en tamaño con el teorema de Cauchy (área proyectada media = superficie/4 en un cuerpo convexo).
- **Objetos de misión:** L_c log-uniforme entre 0,1 y 3 m (supuesto).
- **Proporciones:** uniformes en rangos aproximados de objetos reales.

**Supuestos:** la clase determina la forma (satélite → prisma, etapa → cilindro, fragmento → fragmento, objeto de misión → placa, cono o tronco) y es independiente del tamaño por encima de 10 cm. El área de los satélites incluye los paneles, así que el prisma sale mayor que el cuerpo real.

![Tamaños y clases de 20 000 objetivos sorteados](images/poblacion.png)

*Resultado de sortear 20 000 objetivos. Izquierda, cuántos hay de cada tamaño; derecha, el porcentaje de cada clase frente al del informe de ESA.*

## Sol, sombra y línea de visión

- **Sol:** dirección geocéntrica con SPICE (DE440s).
- **Sombra:** función ν de Montenbruck y Gill (2000, sec. 3.4.2), la fracción del disco solar que ve el objetivo: 1 iluminado, 0 en umbra e intermedia en penumbra. Tierra de radio R⊕, sin atmósfera (`?shadow_function`).
- **Línea de visión:** la tapa una esfera de radio R⊕ + 100 km (línea de Kármán), porque cerca del limbo la atmósfera absorbe y desvía la luz. Si un extremo está por debajo de esa altura, como una estación en tierra, se usa R⊕ (`?earth_occulting_radius`).

![Umbra y penumbra de la Tierra, y discos del Sol y de la Tierra vistos desde el objetivo](images/sombra_geometria.png)

*(a) Umbra y penumbra. (b) Lo que ve el objetivo: la parte del Sol que tapa la Tierra es 1 − ν.*

![Función de sombra y pérdida de brillo al entrar en sombra](images/funcion_sombra.png)

*Entrada en sombra de un objetivo. Arriba, ν; abajo, las magnitudes que pierde. La penumbra dura solo unos segundos.*

## Fotometría

Modelo de Phong (1975) por facetas, en la versión de Ortiz (2026, CE2), con componentes difusa y especular, para obtener la magnitud aparente V. El flujo se multiplica por ν: en penumbra, V = V_Phong − 2,5 log₁₀ ν; en umbra, el objetivo no se ve.

**Límite:** el valor absoluto de V está [por revisar](pendientes.md#magnitud-de-los-objetos). La constante del código (−12,6988) no está justificada. Con el mismo flujo, la ecuación 4.6 de Ortiz (2026, CE2) daría objetos unas 7,4 magnitudes más brillantes, y el código tampoco divide el término difuso por π, como sí hace su ecuación 4.3. Las diferencias de brillo entre instantes no dependen de la constante.

## Cámara

### Ejes

Dextrógiros: x_c a la derecha de la imagen, y_c hacia abajo y z_c = eje óptico. `C_cb` sale de `camera_mount` y `C_ci = C_cb · C_bi`; su tercera fila es el eje óptico en ECI. Con el norte arriba, el este sale a la izquierda, como en un sensor real.

![Ejes de la cámara en la imagen y en el satélite](images/ejes_camara.png)

*Izquierda, los ejes sobre la imagen. Derecha, una cámara montada en la cara +x del satélite.*

### Proyección

*Pinhole* o gnomónica (Ferrando, 2026, CE3), con la matriz K de Porras (2026, Nagoya), ec. 2.5:

1. Coordenadas normalizadas: `x' = x_c/z_c`, `y' = y_c/z_c`, con `r² = x'² + y'²`.
2. Distorsión de Brown–Conrady (Brown, 1966 y 1971), con `R = 1 + k1 r² + k2 r⁴ + k3 r⁶` (`?distort`):
   - `x'' = x' R + 2p1 x'y' + p2 (r² + 2x'²)`
   - `y'' = y' R + p1 (r² + 2y'²) + 2p2 x'y'`
3. Píxeles (`?radec_to_pixels!`): `u = f_x x'' + α y'' + u0`, `v = f_y y'' + v0`. El píxel k ocupa [k − ½, k + ½].

No se proyectan las direcciones donde `r R(r)` deja de crecer, porque la imagen se doblaría.

### Campo de visión

El campo de visión depende del tamaño del sensor y de la focal.

![Modelo pinhole: sensor, centro óptico, focal y campo de visión](images/pinhole.png)

*Modelo *pinhole*: un punto a un ángulo θ del eje óptico cae a f tan θ del centro del sensor.*

Una fuente se ve si su píxel cae dentro del sensor. Con el punto principal centrado, `FOV_x = 2 atan(N_x/2f_x)`; el valor que se imprime no incluye la distorsión (`?sensor_fov_deg`). Antes de proyectar, el catálogo se filtra con un cono que contiene todo el sensor (`?prefilter_cone_deg`).

### Imagen

Estrellas del catálogo Hipparcos y RSOs, con PSF gaussiana, fondo, ruido de Poisson, ruido de lectura y *bias*. La FWHM se pasa a píxeles con la escala del centro de la imagen en cada eje, así que la PSF es elíptica si `f_x ≠ f_y`. Con actitud constante en ECI el campo estelar se calcula una sola vez.

### Magnitud límite

Un RSO con V > `vmag_limit` no se dibuja ni sale en `debris_positions.csv`, en las medidas LOS ni en `relative_vectors.csv` (`?detected_targets_table`).

### Exclusión solar

Si el Sol está a menos de `sun_exclusion_deg` del eje óptico, satura la imagen (`?sun_boresight_angle_deg`). En ese instante no hay PNG, estrellas, RSOs ni medidas LOS, y queda marcado en `frame_status.csv`. El valor por defecto, 30°, es típico del parasol de los sensores estelares (Terma, HE-5AS).

![Cono de exclusión solar alrededor del eje óptico](images/exclusion_solar.png)

*El Sol puede deslumbrar la cámara aunque quede fuera de la imagen.*

### Vectores relativos

`relative_vectors.csv` da la posición relativa en ejes cámara, ρ_c = C_ci ρ (Porras, 2026, Nagoya, ec. 2.27 y 3.9). Sirve para estimar la actitud del RSO, por su pose o su curva de luz, o la del observador. Columnas: [uso.md](uso.md#columnas-de-relative_vectorscsv).

## La Tierra en la imagen

- **Estrellas:** no se pintan las que tapa la Tierra, una esfera de radio R⊕ + 100 km (`?hide_stars_behind_earth`).
- **Brillo:** superficie lambertiana de albedo A = 0,34 (`?paint_earth!`). Cada píxel que la ve recibe un flujo de magnitud

  V = V☉ − 2,5 log₁₀(A cos θ☉ Ω_pix / π)

  con cos θ☉ = máx(0, P̂ · û☉), Ω_pix = cos³γ/(f_x f_y) y V☉ = −26,7 (Montenbruck y Gill, 2000, ec. 3.137; Ortiz, 2026, CE2). A pleno Sol, un píxel de 97″ tiene V ≈ −7,6, así que un RSO delante de la Tierra de día no destaca. Ejemplos: [validacion.md](validacion.md#la-tierra-en-la-imagen).
- **Fracción de imagen:** `earth_fraction` y `earth_daylight_fraction` se miden con una malla de 64 × 64 rayos. `is_earth_in_view` revisa además el borde del sensor, por si la Tierra solo asoma por una esquina (`?earth_coverage`).

**Supuestos:** albedo uniforme, sin nubes, brillo especular del océano ni crepúsculo; ángulo sólido del píxel sin distorsión.

**Límites:** los RSOs delante de la Tierra iluminada siguen en las medidas LOS y en `debris_positions.csv`; decidir si se detectan corresponde al objetivo de magnitud. Con actitud constante, `observed_star_catalog.csv` no descuenta las estrellas que tapa la Tierra.
