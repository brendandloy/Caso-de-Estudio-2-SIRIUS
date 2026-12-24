# Referencias

Fuentes de los modelos y datos de SIRIUS. La primera columna es la forma en que se citan en el código y en la documentación.

Los PDF no se guardan en el repositorio. Los libros y muchos artículos tienen derechos de autor, y cada archivo quedaría para siempre en el historial de git. Se enlaza la página del editor o el documento original cuando es público.

## Apuntes de la asignatura

De la asignatura *Dinámica Orbital y Control de Actitud* (MUSE, ETSIAE-UPM), curso 2026-27. Se citan por su título, porque el número de tema puede cambiar de un curso a otro. Los números de diapositiva son los de esta edición.

| Cita | Documento | Se usa en |
|---|---|---|
| Porras, *Attitude Kinematics* | Á. L. Porras Hermoso. *Attitude Kinematics*. Licencia CC BY-NC 4.0 | Convenios de actitud, cuaterniones, ángulos de Euler y cinemática |
| Porras, *Attitude Determination* | Á. L. Porras Hermoso. *Attitude Determination, Part 2* | Filtro de Kalman *unscented* |

## Trabajos anteriores y del tutor

| Cita | Documento | Se usa en |
|---|---|---|
| Ferrando (2026, CE2) | I. R. Ferrando Magdalena. *Herramienta de simulación orbital para el estudio de basura espacial*. Caso de Estudio 2, MUSE | Arquitectura, propagación y entorno |
| Ferrando (2026, CE3) | I. R. Ferrando Magdalena. *Simulación de cámara orbital para observación de RSOs*. Caso de Estudio 3, MUSE | Cámara |
| Ortiz (2026, CE2) | A. Ortiz Tello. *Simulador fotométrico de basura espacial basado en el modelo de reflexión de Phong*. Caso de Estudio 2, MUSE | Fotometría y propiedades ópticas |
| Porras (2026, Nagoya) | Á. L. Porras Hermoso. *Vision-Based Spacecraft Detection and Pose Estimation Using Fish-Eye Imagery*. Universidad de Nagoya. En el código, «Memoria Nagoya» | Matriz de la cámara y vectores relativos |

## Órbitas

| Cita | Documento | Se usa en |
|---|---|---|
| Montenbruck y Gill (2000) | O. Montenbruck, E. Gill. *Satellite Orbits: Models, Methods and Applications*. Springer. [doi](https://doi.org/10.1007/978-3-642-58351-3) | Armónicos, sombra, albedo de la Tierra y propagación de covarianzas |
| Pavlis et al. (2012) | *The development and evaluation of the Earth Gravitational Model 2008 (EGM2008)*. J. Geophys. Res. 117. [doi](https://doi.org/10.1029/2011JB008916) | Coeficientes del campo gravitatorio |
| Clohessy y Wiltshire (1960) | *Terminal Guidance System for Satellite Rendezvous*. J. Aerosp. Sci. 27, 653-658. [doi](https://doi.org/10.2514/8.8704) | Formaciones |
| Walker (1984) | J. G. Walker. *Satellite Constellations*. J. Br. Interplanet. Soc. 37, 559-572 | Constelaciones |
| Vallado et al. (2006) | *Revisiting Spacetrack Report #3*. AIAA/AAS Astrodynamics Specialist Conference. [doi](https://doi.org/10.2514/6.2006-6753) | SGP4 y TLE |
| SatelliteToolboxSgp4 | JuliaSpace. [Repositorio](https://github.com/JuliaSpace/SatelliteToolboxSgp4.jl) | Implementación de SGP4 |

## Actitud

| Cita | Documento | Se usa en |
|---|---|---|
| Markley y Crassidis (2014) | F. L. Markley, J. L. Crassidis. *Fundamentals of Spacecraft Attitude Determination and Control*. Springer. [doi](https://doi.org/10.1007/978-1-4939-0802-8) | Paso de matriz de rotación a cuaternión |
| Shuster y Oh (1981) | *Three-Axis Attitude Determination from Vector Observations*. J. Guid. Control 4, 70-77. [doi](https://doi.org/10.2514/3.19717) | Método TRIAD |

## Forma y brillo de los objetos

| Cita | Documento | Se usa en |
|---|---|---|
| ESA (2026) | *ESA's Annual Space Environment Report*, GEN-DB-LOG-00288-OPS-SD, issue 10.1. [Última edición](https://www.sdo.esoc.esa.int/environment_report/Space_Environment_Report_latest.pdf) (el enlace cambia cada año) | Población de objetos |
| Johnson et al. (2001) | *NASA's new breakup model of EVOLVE 4.0*. Adv. Space Res. 28, 1377-1384 | Longitud característica y tamaño de los fragmentos |
| Phong (1975) | B. T. Phong. *Illumination for Computer Generated Pictures*. Commun. ACM 18, 311-317. [doi](https://doi.org/10.1145/360825.360839) | Reflexión de cada faceta |

## Cámara

| Cita | Documento | Se usa en |
|---|---|---|
| Brown (1966) | D. C. Brown. *Decentering Distortion of Lenses*. Photogramm. Eng. 32, 444-462 | Distorsión de la lente |
| Brown (1971) | D. C. Brown. *Close-Range Camera Calibration*. Photogramm. Eng. 37, 855-866 | Distorsión de la lente |
| Terma, HE-5AS | Ficha del sensor estelar. [SatCatalog](https://www.satcatalog.com/component/he-5as-45-deg-baffle/) | Ángulo de exclusión solar |

## Estimación

| Cita | Documento | Se usa en |
|---|---|---|
| Van der Merwe (2004) | R. van der Merwe. *Sigma-Point Kalman Filters for Probabilistic Inference in Dynamic State-Space Models*. Tesis, OGI-OHSU. [PDF](https://digitalcollections.ohsu.edu/record/8/files/8_etd.pdf) | Filtro de Kalman *unscented* |
| Walker et al. (1985) | M. J. H. Walker, B. Ireland, J. Owens. *A set of modified equinoctial orbit elements*. Celest. Mech. 36, 409-419. [doi](https://doi.org/10.1007/BF01227493). Errata de 1986: [doi](https://doi.org/10.1007/BF01238929) | Elementos equinocciales |
| Pontani (2021) | M. Pontani. *Optimal Space Trajectories with Multiple Coast Arcs Using Modified Equinoctial Elements*. J. Optim. Theory Appl. 191. [doi](https://doi.org/10.1007/s10957-021-01867-2) | Elementos equinocciales |
| Abbasi et al. (2019) | *The NEOSSat Experience: 5 Years in the Life of Canada's Space Surveillance Telescope*. NEO and Debris Detection Conference, ESA. [PDF](https://conference.sdo.esoc.esa.int/proceedings/neosst1/paper/494/NEOSST1-paper494.pdf) | Observador con GNSS |
| DLR | *Real-Time Onboard Navigation*. [Página web](https://www.dlr.de/en/rb/research-operation/research-projects/flight-dynamics-navigation-and-orbital-sustainability/gnss-technology-and-navigation/real-time-onboard-navigation) | Error de una solución GNSS a bordo |
