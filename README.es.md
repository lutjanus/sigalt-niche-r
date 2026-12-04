# sigalt-niche-r

*[Read in English](README.md)* · Versión en Python: [sigalt-niche-py](https://github.com/lutjanus/sigalt-niche-py)

**Forma y traslape del nicho ecológico: elipsoides, hipervolúmenes de kernel y pruebas de Broennimann**

Modelos de nicho con elipsoides de volumen mínimo (robustos) y selección de variables al estilo ntbox (ROC parcial, omisión, AUC), un elipsoide por grupo con traslape volumétrico por Monte Carlo, hipervolúmenes gaussianos con perfiles de huecos y sensibilidad al ancho de banda, y traslape en el espacio ambiental (D de Schoener) con pruebas de equivalencia y similitud.

## Instalación

```r
# install.packages("remotes")
remotes::install_github("lutjanus/sigalt-niche-r")
library(sigaltNiche)
```

Dependencias: MASS, robustbase.

## Uso

```r
library(sigaltNiche)
z <- standardize(bg[, vars], pres[, vars]); bg_z <- z[[1]]; pres_z <- cbind(z[[2]], region = pres$region)
tab <- select_variables(pres_z, bg_z, vars, dims = 3:5)            # ntbox-style selection
g <- group_ellipsoids(pres_z, c("sst_min", "sst_max", "cloud"), "region")
overlap_mc(g)                                                      # volumetric overlap
bandwidth_sensitivity(pres_z, c("sst_min", "sst_max"), "region")   # kernel hypervolumes
niche_overlap(occ_a, occ_b, bg_a, bg_b, vars, reps = 100)          # D, equivalence, similarity
```

Cada función está documentada en su archivo dentro de `R/`.

## Notas

- Hace los mismos cálculos que la versión en Python, escritos en R. Con los mismos datos de entrada ambas dan las mismas cifras (comprobado hasta ~1e-7 o mejor en cada función determinista).
- Los pasos con números aleatorios (puntos de fondo, particiones, bootstrap, Monte Carlo) usan el generador de cada lenguaje, así que coinciden en distribución, no valor por valor.
- Random Forest y BRT usan los paquetes randomForest y gbm de R (scikit-learn en Python): misma configuración y balanceo, distinta implementación.

## Pruebas

```r
testthat::test_local()   # solo datos sintéticos
```

## Repositorios relacionados

[visión](https://github.com/lutjanus/sigalt-vision-py), [distribución de especies](https://github.com/lutjanus/sigalt-sdm-py) · [R](https://github.com/lutjanus/sigalt-sdm-r), [hábitats](https://github.com/lutjanus/sigalt-habitats-py) · [R](https://github.com/lutjanus/sigalt-habitats-r), [mallas 3D](https://github.com/lutjanus/sigalt-mesh3d-py) · [R](https://github.com/lutjanus/sigalt-mesh3d-r), [estadística](https://github.com/lutjanus/sigalt-stats-py) · [R](https://github.com/lutjanus/sigalt-stats-r), [Monte Carlo económico](https://github.com/lutjanus/sigalt-econ-py) · [R](https://github.com/lutjanus/sigalt-econ-r)

## Cita y licencia

Licencia MIT. Cita este software como indica [CITATION.cff](CITATION.cff) (agrega el DOI de Zenodo después de la primera versión), junto con los métodos que usaste: Osorio-Olvera et al. (2020) for ntbox; Qiao et al. (2016) for NicheA; Blonder et al. (2014) for hypervolumes; Broennimann et al. (2012) for niche overlap tests.
