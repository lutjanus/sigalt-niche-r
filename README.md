# sigalt-niche-r

*[Leer en español](README.es.md)* · Python version: [sigalt-niche-py](https://github.com/lutjanus/sigalt-niche-py)

**Ecological niche shape and overlap: ellipsoids, kernel hypervolumes and Broennimann tests**

Minimum-volume (robust) ellipsoid niche models with ntbox-style variable selection (partial ROC, omission, AUC), one ellipsoid per group with Monte Carlo volumetric overlap, Gaussian kernel hypervolumes with gap profiles and bandwidth sensitivity, and environmental-space overlap (Schoener's D) with equivalence and similarity tests.

## Installation

```r
# install.packages("remotes")
remotes::install_github("lutjanus/sigalt-niche-r")
library(sigaltNiche)
```

Dependencies: MASS, robustbase.

## Usage

```r
library(sigaltNiche)
z <- standardize(bg[, vars], pres[, vars]); bg_z <- z[[1]]; pres_z <- cbind(z[[2]], region = pres$region)
tab <- select_variables(pres_z, bg_z, vars, dims = 3:5)            # ntbox-style selection
g <- group_ellipsoids(pres_z, c("sst_min", "sst_max", "cloud"), "region")
overlap_mc(g)                                                      # volumetric overlap
bandwidth_sensitivity(pres_z, c("sst_min", "sst_max"), "region")   # kernel hypervolumes
niche_overlap(occ_a, occ_b, bg_a, bg_b, vars, reps = 100)          # D, equivalence, similarity
```

Each function is documented in its source file under `R/`.

## Notes

- Same calculations as the Python version, written in R. On identical inputs both give the same numbers (checked to ~1e-7 or better for every deterministic function).
- Steps that draw random numbers (background points, folds, bootstraps, Monte Carlo) use each language's own generator, so they match in distribution, not draw by draw.
- Random Forest and BRT use the R packages randomForest and gbm (scikit-learn in Python): same settings and balancing, different implementations.

## Tests

```r
testthat::test_local()   # synthetic data only
```

## Related repositories

[computer vision](https://github.com/lutjanus/sigalt-vision-py), [species distribution](https://github.com/lutjanus/sigalt-sdm-py) · [R](https://github.com/lutjanus/sigalt-sdm-r), [habitats](https://github.com/lutjanus/sigalt-habitats-py) · [R](https://github.com/lutjanus/sigalt-habitats-r), [3D meshes](https://github.com/lutjanus/sigalt-mesh3d-py) · [R](https://github.com/lutjanus/sigalt-mesh3d-r), [statistics](https://github.com/lutjanus/sigalt-stats-py) · [R](https://github.com/lutjanus/sigalt-stats-r), [Monte Carlo economics](https://github.com/lutjanus/sigalt-econ-py) · [R](https://github.com/lutjanus/sigalt-econ-r)

## Citation and licence

MIT licence. Cite this software as in [CITATION.cff](CITATION.cff) (add the Zenodo DOI after the first release), together with the methods you used: Osorio-Olvera et al. (2020) for ntbox; Qiao et al. (2016) for NicheA; Blonder et al. (2014) for hypervolumes; Broennimann et al. (2012) for niche overlap tests.
