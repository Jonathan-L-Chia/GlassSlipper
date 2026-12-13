# GlassSlipper 0.1.1

* New `growthTV()`, `SlipperTV()`, and `simulateTV()` for latent growth models with individually varying time scores (OpenMx; optional dependency).
* Initial development version.
* `Slipper()` compares nested lavaan growth models: fit indices, sequential
  chi-square difference tests, and the most expansive acceptable-fitting model.
* `plot()` method for `slipper` objects.
* New `growthTV()`: latent growth models with individually varying time scores (person-specific loadings via OpenMx), with no model recommendation.
* New `SlipperTV()`: glass slipper baseline selection for data with individually varying times; uses `growthTV()` and approximate CFI/RMSEA from average-time loadings.
