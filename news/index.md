# Changelog

## GlassSlipper 0.1.1

- New
  [`growthTV()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/growthTV.md),
  [`SlipperTV()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/SlipperTV.md),
  and
  [`simulateTV()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/simulateTV.md)
  for latent growth models with individually varying time scores
  (OpenMx; optional dependency).
- Initial development version.
- [`Slipper()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/Slipper.md)
  compares nested lavaan growth models: fit indices, sequential
  chi-square difference tests, and the most expansive acceptable-fitting
  model.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method for
  `slipper` objects.
- New
  [`growthTV()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/growthTV.md):
  latent growth models with individually varying time scores
  (person-specific loadings via OpenMx), with no model recommendation.
- New
  [`SlipperTV()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/SlipperTV.md):
  glass slipper baseline selection for data with individually varying
  times; uses
  [`growthTV()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/growthTV.md)
  and approximate CFI/RMSEA from average-time loadings.
