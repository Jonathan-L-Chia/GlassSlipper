# GlassSlipper

Baseline-model selection for latent growth mixture modelling (LGMM), following
Chia, Wettstein, & Hartanto (2026), *When the Best-Fit Model Is Not Best: The
Glass Slipper Fallacy and Latent Growth Mixture Modelling* (IJBD).

## Install

```r
# from a local folder
install.packages("path/to/GlassSlipper", repos = NULL, type = "source")
# or: devtools::install("path/to/GlassSlipper")
```

## Usage

```r
library(lavaan)
library(GlassSlipper)

lin  <- growth("i =~ 1*y1+1*y2+1*y3+1*y4+1*y5
                s =~ 0*y1+1*y2+2*y3+3*y4+4*y5", data = dat)
quad <- growth("i =~ 1*y1+1*y2+1*y3+1*y4+1*y5
                s =~ 0*y1+1*y2+2*y3+3*y4+4*y5
                q =~ 0*y1+1*y2+4*y3+9*y4+16*y5", data = dat)

out <- Slipper(linear = lin, quadratic = quad)   # or Slipper(list(...))
out
out$selected       # most expansive model with acceptable fit
out$conventional   # model retained by sequential chi-square testing
out$fit; out$lrt   # data frames
```
