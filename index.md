# GlassSlipper

Baseline-model selection for latent growth mixture modelling (LGMM),
following Chia, Wettstein, & Hartanto (2026), *When the Best-Fit Model
Is Not Best: The Glass Slipper Fallacy and Latent Growth Mixture
Modelling* (IJBD).

## Install

``` r

install.packages("pak")
pak::pak("Jonathan-L-Chia/GlassSlipper")
```

## Usage

``` r

library(lavaan)
library(GlassSlipper)

# simulate 5 waves: 80% linear, 20% quadratic trajectories
set.seed(1); n <- 600; grp <- rbinom(n, 1, .2)
i <- rnorm(n, 50, 1.5)
s <- ifelse(grp == 1, rnorm(n, 2.45, .8), rnorm(n, 2.5, .3))
q <- ifelse(grp == 1, rnorm(n, -.12, .15), 0)
dat <- as.data.frame(sapply(0:4, function(t) i + s*t + q*t^2 + rnorm(n)))
names(dat) <- paste0("y", 1:5)

lin  <- growth("i =~ 1*y1+1*y2+1*y3+1*y4+1*y5
                s =~ 0*y1+1*y2+2*y3+3*y4+4*y5", data = dat)
quad <- growth("i =~ 1*y1+1*y2+1*y3+1*y4+1*y5
                s =~ 0*y1+1*y2+2*y3+3*y4+4*y5
                q =~ 0*y1+1*y2+4*y3+9*y4+16*y5", data = dat)

out <- Slipper(linear = lin, quadratic = quad)
out
plot(out)

out$selected       # most expansive model with acceptable fit
out$conventional   # model retained by sequential chi-square testing
out$fit; out$lrt   # data frames
```
