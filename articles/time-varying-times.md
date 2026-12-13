# Individually varying measurement times

## When to use these functions

[`Slipper()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/Slipper.md)
assumes that everyone is measured at the same times (for example, waves
0, 1, 2, 3, 4). In many panel studies, people are measured at different
times. Two functions handle this case, using each person’s own observed
times as their growth-factor loadings (definition variables in OpenMx):

- [`growthTV()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/growthTV.md)
  estimates one latent growth model and reports the estimates. It does
  not recommend a model.
- [`SlipperTV()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/SlipperTV.md)
  compares intercept-only, linear, quadratic, and (optionally) cubic
  models and recommends the most expansive acceptable baseline,
  following the glass slipper approach (Chia, Wettstein, & Hartanto,
  2026). Use it if you plan to run latent growth mixture models next.

OpenMx is an optional dependency, so install it first if needed:
`install.packages("OpenMx")`.

## Data format

Data are wide, with one outcome column and one time column per wave, in
the same order:

| LS_T1 | LS_T2 | LS_T3 | T1  | T2  | T3  |
|-------|-------|-------|-----|-----|-----|

A time may be missing only where the matching outcome is missing.

## Example data

[`simulateTV()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/simulateTV.md)
generates data with individually varying times. By default, 80% of the
sample follows a linear trajectory and 20% a quadratic one, as in the
glass slipper scenario.

``` r

library(GlassSlipper)
dat <- simulateTV(n = 400, waves = 4, seed = 1)
y  <- paste0("LS_T", 1:4)
tt <- paste0("T", 1:4)
head(dat[, c(y, tt)])
#>      LS_T1    LS_T2    LS_T3    LS_T4          T1        T2       T3       T4
#> 1 49.20132 52.43066 54.28784 59.05314 -0.02459255 1.2277159 1.762793 2.812974
#> 2 51.75126 53.66357 57.35999 60.81638 -0.19841163 1.0676625 1.784371 2.821993
#> 3 52.74775 54.81451 56.71497 60.51315  0.05030923 0.8320505 1.844169 2.905535
#> 4 48.09392 52.10708 58.66284 59.53970 -0.19971105 0.9534847 2.150096 3.237644
#> 5 46.02093 47.59696 52.49959 53.44294  0.22859305 1.2398800 2.167412 2.865882
#> 6 51.36299 54.62735 57.66516 61.49396  0.04048722 0.8234695 2.112344 2.769101
```

## Estimating one model with `growthTV()`

``` r

lin <- growthTV(dat, y = y, time = tt, degree = 1)
lin
#> 
#> growthTV: latent growth model with individually varying time scores
#> linear model; N = 400; residual variances equal across waves
#> 
#>  Parameter Estimate SE    z      p     
#>  mean_i    49.981   0.089 559.60 <0.001
#>  mean_s     2.443   0.039  62.46 <0.001
#>  var_i      2.270   0.230   9.86 <0.001
#>  cov_i_s   -0.003   0.075  -0.04 0.964 
#>  var_s      0.350   0.045   7.80 <0.001
#>  resid_var  1.324   0.066  20.05 <0.001
#> 
#> -2LL = 6202.2 | npar = 6 | AIC = 6214.2 | BIC = 6238.1
```

Set `approx_fit = TRUE` to add approximate CFI, RMSEA, and SRMR. These
come from a lavaan model whose loadings are fixed to the sample-average
time at each wave. They are descriptive approximations, because a
saturated model is not defined when loadings differ by person; they
become less accurate as timing varies more.

``` r

growthTV(dat, y = y, time = tt, degree = 1, approx_fit = TRUE)$approx
#>        cfi      rmsea       srmr
#> 1 0.998815 0.01667423 0.02763131
```

## Choosing a baseline with `SlipperTV()`

``` r

out <- SlipperTV(dat, y = y, time = tt, max_degree = 2)
out
#> 
#> SlipperTV: baseline models with individually varying time scores
#> Selection: most expansive model that passes the gate (lrt_or_bic) with approx. CFI >= 0.95, RMSEA <= 0.06
#> 
#>  Model     npar -2LL   AIC    BIC    CFI   RMSEA Gate Good Selected
#>  intercept  3   8570.6 8576.6 8588.6 0.000 0.720 Yes  No           
#>  linear     6   6202.2 6214.2 6238.1 0.999 0.017 Yes  Yes  <<      
#>  quadratic 10   6196.6 6216.6 6256.6 1.000 0.000 No   Yes          
#> 
#> Sequential likelihood-ratio tests:
#>  Less      More      dChisq  dDf p      dAIC    dBIC    Sig
#>  intercept linear    2368.42 3   <0.001 -2362.4 -2350.4 Yes
#>  linear    quadratic    5.52 4   0.238      2.5    18.5 No 
#> 
#> Result: proceed to mixture analyses with the 'linear' model.
#> Conventional (sequential LRT) choice: 'linear'
#> 
#> Notes:
#>  - CFI/RMSEA/SRMR are approximate: loadings fixed to the sample mean time at each wave.
```

The selected model is the most expansive model that has acceptable
approximate fit and passes a gate relative to the next less expansive
model (a significant likelihood-ratio test or a lower BIC, by default).
The `gate` argument changes this rule (`"lrt"`, `"bic"`, or `"none"`).
The conventional choice from sequential likelihood-ratio testing is
shown for comparison.

``` r

out$selected
#> [1] "linear"
out$growth_factors
#> [1] "i" "s"
```

The selected `growthTV` object is available in `out$selected_fit`, and
all fitted models are in `out$fits`.

## Next steps: mixture analysis in R

[`growthTV()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/growthTV.md)
and
[`SlipperTV()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/SlipperTV.md)
cover the baseline-model step. For the mixture step,
`out$growth_factors` tells you which growth factors to carry into every
mixture model. One R option is the `lcmm` package, which fits latent
class mixtures of mixed models on long-format data and therefore handles
individually varying times directly.

``` r

library(lcmm)

# wide -> long (outcome and time columns paired by wave)
long <- reshape(dat, direction = "long", idvar = "id", timevar = "wave",
                varying = list(y, tt), v.names = c("LS", "time"))

# example: linear baseline selected by SlipperTV()
m1 <- hlme(LS ~ time, random = ~ time, subject = "id", ng = 1, data = long)
m2 <- gridsearch(
  hlme(LS ~ time, mixture = ~ time, random = ~ time, subject = "id",
       ng = 2, nwg = TRUE, data = long),
  rep = 50, maxiter = 30, minit = m1)
m3 <- gridsearch(
  hlme(LS ~ time, mixture = ~ time, random = ~ time, subject = "id",
       ng = 3, nwg = TRUE, data = long),
  rep = 50, maxiter = 30, minit = m1)

summarytable(m1, m2, m3)   # BIC, entropy, class sizes
postprob(m2)               # classification quality
```

For a quadratic baseline, use `LS ~ time + I(time^2)` for the fixed and
mixture parts and `random = ~ time + I(time^2)` (or a reduced random
part if the model does not converge).

Points to report and check:

- **Class-specific variances.** `lcmm` shares the random-effects
  covariance across classes up to a proportionality factor
  (`nwg = TRUE`) and uses one residual variance. If you expect classes
  that differ in variance (as in the glass slipper scenario), state this
  limitation or use software that frees these parameters by class (for
  example, Mplus).
- **Selection criteria.** Compare K = 1, 2, 3, … by BIC, entropy,
  smallest class size (treat classes under about 5% with caution),
  interpretability, and theory. A bootstrap likelihood-ratio test is not
  available in `lcmm`.
- **Classification uncertainty.** Classes are probabilistic. When
  relating class membership to covariates or outcomes, carry uncertainty
  forward (for example, the three-step approach of Asparouhov & Muthen,
  2014, using the posterior probabilities from `postprob()`), rather
  than treating assigned classes as known.
- **Report the decision procedure**, including the baseline models
  compared and their fit.

## References

Asparouhov, T., & Muthen, B. (2014). Auxiliary variables in mixture
modeling: Three-step approaches using Mplus. *Structural Equation
Modeling, 21*(3), 329-341.

Chia, J. L., Wettstein, M., & Hartanto, A. (2026). When the best-fit
model is not best: The glass slipper fallacy and latent growth mixture
modelling. *International Journal of Behavioral Development*.
<https://doi.org/10.1177/01650254261471350>

Proust-Lima, C., Philipps, V., & Liquet, B. (2017). Estimation of
extended mixed models using latent classes and latent processes: The R
package lcmm. *Journal of Statistical Software, 78*(2), 1-56.
