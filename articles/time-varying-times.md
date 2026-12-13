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

## How time enters the model

One model is fitted to the whole sample; growth is not estimated person
by person. For person *j* at wave *w*, the model is:

    outcome(j, w) = i(j) + s(j) * t(j, w) + q(j) * t(j, w)^2 + residual

`t(j, w)` is that person’s own observed time, taken from the matching
time column. In a standard growth model, the slope loadings are the same
for everyone (0, 1, 2, …). Here they are person-specific constants read
from the data. The growth factors `i`, `s`, and `q` remain latent
variables with a mean, a variance, and covariances across people. The
likelihood is computed person by person, so each person contributes
information according to when they were actually measured. A “wave” is
only a label that pairs an outcome column with its time column. Times
are treated as fixed, known values; measurement error in time is not
modelled.

## Data format and constructing the time variables

Data must be **wide**: one row per person, one outcome column and one
time column per wave, with the time columns in the same wave order as
the outcome columns.

| LS_T1 | LS_T2 | LS_T3 | T1  | T2  | T3  |
|-------|-------|-------|-----|-----|-----|
| 51.2  | 53.0  | 55.1  | 0.0 | 1.9 | 4.1 |
| 49.8  | 52.4  | 54.0  | 0.3 | 2.2 | 3.8 |

Rules for the time columns:

1.  Each time column gives, for every person, the time of that
    measurement. All time columns must share **one unit** (for example
    years) and **one origin**.
2.  The origin (time = 0) defines the intercept, so choose it
    deliberately: a common study baseline, a meaningful age (for example
    age 65), or each person’s own first measurement (time since entry,
    so the first time column is 0 for everyone).
3.  Do not use the wave number (1, 2, 3) unless everyone really was
    measured at equal intervals. Doing so reproduces a standard growth
    model and discards the timing information.
4.  If you centre or rescale, apply the **same constant to every time
    column**. Do not centre each column by its own mean, because that
    removes differences between waves.
5.  Avoid raw ages or calendar years (for example 1998, 2004). The
    intercept would refer to year 0, and squared or cubed values cause
    numerical problems. Centre them first.
6.  A time may be missing only where the matching outcome is missing. If
    a time is missing for an observed outcome, the functions stop with
    an error.

Common ways to build the columns (these snippets refer to hypothetical
columns in your own data, so they are not run here):

``` r

tt <- paste0("T", 1:3)

# (a) From interview dates: years since a common study origin
origin <- as.Date("2010-01-01")
date_cols <- c("date1", "date2", "date3")
dat[tt] <- lapply(dat[date_cols], function(d) as.numeric(d - origin) / 365.25)

# (b) From age, centred at a meaningful age (intercept = expected outcome at 65)
age_cols <- c("age1", "age2", "age3")
dat[tt] <- lapply(dat[age_cols], function(a) a - 65)

# (c) Time since each person's own first measurement (T1 is 0 for everyone)
dat[tt] <- lapply(dat[age_cols], function(a) a - dat$age1)

# (d) Change the unit: slopes become change per 2 years
dat[tt] <- lapply(dat[tt], function(v) v / 2)
```

If your data are in long format, reshape them to wide first, for example
with
`reshape(long_data, direction = "wide", idvar = "id", timevar = "wave", v.names = c("LS", "time"))`,
and then pass the resulting column names to `y` and `time`.

A quick check before fitting: the range of each time column should look
like the study design (for example, the first column near 0 and the last
column near the end of follow-up), and the columns should be in wave
order.

## Growth models and the `degree` arguments

The shape of the trajectory is set by the polynomial degree. Each step
up adds one growth factor, with a mean, a variance, and covariances
across people:

| Degree | Model          | Growth factors     | Minimum waves |
|--------|----------------|--------------------|---------------|
| 0      | Intercept only | `i`                | 3             |
| 1      | Linear         | `i`, `s`           | 3             |
| 2      | Quadratic      | `i`, `s`, `q`      | 4             |
| 3      | Cubic          | `i`, `s`, `q`, `c` | 5             |

- In
  [`growthTV()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/growthTV.md),
  `degree` chooses the single model that is fitted.
- In
  [`SlipperTV()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/SlipperTV.md),
  `max_degree` chooses the most expansive model considered. All models
  from degree 0 up to `max_degree` are fitted and compared, so
  `max_degree = 2` compares intercept-only, linear, and quadratic
  models. The most expansive acceptable model is recommended, so choose
  the highest degree you consider theoretically plausible and that your
  number of waves supports.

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
#> Observed time range: -0.25 to 3.25. mean_i refers to time = 0; slopes are per 1 unit of the time variable.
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

## Interpreting the parameters

Parameters are in the units of your time variable. They are not tied to
a wave interval or to the average gap between waves.

- **`mean_i`**: the average expected outcome at time = 0 (the origin you
  chose), not necessarily the first wave.
- **`mean_s` (linear model)**: the average change in the outcome per 1
  unit of time. It is the same whether a person’s waves were close
  together or far apart, because each person’s own times enter the
  model.
- **`mean_s` and `mean_q` (quadratic model)**: `mean_s` is the average
  rate of change at time = 0, and `mean_q` describes curvature. The
  average rate of change at time *t* is `mean_s + 2 * mean_q * t`, so it
  shifts by `2 * mean_q` per unit of time. In a cubic model, `mean_c`
  adds the term `3 * mean_c * t^2` to this rate.
- **`var_*` and `cov_*`**: variances and covariances of the growth
  factors across people. They also depend on the time origin; for
  example, `var_i` is the variance of status at time = 0, and `cov_i_s`
  changes if the origin moves.
- **`resid_var`**: residual variance (shared across waves when
  `resid_equal = TRUE`).

For example, in a quadratic model the average rate of change at several
times can be computed from the estimates:

``` r

quad <- growthTV(dat, y = y, time = tt, degree = 2)
est <- setNames(quad$estimates$estimate, quad$estimates$parameter)
times <- 0:3
data.frame(time = times,
           rate_of_change = round(unname(est["mean_s"] + 2 * est["mean_q"] * times), 2))
#>   time rate_of_change
#> 1    0           2.58
#> 2    1           2.49
#> 3    2           2.40
#> 4    3           2.30
```

The sample-average time at each wave is used only for the approximate
CFI, RMSEA, and SRMR (`approx_fit = TRUE`). It does not enter the main
estimates.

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
