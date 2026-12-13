# SlipperTV: glass slipper baseline selection with individually varying times

Counterpart of \[Slipper()\] for data in which people are measured at
different times. Fits intercept-only to \`max_degree\` polynomial growth
models with \[growthTV()\] and recommends the most expansive model that
has acceptable (approximate) fit and passes a gate, for users who plan
to run latent growth mixture models next (Chia, Wettstein, & Hartanto,
2026). To estimate a growth model without any recommendation, use
\[growthTV()\].

## Usage

``` r
SlipperTV(
  data,
  y,
  time,
  max_degree = 2,
  resid_equal = TRUE,
  cfi_min = 0.95,
  rmsea_max = 0.06,
  alpha = 0.05,
  gate = c("lrt_or_bic", "lrt", "bic", "none"),
  approx_fit = TRUE,
  time_summary = c("mean", "median")
)
```

## Arguments

- data:

  Wide data frame.

- y:

  Character vector of outcome columns, in wave order (e.g., \`c("LS_T1",
  "LS_T2", "LS_T3")\`).

- time:

  Character vector of time-score columns, same order as \`y\` (e.g.,
  \`c("T1", "T2", "T3")\`). Each column holds, for every person, the
  time of that wave's measurement on one common numeric scale (same unit
  and same origin in every column). A time may be missing only where the
  matching outcome is missing. See the section "Constructing the time
  variables".

- max_degree:

  Highest polynomial degree to compare (1 to 3). Every model from degree
  0 (intercept only) up to \`max_degree\` is fitted and compared:
  \`max_degree = 2\` compares intercept-only, linear, and quadratic
  models, and \`max_degree = 3\` adds a cubic model. Models are ordered
  from least to most expansive (fewer to more growth factors), and the
  most expansive acceptable model is recommended, so \`max_degree\` sets
  the most expansive model that could be selected. Choose the highest
  degree you consider theoretically plausible. Needs at least
  \`max_degree + 2\` waves.

- resid_equal:

  Logical. Constrain residual variances equal across waves.

- cfi_min, rmsea_max:

  Cutoffs for acceptable approximate fit; used only if \`approx_fit =
  TRUE\`.

- alpha:

  Significance level for likelihood-ratio tests.

- gate:

  Rule a model must pass, relative to the next less expansive model, to
  be eligible: \`"lrt_or_bic"\` (significant LRT or lower BIC; default),
  \`"lrt"\`, \`"bic"\`, or \`"none"\`.

- approx_fit:

  Logical. Use approximate CFI/RMSEA (average-time loadings) as the
  acceptable-fit criterion. If \`FALSE\`, only the gate is applied.

- time_summary:

  \`"mean"\` (default) or \`"median"\` time used for the approximate-fit
  model.

## Value

An object of class \`"slipperTV"\`: a list with \`fit\`, \`lrt\`,
\`criteria\`, \`selected\`, \`conventional\`, \`growth_factors\`,
\`selected_fit\` (the selected \`"growthTV"\` object), \`fits\` (all
\`"growthTV"\` objects), and \`notes\`.

## Details

Likelihood-ratio tests of added growth factors involve variances on a
boundary and are conservative.

Time scores must be constructed as described in \[growthTV()\] (sections
"How time enters the model" and "Constructing the time variables"): one
numeric time column per wave, on a common unit and origin, in the same
wave order as \`y\`. Parameters of the selected model (available as
\`selected_fit\`) are interpreted as described in the section
"Interpreting the parameters" of \[growthTV()\]; for example, \`mean_i\`
refers to time = 0 and slopes are per 1 unit of the time variable.

## References

Chia, J. L., Wettstein, M., & Hartanto, A. (2026). When the best-fit
model is not best: The glass slipper fallacy and latent growth mixture
modelling. \*International Journal of Behavioral Development\*.
[doi:10.1177/01650254261471350](https://doi.org/10.1177/01650254261471350)

## Examples

``` r
# \donttest{
if (requireNamespace("OpenMx", quietly = TRUE)) {
  set.seed(1); n <- 400
  dat <- data.frame(T1 = runif(n, 0, 1), T2 = runif(n, 1.5, 2.5),
                    T3 = runif(n, 3, 4), T4 = runif(n, 4.5, 5.5))
  i <- rnorm(n, 50, 3); s <- rnorm(n, 2, 0.5)
  for (j in 1:4) dat[[paste0("LS_T", j)]] <-
    i + s * dat[[paste0("T", j)]] + rnorm(n)
  SlipperTV(dat, y = paste0("LS_T", 1:4), time = paste0("T", 1:4))
}
#> 
#> SlipperTV: baseline models with individually varying time scores
#> Selection: most expansive model that passes the gate (lrt_or_bic) with approx. CFI >= 0.95, RMSEA <= 0.06
#> 
#>  Model     npar -2LL   AIC    BIC    CFI   RMSEA Gate Good Selected
#>  intercept  3   9579.6 9585.6 9597.5 0.000 0.771 Yes  No           
#>  linear     6   6646.0 6658.0 6681.9 1.000 0.000 Yes  Yes  <<      
#>  quadratic 10   6644.1 6664.1 6704.0 1.000 0.000 No   Yes          
#> 
#> Sequential likelihood-ratio tests:
#>  Less      More      dChisq  dDf p      dAIC    dBIC    Sig
#>  intercept linear    2933.57 3   <0.001 -2927.6 -2915.6 Yes
#>  linear    quadratic    1.85 4   0.762      6.1    22.1 No 
#> 
#> Result: proceed to mixture analyses with the 'linear' model.
#> Conventional (sequential LRT) choice: 'linear'
#> 
#> Notes:
#>  - CFI/RMSEA/SRMR are approximate: loadings fixed to the sample mean time at each wave.
# }
```
