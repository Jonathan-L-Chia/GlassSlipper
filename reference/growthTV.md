# growthTV: latent growth model with individually varying time scores

Estimates a polynomial latent growth model in which each person's factor
loadings are their own observed times (definition variables in OpenMx).
Data are wide: one column per wave for the outcome and one per wave for
the time score. The function fits the model you ask for and does not
recommend a model; to compare models by the glass slipper approach, use
\[SlipperTV()\].

## Usage

``` r
growthTV(
  data,
  y,
  time,
  degree = 1,
  resid_equal = TRUE,
  approx_fit = FALSE,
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
  \`c("T1", "T2", "T3")\`). A time may be missing only where the
  matching outcome is missing.

- degree:

  Polynomial degree: 0 (intercept only), 1 (linear), 2 (quadratic), or 3
  (cubic). Needs at least \`degree + 2\` waves.

- resid_equal:

  Logical. Constrain residual variances equal across waves.

- approx_fit:

  Logical. If \`TRUE\`, also report approximate CFI, RMSEA, and SRMR
  from a lavaan model whose loadings are fixed to the sample-average
  time at each wave. Indices from a saturated model are not defined when
  loadings differ by person, so these are descriptive approximations
  that become less accurate as timing varies more.

- time_summary:

  \`"mean"\` (default) or \`"median"\` time used for the approximate-fit
  model.

## Value

An object of class \`"growthTV"\`: a list with \`model\` (fitted OpenMx
model), \`estimates\`, \`fit\` (n, npar, -2LL, AIC, BIC), \`approx\`
(approximate fit indices or \`NULL\`), \`approx_model\` (lavaan object
or \`NULL\`), \`time_reference\`, \`degree\`, \`growth_factors\`, and
\`notes\`.

## Details

Wald p-values for variances sit on a boundary and should be treated
cautiously; likelihood-ratio comparisons are available through
\[SlipperTV()\] or \`OpenMx::mxCompare()\` on the \`\$model\` elements.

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
  growthTV(dat, y = paste0("LS_T", 1:4), time = paste0("T", 1:4), degree = 1)
}
#> 
#> growthTV: latent growth model with individually varying time scores
#> linear model; N = 400; residual variances equal across waves
#> 
#>  Parameter Estimate SE    z      p     
#>  mean_i    49.833   0.163 304.89 <0.001
#>  mean_s     2.044   0.030  68.46 <0.001
#>  var_i      9.706   0.757  12.83 <0.001
#>  cov_i_s    0.067   0.099   0.68 0.497 
#>  var_s      0.262   0.026  10.25 <0.001
#>  resid_var  1.064   0.053  20.03 <0.001
#> 
#> -2LL = 6646.0 | npar = 6 | AIC = 6658.0 | BIC = 6681.9
# }
```
