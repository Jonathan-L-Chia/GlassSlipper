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
  \`c("T1", "T2", "T3")\`). Each column holds, for every person, the
  time of that wave's measurement on one common numeric scale (same unit
  and same origin in every column). A time may be missing only where the
  matching outcome is missing. See the section "Constructing the time
  variables".

- degree:

  Polynomial degree of the growth trajectory, which sets the growth
  factors that are estimated: 0 = intercept only (\`i\`); 1 = linear
  (\`i\`, \`s\`); 2 = quadratic (\`i\`, \`s\`, \`q\`); 3 = cubic (\`i\`,
  \`s\`, \`q\`, \`c\`). Each step adds one growth factor (with a mean, a
  variance, and covariances) whose loadings are each person's time
  raised to that power. Needs at least \`degree + 2\` waves (for
  example, 4 waves for a quadratic model and 5 for a cubic model).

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
or \`NULL\`), \`time_reference\`, \`time_range\`, \`degree\`,
\`growth_factors\`, and \`notes\`.

## Details

Wald p-values for variances sit on a boundary and should be treated
cautiously; likelihood-ratio comparisons are available through
\[SlipperTV()\] or \`OpenMx::mxCompare()\` on the \`\$model\` elements.

## How time enters the model

One model is fitted to the whole sample (growth is not estimated person
by person). For person j at wave w the model is \`outcome(j, w) = i(j) +
s(j) \* t(j, w) + q(j) \* t(j, w)^2 + residual\`, where \`t(j, w)\` is
that person's own observed time from the matching column in \`time\`. In
a standard growth model the loadings of the slope are the same for
everyone (0, 1, 2, ...); here they are person-specific fixed constants
read from the data. The growth factors \`i\`, \`s\`, and \`q\` remain
latent variables with a mean, a variance, and covariances across people.
The likelihood is computed person by person, so each person contributes
information according to when they were actually measured. A "wave" is
only a label that pairs an outcome column with its time column. Times
are treated as fixed, known values; measurement error in time is not
modelled.

## Constructing the time variables

Data must be wide: one row per person, one outcome column and one time
column per wave, with the time columns in the same wave order as the
outcome columns (for example \`LS_T1, LS_T2, LS_T3\` and \`T1, T2,
T3\`).

\* Each time column gives, for every person, the time of that
measurement. All time columns must share one unit (for example years)
and one origin. \* The origin (time = 0) defines the intercept, so
choose it deliberately: a common study baseline, a meaningful age (for
example age 65), or each person's own first measurement (time since
entry, so that the first time column is 0 for everyone). \* Build times
from dates as \`(date - origin) / 365.25\` (years), or from age as
\`age - centring age\`. Do not use the wave number (1, 2, 3) unless
everyone really was measured at equal intervals; doing so reproduces a
standard growth model and discards the timing information. \* If you
centre or rescale, apply the same constant to every time column. Do not
centre each column by its own mean, because that removes differences
between waves. \* Avoid raw ages or calendar years (for example 1998,
2004): the intercept would refer to year 0, and squared or cubed values
cause numerical problems. Centre them first. \* A time may be missing
only where the matching outcome is missing; if a time is missing for an
observed outcome, the function stops with an error. \* Long-format data
should be reshaped to wide first, for example with \`reshape(direction =
"wide")\`.

## Interpreting the parameters

Parameters are in the units of your time variable; they are not tied to
a wave interval or to the average gap between waves.

\* \`mean_i\`: average expected outcome at time = 0 (the origin you
chose), not necessarily the first wave. \* \`mean_s\` (linear model):
average change in the outcome per 1 unit of time. It is the same whether
a person's waves were close together or far apart, because each person's
own times enter the model. \* \`mean_s\` and \`mean_q\` (quadratic
model): \`mean_s\` is the average rate of change at time = 0 and
\`mean_q\` describes curvature. The average rate of change at time t is
\`mean_s + 2 \* mean_q \* t\`, so it shifts by \`2 \* mean_q\` per unit
of time. For cubic models, \`mean_c\` adds a further term, and the rate
at time t is \`mean_s + 2 \* mean_q \* t + 3 \* mean_c \* t^2\`. \*
\`var\_\*\` and \`cov\_\*\`: variances and covariances of the growth
factors across people. They also depend on the time origin; for example
\`var_i\` is the variance of status at time = 0, and \`cov_i_s\` changes
if the origin moves. \* \`resid_var\`: residual variance (shared across
waves when \`resid_equal = TRUE\`).

The time values in \`approx_fit\` use the sample average (or median)
time at each wave; they affect only the approximate CFI, RMSEA, and
SRMR, not the main estimates.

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
#> Observed time range: 0.01 to 5.50. mean_i refers to time = 0; slopes are per 1 unit of the time variable.
# }
```
