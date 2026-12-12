# Slipper: choose the most expansive acceptable-fitting baseline growth model

Implements the baseline-model logic of Chia, Wettstein, and Hartanto
(2026). Rather than retaining the single best-fitting baseline growth
model before running latent growth mixture models (LGMM), the user
specifies a set of nested growth models that differ in the number of
growth factors (e.g., linear, quadratic, cubic). \`Slipper()\` (1)
tabulates fit indices, (2) flags which models show acceptable fit, (3)
runs sequential chi-square difference tests between adjacent models, and
(4) identifies the most expansive model that still shows acceptable fit.

## Usage

``` r
Slipper(
  ...,
  model_names = NULL,
  cfi_min = 0.95,
  rmsea_max = 0.06,
  alpha = 0.05,
  robust = FALSE
)
```

## Arguments

- ...:

  Fitted, nested \`lavaan\` objects (e.g., from \[lavaan::growth()\]),
  supplied either as separate arguments or as a single (optionally
  named) list. Argument or list names are used as model labels.

- model_names:

  Optional character vector of labels, in the same order as the models
  supplied. Overrides names taken from \`...\`.

- cfi_min:

  Minimum CFI for acceptable fit. Default \`.95\` (Hu & Bentler, 1999).

- rmsea_max:

  Maximum RMSEA for acceptable fit. Default \`.06\` (Hu & Bentler,
  1999).

- alpha:

  Significance level for chi-square difference tests. Default \`.05\`.

- robust:

  Logical. If \`TRUE\`, robust/scaled versions of chi-square, CFI, TLI,
  and RMSEA are reported where available (e.g., for \`estimator =
  "MLR"\`). Chi-square difference tests are scaled automatically by
  \[lavaan::lavTestLRT()\] for such estimators. Default \`FALSE\`.

## Value

An object of class \`"slipper"\`, a list with elements:

- fit:

  Data frame of fit indices, ordered from least to most expansive.

- lrt:

  Data frame of sequential chi-square difference tests.

- criteria:

  Cutoffs used.

- selected:

  Label of the most expansive acceptable-fitting model (\`NA\` if none).

- conventional:

  Label of the model retained by sequential chi-square difference
  testing.

- growth_factors:

  Names of the latent growth factors in the selected model (\`NULL\` if
  none selected).

- selected_fit:

  The selected \`lavaan\` object (\`NULL\` if none), for reuse when
  specifying the mixture model elsewhere.

- notes:

  Character vector of warnings and notes.

## Details

Models are ordered by expansiveness, defined as fewer residual degrees
of freedom (i.e., more freely estimated parameters). Models must be
fitted to the same data and observed variables. Nestedness is the user's
responsibility; \`Slipper()\` passes the models to
\[lavaan::lavTestLRT()\], whose warnings are collected in \`\$notes\`.

The \`conventional\` element shows which model a sequential chi-square
difference procedure would retain (start with the least expansive model
and move to a more expansive one only while the difference test is
significant). When this differs from \`selected\`, the conventional
route may be favouring the model that fits the largest latent subgroup
(the "glass slipper" pattern).

## References

Chia, J. L., Wettstein, M., & Hartanto, A. (2026). When the best-fit
model is not best: The glass slipper fallacy and latent growth mixture
modelling. \*International Journal of Behavioral Development\*.
[doi:10.1177/01650254261471350](https://doi.org/10.1177/01650254261471350)

Hu, L., & Bentler, P. M. (1999). Cutoff criteria for fit indexes in
covariance structure analysis. \*Structural Equation Modeling, 6\*(1),
1-55.

## Examples

``` r
if (FALSE) { # \dontrun{
library(lavaan)
lin  <- growth("i =~ 1*y1+1*y2+1*y3+1*y4+1*y5
                s =~ 0*y1+1*y2+2*y3+3*y4+4*y5", data = dat)
quad <- growth("i =~ 1*y1+1*y2+1*y3+1*y4+1*y5
                s =~ 0*y1+1*y2+2*y3+3*y4+4*y5
                q =~ 0*y1+1*y2+4*y3+9*y4+16*y5", data = dat)
Slipper(linear = lin, quadratic = quad)
} # }
```
