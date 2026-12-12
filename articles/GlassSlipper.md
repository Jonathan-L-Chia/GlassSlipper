# Getting started with GlassSlipper

## Why this package?

In latent growth mixture modelling (LGMM), a common workflow is to first
fit several single-group growth models (linear, quadratic, and so on),
keep the best-fitting one as the *baseline model*, and then run the
mixture analyses on that model’s growth factors only. Because the
largest subgroup dominates the single-group fit, this can favour a
baseline model that suits the majority while obscuring different
trajectory shapes in smaller subgroups (the “glass slipper fallacy”;
Chia, Wettstein, & Hartanto, 2026).

`GlassSlipper` implements the alternative proposed in that paper. You
supply a set of **nested** lavaan growth models that differ in the
number of growth factors.
[`Slipper()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/Slipper.md)
then:

1.  reports fit indices for every model,
2.  flags which models show acceptable fit (default: CFI \>= .95 and
    RMSEA \<= .06),
3.  runs sequential chi-square difference tests between adjacent models,
    and
4.  identifies the **most expansive model that still shows acceptable
    fit**, which is the recommended baseline for the mixture analyses.

[`Slipper()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/Slipper.md)
covers the baseline-selection step only. It does not estimate the
mixture models themselves.

## Example data

We simulate five waves of data in which 80% of people follow a linear
trajectory and 20% follow a quadratic one, so the quadratic shape sits
in a smaller subgroup.

``` r

library(lavaan)
#> This is lavaan 0.7-4
#> lavaan is FREE software! Please report any bugs.
library(GlassSlipper)

set.seed(1)
n   <- 600
grp <- rbinom(n, 1, .2)
i <- rnorm(n, 50, 1.5)
s <- ifelse(grp == 1, rnorm(n, 2.45, .8), rnorm(n, 2.5, .3))
q <- ifelse(grp == 1, rnorm(n, -.12, .15), 0)

dat <- as.data.frame(sapply(0:4, function(t) i + s * t + q * t^2 + rnorm(n)))
names(dat) <- paste0("y", 1:5)
```

## Step 1: fit nested growth models

Fit each candidate model to the **same data**, with the same observed
variables.

``` r

lin  <- growth("i =~ 1*y1 + 1*y2 + 1*y3 + 1*y4 + 1*y5
                s =~ 0*y1 + 1*y2 + 2*y3 + 3*y4 + 4*y5", data = dat)

quad <- growth("i =~ 1*y1 + 1*y2 + 1*y3 + 1*y4 + 1*y5
                s =~ 0*y1 + 1*y2 + 2*y3 + 3*y4 + 4*y5
                q =~ 0*y1 + 1*y2 + 4*y3 + 9*y4 + 16*y5", data = dat)
```

A model with more growth factors needs more waves: a quadratic model
needs at least four, a cubic model at least five.

## Step 2: run `Slipper()`

Name the models in the call. The names become the labels in the output,
and the order you supply them in does not matter.

``` r

out <- Slipper(linear = lin, quadratic = quad)
out
#> 
#> Slipper: baseline model comparison for LGMM
#> Fit criteria: CFI >= 0.95, RMSEA <= 0.06
#> 
#> Fit indices (least to most expansive; << = most expansive with good fit):
#>  Model     npar chisq df p     CFI   TLI   RMSEA SRMR  AIC     BIC     Good  
#>  linear    10   4.24  10 0.936 1.000 1.002 0.000 0.013 11058.8 11102.7 Yes   
#>  quadratic 14   3.36   6 0.763 1.000 1.002 0.000 0.013 11065.9 11127.4 Yes <<
#> 
#> Sequential chi-square difference tests:
#>  Less   More      dChisq dDf p     dCFI  dRMSEA Sig
#>  linear quadratic 0.88   4   0.927 0.000 0.000  No 
#> 
#> Result: proceed to mixture analyses with the 'quadratic' model.
#> Conventional (sequential chi-square) choice: 'linear'
#> 
#> Notes:
#>  - Sequential chi-square difference testing would retain 'linear', whereas the most expansive acceptable-fitting model is 'quadratic'. Consider running mixture analyses on 'quadratic'.
```

## Reading the output

**Fit indices.** Models are listed from least to most expansive (fewer
to more growth factors). The `Good` column shows whether CFI and RMSEA
meet the cutoffs. The `<<` marker is the most expansive model with
acceptable fit.

**Difference tests.** Each row compares a model with the next more
expansive one. `dChisq` and `dDf` are the chi-square difference and its
degrees of freedom, `p` is its p-value, `dCFI` and `dRMSEA` are the
changes in those indices, and `Sig` shows whether the test is
significant at `alpha` (default .05).

**Result.** Here,
[`Slipper()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/Slipper.md)
selects the **quadratic** model. The conventional route (stop at the
simpler model unless the chi-square difference is significant) would
have retained the **linear** model. When these differ, a note says so.

A non-significant difference test does *not* count against the more
expansive model. The point of the approach is that the single-group fit
is dominated by the largest subgroup, so a quadratic term that matters
for a small subgroup can look unnecessary in the whole sample.
Acceptable fit is the requirement, and the more flexible model is then
preferred because it can represent simpler trajectories as special
cases.

## Plot

``` r

plot(out)
```

![](GlassSlipper_files/figure-html/plot-1.png)

CFI and RMSEA are shown across models with the cutoffs as dashed lines.
The selected model is circled.

## Using the result

The returned object is a list:

``` r

out$selected         # most expansive model with acceptable fit
#> [1] "quadratic"
out$conventional     # model retained by sequential chi-square testing
#> [1] "linear"
out$growth_factors   # growth factors in the selected model
#> [1] "i" "s" "q"
out$fit              # fit table (data frame)
#>       model npar    chisq df    pvalue cfi      tli rmsea       srmr      aic
#> 1    linear   10 4.241274 10 0.9358070   1 1.002440     0 0.01252477 11058.77
#> 2 quadratic   14 3.357570  6 0.7628127   1 1.001866     0 0.01305637 11065.89
#>        bic good_fit expansiveness selected
#> 1 11102.74     TRUE             1    FALSE
#> 2 11127.44     TRUE             2     TRUE
out$lrt              # difference tests (data frame)
#>   less_expansive more_expansive chisq_diff df_diff        p delta_cfi
#> 1         linear      quadratic  0.8837038       4 0.926887         0
#>   delta_rmsea significant
#> 1           0       FALSE
out$notes            # warnings and notes
#> [1] "Sequential chi-square difference testing would retain 'linear', whereas the most expansive acceptable-fitting model is 'quadratic'. Consider running mixture analyses on 'quadratic'."
```

`out$growth_factors` and `out$selected_fit` (the selected lavaan object)
can be used to specify the mixture model in the software you use for
LGMM.

## More than two models

Supply as many nested models as your data allow, for example linear,
quadratic, and cubic with six waves:

``` r

Slipper(linear = lin, quadratic = quad, cubic = cubic)
```

## Options

``` r

Slipper(linear = lin, quadratic = quad,
        cfi_min   = .95,    # minimum CFI for acceptable fit
        rmsea_max = .06,    # maximum RMSEA for acceptable fit
        alpha     = .05,    # level for chi-square difference tests
        robust    = FALSE)  # TRUE: use robust/scaled indices (e.g., estimator = "MLR")
```

You can also pass the models as a list:
`Slipper(list(linear = lin, quadratic = quad))`.

## Cautions

- **Nestedness is your responsibility.**
  [`Slipper()`](https://jonathan-l-chia.github.io/GlassSlipper/reference/Slipper.md)
  checks for signs that models are not nested (equal degrees of freedom,
  a negative chi-square difference, or parameters that are free in the
  simpler model only) and reports them in `$notes`, setting the
  difference test to `NA`. It cannot prove nestedness.
- **Unidentified models are excluded.** If a model has negative degrees
  of freedom (typically too few waves for its number of growth factors),
  it is dropped with a note.
- **Good fit is a requirement.** If no model meets the cutoffs, none is
  appropriate as a baseline.
- **Latent classes are probabilistic.** Smaller and more complex models
  need more data, and classes below roughly 5% of the sample should be
  treated with caution. Consider approaches that carry classification
  uncertainty into later analyses (see the reference below).

## Reference

Chia, J. L., Wettstein, M., & Hartanto, A. (2026). When the best-fit
model is not best: The glass slipper fallacy and latent growth mixture
modelling. *International Journal of Behavioral Development*.
[doi:10.1177/01650254261471350](https://doi.org/10.1177/01650254261471350)
