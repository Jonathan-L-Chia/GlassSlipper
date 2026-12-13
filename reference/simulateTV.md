# Simulate wide data with individually varying measurement times

Generates \`LS_T1\`...\`LS_Tk\` outcomes and \`T1\`...\`Tk\` time
scores. Each person's time at wave w is \`(w - 1)\` plus uniform jitter.
Two latent classes follow the glass slipper scenario: a linear majority
and a quadratic minority with larger parameter variances and residual
error. Set \`p_quad = 0\` for a single linear class.

## Usage

``` r
simulateTV(
  n = 600,
  waves = 5,
  jitter = 0.25,
  p_quad = 0.2,
  i_mean = 50,
  i_sd = c(1.5, 1.5),
  s_mean = c(2.5, 2.45),
  s_sd = c(0.3, 0.8),
  q_mean = -0.12,
  q_sd = c(0, 0.15),
  resid_sd = c(1, 1.5),
  p_miss = 0,
  seed = NULL
)
```

## Arguments

- n:

  Sample size.

- waves:

  Number of waves.

- jitter:

  Maximum absolute deviation of each person's time from the scheduled
  wave (must be \< 0.5 so wave order is preserved).

- p_quad:

  Proportion in the quadratic class.

- i_mean, i_sd:

  Intercept mean and SD (same mean for both classes; SD by class).

- s_mean, s_sd:

  Linear slope mean and SD by class (linear, quadratic).

- q_mean, q_sd:

  Quadratic slope mean and SD for the quadratic class and SD by class
  (linear class has a quadratic slope of 0).

- resid_sd:

  Residual SD by class.

- p_miss:

  Proportion of outcomes set to missing completely at random (their time
  scores are set to missing too).

- seed:

  Optional random seed.

## Value

A data frame with \`id\`, \`class\` (true class), \`LS_T\*\`, and
\`T\*\`.

## Examples

``` r
d <- simulateTV(n = 200, waves = 4, seed = 1)
head(d)
#>   id     class    LS_T1    LS_T2    LS_T3    LS_T4           T1        T2
#> 1  1    linear 50.85210 52.63307 54.69266 57.41444 -0.139614556 0.8704620
#> 2  2    linear 49.57731 50.92499 53.63337 56.81357 -0.248990384 0.9426017
#> 3  3    linear 47.46294 51.70579 56.07515 60.32886  0.059596302 1.1314917
#> 4  4 quadratic 49.58099 54.66880 53.78278 55.45089 -0.048747039 1.1823235
#> 5  5    linear 48.68290 51.59840 54.85445 59.22297  0.200016305 1.0895556
#> 6  6 quadratic 52.59923 57.46753 56.17560 63.30279  0.002940992 1.0883814
#>         T3       T4
#> 1 1.912941 3.189042
#> 2 2.165715 3.191151
#> 3 2.161270 3.243667
#> 4 1.824700 2.800810
#> 5 1.960640 3.059388
#> 6 1.972591 3.102367
```
