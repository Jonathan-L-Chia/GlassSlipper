#' Simulate wide data with individually varying measurement times
#'
#' Generates `LS_T1`...`LS_Tk` outcomes and `T1`...`Tk` time scores. Each person's
#' time at wave w is `(w - 1)` plus uniform jitter. Two latent classes follow
#' the glass slipper scenario: a linear majority and a quadratic minority with
#' larger parameter variances and residual error. Set `p_quad = 0` for a single
#' linear class.
#'
#' @param n Sample size.
#' @param waves Number of waves.
#' @param jitter Maximum absolute deviation of each person's time from the
#'   scheduled wave (must be < 0.5 so wave order is preserved).
#' @param p_quad Proportion in the quadratic class.
#' @param i_mean,i_sd Intercept mean and SD (same mean for both classes; SD by class).
#' @param s_mean,s_sd Linear slope mean and SD by class (linear, quadratic).
#' @param q_mean,q_sd Quadratic slope mean and SD for the quadratic class and
#'   SD by class (linear class has a quadratic slope of 0).
#' @param resid_sd Residual SD by class.
#' @param p_miss Proportion of outcomes set to missing completely at random
#'   (their time scores are set to missing too).
#' @param seed Optional random seed.
#' @return A data frame with `id`, `class` (true class), `LS_T*`, and `T*`.
#' @examples
#' d <- simulateTV(n = 200, waves = 4, seed = 1)
#' head(d)
#' @export
simulateTV <- function(n = 600, waves = 5, jitter = 0.25, p_quad = 0.2,
                       i_mean = 50, i_sd = c(1.5, 1.5),
                       s_mean = c(2.5, 2.45), s_sd = c(0.3, 0.8),
                       q_mean = -0.12, q_sd = c(0, 0.15),
                       resid_sd = c(1, 1.5), p_miss = 0, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  if (jitter >= 0.5) stop("`jitter` must be below 0.5.")
  cls <- stats::rbinom(n, 1, p_quad) + 1L
  i <- stats::rnorm(n, i_mean, i_sd[cls])
  s <- stats::rnorm(n, s_mean[cls], s_sd[cls])
  q <- stats::rnorm(n, c(0, q_mean)[cls], q_sd[cls])
  tm <- sapply(seq_len(waves), function(w) (w - 1) + stats::runif(n, -jitter, jitter))
  y <- i + s * tm + q * tm^2 +
    matrix(stats::rnorm(n * waves, 0, resid_sd[cls]), n, waves)
  if (p_miss > 0) {
    miss <- matrix(stats::runif(n * waves) < p_miss, n, waves)
    y[miss] <- NA; tm[miss] <- NA
  }
  y <- as.data.frame(y); tm <- as.data.frame(tm)
  names(y) <- paste0("LS_T", seq_len(waves))
  names(tm) <- paste0("T", seq_len(waves))
  data.frame(id = seq_len(n), class = c("linear", "quadratic")[cls], y, tm)
}
