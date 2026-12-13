sim_tv <- function(n = 400, seed = 1) {
  set.seed(seed)
  dat <- data.frame(T1 = runif(n, 0, 1), T2 = runif(n, 1.5, 2.5),
                    T3 = runif(n, 3, 4), T4 = runif(n, 4.5, 5.5))
  i <- rnorm(n, 50, 3); s <- rnorm(n, 2, 0.5)
  for (j in 1:4) dat[[paste0("LS_T", j)]] <- i + s * dat[[paste0("T", j)]] + rnorm(n)
  dat
}
y <- paste0("LS_T", 1:4); tt <- paste0("T", 1:4)

test_that("growthTV recovers the simulated linear model", {
  skip_if_not_installed("OpenMx")
  out <- growthTV(sim_tv(), y, tt, degree = 1, approx_fit = TRUE)
  expect_s3_class(out, "growthTV")
  est <- setNames(out$estimates$estimate, out$estimates$parameter)
  expect_equal(unname(est["mean_i"]), 50, tolerance = 0.5)
  expect_equal(unname(est["mean_s"]), 2, tolerance = 0.2)
  expect_false(is.null(out$approx))
})

test_that("growthTV validates inputs", {
  skip_if_not_installed("OpenMx")
  d <- sim_tv()
  expect_error(growthTV(d, y, tt[1:3]), "same length")
  expect_error(growthTV(d, y, tt, degree = 3), "waves")
  d$T2[1] <- NA
  expect_error(growthTV(d, y, tt), "missing")
})

test_that("SlipperTV returns ordered models and a selection", {
  skip_if_not_installed("OpenMx")
  out <- SlipperTV(sim_tv(), y, tt, max_degree = 2)
  expect_s3_class(out, "slipperTV")
  expect_equal(out$fit$model, c("intercept", "linear", "quadratic"))
  expect_equal(nrow(out$lrt), 2)
  expect_s3_class(out$selected_fit, "growthTV")
})
