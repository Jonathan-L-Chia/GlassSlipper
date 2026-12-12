sim_dat <- function(n = 600, seed = 1) {
  set.seed(seed)
  t <- 0:4
  grp <- rbinom(n, 1, 0.2)
  i <- rnorm(n, 50, 1.5)
  s <- ifelse(grp == 1, rnorm(n, 2.45, 0.8), rnorm(n, 2.5, 0.3))
  q <- ifelse(grp == 1, rnorm(n, -0.12, 0.15), 0)
  y <- sapply(t, function(tt) i + s * tt + q * tt^2 + rnorm(n, 0, 1))
  colnames(y) <- paste0("y", 1:5)
  as.data.frame(y)
}

fit_models <- function(dat) {
  lin <- lavaan::growth("i =~ 1*y1+1*y2+1*y3+1*y4+1*y5
                         s =~ 0*y1+1*y2+2*y3+3*y4+4*y5", data = dat)
  quad <- lavaan::growth("i =~ 1*y1+1*y2+1*y3+1*y4+1*y5
                          s =~ 0*y1+1*y2+2*y3+3*y4+4*y5
                          q =~ 0*y1+1*y2+4*y3+9*y4+16*y5", data = dat)
  list(lin = lin, quad = quad)
}

test_that("Slipper returns a slipper object ordered by expansiveness", {
  m <- fit_models(sim_dat())
  out <- Slipper(linear = m$lin, quadratic = m$quad)
  expect_s3_class(out, "slipper")
  expect_equal(out$fit$model, c("linear", "quadratic"))
  expect_true(out$fit$df[1] > out$fit$df[2])
  expect_equal(nrow(out$lrt), 1)
})

test_that("input order does not matter and lists are accepted", {
  m <- fit_models(sim_dat())
  out <- Slipper(list(quadratic = m$quad, linear = m$lin))
  expect_equal(out$fit$model, c("linear", "quadratic"))
})

test_that("selected model is the most expansive with good fit", {
  m <- fit_models(sim_dat())
  out <- Slipper(linear = m$lin, quadratic = m$quad, cfi_min = 0, rmsea_max = 1)
  expect_equal(out$selected, "quadratic")
  out2 <- Slipper(linear = m$lin, quadratic = m$quad, cfi_min = 1.1)
  expect_true(is.na(out2$selected))
})

test_that("mismatched data are rejected", {
  m <- fit_models(sim_dat())
  m2 <- fit_models(sim_dat(n = 300, seed = 2))
  expect_error(Slipper(a = m$lin, b = m2$quad), "different numbers")
  expect_error(Slipper(m$lin), "at least two")
})

test_that("selected fit, growth factors, and plot work", {
  m <- fit_models(sim_dat())
  out <- Slipper(linear = m$lin, quadratic = m$quad, cfi_min = 0, rmsea_max = 1)
  expect_equal(out$growth_factors, c("i", "s", "q"))
  expect_s4_class(out$selected_fit, "lavaan")
  pdf(NULL)
  expect_silent(plot(out))
  dev.off()
})

test_that("unidentified models (too few waves) are excluded with a note", {
  d <- sim_dat(seed = 3)[, 1:3]
  quad3 <- lavaan::growth("i =~ 1*y1+1*y2+1*y3
                           s =~ 0*y1+1*y2+2*y3
                           q =~ 0*y1+1*y2+4*y3", data = d)
  lin3 <- lavaan::growth("i =~ 1*y1+1*y2+1*y3
                          s =~ 0*y1+1*y2+2*y3", data = d)
  out <- suppressWarnings(Slipper(linear = lin3, quadratic = quad3))
  expect_equal(out$fit$model, "linear")
  expect_true(any(grepl("Excluded", out$notes)))
  expect_error(suppressWarnings(Slipper(a = quad3, b = quad3)), "No identified")
})

test_that("non-nested models give NA difference tests and a note", {
  d <- sim_dat(seed = 4)
  lin <- lavaan::growth("i =~ 1*y1+1*y2+1*y3+1*y4+1*y5
                         s =~ 0*y1+1*y2+2*y3+3*y4+4*y5", data = d)
  iq <- suppressWarnings(lavaan::growth("i =~ 1*y1+1*y2+1*y3+1*y4+1*y5
                         q =~ 0*y1+1*y2+4*y3+9*y4+16*y5", data = d))
  out <- Slipper(linear = lin, iq = iq)
  expect_true(is.na(out$lrt$p))
  expect_true(any(grepl("not nested|may not be nested", out$notes)))
})

test_that("cubic, intercept-only, and robust inputs work", {
  d <- sim_dat(seed = 5)
  syn <- function(deg) {
    t <- 0:4; ys <- paste0("y", 1:5)
    f <- function(nm, p) paste0(nm, " =~ ", paste0(t^p, "*", ys, collapse = " + "))
    paste(c(f("i", 0), if (deg >= 1) f("s", 1), if (deg >= 2) f("q", 2),
            if (deg >= 3) f("c", 3)), collapse = "\n")
  }
  g <- function(deg, ...) suppressWarnings(lavaan::growth(syn(deg), data = d, ...))
  out <- Slipper(intercept = g(0), linear = g(1), quadratic = g(2), cubic = g(3))
  expect_true(all(diff(out$fit$df) < 0))
  expect_equal(nrow(out$lrt), nrow(out$fit) - 1)
  rb <- Slipper(linear = g(1, estimator = "MLR"),
                quadratic = g(2, estimator = "MLR"), robust = TRUE)
  expect_s3_class(rb, "slipper")
})
