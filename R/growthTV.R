#' growthTV: latent growth model with individually varying time scores
#'
#' Estimates a polynomial latent growth model in which each person's factor
#' loadings are their own observed times (definition variables in OpenMx).
#' Data are wide: one column per wave for the outcome and one per wave for the
#' time score. The function fits the model you ask for and does not recommend a
#' model; to compare models by the glass slipper approach, use [SlipperTV()].
#'
#' @param data Wide data frame.
#' @param y Character vector of outcome columns, in wave order
#'   (e.g., `c("LS_T1", "LS_T2", "LS_T3")`).
#' @param time Character vector of time-score columns, same order as `y`
#'   (e.g., `c("T1", "T2", "T3")`). A time may be missing only where the
#'   matching outcome is missing.
#' @param degree Polynomial degree: 0 (intercept only), 1 (linear), 2
#'   (quadratic), or 3 (cubic). Needs at least `degree + 2` waves.
#' @param resid_equal Logical. Constrain residual variances equal across waves.
#' @param approx_fit Logical. If `TRUE`, also report approximate CFI, RMSEA, and
#'   SRMR from a lavaan model whose loadings are fixed to the sample-average
#'   time at each wave. Indices from a saturated model are not defined when
#'   loadings differ by person, so these are descriptive approximations that
#'   become less accurate as timing varies more.
#' @param time_summary `"mean"` (default) or `"median"` time used for the
#'   approximate-fit model.
#'
#' @details Wald p-values for variances sit on a boundary and should be treated
#' cautiously; likelihood-ratio comparisons are available through [SlipperTV()]
#' or `OpenMx::mxCompare()` on the `$model` elements.
#'
#' @return An object of class `"growthTV"`: a list with `model` (fitted OpenMx
#' model), `estimates`, `fit` (n, npar, -2LL, AIC, BIC), `approx` (approximate
#' fit indices or `NULL`), `approx_model` (lavaan object or `NULL`),
#' `time_reference`, `degree`, `growth_factors`, and `notes`.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("OpenMx", quietly = TRUE)) {
#'   set.seed(1); n <- 400
#'   dat <- data.frame(T1 = runif(n, 0, 1), T2 = runif(n, 1.5, 2.5),
#'                     T3 = runif(n, 3, 4), T4 = runif(n, 4.5, 5.5))
#'   i <- rnorm(n, 50, 3); s <- rnorm(n, 2, 0.5)
#'   for (j in 1:4) dat[[paste0("LS_T", j)]] <-
#'     i + s * dat[[paste0("T", j)]] + rnorm(n)
#'   growthTV(dat, y = paste0("LS_T", 1:4), time = paste0("T", 1:4), degree = 1)
#' }
#' }
#' @export
growthTV <- function(data, y, time, degree = 1, resid_equal = TRUE,
                     approx_fit = FALSE, time_summary = c("mean", "median")) {
  if (!requireNamespace("OpenMx", quietly = TRUE))
    stop("growthTV() requires the 'OpenMx' package: ",
         "install.packages(\"OpenMx\").", call. = FALSE)
  time_summary <- match.arg(time_summary)
  data <- .tv_prepare(data, y, time)
  k <- length(y)
  if (!degree %in% 0:3) stop("`degree` must be 0, 1, 2, or 3.")
  if (degree > k - 2)
    stop("`degree` = ", degree, " needs at least ", degree + 2,
         " waves; ", k, " supplied.")
  n <- sum(rowSums(!is.na(data[y])) > 0)
  notes <- character(0)

  m <- .tv_fit(data, y, time, degree, resid_equal)
  m2ll <- m$output$fit
  npar <- length(m$output$estimate)
  if (!as.numeric(m$output$status$code) %in% c(0, 1))
    notes <- c(notes, paste("Optimizer did not report a clean solution;",
                            "check summary(x$model) or refit with OpenMx::mxTryHard()."))

  fac <- c("i", "s", "q", "c")[seq_len(degree + 1)]
  pr <- suppressWarnings(summary(m)$parameters)
  pname <- ifelse(
    pr$matrix == "M", paste0("mean_", fac[pr$col]),
    ifelse(pr$matrix == "Psi",
           ifelse(pr$row == pr$col, paste0("var_", fac[pr$row]),
                  paste0("cov_", fac[pmin(pr$row, pr$col)], "_",
                         fac[pmax(pr$row, pr$col)])),
           if (resid_equal) "resid_var" else paste0("resid_var_", y[pr$row])))
  est <- data.frame(parameter = pname, estimate = pr$Estimate,
                    se = pr$Std.Error, stringsAsFactors = FALSE)
  est$z <- est$estimate / est$se
  est$p <- 2 * stats::pnorm(-abs(est$z))

  t_ref <- vapply(time, function(v)
    if (time_summary == "mean") mean(data[[v]], na.rm = TRUE) else
      stats::median(data[[v]], na.rm = TRUE), numeric(1))
  approx <- approx_model <- NULL
  if (approx_fit) {
    approx_model <- .tv_approx(data, y, t_ref, degree, resid_equal)
    fm <- tryCatch(suppressWarnings(
      lavaan::fitMeasures(approx_model, c("cfi", "rmsea", "srmr"))),
      error = function(e) c(cfi = NA, rmsea = NA, srmr = NA))
    approx <- data.frame(cfi = unname(fm["cfi"]), rmsea = unname(fm["rmsea"]),
                         srmr = unname(fm["srmr"]))
    notes <- c(notes, paste("CFI/RMSEA/SRMR are approximate: loadings fixed to",
                            "the sample", time_summary, "time at each wave."))
  }

  structure(
    list(model = m, estimates = est,
         fit = data.frame(n = n, npar = npar, m2ll = m2ll,
                          aic = m2ll + 2 * npar, bic = m2ll + log(n) * npar),
         approx = approx, approx_model = approx_model,
         time_reference = t_ref, degree = degree, growth_factors = fac,
         resid_equal = resid_equal, notes = notes),
    class = "growthTV")
}

#' @export
print.growthTV <- function(x, digits = 3, ...) {
  lab <- c("intercept-only", "linear", "quadratic", "cubic")[x$degree + 1]
  cat("\ngrowthTV: latent growth model with individually varying time scores\n")
  cat(sprintf("%s model; N = %d; residual variances %s\n\n", lab, x$fit$n,
              if (x$resid_equal) "equal across waves" else "free"))
  e <- x$estimates
  print(data.frame(Parameter = e$parameter, Estimate = round(e$estimate, digits),
                   SE = round(e$se, digits), z = round(e$z, 2),
                   p = format.pval(e$p, digits = digits, eps = 0.001),
                   stringsAsFactors = FALSE), row.names = FALSE, right = FALSE)
  cat(sprintf("\n-2LL = %.1f | npar = %d | AIC = %.1f | BIC = %.1f\n",
              x$fit$m2ll, x$fit$npar, x$fit$aic, x$fit$bic))
  if (!is.null(x$approx))
    cat(sprintf("Approximate fit: CFI = %.3f | RMSEA = %.3f | SRMR = %.3f\n",
                x$approx$cfi, x$approx$rmsea, x$approx$srmr))
  if (length(x$notes)) {
    cat("\nNotes:\n"); for (n in x$notes) cat(" - ", n, "\n", sep = "")
  }
  invisible(x)
}

# ---- internal helpers --------------------------------------------------------

.tv_prepare <- function(data, y, time) {
  data <- as.data.frame(data)
  k <- length(y)
  if (k < 3L) stop("At least three waves are required.")
  if (length(time) != k) stop("`y` and `time` must have the same length.")
  absent <- setdiff(c(y, time), names(data))
  if (length(absent)) stop("Columns not found: ", paste(absent, collapse = ", "))
  if (!all(vapply(data[c(y, time)], is.numeric, logical(1))))
    stop("All `y` and `time` columns must be numeric.")
  for (j in seq_len(k)) {
    bad <- is.na(data[[time[j]]]) & !is.na(data[[y[j]]])
    if (any(bad))
      stop("'", time[j], "' is missing for ", sum(bad),
           " people who have an observed '", y[j], "'.")
    fill <- is.na(data[[time[j]]])  # placeholder only where the outcome is missing
    data[[time[j]]][fill] <- mean(data[[time[j]]], na.rm = TRUE)
  }
  data
}

.tv_fit <- function(data, y, time, degree, resid_equal) {
  k <- length(y); nf <- degree + 1
  L_val <- matrix(1, k, nf)
  L_lab <- matrix(NA_character_, k, nf)
  keep <- c(y, time)
  for (p in seq_len(degree)) for (j in seq_len(k)) {
    nm <- paste0(time[j], "_p", p)
    data[[nm]] <- data[[time[j]]]^p
    keep <- c(keep, nm)
    L_val[j, p + 1] <- 0
    L_lab[j, p + 1] <- paste0("data.", nm)
  }
  mx <- OpenMx::mxModel(
    paste0("growthTV_degree", degree),
    OpenMx::mxData(data[, unique(keep), drop = FALSE], type = "raw"),
    OpenMx::mxMatrix("Full", k, nf, free = FALSE, values = L_val,
                     labels = L_lab, name = "L"),
    OpenMx::mxMatrix("Full", 1, nf, free = TRUE,
                     values = c(mean(data[[y[1]]], na.rm = TRUE), rep(0, nf - 1)),
                     name = "M"),
    OpenMx::mxMatrix("Symm", nf, nf, free = TRUE, values = diag(nf), name = "Psi"),
    OpenMx::mxMatrix("Diag", k, k, free = TRUE, values = 1, lbound = 1e-4,
                     labels = if (resid_equal) rep("e", k) else paste0("e", seq_len(k)),
                     name = "Theta"),
    OpenMx::mxAlgebra(M %*% t(L), name = "expMean"),
    OpenMx::mxAlgebra(L %*% Psi %*% t(L) + Theta, name = "expCov"),
    OpenMx::mxExpectationNormal(covariance = "expCov", means = "expMean",
                                dimnames = y),
    OpenMx::mxFitFunctionML()
  )
  OpenMx::mxRun(mx, silent = TRUE)
}

.tv_approx <- function(data, y, t_ref, degree, resid_equal) {
  syn <- paste0("i =~ ", paste0("1*", y, collapse = " + "))
  fac <- c("s", "q", "c")
  for (p in seq_len(degree))
    syn <- c(syn, paste0(fac[p], " =~ ",
                         paste0(sprintf("%.8f", t_ref^p), "*", y, collapse = " + ")))
  if (resid_equal) syn <- c(syn, paste0(y, " ~~ e*", y))
  tryCatch(suppressWarnings(
    lavaan::growth(paste(syn, collapse = "\n"), data = data[y], missing = "fiml")),
    error = function(e) NULL)
}
