#' SlipperTV: glass slipper baseline selection with individually varying times
#'
#' Counterpart of [Slipper()] for data in which people are measured at
#' different times. Fits intercept-only to `max_degree` polynomial growth models
#' with [growthTV()] and recommends the most expansive model that has acceptable
#' (approximate) fit and passes a gate, for users who plan to run latent growth
#' mixture models next (Chia, Wettstein, & Hartanto, 2026). To estimate a growth
#' model without any recommendation, use [growthTV()].
#'
#' @inheritParams growthTV
#' @param max_degree Highest polynomial degree to compare (1 to 3). Every model
#'   from degree 0 (intercept only) up to `max_degree` is fitted and compared:
#'   `max_degree = 2` compares intercept-only, linear, and quadratic models, and
#'   `max_degree = 3` adds a cubic model. Models are ordered from least to most
#'   expansive (fewer to more growth factors), and the most expansive acceptable
#'   model is recommended, so `max_degree` sets the most expansive model that
#'   could be selected. Choose the highest degree you consider theoretically
#'   plausible. Needs at least `max_degree + 2` waves.
#' @param cfi_min,rmsea_max Cutoffs for acceptable approximate fit; used only if
#'   `approx_fit = TRUE`.
#' @param alpha Significance level for likelihood-ratio tests.
#' @param gate Rule a model must pass, relative to the next less expansive
#'   model, to be eligible: `"lrt_or_bic"` (significant LRT or lower BIC;
#'   default), `"lrt"`, `"bic"`, or `"none"`.
#' @param approx_fit Logical. Use approximate CFI/RMSEA (average-time loadings)
#'   as the acceptable-fit criterion. If `FALSE`, only the gate is applied.
#'
#' @details Likelihood-ratio tests of added growth factors involve variances on
#' a boundary and are conservative.
#'
#' Time scores must be constructed as described in [growthTV()] (sections "How
#' time enters the model" and "Constructing the time variables"): one numeric
#' time column per wave, on a common unit and origin, in the same wave order as
#' `y`. Parameters of the selected model (available as `selected_fit`) are
#' interpreted as described in the section "Interpreting the parameters" of
#' [growthTV()]; for example, `mean_i` refers to time = 0 and slopes are per 1
#' unit of the time variable.
#'
#' @return An object of class `"slipperTV"`: a list with `fit`, `lrt`,
#' `criteria`, `selected`, `conventional`, `growth_factors`, `selected_fit`
#' (the selected `"growthTV"` object), `fits` (all `"growthTV"` objects), and
#' `notes`.
#'
#' @references
#' Chia, J. L., Wettstein, M., & Hartanto, A. (2026). When the best-fit model
#' is not best: The glass slipper fallacy and latent growth mixture modelling.
#' *International Journal of Behavioral Development*.
#' \doi{10.1177/01650254261471350}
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
#'   SlipperTV(dat, y = paste0("LS_T", 1:4), time = paste0("T", 1:4))
#' }
#' }
#' @export
SlipperTV <- function(data, y, time, max_degree = 2, resid_equal = TRUE,
                      cfi_min = 0.95, rmsea_max = 0.06, alpha = 0.05,
                      gate = c("lrt_or_bic", "lrt", "bic", "none"),
                      approx_fit = TRUE, time_summary = c("mean", "median")) {
  gate <- match.arg(gate)
  time_summary <- match.arg(time_summary)
  if (!max_degree %in% 1:3) stop("`max_degree` must be 1, 2, or 3.")
  degs <- 0:max_degree
  labs <- c("intercept", "linear", "quadratic", "cubic")[degs + 1]
  K <- length(degs)

  fits <- lapply(degs, function(d)
    growthTV(data, y, time, degree = d, resid_equal = resid_equal,
             approx_fit = approx_fit, time_summary = time_summary))
  names(fits) <- labs
  notes <- unique(unlist(lapply(fits, `[[`, "notes")))
  if (is.null(notes)) notes <- character(0)

  fit <- data.frame(
    model = labs,
    npar = vapply(fits, function(f) f$fit$npar, numeric(1)),
    m2ll = vapply(fits, function(f) f$fit$m2ll, numeric(1)),
    aic  = vapply(fits, function(f) f$fit$aic, numeric(1)),
    bic  = vapply(fits, function(f) f$fit$bic, numeric(1)),
    cfi   = vapply(fits, function(f) if (is.null(f$approx)) NA_real_ else f$approx$cfi, numeric(1)),
    rmsea = vapply(fits, function(f) if (is.null(f$approx)) NA_real_ else f$approx$rmsea, numeric(1)),
    srmr  = vapply(fits, function(f) if (is.null(f$approx)) NA_real_ else f$approx$srmr, numeric(1)),
    stringsAsFactors = FALSE, row.names = NULL)
  fit$good_fit <- if (approx_fit)
    !is.na(fit$cfi) & !is.na(fit$rmsea) &
      fit$cfi >= cfi_min & fit$rmsea <= rmsea_max else rep(NA, K)

  lrt <- data.frame(less_expansive = labs[-K], more_expansive = labs[-1],
                    chisq_diff = fit$m2ll[-K] - fit$m2ll[-1],
                    df_diff = fit$npar[-1] - fit$npar[-K],
                    stringsAsFactors = FALSE)
  neg <- lrt$chisq_diff < 0
  if (any(neg)) {
    notes <- c(notes, paste0("Negative likelihood-ratio statistic (",
                             paste(lrt$more_expansive[neg], collapse = ", "),
                             "): probable non-convergence; test set to NA."))
    lrt$chisq_diff[neg] <- NA_real_
  }
  lrt$p <- stats::pchisq(lrt$chisq_diff, lrt$df_diff, lower.tail = FALSE)
  lrt$delta_aic <- fit$aic[-1] - fit$aic[-K]
  lrt$delta_bic <- fit$bic[-1] - fit$bic[-K]
  lrt$significant <- !is.na(lrt$p) & lrt$p < alpha

  sig <- c(NA, lrt$significant)
  bic_better <- c(NA, lrt$delta_bic < 0)
  gate_pass <- switch(gate, lrt_or_bic = sig | bic_better, lrt = sig,
                      bic = bic_better, none = rep(TRUE, K))
  gate_pass[is.na(gate_pass)] <- FALSE
  gate_pass[1] <- TRUE
  fit$gate_pass <- gate_pass

  eligible <- which(gate_pass & (is.na(fit$good_fit) | fit$good_fit))
  selected <- if (length(eligible)) fit$model[max(eligible)] else NA_character_
  fit$selected <- fit$model %in% selected

  cur <- 1L
  for (i in seq_len(K - 1L))
    if (isTRUE(lrt$significant[i])) cur <- i + 1L else break
  conventional <- fit$model[cur]

  if (is.na(selected)) {
    notes <- c(notes, "No model is eligible (acceptable approximate fit and passes the gate).")
  } else if (!identical(selected, conventional)) {
    notes <- c(notes, paste0("Sequential LRT testing would retain '", conventional,
                             "'; the most expansive eligible model is '", selected, "'."))
  }

  structure(
    list(fit = fit, lrt = lrt,
         criteria = list(cfi_min = cfi_min, rmsea_max = rmsea_max, alpha = alpha,
                         gate = gate, approx_fit = approx_fit,
                         time_summary = time_summary),
         selected = selected, conventional = conventional,
         growth_factors = if (is.na(selected)) NULL else fits[[selected]]$growth_factors,
         selected_fit = if (is.na(selected)) NULL else fits[[selected]],
         fits = fits, notes = notes),
    class = "slipperTV")
}

#' @export
print.slipperTV <- function(x, digits = 3, ...) {
  cr <- x$criteria
  cat("\nSlipperTV: baseline models with individually varying time scores\n")
  cat("Selection: most expansive model that passes the gate (", cr$gate, ")",
      if (cr$approx_fit) sprintf(" with approx. CFI >= %s, RMSEA <= %s",
                                 format(cr$cfi_min), format(cr$rmsea_max)),
      "\n\n", sep = "")
  f <- x$fit
  print(data.frame(Model = f$model, npar = f$npar, `-2LL` = round(f$m2ll, 1),
                   AIC = round(f$aic, 1), BIC = round(f$bic, 1),
                   CFI = formatC(f$cfi, digits = digits, format = "f"),
                   RMSEA = formatC(f$rmsea, digits = digits, format = "f"),
                   Gate = ifelse(f$gate_pass, "Yes", "No"),
                   Good = ifelse(is.na(f$good_fit), "-", ifelse(f$good_fit, "Yes", "No")),
                   Selected = ifelse(f$selected, "<<", ""),
                   check.names = FALSE, stringsAsFactors = FALSE),
        row.names = FALSE, right = FALSE)
  cat("\nSequential likelihood-ratio tests:\n")
  l <- x$lrt
  print(data.frame(Less = l$less_expansive, More = l$more_expansive,
                   dChisq = round(l$chisq_diff, 2), dDf = l$df_diff,
                   p = format.pval(l$p, digits = digits, eps = 0.001),
                   dAIC = round(l$delta_aic, 1), dBIC = round(l$delta_bic, 1),
                   Sig = ifelse(l$significant, "Yes", "No"),
                   stringsAsFactors = FALSE), row.names = FALSE, right = FALSE)
  cat("\n")
  if (is.na(x$selected)) cat("Result: no eligible model.\n") else
    cat("Result: proceed to mixture analyses with the '", x$selected, "' model.\n", sep = "")
  cat("Conventional (sequential LRT) choice: '", x$conventional, "'\n", sep = "")
  if (length(x$notes)) {
    cat("\nNotes:\n"); for (n in x$notes) cat(" - ", n, "\n", sep = "")
  }
  invisible(x)
}
