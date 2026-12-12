#' Slipper: choose the most expansive acceptable-fitting baseline growth model
#'
#' Implements the baseline-model logic of Chia, Wettstein, and Hartanto (2026).
#' Rather than retaining the single best-fitting baseline growth model before
#' running latent growth mixture models (LGMM), the user specifies a set of
#' nested growth models that differ in the number of growth factors (e.g.,
#' linear, quadratic, cubic). `Slipper()` (1) tabulates fit indices, (2) flags
#' which models show acceptable fit, (3) runs sequential chi-square difference
#' tests between adjacent models, and (4) identifies the most expansive model
#' that still shows acceptable fit.
#'
#' @param ... Fitted, nested `lavaan` objects (e.g., from [lavaan::growth()]),
#'   supplied either as separate arguments or as a single (optionally named)
#'   list. Argument or list names are used as model labels.
#' @param model_names Optional character vector of labels, in the same order as
#'   the models supplied. Overrides names taken from `...`.
#' @param cfi_min Minimum CFI for acceptable fit. Default `.95`
#'   (Hu & Bentler, 1999).
#' @param rmsea_max Maximum RMSEA for acceptable fit. Default `.06`
#'   (Hu & Bentler, 1999).
#' @param alpha Significance level for chi-square difference tests. Default
#'   `.05`.
#' @param robust Logical. If `TRUE`, robust/scaled versions of chi-square, CFI,
#'   TLI, and RMSEA are reported where available (e.g., for `estimator = "MLR"`).
#'   Chi-square difference tests are scaled automatically by
#'   [lavaan::lavTestLRT()] for such estimators. Default `FALSE`.
#'
#' @details
#' Models are ordered by expansiveness, defined as fewer residual degrees of
#' freedom (i.e., more freely estimated parameters). Models must be fitted to
#' the same data and observed variables. Nestedness is the user's
#' responsibility; `Slipper()` passes the models to [lavaan::lavTestLRT()],
#' whose warnings are collected in `$notes`.
#'
#' The `conventional` element shows which model a sequential chi-square
#' difference procedure would retain (start with the least expansive model and
#' move to a more expansive one only while the difference test is significant).
#' When this differs from `selected`, the conventional route may be favouring
#' the model that fits the largest latent subgroup (the "glass slipper"
#' pattern).
#'
#' @return An object of class `"slipper"`, a list with elements:
#' \describe{
#'   \item{fit}{Data frame of fit indices, ordered from least to most expansive.}
#'   \item{lrt}{Data frame of sequential chi-square difference tests.}
#'   \item{criteria}{Cutoffs used.}
#'   \item{selected}{Label of the most expansive acceptable-fitting model
#'     (`NA` if none).}
#'   \item{conventional}{Label of the model retained by sequential
#'     chi-square difference testing.}
#'   \item{growth_factors}{Names of the latent growth factors in the selected
#'     model (`NULL` if none selected).}
#'   \item{selected_fit}{The selected `lavaan` object (`NULL` if none), for
#'     reuse when specifying the mixture model elsewhere.}
#'   \item{notes}{Character vector of warnings and notes.}
#' }
#'
#' @references
#' Chia, J. L., Wettstein, M., & Hartanto, A. (2026). When the best-fit model
#' is not best: The glass slipper fallacy and latent growth mixture modelling.
#' *International Journal of Behavioral Development*.
#' \doi{10.1177/01650254261471350}
#'
#' Hu, L., & Bentler, P. M. (1999). Cutoff criteria for fit indexes in
#' covariance structure analysis. *Structural Equation Modeling, 6*(1), 1-55.
#'
#' @examples
#' \dontrun{
#' library(lavaan)
#' lin  <- growth("i =~ 1*y1+1*y2+1*y3+1*y4+1*y5
#'                 s =~ 0*y1+1*y2+2*y3+3*y4+4*y5", data = dat)
#' quad <- growth("i =~ 1*y1+1*y2+1*y3+1*y4+1*y5
#'                 s =~ 0*y1+1*y2+2*y3+3*y4+4*y5
#'                 q =~ 0*y1+1*y2+4*y3+9*y4+16*y5", data = dat)
#' Slipper(linear = lin, quadratic = quad)
#' }
#'
#' @importFrom stats setNames
#' @export
Slipper <- function(..., model_names = NULL, cfi_min = 0.95, rmsea_max = 0.06,
                    alpha = 0.05, robust = FALSE) {

  # ---- collect models and labels -------------------------------------------
  dots <- list(...)
  arg_txt <- vapply(as.list(substitute(list(...)))[-1L],
                    function(x) paste(deparse(x), collapse = ""), character(1))

  if (length(dots) == 1L && is.list(dots[[1L]]) &&
      !inherits(dots[[1L]], "lavaan")) {
    fits <- dots[[1L]]
    labs <- names(fits)
  } else {
    fits <- dots
    labs <- names(dots)
    if (is.null(labs)) labs <- rep("", length(fits))
    blank <- labs == ""
    labs[blank] <- arg_txt[blank]
  }
  if (length(fits) < 2L) stop("Supply at least two nested lavaan models.")
  if (is.null(labs)) labs <- paste0("Model", seq_along(fits))
  labs[labs == ""] <- paste0("Model", which(labs == ""))
  if (!is.null(model_names)) {
    if (length(model_names) != length(fits))
      stop("`model_names` must have one entry per model.")
    labs <- model_names
  }
  if (anyDuplicated(labs)) stop("Model labels must be unique.")
  names(fits) <- labs

  # ---- validate ------------------------------------------------------------
  if (!all(vapply(fits, inherits, logical(1), what = "lavaan")))
    stop("All inputs must be fitted lavaan objects.")
  notes <- character(0)

  conv <- vapply(fits, lavaan::lavInspect, logical(1), what = "converged")
  if (any(!conv))
    stop("These models did not converge: ",
         paste(labs[!conv], collapse = ", "))

  nobs <- vapply(fits, lavaan::lavInspect, numeric(1), what = "ntotal")
  if (length(unique(nobs)) > 1L)
    stop("Models were fitted to different numbers of observations (",
         paste(nobs, collapse = ", "), "). Fit all models to the same data.")

  ov <- lapply(fits, function(f) sort(lavaan::lavNames(f, "ov")))
  if (length(unique(ov)) > 1L)
    stop("Models do not share the same observed variables.")

  # ---- fit indices ---------------------------------------------------------
  get_fit <- function(f) {
    fm <- suppressWarnings(lavaan::fitMeasures(f))
    pick <- function(base, sfx = c(".robust", ".scaled")) {
      if (robust) {
        for (s in sfx) {
          nm <- paste0(base, s)
          if (nm %in% names(fm) && !is.na(fm[[nm]])) return(unname(fm[[nm]]))
        }
      }
      if (base %in% names(fm)) unname(fm[[base]]) else NA_real_
    }
    data.frame(
      npar  = unname(fm[["npar"]]),
      chisq = pick("chisq", ".scaled"),
      df    = pick("df", ".scaled"),
      pvalue = pick("pvalue", ".scaled"),
      cfi   = pick("cfi"),
      tli   = pick("tli"),
      rmsea = pick("rmsea"),
      srmr  = if ("srmr" %in% names(fm)) unname(fm[["srmr"]]) else NA_real_,
      aic   = if ("aic" %in% names(fm)) unname(fm[["aic"]]) else NA_real_,
      bic   = if ("bic" %in% names(fm)) unname(fm[["bic"]]) else NA_real_
    )
  }
  fit <- do.call(rbind, lapply(fits, get_fit))
  fit <- cbind(model = labs, fit, stringsAsFactors = FALSE)
  rownames(fit) <- NULL

  # ---- drop unidentified models; flag saturated ones -----------------------
  neg <- !is.na(fit$df) & fit$df < 0
  if (any(neg)) {
    notes <- c(notes, paste0(
      "Excluded (negative df, model not identified; too few time points for ",
      "this many growth factors): ", paste(fit$model[neg], collapse = ", "), "."))
    fit <- fit[!neg, , drop = FALSE]
    fits <- fits[fit$model]
  }
  if (nrow(fit) < 1L) stop("No identified models remain after exclusions.")
  # retained models need more observed time points than growth factors
  # (e.g., quadratic >= 4 waves, cubic >= 5; Chia et al., 2026)
  n_ov <- vapply(fits, function(f) length(lavaan::lavNames(f, "ov")), numeric(1))
  n_lv <- vapply(fits, function(f) length(lavaan::lavNames(f, "lv")), numeric(1))
  few <- n_ov < n_lv + 1
  if (any(few))
    notes <- c(notes, paste0(
      "Few time points for the number of growth factors in: ",
      paste(names(fits)[few], collapse = ", "),
      " (assumes one indicator per wave)."))
  sat <- !is.na(fit$df) & fit$df == 0
  if (any(sat))
    notes <- c(notes, paste0(
      "Fit indices cannot be evaluated for saturated (df = 0) models, which ",
      "are treated as not acceptable: ", paste(fit$model[sat], collapse = ", "), "."))

  # ---- order by expansiveness (fewer df = more expansive) ------------------
  ord <- order(-fit$df, fit$npar)
  fit <- fit[ord, , drop = FALSE]
  fits <- fits[fit$model]
  rownames(fit) <- NULL
  if (anyDuplicated(fit$df))
    notes <- c(notes, paste("Some models have identical df; they cannot be",
                            "ordered by expansiveness or be strictly nested."))

  fit$good_fit <- !is.na(fit$cfi) & !is.na(fit$rmsea) &
    fit$cfi >= cfi_min & fit$rmsea <= rmsea_max
  fit$expansiveness <- seq_len(nrow(fit))

  # ---- sequential chi-square difference tests ------------------------------
  k <- nrow(fit)
  nt <- k - 1L
  lo <- seq_len(nt)
  hi <- lo + 1L
  lrt <- data.frame(
    less_expansive = fit$model[lo],
    more_expansive = fit$model[hi],
    chisq_diff = rep(NA_real_, nt), df_diff = rep(NA_real_, nt),
    p = rep(NA_real_, nt),
    delta_cfi = fit$cfi[hi] - fit$cfi[lo],
    delta_rmsea = fit$rmsea[hi] - fit$rmsea[lo],
    stringsAsFactors = FALSE
  )
  free_set <- function(f) {
    pt <- lavaan::parTable(f)
    pt <- pt[pt$free > 0, , drop = FALSE]
    unique(paste(pt$lhs, pt$op, pt$rhs, pt$group))
  }
  for (i in lo) {
    pair <- paste0(fit$model[i], " vs ", fit$model[i + 1L])
    res <- tryCatch(
      withCallingHandlers(
        lavaan::lavTestLRT(fits[[i]], fits[[i + 1L]],
                           model.names = c(fit$model[i], fit$model[i + 1L])),
        warning = function(w) {
          notes <<- c(notes, paste0(pair, ": ",
                                    gsub("\\s+", " ", conditionMessage(w))))
          invokeRestart("muffleWarning")
        }),
      error = function(e) {
        notes <<- c(notes, paste0(pair, ": ", conditionMessage(e)))
        NULL
      })
    if (!is.null(res)) {
      d <- res[2L, "Chisq diff"]; ddf <- res[2L, "Df diff"]
      if (is.na(d) || is.na(ddf) || ddf <= 0 || d < 0) {
        notes <- c(notes, paste0(
          pair, ": chi-square difference test not interpretable (df difference ",
          "<= 0 or negative chi-square difference); models are probably not ",
          "nested. Test set to NA."))
      } else {
        lrt$chisq_diff[i] <- d
        lrt$df_diff[i]    <- ddf
        lrt$p[i]          <- res[2L, "Pr(>Chisq)"]
      }
    }
    extra <- setdiff(free_set(fits[[i]]), free_set(fits[[i + 1L]]))
    if (length(extra))
      notes <- c(notes, paste0(
        pair, ": parameters freely estimated in '", fit$model[i], "' are not ",
        "free in '", fit$model[i + 1L], "' (", paste(extra, collapse = "; "),
        "); the models may not be nested."))
  }
  lrt$significant <- !is.na(lrt$p) & lrt$p < alpha

  # ---- selection -----------------------------------------------------------
  good <- which(fit$good_fit)
  selected <- if (length(good)) fit$model[max(good)] else NA_character_
  fit$selected <- fit$model %in% selected

  cur <- 1L
  for (i in lo) {
    if (isTRUE(lrt$significant[i])) cur <- i + 1L else break
  }
  conventional <- fit$model[cur]

  if (is.na(selected)) {
    notes <- c(notes, paste("No model meets the fit criteria; per the proposed",
                            "framework, none is appropriate as a baseline."))
  } else if (anyDuplicated(fit$df)) {
    notes <- c(notes, paste("Equal-df models cannot be ranked by expansiveness;",
                            "supply nested models that differ in df."))
  } else if (!identical(selected, conventional)) {
    notes <- c(notes, paste0(
      "Sequential chi-square difference testing would retain '", conventional,
      "', whereas the most expansive acceptable-fitting model is '", selected,
      "'. Consider running mixture analyses on '", selected, "'."))
  }

  growth_factors <- if (is.na(selected)) NULL else
    lavaan::lavNames(fits[[selected]], "lv")
  selected_fit <- if (is.na(selected)) NULL else fits[[selected]]

  structure(
    list(fit = fit, lrt = lrt,
         criteria = list(cfi_min = cfi_min, rmsea_max = rmsea_max,
                         alpha = alpha, robust = robust),
         selected = selected, conventional = conventional,
         growth_factors = growth_factors, selected_fit = selected_fit,
         notes = notes),
    class = "slipper"
  )
}

#' @export
print.slipper <- function(x, digits = 3, ...) {
  f <- x$fit
  cr <- x$criteria
  cat("\nSlipper: baseline model comparison for LGMM\n")
  cat(sprintf("Fit criteria: CFI >= %s, RMSEA <= %s%s\n\n",
              format(cr$cfi_min), format(cr$rmsea_max),
              if (cr$robust) " (robust/scaled indices where available)" else ""))

  tab <- data.frame(
    Model = f$model,
    npar = f$npar,
    chisq = round(f$chisq, 2),
    df = f$df,
    p = format.pval(f$pvalue, digits = digits, eps = 0.001),
    CFI = formatC(f$cfi, digits = digits, format = "f"),
    TLI = formatC(f$tli, digits = digits, format = "f"),
    RMSEA = formatC(f$rmsea, digits = digits, format = "f"),
    SRMR = formatC(f$srmr, digits = digits, format = "f"),
    AIC = round(f$aic, 1),
    BIC = round(f$bic, 1),
    Good = ifelse(f$good_fit, ifelse(f$selected, "Yes <<", "Yes"), "No"),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  cat("Fit indices (least to most expansive; << = most expansive with good fit):\n")
  print(tab, row.names = FALSE, right = FALSE)

  cat("\nSequential chi-square difference tests:\n")
  l <- x$lrt
  ltab <- data.frame(
    Less = l$less_expansive,
    More = l$more_expansive,
    dChisq = round(l$chisq_diff, 2),
    dDf = l$df_diff,
    p = format.pval(l$p, digits = digits, eps = 0.001),
    dCFI = formatC(l$delta_cfi, digits = digits, format = "f"),
    dRMSEA = formatC(l$delta_rmsea, digits = digits, format = "f"),
    Sig = ifelse(l$significant, "Yes", "No"),
    check.names = FALSE, stringsAsFactors = FALSE
  )
  if (nrow(ltab)) print(ltab, row.names = FALSE, right = FALSE) else
    cat("(fewer than two identified models; no difference tests)\n")

  cat("\n")
  if (is.na(x$selected)) {
    cat("Result: no model meets the fit criteria.\n")
  } else {
    cat("Result: proceed to mixture analyses with the '", x$selected,
        "' model.\n", sep = "")
  }
  cat("Conventional (sequential chi-square) choice: '", x$conventional,
      "'\n", sep = "")
  if (length(x$notes)) {
    cat("\nNotes:\n")
    for (n in x$notes) cat(" - ", n, "\n", sep = "")
  }
  invisible(x)
}

#' Plot fit indices from Slipper
#'
#' Plots CFI and RMSEA across models (least to most expansive) with the
#' acceptable-fit cutoffs as dashed lines. The selected model is circled.
#'
#' @param x A `"slipper"` object.
#' @param ... Unused.
#' @export
plot.slipper <- function(x, ...) {
  f <- x$fit
  k <- nrow(f)
  op <- graphics::par(mfrow = c(1, 2), mar = c(6, 4, 3, 1))
  on.exit(graphics::par(op))

  panel <- function(y, cut, ylab, main, good_is_high) {
    rng <- range(c(y, cut), na.rm = TRUE)
    pad <- max(diff(rng) * 0.15, 0.005)
    graphics::plot(seq_len(k), y, type = "b", pch = 19, xaxt = "n",
                   xlim = c(0.5, k + 0.5), ylim = rng + c(-pad, pad),
                   xlab = "", ylab = ylab, main = main,
                   col = ifelse(f$good_fit, "black", "grey60"))
    graphics::axis(1, at = seq_len(k), labels = f$model, las = 2)
    graphics::abline(h = cut, lty = 2)
    sel <- which(f$selected)
    if (length(sel))
      graphics::points(sel, y[sel], pch = 1, cex = 2.5, lwd = 2)
  }
  panel(f$cfi, x$criteria$cfi_min, "CFI", "CFI (dashed = minimum)")
  panel(f$rmsea, x$criteria$rmsea_max, "RMSEA", "RMSEA (dashed = maximum)")
  invisible(x)
}
