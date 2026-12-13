library(GlassSlipper)
y <- paste0("LS_T", 1:5); tt <- paste0("T", 1:5)
nm <- c("mean_i", "mean_s", "var_i", "cov_i_s", "var_s", "resid_var")
truth <- c(mean_i = 50, mean_s = 2.5, var_i = 2.25, cov_i_s = 0, var_s = 0.09, resid_var = 1)

rec <- t(sapply(1:50, function(r) {
  d <- simulateTV(n = 500, waves = 5, p_quad = 0, seed = r)   # one linear class
  e <- growthTV(d, y, tt, degree = 1)$estimates
  e$estimate[match(nm, e$parameter)]
}))
colnames(rec) <- nm
round(rbind(truth = truth[nm], mean_estimate = colMeans(rec),
            bias = colMeans(rec) - truth[nm]), 3)
