library(GlassSlipper)
y <- paste0("LS_T", 1:5); tt <- paste0("T", 1:5)
reps <- 100

res <- lapply(seq_len(reps), function(r) {
  d <- simulateTV(n = 600, waves = 5, jitter = 0.25, seed = r)
  out <- tryCatch(SlipperTV(d, y, tt, max_degree = 2), error = function(e) NULL)
  if (is.null(out)) return(NULL)
  data.frame(rep = r, selected = out$selected, conventional = out$conventional,
             p_lrt_quad = out$lrt$p[out$lrt$more_expansive == "quadratic"])
})
res <- do.call(rbind, res)

table(selected = res$selected, useNA = "ifany")
table(conventional = res$conventional)
c(slipper_quadratic = mean(res$selected == "quadratic", na.rm = TRUE),
  conventional_quadratic = mean(res$conventional == "quadratic"))
