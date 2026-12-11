suppressPackageStartupMessages({library(survival)})
d <- read.csv("C:/Users/lxddz/AppData/Local/Temp/_eclin_audit/rcs_input.csv")
fml <- Surv(t10, ev) ~ LBXGLU + a1c + ogtt2h + RIDAGEYR + female + black + mex +
  othhisp + othrace + college + pir + former + current
f <- coxph(fml, data = d)
c0 <- concordance(f)$concordance
set.seed(20261210)
bs <- numeric(200)
for (b in 1:200) {
  i <- sample(nrow(d), replace = TRUE)
  fb <- tryCatch(coxph(fml, data = d[i, ]), error = function(e) NULL)
  bs[b] <- if (is.null(fb)) NA else concordance(fb)$concordance
}
bs <- bs[!is.na(bs)]
q <- quantile(bs, c(.025, .975))
cat(sprintf("C-index %.4f (bootstrap 95%% CI %.4f-%.4f), B=%d\n", c0, q[1], q[2], length(bs)))
