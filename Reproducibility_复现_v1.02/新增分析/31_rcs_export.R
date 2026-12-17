suppressPackageStartupMessages({library(survey); library(survival); library(splines)})
options(survey.lonely.psu = "adjust")
args <- commandArgs(trailingOnly = FALSE)
fa <- grep("^--file=", args, value = TRUE)
here <- if (length(fa) == 1) dirname(normalizePath(sub("^--file=", "", fa))) else getwd()
d <- read.csv(file.path(here, "..", "输入", "rcs_input.csv"))
d$w <- d$W / 6
d <- d[d$w > 0, ]
des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w, nest = TRUE, data = d)

fit <- svycoxph(Surv(t10, ev) ~ ns(ogtt2h, df = 3) + RIDAGEYR + female + black + mex +
                  othhisp + othrace + college + pir + former + current, design = des)

nd <- data.frame(ogtt2h = seq(60, 320, by = 5))
for (v in c("RIDAGEYR","female","black","mex","othhisp","othrace","college","pir","former","current")) {
  nd[[v]] <- median(d[[v]], na.rm = TRUE)
}
lp <- predict(fit, newdata = nd, type = "lp", se.fit = TRUE)
base <- nd; base$ogtt2h <- 140
lp0 <- predict(fit, newdata = base, type = "lp")
out <- data.frame(
  ogtt2h = nd$ogtt2h,
  hr = exp(lp$fit - as.numeric(lp0)),
  lo = exp(lp$fit - as.numeric(lp0) - 1.96 * lp$se.fit),
  hi = exp(lp$fit - as.numeric(lp0) + 1.96 * lp$se.fit)
)
write.csv(out, file.path(here, "..", "输入", "rcs_curve.csv"), row.names = FALSE)
cat("导出", nrow(out), "点\n")
cat(sprintf("200 mg/dL: HR %.2f (%.2f-%.2f)\n", out$hr[out$ogtt2h == 200], out$lo[out$ogtt2h == 200], out$hi[out$ogtt2h == 200]))
cat(sprintf("280 mg/dL: HR %.2f (%.2f-%.2f)\n", out$hr[out$ogtt2h == 280], out$lo[out$ogtt2h == 280], out$hi[out$ogtt2h == 280]))
