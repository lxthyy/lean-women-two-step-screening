# 12_direct_contrast.R — v1.21.6 增补
# 隐匿糖尿病 vs 检出糖尿病 的直接对比（同一 Cox 模型系数协方差）
# 用法：与 11_svy_mortality.R 相同，读取 ./输入/svy_main.csv

suppressPackageStartupMessages({
  library(survey)
  library(survival)
})
options(survey.lonely.psu = "adjust")

args <- commandArgs(trailingOnly = FALSE)
fa <- grep("^--file=", args, value = TRUE)
here <- if (length(fa) == 1) dirname(normalizePath(sub("^--file=", "", fa))) else getwd()
main <- read.csv(file.path(here, "输入", "svy_main.csv"))

des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w, nest = TRUE, data = main)
CONF <- c("occult", "visible", "RIDAGEYR", "female", "black", "mex", "othhisp", "othrace",
          "college", "pir", "former", "current")
m <- svycoxph(as.formula(paste("Surv(t10, ev) ~", paste(CONF, collapse = " + "))), design = des)
est <- coef(m)
V <- vcov(m)
b <- est["occult"] - est["visible"]
se <- sqrt(V["occult", "occult"] + V["visible", "visible"] - 2 * V["occult", "visible"])
cat(sprintf("n=%d  events=%d\n", m$n, sum(m$y[, 2])))
cat(sprintf("occult vs visible: HR %.3f (95%% CI %.3f-%.3f), P=%.3f\n",
            exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), 2 * pnorm(-abs(b / se))))
