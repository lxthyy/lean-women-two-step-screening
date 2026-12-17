# 11_svy_mortality.R — 第四次冻结 v1.01
# 设计校正 Cox（design-based Taylor, strata=SDMVSTRA, PSU=SDMVPSU）
# 用法：先 python 第四次冻结_v1.00/10_export_svy_input.py，再运行本脚本

suppressPackageStartupMessages({
  library(survey)
  library(survival)
})
options(survey.lonely.psu = "adjust")

args <- commandArgs(trailingOnly = FALSE)
fa <- grep("^--file=", args, value = TRUE)
here <- if (length(fa) == 1) dirname(normalizePath(sub("^--file=", "", fa))) else getwd()
inp <- file.path(here, "输入")
need <- file.path(inp, "svy_main.csv")
if (!file.exists(need)) stop("找不到 ", need, "\n请先运行：python 第四次冻结_v1.00/10_export_svy_input.py")

mk <- function(dat, covs) {
  des <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~w, nest = TRUE, data = dat)
  svycoxph(as.formula(paste("Surv(t10, ev) ~", paste(covs, collapse = " + "))), design = des)
}
show <- function(m, label) {
  ci <- confint(m)
  cat(sprintf("%-18s n=%5d ev=%4d  occult %.3f (%.3f-%.3f)  visible %.3f (%.3f-%.3f)\n",
              label, m$n, sum(m$y[, 2]),
              exp(coef(m))["occult"], exp(ci["occult", 1]), exp(ci["occult", 2]),
              exp(coef(m))["visible"], exp(ci["visible", 1]), exp(ci["visible", 2])))
}

g <- c("occult", "visible")
CONF <- c(g, "RIDAGEYR", "female", "black", "mex", "othhisp", "othrace", "college",
          "pir", "former", "current")

full <- read.csv(file.path(inp, "svy_full.csv"))
main <- read.csv(file.path(inp, "svy_main.csv"))
wash <- read.csv(file.path(inp, "svy_washout.csv"))
sens <- read.csv(file.path(inp, "svy_pir_drop.csv"))

cat("== 第四次冻结 v1.01 · 设计校正 Cox ==\n\n")
show(mk(full, c(g, "RIDAGEYR", "female")), "age+sex (全样本)")
show(mk(main, CONF), "main (PIR 保留)")
show(mk(main, c(CONF, "BMXBMI", "sbp")), "+BMI+SBP")
show(mk(main, c(CONF, "BMXBMI", "sbp", "loguacr", "logegfr")), "+kidney")
show(mk(wash, CONF), "washout 24m")
show(mk(sens, CONF), "sens: PIR<0.06 置缺")

cat("\n披露（必须进 Methods）：\n")
cat("  1) PIR 0.00-0.05 保留（n=112）；置缺版为敏感性（n=9,752，HR 1.53）\n")
cat("  2) 死亡时点按 <120 个月；恰好第 120 个月死亡 4 例（全在无糖尿病组）按删失处理\n")
cat("  3) 教育缺失 7 人剔除；吸烟状态未知 10 人剔除；WTSOG2YR 缺失 4 人剔除\n")
