# Simple Kaplan-Meier analysis script
# Input: "mNSCLC_km_dataset.csv" (place on Desktop or in working dir)
# Outputs (saved to Desktop): text summary, CSV tables, PNG plots

# ---------- Setup ----------
# detect Desktop path (works on Windows / macOS / Linux)
desktop <- if (tolower(Sys.info()[["sysname"]]) == "windows") {
  file.path(Sys.getenv("USERPROFILE"), "Desktop")
} else {
  file.path(Sys.getenv("HOME"), "Desktop")
}

# packages we need
pkgs <- c("survival", "survminer", "dplyr")
new.pkgs <- pkgs[!(pkgs %in% installed.packages()[, "Package"])]
if (length(new.pkgs)) install.packages(new.pkgs, repos = "https://cloud.r-project.org")
lapply(pkgs, library, character.only = TRUE)

# ---------- Read data ----------
csv_on_desktop <- file.path(desktop, "mNSCLC_km_dataset.csv")
if (file.exists(csv_on_desktop)) {
  df <- read.csv(csv_on_desktop, stringsAsFactors = FALSE)
} else {
  # fallback: try working directory
  df <- read.csv("mNSCLC_km_dataset.csv", stringsAsFactors = FALSE)
}

# quick data checks / tidy
df$time_months  <- as.numeric(df$time_months)
df$event_death  <- as.numeric(df$event_death) # 1 = death, 0 = censored
df$treatment    <- factor(df$treatment)
df$sex          <- factor(df$sex)

# set treatment reference (optional; useful for Cox HR) -- make "Chemo" the ref
if ("Chemo" %in% levels(df$treatment)) df$treatment <- relevel(df$treatment, ref = "Chemo")

# ---------- Fit KM models ----------
surv_obj   <- Surv(df$time_months, df$event_death)
fit_all    <- survfit(surv_obj ~ 1, data = df)                # overall KM
fit_trt    <- survfit(surv_obj ~ treatment, data = df)       # by treatment

# ---------- Numerical results ----------
# 1) Save a plain text summary (console-style) to Desktop
out_txt <- file.path(desktop, "km_results.txt")
sink(out_txt)
cat("Kaplan-Meier analysis\n")
cat("=====================\n\n")

cat("Overall survival (survfit summary):\n")
print(summary(fit_all))

cat("\nSurvival by treatment (survfit summary):\n")
print(summary(fit_trt))

cat("\nMedian survival (if reached):\n")
# surv_median() from survminer gives a neat table
if ("surv_median" %in% ls(getNamespace("survminer"))) {
  print(surv_median(fit_all))
  print(surv_median(fit_trt))
} else {
  cat("surv_median() not available; see survfit summary above for median estimates.\n")
}

cat("\nLog-rank test (survdiff) comparing treatments:\n")
lr <- survdiff(surv_obj ~ treatment, data = df)
print(lr)
pval_lr <- 1 - pchisq(lr$chisq, df = length(lr$n) - 1)
cat(sprintf("Approximate p-value = %.4g\n", pval_lr))

# Optional: simple Cox (one-line) to get HR between treatment groups
cat("\n(Optional) Cox model (treatment only):\n")
cox_fit <- coxph(surv_obj ~ treatment, data = df)
print(summary(cox_fit))
sink() # stop writing to file

cat("Text summary written to:\n", out_txt, "\n")

# 2) Export a small CSV table: survival probabilities at chosen times (6, 12, 24 months)
times <- c(6, 12, 24)
surv_list <- lapply(levels(df$treatment), function(g) {
  fitg <- survfit(Surv(time_months, event_death) ~ 1, data = subset(df, treatment == g))
  s <- summary(fitg, times = times)
  # summary may return NA for times beyond follow-up; build a small df
  data.frame(treatment = g,
             time_months = s$time,
             surv = ifelse(is.null(s$surv), NA, s$surv),
             n.risk = ifelse(is.null(s$n.risk), NA, s$n.risk),
             n.event = ifelse(is.null(s$n.event), NA, s$n.event))
})
surv_probs_df <- do.call(rbind, surv_list)
write.csv(surv_probs_df, file.path(desktop, "km_surv_probs_by_treatment.csv"), row.names = FALSE)
cat("Survival probabilities by group at 6/12/24 months written to Desktop as km_surv_probs_by_treatment.csv\n")

# Also save the survfit summary table (if present) as CSV
# For grouped fits, summary(fit_trt)$table gives a small matrix with medians and CIs
if (!is.null(summary(fit_trt)$table)) {
  trt_table <- as.data.frame(summary(fit_trt)$table)
  write.csv(trt_table, file.path(desktop, "km_summary_by_treatment.csv"), row.names = TRUE)
  cat("Survfit summary table saved as km_summary_by_treatment.csv\n")
}

# ---------- Plots ----------
# 1) Overall KM with risk table
p_all <- ggsurvplot(
  fit_all, data = df,
  risk.table = TRUE,
  conf.int = TRUE,
  xlab = "Time (months)",
  ylab = "Survival probability",
  title = "Overall Kaplan-Meier curve"
)
png(file.path(desktop, "KM_overall_with_risktable.png"), width = 900, height = 700)
print(p_all)
dev.off()

# 2) KM by treatment (with p-value and risk table)
p_trt <- ggsurvplot(
  fit_trt, data = df,
  risk.table = TRUE,
  pval = TRUE,
  conf.int = FALSE,
  xlab = "Time (months)",
  ylab = "Survival probability",
  title = "Kaplan-Meier by treatment",
  legend.title = "Treatment",
  palette = c("#2E9FDF", "#E7B800")
)
png(file.path(desktop, "KM_by_treatment_with_risktable.png"), width = 1000, height = 700)
print(p_trt)
dev.off()

# save the plot-only (no risk table) as a separate PNG using ggplot save
try({
  ggsave(file.path(desktop, "KM_by_treatment_plot_only.png"), plot = p_trt$plot, width = 8, height = 6, dpi = 300)
}, silent = TRUE)

cat("Plots saved to Desktop:\n - KM_overall_with_risktable.png\n - KM_by_treatment_with_risktable.png\n - KM_by_treatment_plot_only.png (plot-only, optional)\n")