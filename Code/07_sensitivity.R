# 07_sensitivity.R
# Sensitivity analyses for the main results
#   S1. Propensity overlap: overlap-weighted and trimmed average effects
#   S2. Random split: repeat the discovery/validation analysis with other seeds
#   S3. Covariate set: HbA1c x primary diagnosis with different adjustments
#   S4. Multiple testing: Holm adjustment of the validation interaction tests
# Input : analysis_coded.rds, main_results.rds (from 05_main_analysis.R)
# Output: Table5.docx, Table5.csv, FigureS2_seeds.csv, FigureS2_seeds.png

# install.packages(c("grf", "ggplot2", "flextable"))   # run once
library(grf)
library(ggplot2)
library(flextable)

source("../Code/plos_style.R", local = TRUE)   # PLOS ONE table/figure formatting
df  <- readRDS("analysis_coded.rds")
res <- readRDS("main_results.rds")

n_seeds <- 10      # number of repeated splits in S2 (reduce to 5 if slow)
n_trees <- 1000    # trees per forest in S2

# Same outcome, exposure and covariates as 05_main_analysis.R
Y <- df$readmit30
W <- as.integer(df$a1c_measured == "Measured")
cov_vars <- c("age_group", "sex", "race_group", "adm_type", "adm_source",
              "specialty", "discharge", "diag1_group", "glu_cat",
              "time_in_hospital", "num_lab_procedures", "num_procedures",
              "num_medications", "number_diagnoses", "number_outpatient",
              "number_emergency", "number_inpatient")
mm_full <- model.matrix(as.formula(paste("~", paste(cov_vars,
                                                    collapse = " + "))),
                        data = df)
mm      <- mm_full[, -1]
col_var <- cov_vars[attr(mm_full, "assign")[-1]]

fmt_p  <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
fmt_rd <- function(a) sprintf("%.2f (%.2f, %.2f)", 100 * a[["estimate"]],
                              100 * (a[["estimate"]] - 1.96 * a[["std.err"]]),
                              100 * (a[["estimate"]] + 1.96 * a[["std.err"]]))
p_rd   <- function(a) fmt_p(2 * pnorm(-abs(a[["estimate"]] / a[["std.err"]])))
fmt_or <- function(or, lo, hi) sprintf("%.2f (%.2f, %.2f)", or, lo, hi)

rows <- list()
add_row <- function(section, analysis, est, p) {
  rows[[length(rows) + 1]] <<- data.frame(Section = section,
                                          Analysis = analysis,
                                          Estimate = est, P = p)
}

# S1. Propensity overlap (one forest on the full sample)
# Overlap weights down-weight patients with extreme propensity scores;
# trimming drops patients with estimated propensity < 0.05 or > 0.95
cf_all <- causal_forest(mm, Y, W, num.trees = 2000, seed = 2026)
ps     <- cf_all$W.hat
keep   <- ps >= 0.05 & ps <= 0.95
cat("Patients kept after trimming:", sum(keep), "of", length(keep), "\n")

ate_all  <- average_treatment_effect(cf_all, target.sample = "all")
ate_ovl  <- average_treatment_effect(cf_all, target.sample = "overlap")
ate_trim <- average_treatment_effect(cf_all, target.sample = "all",
                                     subset = keep)
print(rbind(all = ate_all, overlap = ate_ovl, trimmed = ate_trim))

s1 <- "S1. Propensity overlap (full sample)"
add_row(s1, paste0("Average effect, all patients (n = ",
                   format(length(Y), big.mark = ","), ")"),
        fmt_rd(ate_all), p_rd(ate_all))
add_row(s1, "Average effect, overlap-weighted", fmt_rd(ate_ovl), p_rd(ate_ovl))
add_row(s1, paste0("Average effect, trimmed to PS 0.05-0.95 (n = ",
                   format(sum(keep), big.mark = ","), ")"),
        fmt_rd(ate_trim), p_rd(ate_trim))

# S2. Repeated random splits
# Re-runs the 05 discovery/validation analysis with different split seeds
seed_rows <- list()
top_vars  <- character(0)
for (s in seq_len(n_seeds)) {
  cat("Split seed", s, "of", n_seeds, "\n")
  set.seed(s)
  disc <- seq_len(nrow(df)) %in% sample(seq_len(nrow(df)),
                                        floor(nrow(df) / 2))
  val  <- !disc

  cf_d <- causal_forest(mm[disc, ], Y[disc], W[disc],
                        num.trees = n_trees, seed = s)
  cf_v <- causal_forest(mm[val, ], Y[val], W[val],
                        num.trees = n_trees, seed = s)
  a_d  <- average_treatment_effect(cf_d, target.sample = "all")
  a_v  <- average_treatment_effect(cf_v, target.sample = "all")
  cal  <- test_calibration(cf_d)
  rt   <- rank_average_treatment_effect(
            cf_v, predict(cf_d, mm[val, ])$predictions, target = "AUTOC")

  vi <- sort(tapply(as.numeric(variable_importance(cf_d)), col_var, sum),
             decreasing = TRUE)
  top_vars <- c(top_vars, names(vi)[1:3])

  seed_rows[[s]] <- data.frame(
    seed = s,
    ate_disc = a_d[["estimate"]], se_disc = a_d[["std.err"]],
    ate_val  = a_v[["estimate"]], se_val  = a_v[["std.err"]],
    calib_diff = cal["differential.forest.prediction", "Estimate"],
    calib_p    = cal["differential.forest.prediction", "Pr(>t)"],
    rate = rt$estimate, rate_se = rt$std.err,
    top3 = paste(names(vi)[1:3], collapse = ", "))
}
seeds <- do.call(rbind, seed_rows)
seeds$rate_p <- 2 * pnorm(-abs(seeds$rate / seeds$rate_se))
write.csv(seeds, "FigureS2_seeds.csv", row.names = FALSE)
print(seeds)

sig_neg <- function(est, se) sum(est + 1.96 * se < 0)   # CI entirely < 0
rng <- function(x) sprintf("%.2f to %.2f", 100 * min(x), 100 * max(x))
var_labels <- c(
  age_group = "Age group", sex = "Sex", race_group = "Race",
  adm_type = "Admission type", adm_source = "Admission source",
  specialty = "Physician specialty", discharge = "Discharge disposition",
  diag1_group = "Primary diagnosis", glu_cat = "Serum glucose test",
  time_in_hospital = "Length of stay", num_lab_procedures = "Laboratory tests",
  num_procedures = "Procedures", num_medications = "Medications",
  number_diagnoses = "Number of diagnoses",
  number_outpatient = "Prior outpatient visits",
  number_emergency = "Prior emergency visits",
  number_inpatient = "Prior inpatient admissions")
top_freq <- sort(table(var_labels[top_vars]), decreasing = TRUE)

s2 <- paste0("S2. Repeated random splits (", n_seeds, " seeds)")
add_row(s2, "Average effect, discovery set: range (%p)",
        rng(seeds$ate_disc),
        paste0(sig_neg(seeds$ate_disc, seeds$se_disc), "/", n_seeds,
               " with CI < 0"))
add_row(s2, "Average effect, validation set: range (%p)",
        rng(seeds$ate_val),
        paste0(sig_neg(seeds$ate_val, seeds$se_val), "/", n_seeds,
               " with CI < 0"))
add_row(s2, "Calibration test (differential): range",
        sprintf("%.2f to %.2f", min(seeds$calib_diff), max(seeds$calib_diff)),
        paste0(sum(seeds$calib_p < 0.05), "/", n_seeds, " with P < 0.05"))
add_row(s2, "RATE (AUTOC), validation set: range (%p)", rng(seeds$rate),
        paste0(sum(seeds$rate_p < 0.05), "/", n_seeds, " with P < 0.05"))
add_row(s2, "Most frequent top-3 variables (times selected)",
        paste0(names(top_freq)[1:3], " (", top_freq[1:3], ")",
               collapse = ", "), "")

# Figure S2: average effects and RATE by split seed
fig <- rbind(
  data.frame(seed = seeds$seed, what = "Average effect, discovery",
             est = seeds$ate_disc, se = seeds$se_disc),
  data.frame(seed = seeds$seed, what = "Average effect, validation",
             est = seeds$ate_val, se = seeds$se_val),
  data.frame(seed = seeds$seed, what = "RATE (AUTOC), validation",
             est = seeds$rate, se = seeds$rate_se))
p_s2 <- ggplot(fig, aes(x = factor(seed), y = 100 * est)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(ymin = 100 * (est - 1.96 * se),
                    ymax = 100 * (est + 1.96 * se)), width = 0.2,
                colour = "#0072B2") +
  geom_point(colour = "#0072B2", size = 2) +
  facet_wrap(~ what, ncol = 1) +
  labs(title = "Main results across random discovery/validation splits",
       x = "Split seed", y = "Estimate (percentage points, 95% CI)",
       caption = paste0("Each seed re-splits the sample 50/50 and refits ",
                        "Causal Forest (", n_trees, " trees).\n",
                        "Average effect < 0 = lower readmission with HbA1c ",
                        "measurement; RATE > 0 = ranking validated.")) +
  theme_minimal(base_size = 10) +
  theme(plot.caption = element_text(hjust = 0),
        plot.caption.position = "plot")
save_fig(p_s2, "S2_Fig", width = 6.5, height = 6)

# S3. Covariate set for the pre-specified HbA1c x primary diagnosis test
# In-hospital process variables (tests, procedures, medications, length of
# stay, number of diagnoses) may partly reflect care after admission
df$W <- W; df$Y <- Y
df$diag <- relevel(df$diag1_group, ref = "Diabetes")

base_vars    <- c("age_group", "sex", "race_group", "adm_type", "adm_source",
                  "specialty", "discharge", "glu_cat", "number_outpatient",
                  "number_emergency", "number_inpatient")
process_vars <- c("time_in_hospital", "num_lab_procedures", "num_procedures",
                  "num_medications", "number_diagnoses")
cov_sets <- list(
  "All covariates (main analysis)"   = c(base_vars, process_vars),
  "Without in-hospital process variables" = base_vars,
  "Demographics only (age, sex, race)" = c("age_group", "sex", "race_group"))

for (nm in names(cov_sets)) {
  f  <- paste(cov_sets[[nm]], collapse = " + ")
  m0 <- glm(as.formula(paste("Y ~ W + diag +", f)), data = df,
            family = binomial)
  m1 <- glm(as.formula(paste("Y ~ W * diag +", f)), data = df,
            family = binomial)
  lrt <- anova(m0, m1, test = "LRT")
  cf  <- summary(m1)$coefficients
  p_c <- cf["W:diagCirculatory", "Pr(>|z|)"]       # circulatory vs diabetes
  # Only the interaction test is reported here. Diagnosis-specific ORs are
  # given in Table 4 (stratified models), so they are not repeated.
  add_row("S3. Covariate set: HbA1c x primary diagnosis (full sample)", nm,
          sprintf("chi-sq = %.2f (df = %d)",
                  lrt$Deviance[2], lrt$Df[2]),
          paste0(fmt_p(lrt$`Pr(>Chi)`[2]), "; circulatory vs diabetes ",
                 fmt_p(p_c)))
}

# S4. Multiple testing: Holm adjustment of the 4 validation-set tests
lrt_main <- res$lrt
lrt_main$p_holm <- p.adjust(lrt_main$p, method = "holm")
for (i in seq_len(nrow(lrt_main))) {
  add_row("S4. Multiple testing (validation-set interaction tests)",
          paste0("HbA1c x ", lrt_main$variable[i]),
          paste0("unadjusted P = ", fmt_p(lrt_main$p[i])),
          paste0("Holm P = ", fmt_p(lrt_main$p_holm[i])))
}

# Table 5: sensitivity summary
tab5 <- do.call(rbind, rows)
write.csv(tab5, "Table5.csv", row.names = FALSE)

sec_rows <- which(!duplicated(tab5$Section))
tab5$Section[duplicated(tab5$Section)] <- ""
names(tab5) <- c("Sensitivity analysis", "Analysis", "Estimate (95% CI)",
                 "P / summary")

foot5 <- paste0(
  "Average effects are risk differences in percentage points (%p) from ",
  "Causal Forest; negative values mean lower 30-day readmission with HbA1c ",
  "measurement. S1: one forest (2,000 trees) on all ",
  format(length(Y), big.mark = ","), " patients; overlap weights ",
  "emphasise patients with propensity scores near 0.5. S2: the 50/50 split ",
  "of the main analysis was repeated with ", n_seeds, " seeds (",
  n_trees, " trees per forest); ranges show the smallest and largest ",
  "estimates. S3: likelihood ratio test of HbA1c x primary diagnosis in ",
  "logistic regression with diabetes as the reference group; ",
  "diagnosis-specific odds ratios are shown in Table 4. S4: Holm ",
  "adjustment of the four interaction tests in the validation set.")

ft5 <- flextable(plos_df(tab5))
ft5 <- bold(ft5, part = "header")
ft5 <- bold(ft5, i = sec_rows, j = 1)
ft5 <- add_footer_lines(ft5, plos_text(foot5))
ft5 <- fontsize(ft5, size = 8, part = "all")
ft5 <- set_caption(ft5, "Table 5. Sensitivity analyses")
ft5 <- width(ft5, j = 1, width = 1.6)
ft5 <- width(ft5, j = 2, width = 2.3)
ft5 <- width(ft5, j = 3, width = 2.0)
ft5 <- width(ft5, j = 4, width = 1.5)
ft5 <- set_table_properties(ft5, layout = "fixed")
save_as_docx(ft5, path = "Table5.docx")

print(do.call(rbind, rows), row.names = FALSE)
