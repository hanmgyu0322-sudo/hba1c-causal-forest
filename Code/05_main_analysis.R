# 05_main_analysis.R
# Main analysis: does the association between HbA1c measurement and
# 30-day readmission differ across patients? (Causal Forest + interaction tests)
# Output: FigureS1_propensity.png, main_results.rds
# Final tables and figures are made by 06_strack_and_final_outputs.R

# install.packages(c("grf", "ggplot2"))   # run once
library(grf)
library(ggplot2)

source("../Code/plos_style.R", local = TRUE)   # PLOS ONE table/figure formatting
set.seed(2026)
df <- readRDS("analysis_coded.rds")

# Outcome (1 = readmitted within 30 days) and exposure (1 = HbA1c measured)
Y <- df$readmit30
W <- as.integer(df$a1c_measured == "Measured")

# Covariates. Medication variables are excluded because they can be
# decided after the HbA1c result (post-treatment variables)
fac_vars <- c("age_group", "sex", "race_group", "adm_type", "adm_source",
              "specialty", "discharge", "diag1_group", "glu_cat")
num_vars <- c("time_in_hospital", "num_lab_procedures", "num_procedures",
              "num_medications", "number_diagnoses", "number_outpatient",
              "number_emergency", "number_inpatient")
cov_vars <- c(fac_vars, num_vars)
cov_f    <- paste(cov_vars, collapse = " + ")

# Dummy-coded covariate matrix for the forest; col_var maps column -> variable
mm_full <- model.matrix(as.formula(paste("~", cov_f)), data = df)
mm      <- mm_full[, -1]
col_var <- cov_vars[attr(mm_full, "assign")[-1]]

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

# 1. Propensity score overlap (logistic regression)
ps_fit <- glm(as.formula(paste("W ~", cov_f)), data = cbind(df, W = W),
              family = binomial)
df$ps <- fitted(ps_fit)

print(tapply(df$ps, df$a1c_measured, range))
cat("Share with PS < 0.05 or > 0.95:",
    round(mean(df$ps < 0.05 | df$ps > 0.95) * 100, 2), "%\n")

p_ps <- ggplot(df, aes(x = ps, fill = a1c_measured)) +
  geom_density(alpha = 0.5, colour = NA) +
  scale_fill_manual(values = c("Measured" = "#D55E00",
                               "Not measured" = "#0072B2")) +
  labs(title = "Propensity score distribution by HbA1c measurement",
       x = "Estimated probability of HbA1c measurement",
       y = "Density", fill = NULL,
       caption = paste0("N = ", format(nrow(df), big.mark = ","),
                        ". Logistic regression on all covariates.")) +
  theme_minimal(base_size = 11) + theme(legend.position = "top")
save_fig(p_ps, "S1_Fig", width = 6.5, height = 4)

# 2. Random split: discovery (50%) / validation (50%)
idx  <- sample(seq_len(nrow(df)), size = floor(nrow(df) / 2))
disc <- seq_len(nrow(df)) %in% idx
val  <- !disc

split_summary <- data.frame(
  set       = c("Discovery", "Validation"),
  n         = c(sum(disc), sum(val)),
  measured  = c(sum(W[disc]), sum(W[val])),
  readmit30 = c(sum(Y[disc]), sum(Y[val])))
print(split_summary)

# 3. Causal Forest on the discovery set
cf_disc  <- causal_forest(mm[disc, ], Y[disc], W[disc],
                          num.trees = 2000, seed = 2026)
ate_disc <- average_treatment_effect(cf_disc, target.sample = "all")
calib    <- test_calibration(cf_disc)
print(ate_disc); print(calib)

# Variable importance, summed over the dummy columns of each variable
vi_col <- as.numeric(variable_importance(cf_disc))
vi     <- sort(tapply(vi_col, col_var, sum), decreasing = TRUE)
vi_df  <- data.frame(variable = names(vi), importance = as.numeric(vi))
vi_df$label <- factor(var_labels[vi_df$variable],
                      levels = rev(var_labels[vi_df$variable]))
print(vi_df)

# Pre-specified rule: top 3 variables + primary diagnosis (Strack et al.)
sg_vars <- unique(c(head(vi_df$variable, 3), "diag1_group"))
cat("Subgroup variables:", sg_vars, "\n")

# 4. Validation set: average effect and RATE
# RATE checks whether the discovery-set ranking holds in new data
tau_val <- predict(cf_disc, mm[val, ])$predictions
cf_val  <- causal_forest(mm[val, ], Y[val], W[val],
                         num.trees = 2000, seed = 2026)
ate_val <- average_treatment_effect(cf_val, target.sample = "all")
rate    <- rank_average_treatment_effect(cf_val, tau_val, target = "AUTOC")
print(ate_val); print(rate)

# 5. Validation set: interaction tests and subgroup odds ratios
# Subgroups: factor -> its levels; numeric -> 0 vs >=1 or median split
make_sg <- function(x) {
  if (is.factor(x)) return(droplevels(x))
  m <- median(x)
  if (m == 0) factor(ifelse(x >= 1, "\u22651", "0"), levels = c("0", "\u22651"))
  else factor(ifelse(x <= m, paste0("\u2264", m), paste0(">", m)),
              levels = c(paste0("\u2264", m), paste0(">", m)))
}

dv <- df[val, ]
dv$W <- W[val]; dv$Y <- Y[val]

lrt_rows <- list(); or_rows <- list()
for (v in sg_vars) {
  dv$sg <- make_sg(dv[[v]])
  covs  <- setdiff(cov_vars, v)

  # Likelihood ratio test of HbA1c x subgroup
  m0  <- glm(as.formula(paste("Y ~ W + sg +", paste(covs, collapse = " + "))),
             data = dv, family = binomial)
  m1  <- glm(as.formula(paste("Y ~ W * sg +", paste(covs, collapse = " + "))),
             data = dv, family = binomial)
  lrt <- anova(m0, m1, test = "LRT")
  lrt_rows[[v]] <- data.frame(variable = var_labels[v], df = lrt$Df[2],
                              chisq = lrt$Deviance[2], p = lrt$`Pr(>Chi)`[2])

  # Adjusted OR within each level (skipped if < 30 measured or readmitted)
  for (lv in levels(dv$sg)) {
    d_lv <- dv[dv$sg == lv, ]
    n_w  <- sum(d_lv$W); n_y <- sum(d_lv$Y)
    or <- lo <- hi <- NA
    if (n_w >= 30 && n_y >= 30) {
      keep <- sapply(covs, function(cv) length(unique(d_lv[[cv]])) > 1)
      m_lv <- glm(as.formula(paste("Y ~ W +",
                                   paste(covs[keep], collapse = " + "))),
                  data = d_lv, family = binomial)
      b  <- unname(coef(m_lv)["W"]); se <- sqrt(vcov(m_lv)["W", "W"])
      or <- exp(b); lo <- exp(b - 1.96 * se); hi <- exp(b + 1.96 * se)
    }
    or_rows[[length(or_rows) + 1]] <- data.frame(
      variable = var_labels[v], level = lv, n = nrow(d_lv),
      n_measured = n_w, n_readmit = n_y, or = or, lo = lo, hi = hi)
  }
}
lrt_tab <- do.call(rbind, lrt_rows)
or_tab  <- do.call(rbind, or_rows)
print(lrt_tab, row.names = FALSE)
print(or_tab, row.names = FALSE)

# Overall adjusted OR (validation set)
m_all  <- glm(as.formula(paste("Y ~ W +", cov_f)), data = dv,
              family = binomial)
b      <- unname(coef(m_all)["W"]); se <- sqrt(vcov(m_all)["W", "W"])
or_all <- c(or = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se))
print(or_all)

# Save results for 06_strack_and_final_outputs.R
saveRDS(list(split = split_summary, ate_disc = ate_disc, ate_val = ate_val,
             calib = calib, importance = vi_df, rate = rate,
             lrt = lrt_tab, subgroup_or = or_tab, or_all = or_all),
        "main_results.rds")
