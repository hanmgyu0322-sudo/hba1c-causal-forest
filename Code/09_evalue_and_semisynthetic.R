# 09_evalue_and_semisynthetic.R
# Additional analyses requested for the review stage
#   Part A. E-values: how strong an unmeasured confounder would have to be to
#           explain away the observed associations (VanderWeele & Ding, 2017)
#   Part B. Semi-synthetic positive control: real covariates and real HbA1c
#           measurement, synthetic outcome with KNOWN heterogeneity. Checks
#           whether the main-analysis pipeline can detect heterogeneity of a
#           given size in data like ours.
# Input : analysis_coded.rds (from 03)
# Output: TableS3_evalue.docx/.csv, TableS4_semisynthetic.docx/.csv,
#         FigureS4_semisynthetic.png, semisynthetic_runs.csv

library(grf)
library(ggplot2)
library(flextable)

source("../Code/plos_style.R", local = TRUE)   # PLOS ONE table/figure formatting
df <- readRDS("analysis_coded.rds")

# Settings for Part B (runtime grows with n_rep x scenarios x n_trees)
n_rep   <- 10      # replicates per scenario
n_trees <- 500     # trees per forest

Y <- df$readmit30
W <- as.integer(df$a1c_measured == "Measured")
cov_vars <- c("age_group", "sex", "race_group", "adm_type", "adm_source",
              "specialty", "discharge", "diag1_group", "glu_cat",
              "time_in_hospital", "num_lab_procedures", "num_procedures",
              "num_medications", "number_diagnoses", "number_outpatient",
              "number_emergency", "number_inpatient")
cov_f <- paste(cov_vars, collapse = " + ")
fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

make_ft <- function(tab, caption, footnote, widths) {
  tab <- plos_df(tab); caption <- plos_text(caption)
  footnote <- plos_text(footnote)
  ft <- flextable(tab)
  ft <- bold(ft, part = "header")
  ft <- add_footer_lines(ft, footnote)
  ft <- fontsize(ft, size = 8, part = "all")
  ft <- set_caption(ft, caption)
  for (j in seq_along(widths)) ft <- width(ft, j = j, width = widths[j])
  set_table_properties(ft, layout = "fixed")
}

# =============================================================
# PART A. E-values
# =============================================================
# E-value for a risk ratio RR: RR + sqrt(RR * (RR - 1)), with RR < 1 inverted.
# Odds ratios are converted to risk ratios: OR itself when the outcome is
# rare (< 15%), sqrt(OR) otherwise (VanderWeele & Ding, 2017).
# For the confidence interval, the limit closer to 1 is used; if the
# interval includes 1, the E-value for the interval is 1.
e_rr <- function(rr) { rr <- ifelse(rr < 1, 1 / rr, rr); rr + sqrt(rr * (rr - 1)) }
evalue_or <- function(or, lo, hi, p_out) {
  conv <- if (p_out < 0.15) function(x) x else sqrt
  rr <- conv(unname(or)); rl <- conv(unname(lo)); rh <- conv(unname(hi))
  e_ci <- if (rl <= 1 && rh >= 1) 1 else if (rr < 1) e_rr(rh) else e_rr(rl)
  c(e_point = e_rr(rr), e_ci = e_ci)
}
adj_or <- function(data, covs) {
  m <- glm(as.formula(paste("Y ~ W +", paste(covs, collapse = " + "))),
           data = data, family = binomial)
  b <- unname(coef(m)["W"]); se <- sqrt(vcov(m)["W", "W"])
  c(or = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se))
}

d_all <- df; d_all$W <- W; d_all$Y <- Y
set.seed(2026)                                   # same split as 05
val <- !(seq_len(nrow(df)) %in% sample(seq_len(nrow(df)), floor(nrow(df) / 2)))

ev_rows <- list()
add_ev <- function(label, data, covs) {
  o <- adj_or(data, covs); p <- mean(data$Y)
  e <- evalue_or(o["or"], o["lo"], o["hi"], p)
  ev_rows[[length(ev_rows) + 1]] <<- data.frame(
    Association = label, n = format(nrow(data), big.mark = ",", trim = TRUE),
    Readmission = sprintf("%.1f%%", 100 * p),
    OR = sprintf("%.2f (%.2f, %.2f)", o["or"], o["lo"], o["hi"]),
    E_point = sprintf("%.2f", e["e_point"]), E_CI = sprintf("%.2f", e["e_ci"]))
}
add_ev("All patients (full sample)", d_all, cov_vars)
add_ev("Validation set (Table 2)", d_all[val, ], cov_vars)
covs_dx <- setdiff(cov_vars, "diag1_group")
for (lv in c("Diabetes", "Circulatory", "Respiratory", "Injury")) {
  add_ev(paste0("Primary diagnosis: ", lv, " (Table 4)"),
         d_all[d_all$diag1_group == lv, ], covs_dx)
}
tab_e <- do.call(rbind, ev_rows)
names(tab_e) <- c("Association", "n", "30-day readmission",
                  "Adjusted OR (95% CI)", "E-value (estimate)",
                  "E-value (CI limit)")
write.csv(tab_e, "TableS3_evalue.csv", row.names = FALSE)
print(tab_e, row.names = FALSE)

save_as_docx(make_ft(
  tab_e, "Table S3. E-values for the adjusted associations of HbA1c measurement with 30-day readmission",
  paste("OR: HbA1c measured vs not, logistic regression adjusted for all",
        "covariates (diagnosis-specific ORs: stratified models, as in Table 4).",
        "E-value: the minimum strength of association, on the risk ratio",
        "scale, that an unmeasured confounder would need to have with both",
        "HbA1c measurement and readmission to fully explain away the",
        "estimate (or to move the confidence interval to include 1).",
        "ORs were treated as risk ratios because 30-day readmission was",
        "below 15% (VanderWeele & Ding, 2017). E-value of 1 for the CI",
        "means the interval already includes 1."),
  c(2.3, 0.7, 0.9, 1.5, 0.8, 0.8)), path = "S3_Table.docx")

# =============================================================
# PART B. Semi-synthetic positive control
# =============================================================
# Baseline risk p0(X): logistic model of the real outcome on all covariates
# and W, predicted with W = 0. Synthetic outcome:
#   Y* ~ Bernoulli( p0(X) + W * tau(X) )
# so the real covariates and the real (confounded) HbA1c measurement are
# kept, and only the effect of W is replaced by a known tau(X).
# Scenarios (tau in risk-difference units):
#   null      : tau = 0 (false-positive check)
#   linear h  : tau = h * z, z = standardized number of medications
#               (average effect 0; h %p change per 1 SD)
#   subgroup d: tau = -d for lab tests above the median, 0 otherwise
base_fit <- glm(as.formula(paste("Y ~ W +", cov_f)), data = d_all,
                family = binomial)
p0 <- predict(base_fit, newdata = transform(d_all, W = 0), type = "response")
z_med <- as.numeric(scale(df$num_medications))
hi_lab <- df$num_lab_procedures > median(df$num_lab_procedures)

scen <- data.frame(
  scenario = c("Null", "Linear", "Linear", "Linear", "Subgroup", "Subgroup"),
  size     = c(0, 1, 2, 3, 2, 4))          # %p
scen$label <- ifelse(scen$scenario == "Null", "Null (no heterogeneity)",
              ifelse(scen$scenario == "Linear",
                     paste0("Linear in medications, ", scen$size, " pp per SD"),
                     paste0("Subgroup (laboratory tests > median), ", scen$size, " pp")))
tau_of <- function(type, size) {
  if (type == "Null") return(rep(0, nrow(df)))
  if (type == "Linear") return(size / 100 * z_med)
  -size / 100 * hi_lab
}

mm_full <- model.matrix(as.formula(paste("~", cov_f)), data = df)
X <- mm_full[, -1]
col_var <- cov_vars[attr(mm_full, "assign")[-1]]

runs <- list()
for (k in seq_len(nrow(scen))) {
  tau <- tau_of(scen$scenario[k], scen$size[k])
  for (r in seq_len(n_rep)) {
    cat(sprintf("Scenario %d/%d (%s), replicate %d/%d\n", k, nrow(scen),
                scen$label[k], r, n_rep))
    set.seed(1000 * k + r)
    Ys   <- rbinom(nrow(df), 1, pmin(pmax(p0 + W * tau, 0.001), 0.999))
    disc <- seq_len(nrow(df)) %in% sample(seq_len(nrow(df)),
                                          floor(nrow(df) / 2))
    v    <- !disc
    cf_d <- causal_forest(X[disc, ], Ys[disc], W[disc],
                          num.trees = n_trees, seed = 1000 * k + r)
    cf_v <- causal_forest(X[v, ], Ys[v], W[v],
                          num.trees = n_trees, seed = 1000 * k + r)
    cal  <- test_calibration(cf_d)
    rt   <- rank_average_treatment_effect(
              cf_v, predict(cf_d, X[v, ])$predictions, target = "AUTOC")
    vi   <- sort(tapply(as.numeric(variable_importance(cf_d)), col_var, sum),
                 decreasing = TRUE)

    # Interaction test for the true modifier in the validation set
    # (Null: medications, as in the linear scenarios)
    tv <- if (scen$scenario[k] == "Subgroup") "num_lab_procedures" else
      "num_medications"
    dv <- df[v, ]; dv$W <- W[v]; dv$Y <- Ys[v]
    covs <- paste(setdiff(cov_vars, tv), collapse = " + ")
    if (scen$scenario[k] == "Subgroup") {
      dv$g <- factor(dv[[tv]] > median(dv[[tv]]))
    } else {
      dv$g <- dv[[tv]] / 10
    }
    m0 <- glm(as.formula(paste("Y ~ W + g +", covs)), data = dv,
              family = binomial)
    m1 <- glm(as.formula(paste("Y ~ W * g +", covs)), data = dv,
              family = binomial)
    p_int <- anova(m0, m1, test = "LRT")$`Pr(>Chi)`[2]

    runs[[length(runs) + 1]] <- data.frame(
      scenario = scen$scenario[k], size = scen$size[k], label = scen$label[k],
      rep = r,
      calib_diff = cal["differential.forest.prediction", "Estimate"],
      calib_p    = cal["differential.forest.prediction", "Pr(>t)"],
      rate = rt$estimate, rate_p = 2 * pnorm(-abs(rt$estimate / rt$std.err)),
      true_rank = match(tv, names(vi)), p_int = p_int)
  }
}
runs <- do.call(rbind, runs)
write.csv(runs, "semisynthetic_runs.csv", row.names = FALSE)

# Detection rates per scenario
pct <- function(x) sprintf("%d/%d", sum(x), length(x))
tab_s <- do.call(rbind, lapply(split(runs, factor(runs$label,
                                                   levels = scen$label)),
  function(d) data.frame(
    Scenario = d$label[1],
    Calibration = pct(d$calib_p < 0.05),
    RATE = pct(d$rate_p < 0.05),
    Interaction = pct(d$p_int < 0.05),
    Top3 = pct(d$true_rank <= 3),
    Median_RATE = sprintf("%.2f", 100 * median(d$rate)))))
names(tab_s) <- c("Scenario (true heterogeneity)",
                  "Calibration test P < 0.05", "RATE P < 0.05",
                  "Interaction test P < 0.05", "Target variable in top 3",
                  "Median RATE (%p)")
write.csv(tab_s, "TableS4_semisynthetic.csv", row.names = FALSE)
print(tab_s, row.names = FALSE)

save_as_docx(make_ft(
  tab_s, "Table S4. Detection of known heterogeneity in semi-synthetic data",
  paste0("Real covariates and real HbA1c measurement (N = ",
         format(nrow(df), big.mark = ","), "); synthetic 30-day ",
         "readmission with a known effect of HbA1c measurement. Baseline ",
         "risk from logistic regression on all covariates. Each scenario ",
         "was repeated ", n_rep, " times with a new outcome draw and a new ",
         "50/50 split (", n_trees, " trees per forest). Calibration test ",
         "(differential, one-sided) and variable importance: discovery set; ",
         "RATE and the logistic interaction test for the true modifier: ",
         "validation set. Null: medications used for the interaction test."),
  c(2.4, 1.0, 0.9, 1.0, 1.0, 0.8)), path = "S4_Table.docx")

# Figure S4: detection rates by scenario
long <- rbind(
  data.frame(label = runs$label, metric = "Calibration test", hit = runs$calib_p < 0.05),
  data.frame(label = runs$label, metric = "RATE", hit = runs$rate_p < 0.05),
  data.frame(label = runs$label, metric = "Interaction test", hit = runs$p_int < 0.05),
  data.frame(label = runs$label, metric = "Target variable in top 3", hit = runs$true_rank <= 3))
agg <- aggregate(hit ~ label + metric, data = long, FUN = mean)
agg$metric <- factor(agg$metric, levels = c("Calibration test", "RATE",
                                            "Interaction test",
                                            "Target variable in top 3"))
agg$label <- factor(agg$label, levels = rev(scen$label))
p4 <- ggplot(agg, aes(x = 100 * hit, y = label, fill = metric)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_vline(xintercept = 5, linetype = "dashed", colour = "grey50") +
  scale_fill_manual(values = c("#0072B2", "#56B4E9", "#D55E00", "#009E73")) +
  labs(title = "Detection of known heterogeneity in semi-synthetic data",
       x = paste0("Replicates detecting heterogeneity (%, of ", n_rep, ")"),
       y = NULL, fill = NULL,
       caption = paste0("Real covariates and HbA1c measurement; synthetic ",
                        "outcome with known effect. Dashed line: 5%.")) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "top", plot.caption = element_text(hjust = 0),
        plot.caption.position = "plot")
save_fig(p4, "S4_Fig", width = 7, height = 4.8)
