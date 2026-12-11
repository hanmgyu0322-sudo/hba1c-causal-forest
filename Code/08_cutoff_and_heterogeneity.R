# 08_cutoff_and_heterogeneity.R
# Follow-up to instructor feedback on Table 3
# Part A (cutoffs): where, if anywhere, does the HbA1c association change
#   along lab tests and medications? Cutoffs are re-derived from
#   (1) the data (discovery set only), (2) the literature, (3) quartiles,
#   and checked without any cutoff (continuous and spline interactions)
# Part B (why results are weak): size of heterogeneity, power,
#   importance bias, post-treatment variables, inference-based importance
# Input : analysis_coded.rds, main_results.rds (from 05_main_analysis.R)
# Output: Figure3_cutoff_curves.png, TableS1_cutoffs.docx/.csv,
#         TableS2_heterogeneity_checks.docx/.csv, FigureS3_noise_importance.png

# install.packages(c("grf", "ggplot2", "flextable"))   # run once
library(grf)
library(ggplot2)
library(flextable)
library(splines)
library(rpart)

source("../Code/plos_style.R", local = TRUE)   # PLOS ONE table/figure formatting
df  <- readRDS("analysis_coded.rds")
res <- readRDS("main_results.rds")
n_trees <- 2000

# 0. Same outcome, exposure, covariates and split as 05_main_analysis.R
Y <- df$readmit30
W <- as.integer(df$a1c_measured == "Measured")
cov_vars <- c("age_group", "sex", "race_group", "adm_type", "adm_source",
              "specialty", "discharge", "diag1_group", "glu_cat",
              "time_in_hospital", "num_lab_procedures", "num_procedures",
              "num_medications", "number_diagnoses", "number_outpatient",
              "number_emergency", "number_inpatient")
labels <- c(
  age_group = "Age group", sex = "Sex", race_group = "Race",
  adm_type = "Admission type", adm_source = "Admission source",
  specialty = "Physician specialty", discharge = "Discharge disposition",
  diag1_group = "Primary diagnosis", glu_cat = "Serum glucose test",
  time_in_hospital = "Length of stay", num_lab_procedures = "Laboratory tests",
  num_procedures = "Procedures", num_medications = "Medications",
  number_diagnoses = "Number of diagnoses",
  number_outpatient = "Prior outpatient visits",
  number_emergency = "Prior emergency visits",
  number_inpatient = "Prior inpatient admissions",
  noise_cont = "Random noise (1\u2013100)", noise_bin = "Random noise (0/1)")

make_mm <- function(data, vars) {
  m <- model.matrix(as.formula(paste("~", paste(vars, collapse = " + "))),
                    data = data)
  list(X = m[, -1], var = vars[attr(m, "assign")[-1]])
}
importance <- function(cf, var) {
  sort(tapply(as.numeric(variable_importance(cf)), var, sum),
       decreasing = TRUE)
}
fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

mm <- make_mm(df, cov_vars)
set.seed(2026)
disc <- seq_len(nrow(df)) %in% sample(seq_len(nrow(df)), floor(nrow(df) / 2))
val  <- !disc
stopifnot(sum(W[disc]) == res$split$measured[1],      # same split as 05
          sum(Y[disc]) == res$split$readmit30[1])

# Main-analysis forests (same data and seed as 05)
cf_disc <- causal_forest(mm$X[disc, ], Y[disc], W[disc],
                         num.trees = n_trees, seed = 2026)
cf_val  <- causal_forest(mm$X[val, ], Y[val], W[val],
                         num.trees = n_trees, seed = 2026)

dd <- df[disc, ]; dd$W <- W[disc]; dd$Y <- Y[disc]
dd$dr <- get_scores(cf_disc)                   # doubly robust scores
dv <- df[val, ];  dv$W <- W[val];  dv$Y <- Y[val]
dv$dr  <- get_scores(cf_val)
dv$tau <- predict(cf_disc, mm$X[val, ])$predictions

check_vars <- c(num_lab_procedures = "Laboratory tests",
                num_medications = "Medications")

# =============================================================
# PART A. Cutoffs (feedback 2)
# =============================================================

# A1. Effect-modification curves without any cutoff (validation set)
# (a) Logistic regression with a natural spline interaction: adjusted OR of
#     HbA1c measurement as a smooth function of the variable
# (b) Causal Forest: mean doubly robust score (observed effect) and mean
#     predicted effect within deciles, on the risk-difference scale
curve_rows <- list(); bin_rows <- list()
for (v in names(check_vars)) {
  covs <- paste(setdiff(cov_vars, v), collapse = " + ")
  x    <- dv[[v]]
  nsb  <- ns(x, df = 3)
  dv$b1 <- nsb[, 1]; dv$b2 <- nsb[, 2]; dv$b3 <- nsb[, 3]
  m <- glm(as.formula(paste("Y ~ W * (b1 + b2 + b3) +", covs)),
           data = dv, family = binomial)
  idx  <- c("W", "W:b1", "W:b2", "W:b3")
  grid <- seq(quantile(x, 0.02), quantile(x, 0.98), length.out = 100)
  G    <- cbind(1, predict(nsb, grid))
  est  <- as.numeric(G %*% coef(m)[idx])
  se   <- sqrt(rowSums((G %*% vcov(m)[idx, idx]) * G))
  curve_rows[[v]] <- data.frame(variable = unname(check_vars[v]), x = grid,
                                est = exp(est), lo = exp(est - 1.96 * se),
                                hi = exp(est + 1.96 * se))

  br <- unique(quantile(x, seq(0, 1, 0.1)))
  g  <- cut(x, br, include.lowest = TRUE)
  for (lv in levels(g)) {
    i <- which(g == lv)
    bin_rows[[length(bin_rows) + 1]] <- data.frame(
      variable = unname(check_vars[v]), x = median(x[i]),
      type = c("Observed (doubly robust)", "Predicted (discovery forest)"),
      est = 100 * c(mean(dv$dr[i]), mean(dv$tau[i])),
      se  = 100 * c(sd(dv$dr[i]) / sqrt(length(i)), NA))
  }
}
curves <- do.call(rbind, curve_rows)
bins   <- do.call(rbind, bin_rows)

# A2. Candidate cutoffs
# (1) Data-driven: a one-split regression tree on the discovery-set doubly
#     robust scores finds the cutoff that best separates larger and smaller
#     effects. It uses the discovery set only, so it is tested fairly in
#     the validation set.
# (2) Literature: polypharmacy >= 5 and hyperpolypharmacy >= 10 medications
#     (Masnoon et al., 2017). No accepted cutoff exists for lab tests.
# (3) Median (main analysis) and quartiles of the validation set
dd_cut <- sapply(names(check_vars), function(v) {
  t <- rpart(dr ~ x, data = data.frame(dr = dd$dr, x = dd[[v]]),
             method = "anova",
             control = rpart.control(maxdepth = 1, cp = 0,
                                     minbucket = round(0.1 * nrow(dd))))
  if (is.null(t$splits)) NA else ceiling(t$splits[1, "index"])
})
print(dd_cut)

lrt <- function(f0, f1, data) {
  m0 <- glm(f0, data = data, family = binomial)
  m1 <- glm(f1, data = data, family = binomial)
  list(p = anova(m0, m1, test = "LRT")$`Pr(>Chi)`[2], m1 = m1)
}
# Adjusted OR of HbA1c measurement within each group of g
or_by <- function(g, covs) {
  sapply(levels(g), function(lv) {
    d <- dv[g == lv, ]
    if (sum(d$W) < 30 || sum(d$Y) < 30) return("Not estimated")
    keep <- sapply(covs, function(cv) length(unique(d[[cv]])) > 1)
    m <- glm(as.formula(paste("Y ~ W +", paste(covs[keep], collapse = " + "))),
             data = d, family = binomial)
    b <- coef(m)["W"]; se <- sqrt(vcov(m)["W", "W"])
    sprintf("%.2f (%.2f, %.2f)", exp(b), exp(b - 1.96 * se),
            exp(b + 1.96 * se))
  })
}
cut_test <- function(v, g, label) {
  covs <- setdiff(cov_vars, v)
  dv$g <- g
  r <- lrt(as.formula(paste("Y ~ W + g +", paste(covs, collapse = " + "))),
           as.formula(paste("Y ~ W * g +", paste(covs, collapse = " + "))),
           dv)
  ors <- or_by(g, covs)
  data.frame(Variable = unname(check_vars[v]), Cutoff = label,
             Groups = paste0(names(ors), " (n = ",
                             format(as.numeric(table(g)), big.mark = ",", trim = TRUE),
                             ")", collapse = "; "),
             OR = paste(ors, collapse = "; "), P = fmt_p(r$p))
}
two_groups <- function(x, c) factor(ifelse(x < c, paste0("<", c),
                                           paste0(">=", c)),
                                    levels = c(paste0("<", c),
                                               paste0(">=", c)))

rows_a <- list(); power_rows <- list()
for (v in names(check_vars)) {
  x    <- dv[[v]]
  covs <- paste(setdiff(cov_vars, v), collapse = " + ")
  med  <- median(x)

  # Median split, as in Table 3 (<= median vs > median)
  g_med <- factor(ifelse(x <= med, paste0("<=", med), paste0(">", med)),
                  levels = c(paste0("<=", med), paste0(">", med)))
  rows_a[[length(rows_a) + 1]] <- cut_test(v, g_med, "Median (Table 3)")

  # Data-driven cutoff from the discovery set
  if (!is.na(dd_cut[v])) {
    rows_a[[length(rows_a) + 1]] <- cut_test(
      v, two_groups(x, dd_cut[v]),
      paste0("Data-driven (discovery set): ", dd_cut[v]))
  }

  # Literature cutoffs (medications only)
  if (v == "num_medications") {
    for (c in c(5, 10)) {
      rows_a[[length(rows_a) + 1]] <- cut_test(
        v, two_groups(x, c), paste0("Literature: ", c,
                                    ifelse(c == 5, " (polypharmacy)",
                                           " (hyperpolypharmacy)")))
    }
  }

  # Quartiles of the validation set
  rows_a[[length(rows_a) + 1]] <- cut_test(
    v, cut(x, unique(quantile(x, 0:4 / 4)), include.lowest = TRUE),
    "Quartiles")

  # No cutoff: linear and spline interactions
  dv$xs <- x / 10
  r_lin <- lrt(as.formula(paste("Y ~ W + xs +", covs)),
               as.formula(paste("Y ~ W * xs +", covs)), dv)
  r_spl <- lrt(as.formula(paste("Y ~ W + ns(xs, 3) +", covs)),
               as.formula(paste("Y ~ W * ns(xs, 3) +", covs)), dv)
  rows_a[[length(rows_a) + 1]] <- data.frame(
    Variable = unname(check_vars[v]), Cutoff = "None: linear interaction",
    Groups = "per 10 units",
    OR = sprintf("Ratio of ORs %.3f", exp(coef(r_lin$m1)["W:xs"])),
    P = fmt_p(r_lin$p))
  rows_a[[length(rows_a) + 1]] <- data.frame(
    Variable = unname(check_vars[v]),
    Cutoff = "None: spline interaction (3 df)", Groups = "-",
    OR = "See Figure 3", P = fmt_p(r_spl$p))

  # Same question on the risk-difference scale (Causal Forest)
  blp <- best_linear_projection(cf_val, A = matrix(x / 10))
  rows_a[[length(rows_a) + 1]] <- data.frame(
    Variable = unname(check_vars[v]),
    Cutoff = "None: Causal Forest, risk difference", Groups = "per 10 units",
    OR = sprintf("%.2f%%p change in effect", 100 * blp[2, 1]),
    P = fmt_p(blp[2, 4]))

  # Detectable interaction with the median split (80% power, alpha 0.05)
  dv$g <- g_med
  m1 <- glm(as.formula(paste("Y ~ W * g +", covs)), data = dv,
            family = binomial)
  se_int <- sqrt(diag(vcov(m1)))[grep("^W:g", names(coef(m1)))]
  power_rows[[v]] <- data.frame(
    variable = unname(check_vars[v]),
    mde_ror = exp((1.96 + 0.84) * se_int))
}
tab_a <- do.call(rbind, rows_a)
write.csv(tab_a, "TableS1_cutoffs.csv", row.names = FALSE)
print(tab_a, row.names = FALSE)

# Figure 3: OR curves (top) and Causal Forest effects by decile (bottom)
cut_lines <- rbind(
  data.frame(variable = unname(check_vars),
             x = sapply(names(check_vars), function(v) median(dv[[v]])),
             cutoff = "Median (Table 3)"),
  data.frame(variable = unname(check_vars[!is.na(dd_cut)]),
             x = dd_cut[!is.na(dd_cut)], cutoff = "Data-driven"),
  data.frame(variable = "Medications", x = 10,
             cutoff = "Literature (\u2265 10)"))
cut_lines <- rbind(transform(cut_lines, panel = "A. Adjusted odds ratio"),
                   transform(cut_lines, panel = "B. Risk difference (pp)"))

curves$panel <- "A. Adjusted odds ratio"; curves$ref <- 1
bins$panel   <- "B. Risk difference (pp)"; bins$ref  <- 0

p3 <- ggplot() +
  geom_hline(data = rbind(curves[1, c("panel", "ref")],
                          bins[1, c("panel", "ref")]),
             aes(yintercept = ref), linetype = "dashed", colour = "grey50") +
  geom_ribbon(data = curves, aes(x = x, ymin = lo, ymax = hi),
              fill = "#0072B2", alpha = 0.2) +
  geom_line(data = curves, aes(x = x, y = est), colour = "#0072B2") +
  geom_errorbar(data = bins, aes(x = x, ymin = est - 1.96 * se,
                                 ymax = est + 1.96 * se, colour = type),
                width = 0, na.rm = TRUE) +
  geom_point(data = bins, aes(x = x, y = est, colour = type), size = 1.6) +
  geom_line(data = bins, aes(x = x, y = est, colour = type)) +
  geom_vline(data = cut_lines, aes(xintercept = x, linetype = cutoff),
             colour = "grey30") +
  scale_colour_manual(values = c("#D55E00", "#009E73")) +
  scale_linetype_manual(values = c("dotted", "dotdash", "longdash")) +
  facet_grid(panel ~ variable, scales = "free") +
  labs(title = "HbA1c association along lab tests and medications",
       x = "Value of the variable", y = NULL, colour = NULL, linetype = NULL,
       caption = paste0(
         "Validation set, n = ", format(sum(val), big.mark = ","), ". ",
         "A: adjusted OR of 30-day readmission (HbA1c measured vs not) from ",
         "logistic regression with a natural\nspline interaction (3 df), ",
         "95% CI shaded. B: within deciles of the variable, mean doubly ",
         "robust score (observed, 95% CI)\nand mean effect predicted by the ",
         "discovery-set Causal Forest. Vertical lines: candidate cutoffs. ",
         "OR < 1 or effect < 0 = lower\nreadmission with HbA1c measurement.")) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "top", legend.box = "vertical",
        plot.caption = element_text(hjust = 0),
        plot.caption.position = "plot")
save_fig(p3, "Fig3", width = 7.5, height = 6.5)

# =============================================================
# PART B. Why the subgroup results are weak (feedback 3)
# =============================================================
rows_b <- list()
add_b <- function(check, result, meaning) {
  rows_b[[length(rows_b) + 1]] <<- data.frame(Check = check,
                                              Result = result,
                                              Meaning = meaning)
}

# B1. How large is the heterogeneity?
# Spread of predicted individual effects vs the uncertainty of the average
tau_d <- predict(cf_disc)$predictions                 # out-of-bag
ate_d <- average_treatment_effect(cf_disc)
cal_v <- test_calibration(cf_val)
add_b("B1. Spread of predicted individual effects (discovery, %p)",
      sprintf("SD %.2f; 10th-90th percentile %.2f to %.2f",
              100 * sd(tau_d), 100 * quantile(tau_d, 0.1),
              100 * quantile(tau_d, 0.9)),
      sprintf("Compare with the standard error of the average effect (%.2f%%p)",
              100 * ate_d[["std.err"]]))
add_b("B1. Calibration test in the validation set (differential)",
      sprintf("%.2f (one-sided P = %s)",
              cal_v["differential.forest.prediction", "Estimate"],
              fmt_p(cal_v["differential.forest.prediction", "Pr(>t)"])),
      "Coefficient near 0 or P > 0.05: little detectable heterogeneity")

# B2. Power: smallest interaction detectable with the median split
pw <- do.call(rbind, power_rows)
for (i in seq_len(nrow(pw))) {
  add_b(paste0("B2. Detectable ratio of ORs, ", pw$variable[i],
               " (median split)"),
        sprintf("%.2f", pw$mde_ror[i]),
        "Ratio of the two subgroup ORs needed for 80% power at alpha 0.05")
}

# B3. Does split-frequency importance favour continuous variables?
# Two pure-noise variables are added: a continuous one (random 1-100) and a
# binary one. Neither can truly modify the effect.
set.seed(2026)
df$noise_cont <- sample(1:100, nrow(df), replace = TRUE)
df$noise_bin  <- factor(sample(0:1, nrow(df), replace = TRUE))
mm_n <- make_mm(df, c(cov_vars, "noise_cont", "noise_bin"))
cf_n <- causal_forest(mm_n$X[disc, ], Y[disc], W[disc],
                      num.trees = n_trees, seed = 2026)
vi_n <- importance(cf_n, mm_n$var)
rank_n <- match(c("noise_cont", "noise_bin"), names(vi_n))
add_b("B3. Importance rank of pure-noise variables (of 19)",
      sprintf("Random 1-100: rank %d; random 0/1: rank %d",
              rank_n[1], rank_n[2]),
      "A high rank for random noise shows the bias toward continuous variables")

vi_df <- data.frame(variable = names(vi_n), importance = as.numeric(vi_n))
vi_df$label <- factor(labels[vi_df$variable],
                      levels = rev(labels[vi_df$variable]))
vi_df$type  <- ifelse(grepl("^noise", vi_df$variable), "Random noise",
               ifelse(vi_df$variable %in% c("time_in_hospital",
                        "num_lab_procedures", "num_procedures",
                        "num_medications", "number_diagnoses",
                        "number_outpatient", "number_emergency",
                        "number_inpatient"), "Continuous", "Categorical"))
p_n <- ggplot(vi_df, aes(x = importance, y = label, fill = type)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = c("Categorical" = "#0072B2",
                               "Continuous" = "#56B4E9",
                               "Random noise" = "#D55E00")) +
  labs(title = "Variable importance with two random-noise variables added",
       x = "Variable importance (weighted split frequency)", y = NULL,
       fill = NULL,
       caption = paste0("Discovery set, n = ", format(sum(disc), big.mark = ","),
                        "; ", n_trees, " trees. Noise variables are random ",
                        "and cannot modify the effect of HbA1c measurement.")) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "top", plot.caption = element_text(hjust = 0),
        plot.caption.position = "plot")
save_fig(p_n, "S3_Fig", width = 6.5, height = 4.8)

# B4. Remove variables that may reflect care after the HbA1c result
vars_x <- setdiff(cov_vars, names(check_vars))
mm_x   <- make_mm(df, vars_x)
cf_xd  <- causal_forest(mm_x$X[disc, ], Y[disc], W[disc],
                        num.trees = n_trees, seed = 2026)
cf_xv  <- causal_forest(mm_x$X[val, ], Y[val], W[val],
                        num.trees = n_trees, seed = 2026)
vi_x   <- importance(cf_xd, mm_x$var)
cal_x  <- test_calibration(cf_xd)
rate_x <- rank_average_treatment_effect(
            cf_xv, predict(cf_xd, mm_x$X[val, ])$predictions,
            target = "AUTOC")
add_b("B4. Without lab tests and medications: top 3 variables",
      paste(labels[names(vi_x)[1:3]], collapse = ", "),
      "Which variables lead once the two post-admission counts are removed")
add_b("B4. Without lab tests and medications: calibration / RATE",
      sprintf("Differential %.2f (P = %s); RATE %.2f%%p (P = %s)",
              cal_x["differential.forest.prediction", "Estimate"],
              fmt_p(cal_x["differential.forest.prediction", "Pr(>t)"]),
              100 * rate_x$estimate,
              fmt_p(2 * pnorm(-abs(rate_x$estimate / rate_x$std.err)))),
      sprintf("Compare with the main analysis (%.2f, P = %s; %.2f%%p, P = %s)",
              res$calib["differential.forest.prediction", "Estimate"],
              fmt_p(res$calib["differential.forest.prediction", "Pr(>t)"]),
              100 * res$rate$estimate,
              fmt_p(2 * pnorm(-abs(res$rate$estimate / res$rate$std.err)))))

# B5. Importance with inference: best linear projection of the effect on
# each continuous variable (standardized), validation set
num_vars <- c("time_in_hospital", "num_lab_procedures", "num_procedures",
              "num_medications", "number_diagnoses", "number_outpatient",
              "number_emergency", "number_inpatient")
A   <- scale(as.matrix(dv[, num_vars]))
blp <- best_linear_projection(cf_val, A = A)
for (j in seq_along(num_vars)) {
  add_b(paste0("B5. Linear effect modification per SD: ",
               labels[num_vars[j]]),
        sprintf("%.2f%%p (P = %s)", 100 * blp[j + 1, 1],
                fmt_p(blp[j + 1, 4])),
        "Change in the risk difference per 1 SD, other variables held fixed")
}

tab_b <- do.call(rbind, rows_b)
write.csv(tab_b, "TableS2_heterogeneity_checks.csv", row.names = FALSE)
print(tab_b, row.names = FALSE)

# Word tables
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
tab_a_out <- tab_a
tab_a_out$Variable[duplicated(tab_a_out$Variable)] <- ""
names(tab_a_out) <- c("Variable", "Cutoff", "Groups (n)",
                      "Adjusted OR (95% CI) by group", "P interaction")
save_as_docx(make_ft(
  tab_a_out,
  paste("Table S1. Interaction of HbA1c measurement with lab tests and",
        "medications under different cutoffs (validation set)"),
  paste0("Validation set, n = ", format(sum(val), big.mark = ","), ". ",
         "ORs compare HbA1c measured vs not within each group, adjusted for ",
         "all other covariates. P interaction: likelihood ratio test. ",
         "Data-driven cutoff: one-split regression tree on discovery-set ",
         "doubly robust scores (validation set not used). Literature cutoffs ",
         "for medications: polypharmacy (>= 5) and hyperpolypharmacy (>= 10) ",
         "(Masnoon et al., 2017); no accepted cutoff exists for lab tests. ",
         "Risk-difference row: best linear projection of the Causal Forest ",
         "effect on the variable."),
  c(0.9, 1.7, 1.9, 2.2, 0.7)), path = "S1_Table.docx")

save_as_docx(make_ft(
  tab_b, "Table S2. Additional checks on the weak data-driven heterogeneity",
  paste0("Discovery set n = ", format(sum(disc), big.mark = ","),
         "; validation set n = ", format(sum(val), big.mark = ","), ". ",
         "Effects are risk differences in percentage points (%p). ",
         "B3 adds two random variables to the discovery-set forest. ",
         "B4 refits the main analysis without lab tests and medications."),
  c(2.3, 2.0, 3.1)), path = "S2_Table.docx")
