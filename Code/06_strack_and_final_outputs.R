# 06_strack_and_final_outputs.R
# Comparison with Strack et al. (2014) and final tables/figures
# Input : analysis_coded.rds, main_results.rds (from 05_main_analysis.R)
# Output: Table2-4 (.docx), Table2.csv, Table4.csv,
#         Figure1_importance.png, Figure2_forest.png

library(ggplot2)
library(flextable)

source("../Code/plos_style.R", local = TRUE)   # PLOS ONE table/figure formatting
df  <- readRDS("analysis_coded.rds")
res <- readRDS("main_results.rds")

fmt_p  <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
fmt_or <- function(or, lo, hi) sprintf("%.2f (%.2f, %.2f)", or, lo, hi)
n_fmt  <- function(x) format(x, big.mark = ",", trim = TRUE)

make_ft <- function(tab, caption, footnote, widths) {
  tab <- plos_df(tab); caption <- plos_text(caption)
  footnote <- plos_text(footnote)
  ft <- flextable(tab)
  ft <- bold(ft, part = "header")
  ft <- align(ft, j = 2:ncol(tab), align = "center", part = "all")
  ft <- add_footer_lines(ft, footnote)
  ft <- fontsize(ft, size = 8, part = "all")
  ft <- set_caption(ft, caption)
  for (j in seq_along(widths)) ft <- width(ft, j = j, width = widths[j])
  set_table_properties(ft, layout = "fixed")
}

# 1. Comparison with Strack et al. (2014): HbA1c x primary diagnosis
# Primary diagnosis was pre-specified (not chosen from the data),
# so it is tested in the full analysis sample
df$W <- as.integer(df$a1c_measured == "Measured")
df$Y <- df$readmit30
df$diag <- relevel(df$diag1_group, ref = "Diabetes")

covs <- c("age_group", "sex", "race_group", "adm_type", "adm_source",
          "specialty", "discharge", "glu_cat", "time_in_hospital",
          "num_lab_procedures", "num_procedures", "num_medications",
          "number_diagnoses", "number_outpatient", "number_emergency",
          "number_inpatient")
cov_f <- paste(covs, collapse = " + ")

m0 <- glm(as.formula(paste("Y ~ W + diag +", cov_f)), data = df,
          family = binomial)
m1 <- glm(as.formula(paste("Y ~ W * diag +", cov_f)), data = df,
          family = binomial)
lrt_full <- anova(m0, m1, test = "LRT")
p_int_full <- lrt_full$`Pr(>Chi)`[2]
cat("Full sample HbA1c x primary diagnosis LRT: chi-sq =",
    round(lrt_full$Deviance[2], 2), ", df =", lrt_full$Df[2],
    ", p =", fmt_p(p_int_full), "\n")

# Wald P of each diagnosis vs diabetes (interaction terms)
cf <- summary(m1)$coefficients
int_p <- function(lv) cf[paste0("W:diag", lv), "Pr(>|z|)"]

# Adjusted OR of HbA1c measurement within each diagnosis (full sample)
or_dx <- do.call(rbind, lapply(levels(df$diag1_group), function(lv) {
  d  <- df[df$diag1_group == lv, ]
  m  <- glm(as.formula(paste("Y ~ W +", cov_f)), data = d,
            family = binomial)
  b  <- unname(coef(m)["W"]); se <- sqrt(vcov(m)["W", "W"])
  data.frame(diagnosis = lv, n = nrow(d), n_measured = sum(d$W),
             rate_measured = 100 * mean(d$Y[d$W == 1]),
             rate_not = 100 * mean(d$Y[d$W == 0]),
             or = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
             p_vs_diabetes = if (lv == "Diabetes") NA else int_p(lv))
}))
print(or_dx)

# Unadjusted readmission rate by HbA1c measurement
rate_m <- 100 * mean(df$Y[df$W == 1]); rate_n <- 100 * mean(df$Y[df$W == 0])
p_chi  <- chisq.test(table(df$W, df$Y))$p.value

strack_txt <- c(
  Diabetes    = "Lower readmission with measurement (reference group)",
  Circulatory = "Differed from diabetes (P < 0.001)",
  Respiratory = "Borderline difference from diabetes (P = 0.02)")

tab4 <- data.frame(
  Comparison = c("Overall, unadjusted readmission (measured vs not)",
                 "HbA1c x primary diagnosis interaction",
                 paste0("Primary diagnosis: ", c("Diabetes", "Circulatory",
                                                 "Respiratory"))),
  Strack = c("8.7% vs 9.4% (P = 0.007)",
             "Significant; relationship depends on primary diagnosis",
             strack_txt),
  This_study = c(
    sprintf("%.1f%% vs %.1f%% (P = %s)", rate_m, rate_n, fmt_p(p_chi)),
    sprintf("chi-sq = %.2f, df = %d, P = %s", lrt_full$Deviance[2],
            lrt_full$Df[2], fmt_p(p_int_full)),
    sapply(c("Diabetes", "Circulatory", "Respiratory"), function(lv) {
      r <- or_dx[or_dx$diagnosis == lv, ]
      s <- paste0("OR ", fmt_or(r$or, r$lo, r$hi))
      if (lv != "Diabetes") s <- paste0(s, "; vs diabetes P = ",
                                        fmt_p(r$p_vs_diabetes))
      s
    })),
  stringsAsFactors = FALSE)
names(tab4) <- c("Comparison", "Strack et al. (2014)",
                 "This study (full sample)")
write.csv(tab4, "Table4.csv", row.names = FALSE)

foot4 <- paste0(
  "This study: N = ", n_fmt(nrow(df)), ", first encounter per patient. ",
  "Odds ratios (OR, 95% CI) compare HbA1c measured vs not measured ",
  "within each primary diagnosis, adjusted for all other covariates. ",
  "'vs diabetes P' tests whether the OR differs from that in the ",
  "diabetes group (Wald test of the interaction term). The overall ",
  "interaction is a likelihood ratio test over all 9 diagnosis groups. ",
  "Primary diagnosis was pre-specified, so the full sample was used. ",
  "Strack et al. used a significance level of 0.01, included HbA1c ",
  "result and medication change in the HbA1c variable, and used a ",
  "different covariate set; results are compared qualitatively.")
ft4 <- make_ft(tab4, paste("Table 4. Comparison with Strack et al. (2014):",
                           "HbA1c measurement and 30-day readmission by",
                           "primary diagnosis"),
               foot4, c(2.3, 2.4, 2.6))
save_as_docx(ft4, path = "Table4.docx")

# 2. Table 2: main results
lrt <- res$lrt; sp <- res$split
ci <- function(est, se, k = 100) sprintf("%.2f (%.2f, %.2f)", k * est,
                                         k * (est - 1.96 * se),
                                         k * (est + 1.96 * se))
pz <- function(est, se) fmt_p(2 * pnorm(-abs(est / se)))
a_d <- res$ate_disc; a_v <- res$ate_val; cal <- res$calib; rt <- res$rate
or_all <- res$or_all
p_or <- fmt_p(2 * pnorm(-abs(log(or_all["or"]) /
                             ((log(or_all["hi"]) - log(or_all["lo"])) /
                                (2 * 1.96)))))

tab2 <- data.frame(
  Analysis = c(
    "Average effect, discovery set (risk difference, %p)",
    "Average effect, validation set (risk difference, %p)",
    "Adjusted odds ratio, validation set",
    "Calibration test: mean forest prediction",
    "Calibration test: differential forest prediction",
    "RATE (AUTOC), validation set (%p)",
    paste0("Interaction test: HbA1c x ", lrt$variable)),
  Est = c(ci(a_d["estimate"], a_d["std.err"]),
          ci(a_v["estimate"], a_v["std.err"]),
          fmt_or(or_all["or"], or_all["lo"], or_all["hi"]),
          sprintf("%.2f", cal["mean.forest.prediction", "Estimate"]),
          sprintf("%.2f", cal["differential.forest.prediction", "Estimate"]),
          ci(rt$estimate, rt$std.err),
          sprintf("chi-sq = %.2f (df = %d)", lrt$chisq, lrt$df)),
  P = c(pz(a_d["estimate"], a_d["std.err"]),
        pz(a_v["estimate"], a_v["std.err"]), p_or,
        fmt_p(cal["mean.forest.prediction", "Pr(>t)"]),
        fmt_p(cal["differential.forest.prediction", "Pr(>t)"]),
        pz(rt$estimate, rt$std.err), fmt_p(lrt$p)),
  stringsAsFactors = FALSE)
names(tab2) <- c("Analysis", "Estimate (95% CI)", "P")
write.csv(tab2, "Table2.csv", row.names = FALSE)

foot2 <- paste0(
  "Discovery set n = ", n_fmt(sp$n[1]), " (", n_fmt(sp$measured[1]),
  " measured, ", n_fmt(sp$readmit30[1]), " readmitted); validation set n = ",
  n_fmt(sp$n[2]), " (", n_fmt(sp$measured[2]), " measured, ",
  n_fmt(sp$readmit30[2]), " readmitted). ",
  "Risk difference = 30-day readmission risk if HbA1c measured minus if ",
  "not measured, in percentage points (%p); negative values mean lower ",
  "risk with measurement. Average effects are doubly robust estimates ",
  "from Causal Forest (2,000 trees). Odds ratio from logistic regression ",
  "adjusted for all covariates. Calibration test: a differential forest ",
  "prediction coefficient > 0 with small P suggests heterogeneity ",
  "(one-sided P). RATE (AUTOC) tests whether patients ranked by the ",
  "discovery-set forest show different effects in the validation set. ",
  "Interaction tests are likelihood ratio tests in the validation set, ",
  "adjusted for all other covariates. Subgroup variables: top three by ",
  "variable importance plus primary diagnosis (pre-specified). ",
  "Medication variables were not adjusted for (post-treatment).")
save_as_docx(make_ft(tab2, paste("Table 2. Average and heterogeneous",
                                 "association of HbA1c measurement with",
                                 "30-day readmission"),
                     foot2, c(3.4, 2.0, 0.8)),
             path = "Table2.docx")

# 3. Table 3: subgroup odds ratios (validation set)
sg <- res$subgroup_or
tab3 <- data.frame(
  Subgroup = sg$variable, Level = sg$level, n = n_fmt(sg$n),
  Measured = n_fmt(sg$n_measured), Readmitted = n_fmt(sg$n_readmit),
  OR = ifelse(is.na(sg$or), "Not estimated", fmt_or(sg$or, sg$lo, sg$hi)),
  P_int = fmt_p(lrt$p[match(sg$variable, lrt$variable)]),
  stringsAsFactors = FALSE)
tab3$Subgroup[duplicated(tab3$Subgroup)] <- ""
tab3$P_int[tab3$Subgroup == ""] <- ""
names(tab3) <- c("Subgroup", "Level", "n", "HbA1c measured, n",
                 "Readmitted, n", "Adjusted OR (95% CI)", "P interaction")
foot3 <- paste0(
  "Validation set, n = ", n_fmt(sp$n[2]), ". OR = odds of 30-day ",
  "readmission, HbA1c measured vs not measured, from logistic regression ",
  "within each level, adjusted for all other covariates. Lab tests and ",
  "medications were split at the median. P interaction = likelihood ratio ",
  "test of HbA1c x subgroup. ORs are not estimated when a level has < 30 ",
  "measured patients or < 30 readmissions.")
save_as_docx(make_ft(tab3, paste("Table 3. Adjusted odds ratios of 30-day",
                                 "readmission for HbA1c measurement by",
                                 "subgroup"),
                     foot3, c(1.3, 1.9, 0.6, 0.8, 0.8, 1.3, 0.7)),
             path = "Table3.docx")

# 4. Figure 1: variable importance
vi <- res$importance
p_vi <- ggplot(vi, aes(x = importance, y = label)) +
  geom_col(fill = "#0072B2", width = 0.7) +
  labs(title = "Variables used most by the Causal Forest",
       x = "Variable importance (weighted split frequency)", y = NULL,
       caption = paste0(
         "Discovery set, n = ", n_fmt(sp$n[1]), "; 2,000 trees.\n",
         "Importance is summed over the dummy columns of each variable.\n",
         "Split-frequency importance favours continuous variables and ",
         "does not\nby itself show effect heterogeneity.")) +
  theme_minimal(base_size = 11) +
  theme(plot.caption = element_text(hjust = 0),
        plot.caption.position = "plot")
save_fig(p_vi, "Fig1", width = 6.5, height = 4.5)

# 5. Figure 2: subgroup forest plot (validation set)
fp <- sg[!is.na(sg$or), ]
fp$panel <- paste0(fp$variable, "\n(P int = ",
                   fmt_p(lrt$p[match(fp$variable, lrt$variable)]), ")")
fp$panel <- factor(fp$panel, levels = unique(fp$panel))
fp$row <- paste0(fp$level, " (n = ", n_fmt(fp$n), ")")
fp$row <- factor(fp$row, levels = rev(unique(fp$row)))

p_fp <- ggplot(fp, aes(x = or, y = row, colour = variable)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = unname(or_all["or"]), colour = "grey70") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25) +
  geom_point(size = 2) +
  scale_x_log10() +
  labs(title = "HbA1c measurement and 30-day readmission by subgroup",
       x = "Adjusted odds ratio (95% CI, log scale)", y = NULL,
       caption = paste0(
         "Validation set, n = ", n_fmt(sp$n[2]), ". OR < 1 = lower ",
         "readmission with HbA1c measurement.\nGrey solid line = overall ",
         "OR (", sprintf("%.2f", or_all["or"]), "). Each OR adjusted for ",
         "all other covariates.\nP int = likelihood ratio test of ",
         "HbA1c x subgroup.")) +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "none", plot.caption = element_text(hjust = 0),
        strip.text.y = element_text(angle = 0, hjust = 0))
save_fig(p_fp, "Fig2", width = 7.5, height = 0.8 + 0.28 * nrow(fp))
