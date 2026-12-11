# 04_table1.R
# Table 1: Patient characteristics by HbA1c measurement
# Input : analysis_coded.rds (from 03)
# Output: Table1.csv, Table1.docx

# install.packages("flextable")   # run once
library(flextable)

source("../Code/plos_style.R", local = TRUE)   # PLOS ONE table/figure formatting
df <- readRDS("analysis_coded.rds")
g1 <- df$a1c_measured == "Measured"
g0 <- df$a1c_measured == "Not measured"

# Summary formats (denominator = column total)
fmt_n_pct <- function(x, level) {
  n <- sum(x == level)
  sprintf("%s (%.1f)", format(n, big.mark = ","), 100 * n / length(x))
}
fmt_med_iqr <- function(x) {
  q <- quantile(x, c(0.5, 0.25, 0.75))
  sprintf("%g [%g, %g]", q[1], q[2], q[3])
}

# Standardized mean difference
smd_cont <- function(x1, x0) {
  abs(mean(x1) - mean(x0)) / sqrt((var(x1) + var(x0)) / 2)
}
# Categorical SMD for 2+ levels (Yang & Dalton, 2012)
smd_cat <- function(x1, x0) {
  lv <- levels(factor(c(as.character(x1), as.character(x0))))
  p1 <- as.numeric(table(factor(x1, levels = lv)) / length(x1))[-1]
  p0 <- as.numeric(table(factor(x0, levels = lv)) / length(x0))[-1]
  k  <- length(p1)
  S  <- matrix(0, k, k)
  for (i in 1:k) for (j in 1:k) {
    S[i, j] <- if (i == j) (p1[i] * (1 - p1[i]) + p0[i] * (1 - p0[i])) / 2
               else -(p1[i] * p1[j] + p0[i] * p0[j]) / 2
  }
  d <- p1 - p0
  sqrt(as.numeric(t(d) %*% solve(S) %*% d))
}

# Row builders
rows <- list()
add_header <- function(label) {
  rows[[length(rows) + 1]] <<- c(label, "", "", "", "")
}
add_cat <- function(var, label) {               # one row per level
  x <- df[[var]]
  rows[[length(rows) + 1]] <<- c(label, "", "", "",
                                 sprintf("%.2f", smd_cat(x[g1], x[g0])))
  for (lv in levels(x)) {
    rows[[length(rows) + 1]] <<- c(paste0("    ", lv), fmt_n_pct(x, lv),
                                   fmt_n_pct(x[g1], lv),
                                   fmt_n_pct(x[g0], lv), "")
  }
}
add_binary <- function(var, label, level = "Yes") {   # single row
  x <- df[[var]]
  rows[[length(rows) + 1]] <<- c(label, fmt_n_pct(x, level),
                                 fmt_n_pct(x[g1], level),
                                 fmt_n_pct(x[g0], level),
                                 sprintf("%.2f", smd_cat(x[g1], x[g0])))
}
add_cont <- function(var, label) {
  x <- df[[var]]
  rows[[length(rows) + 1]] <<- c(label, fmt_med_iqr(x),
                                 fmt_med_iqr(x[g1]), fmt_med_iqr(x[g0]),
                                 sprintf("%.2f", smd_cont(x[g1], x[g0])))
}

# Build Table 1
add_header("Demographics")
add_cat("age_group", "Age group (years), n (%)")
add_binary("sex", "Female, n (%)", level = "Female")
add_cat("race_group", "Race, n (%)")

add_header("Admission characteristics")
add_cat("adm_type", "Admission type, n (%)")
add_cat("adm_source", "Admission source, n (%)")
add_cat("specialty", "Admitting physician specialty, n (%)")
add_cont("time_in_hospital", "Length of stay (days), median [IQR]")
add_cat("discharge", "Discharge disposition, n (%)")

add_header("Clinical characteristics")
add_cat("diag1_group", "Primary diagnosis, n (%)")
add_cont("number_diagnoses", "Number of diagnoses, median [IQR]")
add_cont("num_lab_procedures", "Number of lab tests, median [IQR]")
add_cont("num_procedures", "Number of procedures, median [IQR]")
add_cont("num_medications", "Number of medications, median [IQR]")
add_cat("glu_cat", "Serum glucose test, n (%)")

add_header("Healthcare use in the preceding year")
add_binary("prior_outpatient", ">=1 outpatient visit, n (%)")
add_binary("prior_emergency",  ">=1 emergency visit, n (%)")
add_binary("prior_inpatient",  ">=1 inpatient admission, n (%)")

add_header("Diabetes medication during the encounter")
add_binary("diabetes_med", "Any diabetes medication prescribed, n (%)")
add_binary("insulin_use",  "Insulin prescribed, n (%)")
add_binary("med_change",   "Change in diabetes medication, n (%)")

add_header("Outcome")
df$readmit30_f <- factor(ifelse(df$readmit30 == 1, "Yes", "No"),
                         levels = c("No", "Yes"))
add_binary("readmit30_f", "Readmitted within 30 days, n (%)")

tab <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
N <- function(x) format(sum(x), big.mark = ",")
names(tab) <- c("Characteristic",
                paste0("Overall (N = ", N(rep(TRUE, nrow(df))), ")"),
                paste0("HbA1c measured (n = ", N(g1), ")"),
                paste0("HbA1c not measured (n = ", N(g0), ")"),
                "SMD")

write.csv(tab, "Table1.csv", row.names = FALSE)

# Export to Word
footnote <- paste(
  "Values are n (%) or median [interquartile range, IQR].",
  "Percentages use the column total as the denominator.",
  "Analysis sample: first encounter per patient; encounters ending in",
  "death or discharge to hospice and 3 encounters with unknown gender",
  "were excluded (101,766 encounters -> 69,970 patients).",
  "HbA1c measured = any recorded HbA1c result (normal, 7-8%, or >8%).",
  "Missing race and admitting physician specialty are shown as",
  "separate categories; missing primary diagnosis (n = 10) is included",
  "in 'Other'. Primary diagnosis groups follow ICD-9 codes as in",
  "Strack et al. (2014).",
  "Healthcare use counts visits in the year before the encounter.",
  "Medication changes may follow the HbA1c result and are shown for",
  "description only.",
  "SMD = standardized mean difference between HbA1c measured and",
  "not measured groups; SMD > 0.10 indicates a meaningful imbalance.")

header_rows <- which(tab[[2]] == "" & tab[[5]] == "")
ft <- flextable(plos_df(tab))
ft <- bold(ft, i = header_rows, j = 1)
ft <- bold(ft, part = "header")
ft <- align(ft, j = 2:5, align = "center", part = "all")
ft <- add_footer_lines(ft, plos_text(footnote))
ft <- fontsize(ft, size = 8, part = "all")
ft <- set_caption(ft, paste("Table 1. Characteristics of patients with",
                            "diabetes by HbA1c measurement during",
                            "hospitalization"))
ft <- padding(ft, padding.top = 1, padding.bottom = 1, part = "all")
ft <- width(ft, j = 1, width = 2.6)      # inches
ft <- width(ft, j = 2:4, width = 1.35)
ft <- width(ft, j = 5, width = 0.5)
ft <- set_table_properties(ft, layout = "fixed")

save_as_docx(ft, path = "Table1.docx")
print(tab, right = FALSE, row.names = FALSE)
