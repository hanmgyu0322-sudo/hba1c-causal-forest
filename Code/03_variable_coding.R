# 03_variable_coding.R
# Recode variables for analysis and Table 1 (rules: Codebook_for_inputdata/codebook_variables.csv)
# Input : analysis_sample.rds (from 02)
# Output: analysis_coded.rds

df <- readRDS("analysis_sample.rds")

# Outcome: 30-day readmission (1 = readmitted within 30 days)
df$readmit30 <- ifelse(df$readmitted == "<30", 1L, 0L)

# Exposure: HbA1c measured during the encounter ("None" = not measured)
df$a1c_measured <- factor(ifelse(df$A1Cresult == "None",
                                 "Not measured", "Measured"),
                          levels = c("Measured", "Not measured"))
df$a1c_cat <- factor(df$A1Cresult,
                     levels = c("None", "Norm", ">7", ">8"),
                     labels = c("Not measured", "Normal (<7%)",
                                "7-8%", ">8%"))

# Demographics
age_map <- c("[0-10)" = "<40", "[10-20)" = "<40", "[20-30)" = "<40",
             "[30-40)" = "<40", "[40-50)" = "40-59", "[50-60)" = "40-59",
             "[60-70)" = "60-79", "[70-80)" = "60-79",
             "[80-90)" = ">=80", "[90-100)" = ">=80")
df$age_group <- factor(age_map[df$age],
                       levels = c("<40", "40-59", "60-79", ">=80"))

df$sex <- factor(df$gender, levels = c("Female", "Male"))

# Race: missing kept as "Unknown"; Asian, Hispanic, Other -> "Other"
df$race_group <- ifelse(is.na(df$race), "Unknown",
                 ifelse(df$race == "Caucasian", "Caucasian",
                 ifelse(df$race == "AfricanAmerican", "African American",
                        "Other")))
df$race_group <- factor(df$race_group,
                        levels = c("Caucasian", "African American",
                                   "Other", "Unknown"))

# Admission and discharge (codes from IDS_mapping.csv)
df$adm_type <- ifelse(df$admission_type_id == 1, "Emergency",
               ifelse(df$admission_type_id == 2, "Urgent",
               ifelse(df$admission_type_id == 3, "Elective",
                      "Other/Unknown")))
df$adm_type <- factor(df$adm_type,
                      levels = c("Emergency", "Urgent", "Elective",
                                 "Other/Unknown"))

df$adm_source <- ifelse(df$admission_source_id == 7, "Emergency room",
                 ifelse(df$admission_source_id %in% c(1, 2, 3), "Referral",
                 ifelse(df$admission_source_id %in%
                          c(4, 5, 6, 10, 18, 22, 25, 26), "Transfer",
                        "Other/Unknown")))
df$adm_source <- factor(df$adm_source,
                        levels = c("Emergency room", "Referral",
                                   "Transfer", "Other/Unknown"))

transfer_codes <- c(2, 3, 4, 5, 15, 16, 17, 22, 23, 24, 27, 28, 29, 30)
df$discharge <- ifelse(df$discharge_disposition_id == 1, "Home",
                ifelse(df$discharge_disposition_id == 6,
                       "Home with home health service",
                ifelse(df$discharge_disposition_id %in% transfer_codes,
                       "Transferred to another facility",
                       "Other/Unknown")))
df$discharge <- factor(df$discharge,
                       levels = c("Home", "Home with home health service",
                                  "Transferred to another facility",
                                  "Other/Unknown"))

# Admitting physician specialty: missing kept as "Missing"
spec <- df$medical_specialty
df$specialty <- ifelse(is.na(spec), "Missing",
                ifelse(spec == "InternalMedicine", "Internal medicine",
                ifelse(spec == "Family/GeneralPractice",
                       "Family/general practice",
                ifelse(spec == "Emergency/Trauma", "Emergency/trauma",
                ifelse(spec == "Cardiology", "Cardiology",
                ifelse(grepl("^Surgery|Surgeon", spec), "Surgery",
                       "Other"))))))
df$specialty <- factor(df$specialty,
                       levels = c("Internal medicine",
                                  "Family/general practice",
                                  "Emergency/trauma", "Cardiology",
                                  "Surgery", "Other", "Missing"))

# Primary diagnosis: ICD-9 -> 9 groups (Strack et al., 2014)
# V/E codes and missing codes go to "Other"
icd9_group <- function(code) {
  out <- rep("Other", length(code))
  num <- suppressWarnings(as.numeric(code))
  out[(num >= 390 & num <= 459) | floor(num) == 785] <- "Circulatory"
  out[(num >= 460 & num <= 519) | floor(num) == 786] <- "Respiratory"
  out[(num >= 520 & num <= 579) | floor(num) == 787] <- "Digestive"
  out[floor(num) == 250]                              <- "Diabetes"
  out[num >= 800 & num <= 999]                        <- "Injury"
  out[num >= 710 & num <= 739]                        <- "Musculoskeletal"
  out[(num >= 580 & num <= 629) | floor(num) == 788] <- "Genitourinary"
  out[num >= 140 & num <= 239]                        <- "Neoplasms"
  out[is.na(code)] <- "Other"
  factor(out, levels = c("Circulatory", "Respiratory", "Digestive",
                         "Diabetes", "Injury", "Musculoskeletal",
                         "Genitourinary", "Neoplasms", "Other"))
}
df$diag1_group <- icd9_group(df$diag_1)

# Healthcare use in the preceding year (>= 1 visit)
yes_no <- function(x) factor(ifelse(x >= 1, "Yes", "No"),
                             levels = c("No", "Yes"))
df$prior_outpatient <- yes_no(df$number_outpatient)
df$prior_emergency  <- yes_no(df$number_emergency)
df$prior_inpatient  <- yes_no(df$number_inpatient)

# Glucose test and diabetes medication
df$glu_cat <- factor(df$max_glu_serum,
                     levels = c("None", "Norm", ">200", ">300"),
                     labels = c("Not measured", "Normal", ">200 mg/dL",
                                ">300 mg/dL"))
df$diabetes_med <- factor(df$diabetesMed, levels = c("No", "Yes"))
df$med_change   <- factor(ifelse(df$change == "Ch", "Yes", "No"),
                          levels = c("No", "Yes"))
df$insulin_use  <- factor(ifelse(df$insulin == "No", "No", "Yes"),
                          levels = c("No", "Yes"))

# Not used: weight (97% missing), payer_code, diag_2, diag_3

# Check that no missing values remain in the coded variables
coded_vars <- c("readmit30", "a1c_measured", "a1c_cat", "age_group", "sex",
                "race_group", "adm_type", "adm_source", "discharge",
                "specialty", "diag1_group", "prior_outpatient",
                "prior_emergency", "prior_inpatient", "glu_cat",
                "diabetes_med", "med_change", "insulin_use",
                "time_in_hospital", "num_lab_procedures", "num_procedures",
                "num_medications", "number_diagnoses")
print(colSums(is.na(df[, coded_vars])))

for (v in coded_vars[sapply(df[, coded_vars], is.factor)]) {
  cat("\n--", v, "--\n"); print(table(df[[v]], useNA = "ifany"))
}

saveRDS(df, "analysis_coded.rds")
