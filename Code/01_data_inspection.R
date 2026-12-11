# 01. Data inspection
# Reads the raw UCI file and prints its basic structure.
# No file is saved; this step only checks the input before 02.
#
# Working directory: Output/ (set by 00_run_all.R)
# Input: ../Input_data/diabetic_data.csv

input_dir <- "../Input_data"

raw <- read.csv(file.path(input_dir, "diabetic_data.csv"),
                na.strings = "?", stringsAsFactors = FALSE)

# Size: 101,766 encounters and 50 variables expected
cat("Rows:", nrow(raw), " Columns:", ncol(raw), "\n")
cat("Unique patients:", length(unique(raw$patient_nbr)), "\n\n")
print(head(raw, 3))

# Missing values ('?' in the raw file) by variable, largest first
miss <- colSums(is.na(raw))
miss <- miss[miss > 0]
cat("\nMissing values by variable (%):\n")
print(round(100 * sort(miss, decreasing = TRUE) / nrow(raw), 1))

# Outcome and treatment as recorded in the raw file
# 'None' in A1Cresult means the test was not done (not missing)
cat("\nreadmitted:\n");  print(table(raw$readmitted, useNA = "ifany"))
cat("\nA1Cresult:\n");   print(table(raw$A1Cresult, useNA = "ifany"))
cat("\ndischarge_disposition_id:\n")
print(table(raw$discharge_disposition_id, useNA = "ifany"))

rm(raw, miss)
