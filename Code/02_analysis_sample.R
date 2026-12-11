# 02_analysis_sample.R
# Define the final analysis sample and record exclusions at each step
# Working directory: Output/ (set by 00_run_all.R)
# Input : ../Input_data/diabetic_data.csv
# Output: analysis_sample.rds, exclusion_flow.csv

# "?" = missing; "None" = test not performed (kept as a value)
df <- read.csv(file.path("../Input_data", "diabetic_data.csv"), na.strings = "?",
               stringsAsFactors = FALSE)

flow <- data.frame(step = "All encounters", n_excluded = NA,
                   n_remaining = nrow(df))
add_step <- function(flow, step, before, after) {
  rbind(flow, data.frame(step = step, n_excluded = before - after,
                         n_remaining = after))
}

# Step 1. Keep the first encounter per patient (smallest encounter_id)
n0 <- nrow(df)
df <- df[order(df$patient_nbr, df$encounter_id), ]
df <- df[!duplicated(df$patient_nbr), ]
flow <- add_step(flow, "Step 1: Keep first encounter per patient",
                 n0, nrow(df))

# Step 2. Exclude death (11, 19, 20, 21) and hospice (13, 14)
n0 <- nrow(df)
df <- df[!(df$discharge_disposition_id %in% c(11, 13, 14, 19, 20, 21)), ]
flow <- add_step(flow, "Step 2: Exclude discharge to hospice or death",
                 n0, nrow(df))

# Step 3. Exclude unknown/invalid gender
n0 <- nrow(df)
df <- df[df$gender %in% c("Female", "Male"), ]
flow <- add_step(flow, "Step 3: Exclude unknown/invalid gender",
                 n0, nrow(df))

print(flow, row.names = FALSE)

# Exposure and outcome distribution in the final sample
cat("\nFinal analysis sample:", nrow(df), "patients\n")
print(table(HbA1c_measured = df$A1Cresult != "None"))
print(table(Readmit_30d = df$readmitted == "<30"))

saveRDS(df, "analysis_sample.rds")
write.csv(flow, "exclusion_flow.csv", row.names = FALSE)
