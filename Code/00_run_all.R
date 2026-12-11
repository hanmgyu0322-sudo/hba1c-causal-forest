# 00_run_all.R
# Reproduces every table and figure of the manuscript in one run.
#
# How to run
#   1. Set the working directory to the project folder, i.e. the folder that
#      contains Code/, Input_data/ and Output/
#      (RStudio: Session > Set Working Directory > Choose Directory)
#   2. source("Code/00_run_all.R")
#
# All intermediate files (.rds) and results (tables, figures) are written to
# Output/. Steps 05, 07, 08 and 09 fit many Causal Forests and take the longest.
# Required packages: grf, ggplot2, flextable, rpart, splines (see README.md)

scripts <- c("01_data_inspection.R",
             "02_analysis_sample.R",
             "03_variable_coding.R",
             "04_table1.R",
             "05_main_analysis.R",
             "06_strack_and_final_outputs.R",
             "07_sensitivity.R",
             "08_cutoff_and_heterogeneity.R",
             "09_evalue_and_semisynthetic.R")

stopifnot("Run from the project folder (Code/ not found)" = dir.exists("Code"),
          "Input_data/diabetic_data.csv not found" =
            file.exists("Input_data/diabetic_data.csv"))
dir.create("Output", showWarnings = FALSE)

project_dir <- getwd()
setwd("Output")
run_log <- data.frame(script = scripts, minutes = NA_real_)

tryCatch({
  for (i in seq_along(scripts)) {
    cat("\n========== ", scripts[i], " ==========\n", sep = "")
    t0 <- Sys.time()
    # Each script runs in its own environment and reads its inputs from
    # files, so a script can also be run alone (working directory = Output/)
    source(file.path("..", "Code", scripts[i]), local = new.env())
    run_log$minutes[i] <- round(as.numeric(difftime(Sys.time(), t0,
                                                units = "mins")), 1)
  }
  print(run_log, row.names = FALSE)
  writeLines(c(paste("Run finished:", format(Sys.time())), "",
               capture.output(print(run_log, row.names = FALSE)), "",
               capture.output(sessionInfo())),
             "sessionInfo.txt")
  cat("\nDone. Results and sessionInfo.txt are in Output/\n")
}, finally = setwd(project_dir))   # always return to the project folder
