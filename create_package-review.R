files <- c("README.md",
           "run_sims.R",
           "process_main_results.R",
           list.files("aux_functions", pattern = "\\.R$", full.names = TRUE),
           list.files("methods", pattern = "\\.R$", full.names = TRUE),
           list.files("sim_functions", pattern = "\\.R$", full.names = TRUE),
           list.files("summaries", pattern = "\\.R$", full.names = TRUE),
           list.files("verification", pattern = "\\.R$", full.names = TRUE)
)
# Exclude scratch/check files if still present
files <- files[!grepl("check_", files)]
cat(paste0("\n\n", strrep("=", 80), "\n",files,"\n", strrep("=", 80), "\n",
           vapply(files, function(f) paste(readLines(f, warn = FALSE), collapse = "\n"), character(1)),
           collapse = "\n"),
    file = "package-review.txt"
)