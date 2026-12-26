# Run from the repository root: Rscript run_all.R
options(stringsAsFactors=FALSE)
set.seed(123)
dir.create("results", showWarnings=FALSE)
source("scripts/01_single_nucleus.R")
writeLines(capture.output(sessionInfo()), "results/session_info.txt")
