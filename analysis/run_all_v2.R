# Runs the whole v2 figure pipeline (from the analysis folder).
# Produces the main version (all site-years) and, for Figures 4 and CV, also the sensitivity
# version with site means based on at least 3 observed trees ("_min3trees" files).
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  p <- tryCatch(rstudioapi::getActiveDocumentContext()$path, error = function(e) "")
  if (nzchar(p)) setwd(dirname(p))
}
run_script <- function(f) {
  message("\n==== ", f, if (exists("MIN_TREES_OVERRIDE")) paste0("  (min trees = ", MIN_TREES_OVERRIDE, ")") else "")
  tryCatch(source(f, local = new.env()), error = function(e) message("ERROR in ", f, ": ", conditionMessage(e)))
}
if (exists("MIN_TREES_OVERRIDE")) rm(MIN_TREES_OVERRIDE)
# the figures are made only if the data were built from the current run
ok <- tryCatch({ source("01_build_data_v2.R", local = new.env()); TRUE },
               error = function(e) { message("\nSTOP - 01_build_data_v2.R: ", conditionMessage(e)); FALSE })
if (!ok) stop("figures not updated (the files in figures/ and tables/ are those of the last complete build)", call. = FALSE)
for (f in c("Figure_4_v2.R", "Figure_5_v2.R", "Figure_6_v2.R", "Figure_7_v2.R",
            "Figure_8_v2.R", "Figure_CV_v2.R", "Figure_parameters_v2.R", "Figure_S8_v2.R",
            "Table_benchmark_statistical_v2.R", "Figure_skill_v2.R", "Figure_S5_levels_v2.R",
            "Table_bootstrap_v2.R",            # about 5 minutes
            "Tables_supplementary_v2.R", "Figure_S1_response_functions_v2.R")) run_script(f)
MIN_TREES_OVERRIDE <- 3
for (f in c("Figure_4_v2.R", "Figure_CV_v2.R")) run_script(f)
rm(MIN_TREES_OVERRIDE)
