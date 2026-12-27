# Entry scripts locate this file using their own path.
single_thread <- function() {
  Sys.setenv(OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
             VECLIB_MAXIMUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
}
single_thread()
for (f in c("00_paths.R", "01_data_utils.R", "02_cv_utils.R", "03_dsen_utils.R"))
  source(file.path(code_dir, "lib", f))
for (f in c("protocol.R", "model.R", "comparators.R", "fold.R", "checkpoint.R", "report.R", "driver.R"))
  source(file.path(code_dir, f))
