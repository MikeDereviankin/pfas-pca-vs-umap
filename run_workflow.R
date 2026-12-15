# PFAS fingerprinting: imputation, normalization and PCA versus UMAP.
#   Rscript run_workflow.R      (from this folder; about 5 to 10 minutes)
#
# Step 1  R/01_impute.R     non-detects imputed with MICE inside assumed detection limits
# Step 2  R/02_normalize.R  seven transforms ranked by Shapiro-Wilk; the best one feeds PCA
# Step 3  R/03_dimred.R     PCA versus the site UMAP, scored, plus a UMAP sensitivity grid

source("R/00_setup.R")
source("R/01_impute.R")
source("R/02_normalize.R")
source("R/03_dimred.R")

t0 <- Sys.time()
d <- load_site()
log_msg(nrow(d), " samples, ", length(ANALYTES), " analytes")

imp <- run_impute(d)                                   # Step 1
fig_example_fingerprints(d, imp$conc)
nrm <- run_normalize(imp$conc)                         # Step 2
Xsp <- sqrt(closure(as.matrix(d[ANALYTES])) * 100)     # input of the site UMAP
dr  <- run_dimred(d, nrm$X, Xsp)                       # Step 3

json_safe <- function(x) {
  if (inherits(x, "table")) return(as.list(setNames(as.numeric(x), names(x))))
  if (is.data.frame(x)) return(x)
  if (is.list(x)) return(lapply(x, json_safe))
  x
}
write_json(lapply(as.list(KEY), json_safe), file.path(RES, "key_numbers.json"),
           auto_unbox = TRUE, pretty = TRUE, digits = 4, force = TRUE)
writeLines(capture.output(sessionInfo()), file.path(RES, "sessionInfo.txt"))
log_msg(sprintf("done in %.1f minutes", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
