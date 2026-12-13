# ==============================================================================
# Liem 2018 CKD-Only (N = 868) Audit & IPDfromKM Reconstruction Reference
# Study Authors: Negin Sane, Maziar Afshar, Yousef Moradi
# Code Author:   Maziar Afshar (maziar.afshar@yahoo.com)
# 1. Re-verifies fixed-effect pooling of Fig. 3C adjusted HRs across CKD strata
# 2. Documents exact Fig. 2b-2d Kaplan-Meier IPDfromKM parameters & outputs
# ==============================================================================
suppressPackageStartupMessages({
  library(metafor)
})

# Part 1: Verify Fig. 3C pooled CKD-only High-vs-Low HR (>=50 vs <50 ng/L)
fig3c <- read.csv("data/liem_ckd_fig3c_pooled.csv", stringsAsFactors = FALSE)
cat("=== Liem 2018 Fig. 3C Digitized CKD Strata (N = 868) ===\n")
print(fig3c[, c("stratum", "hr", "lower_ci", "upper_ci", "yi", "sei")])

fe <- rma(yi = yi, sei = sei, data = fig3c, method = "FE")
re <- rma(yi = yi, sei = sei, data = fig3c, method = "REML")
cat(sprintf("\nPooled FE   (N=868): HR = %.4f (%.4f - %.4f), I2 = %.2f%%, Qp = %.4f\n",
            exp(fe$beta), exp(fe$ci.lb), exp(fe$ci.ub), fe$I2, fe$QEp))
cat(sprintf("Pooled REML (N=868): HR = %.4f (%.4f - %.4f)\n",
            exp(re$beta), exp(re$ci.lb), exp(re$ci.ub)))

# Part 2: Verify Fig. 2b-2d IPDfromKM reconstructed 4-tier Cox HRs
ipd_res <- read.csv("data/liem_ckd_ipd_results.csv", stringsAsFactors = FALSE)
cat("\n=== Liem 2018 Fig. 2b-2d Reconstructed IPD Results (2-yr KM vs 1-yr Table 3) ===\n")
print(ipd_res)
stopifnot(sum(ipd_res$participants) == 868)
