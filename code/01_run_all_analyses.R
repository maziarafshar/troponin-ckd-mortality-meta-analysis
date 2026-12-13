# ==============================================================================
# Statistical Analysis Pipeline: Troponin T / I and Mortality in CKD
# Study Authors: Negin Sane, Maziar Afshar, Yousef Moradi
# Code Author:   Maziar Afshar (maziar.afshar@yahoo.com)
# Run from repository root:
#   Rscript code/01_run_all_analyses.R
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(metafor)
  library(meta)
  library(dosresmeta)
  library(rms)
  library(mixmeta)
})

res_dir <- "outputs"
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

master <- read.csv("data/master_study_audit.csv", stringsAsFactors = FALSE)
hl_raw <- read.csv("data/verified_high_low.csv", stringsAsFactors = FALSE)
dr_raw <- read.csv("data/verified_dose_response.csv", stringsAsFactors = FALSE)

# ==============================================================================
# SECTION 0: AUTOMATED DATA-INTEGRITY ASSERTIONS
# ==============================================================================
cat("=== SECTION 0: DATA INTEGRITY CHECKS ===\n")
stopifnot(nrow(master) == 24)
stopifnot(sum(master$ckd_n) == 15876)
stopifnot(master$ckd_n[master$study_id == "S12"] == 868)
stopifnot(nrow(hl_raw) == 36, nrow(dr_raw) == 105)
stopifnot(max(abs(hl_raw$ln - log(hl_raw$hr))) < 1e-6)
stopifnot(max(abs(hl_raw$se - (log(hl_raw$upper_ci) - log(hl_raw$lower_ci)) / 3.92)) < 1e-6)
stopifnot(max(abs(dr_raw$ln - log(dr_raw$hr))) < 1e-6)
stopifnot(max(abs(dr_raw$se - (log(dr_raw$upper_ci) - log(dr_raw$lower_ci)) / 3.92)) < 1e-6)
cat("PASS: 24 studies, N = 15,876 CKD participants, Liem N = 868, 36 HL rows, 105 DR rows.\n\n")

# Helper: Base-R exact Wald test
wald_test <- function(b, V, L) {
  w <- as.numeric(t(L %*% b) %*% solve(L %*% V %*% t(L)) %*% (L %*% b))
  df <- nrow(L)
  p <- pchisq(w, df = df, lower.tail = FALSE)
  list(chi2 = w, df = df, p = p)
}

# Clean study-level moderators onto master
master$egfr_num <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", sapply(strsplit(master$baseline_egfr, " "), `[`, 1))))
master$egfr_num[master$study_id %in% c("S01", "S12", "S19", "S22")] <- NA_real_
master$egfr_num[master$study_id == "S15"] <- NA_real_
master$hf_num <- suppressWarnings(as.numeric(sapply(strsplit(master$prevalent_hf_pct, " "), `[`, 1)))
master$cad_num <- suppressWarnings(as.numeric(sapply(strsplit(master$prevalent_cad_pct, " "), `[`, 1)))
master$female_pct <- suppressWarnings(as.numeric(master$female_pct))
master$dialysis_grp <- ifelse(grepl("Non-dialysis", master$dialysis_status), "Non-dialysis CKD",
                       ifelse(grepl("^HD|^PD|^Mixed HD", master$dialysis_status), "Dialysis (HD/PD)", "Mixed CKD/Dialysis"))
master$np_adj_any <- ifelse(grepl("^Yes", master$adjusted_for_np), "Yes", "No")

mod_cols <- master[, c("study_id", "continent_fixed", "sample_matrix", "age_years", "female_pct",
                       "followup_years", "yuan_category", "assay_manufacturer", "dialysis_grp",
                       "egfr_num", "hf_num", "cad_num", "np_adj_any")]
hl_raw$merge_id <- sub("[a-z]$", "", hl_raw$study_id)
dr_raw$merge_id <- sub("[a-z]$", "", dr_raw$study_id)
hl <- merge(hl_raw, mod_cols, by.x = "merge_id", by.y = "study_id", all.x = TRUE, sort = FALSE)
dr <- merge(dr_raw, mod_cols, by.x = "merge_id", by.y = "study_id", all.x = TRUE, sort = FALSE)

clean_mat <- function(df) {
  ifelse(grepl("^Plasma", df$sample_matrix), "Plasma",
  ifelse(df$sample_matrix == "Serum", "Serum",
  ifelse(df$sample_matrix == "Serum (T); Plasma (I)",
         ifelse(grepl("_t$", df$dataset), "Serum", "Plasma"), NA_character_)))
}
clean_mfg <- function(df) {
  ifelse(df$assay_manufacturer == "Roche; Abbott",
         ifelse(grepl("_t$", df$dataset), "Roche Diagnostics", "Abbott"),
  ifelse(df$assay_manufacturer == "Roche; Bayer",
         ifelse(grepl("_t$", df$dataset), "Roche Diagnostics", "Bayer"),
         df$assay_manufacturer))
}
hl$matrix_clean <- clean_mat(hl)
dr$matrix_clean <- clean_mat(dr)
hl$mfg_clean <- clean_mfg(hl)
dr$mfg_clean <- clean_mfg(dr)

# ==============================================================================
# SECTION 1 (BLOCK A): PAIRWISE HIGH-VS-LOW META-ANALYSES (REML) & SENSITIVITIES
# ==============================================================================
run_rma_summary <- function(df, label, ds_name, method = "REML") {
  if (nrow(df) == 0) return(NULL)
  if (nrow(df) == 1) {
    return(data.frame(
      dataset = ds_name, analysis = label, method = method, k = 1,
      total_n = sum(df$total_n, na.rm = TRUE),
      hr = df$hr[1], ci_lb = df$lower_ci[1], ci_ub = df$upper_ci[1],
      pi_lb = NA_real_, pi_ub = NA_real_,
      tau2 = NA_real_, i2 = NA_real_, q_stat = NA_real_, p_het = NA_real_,
      loo_min_hr = NA_real_, loo_max_hr = NA_real_, egger_p = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  fit <- rma(yi = ln, sei = se, data = df, method = method, slab = author_year)
  se_pi <- if (nrow(df) >= 3) sqrt(fit$tau2 + as.numeric(fit$se)^2) else NA_real_
  t_crit <- if (nrow(df) >= 3) qt(0.975, df = nrow(df) - 2) else NA_real_
  loo_vals <- if (nrow(df) >= 3) exp(leave1out(fit)$estimate) else NULL
  eg <- if (nrow(df) >= 3) tryCatch(regtest(fit, model = "lm")$pval, error = function(e) NA_real_) else NA_real_
  data.frame(
    dataset = ds_name, analysis = label, method = method, k = nrow(df),
    total_n = sum(df$total_n, na.rm = TRUE),
    hr = exp(as.numeric(fit$beta)), ci_lb = exp(fit$ci.lb), ci_ub = exp(fit$ci.ub),
    pi_lb = if (nrow(df) >= 3) exp(as.numeric(fit$beta) - t_crit * se_pi) else NA_real_,
    pi_ub = if (nrow(df) >= 3) exp(as.numeric(fit$beta) + t_crit * se_pi) else NA_real_,
    tau2 = fit$tau2, i2 = fit$I2, q_stat = fit$QE, p_het = fit$QEp,
    loo_min_hr = if (!is.null(loo_vals)) min(loo_vals, na.rm = TRUE) else NA_real_,
    loo_max_hr = if (!is.null(loo_vals)) max(loo_vals, na.rm = TRUE) else NA_real_,
    egger_p = eg, stringsAsFactors = FALSE
  )
}

hl_res_list <- list(); hl_sub_list <- list(); hl_metareg_list <- list()

for (ds in c("all_t", "cv_t", "all_i", "cv_i")) {
  sub_pri <- hl[hl$dataset == ds & hl$primary_eligible == "Yes", ]
  sub_all <- hl[hl$dataset == ds, ]

  hl_res_list[[length(hl_res_list)+1]] <- run_rma_summary(sub_pri, "Primary (Adjusted within-CKD)", ds, "REML")
  hl_res_list[[length(hl_res_list)+1]] <- run_rma_summary(sub_pri, "Primary (DL comparator)", ds, "DL")
  hl_res_list[[length(hl_res_list)+1]] <- run_rma_summary(sub_all, "All studies (incl. unadjusted/KM)", ds, "REML")
  hl_res_list[[length(hl_res_list)+1]] <- run_rma_summary(sub_pri[sub_pri$true_hs_assay == "Yes", ], "Verified IFCC hs-cTn only", ds, "REML")
  hl_res_list[[length(hl_res_list)+1]] <- run_rma_summary(sub_pri[sub_pri$chronic_stable_ckd == "Yes", ], "Chronic stable CKD/dialysis only", ds, "REML")
  hl_res_list[[length(hl_res_list)+1]] <- run_rma_summary(sub_pri[sub_pri$non_acute_setting == "Yes", ], "Excluding postoperative (Liem 2018)", ds, "REML")
  hl_res_list[[length(hl_res_list)+1]] <- run_rma_summary(sub_all[sub_all$non_overlapping_cohort == "Yes", ], "All studies excl. overlapping Cheikh Hassan", ds, "REML")
  hl_res_list[[length(hl_res_list)+1]] <- run_rma_summary(sub_pri[sub_pri$yuan_category == "In Yuan 2023", ], "Yuan-bridge: Pre-2021 studies (REML)", ds, "REML")
  hl_res_list[[length(hl_res_list)+1]] <- run_rma_summary(sub_pri[sub_pri$yuan_category == "In Yuan 2023", ], "Yuan-bridge: Pre-2021 studies (DL)", ds, "DL")
  hl_res_list[[length(hl_res_list)+1]] <- run_rma_summary(sub_pri[sub_pri$yuan_category != "In Yuan 2023", ], "Yuan-bridge: Post-2021 new studies (REML)", ds, "REML")

  if (ds == "all_t") {
    sub_np <- sub_pri
    idx_v <- which(sub_np$study_id == "S22")
    idx_w <- which(sub_np$study_id == "S25")
    if (length(idx_v) == 1) {
      sub_np$hr[idx_v] <- 2.54; sub_np$lower_ci[idx_v] <- 1.82; sub_np$upper_ci[idx_v] <- 3.54
      sub_np$ln[idx_v] <- log(2.54); sub_np$se[idx_v] <- (log(3.54) - log(1.82))/3.92
    }
    if (length(idx_w) == 1) {
      sub_np$hr[idx_w] <- 2.90; sub_np$lower_ci[idx_w] <- 2.19; sub_np$upper_ci[idx_w] <- 3.84
      sub_np$ln[idx_w] <- log(2.90); sub_np$se[idx_w] <- (log(3.84) - log(2.19))/3.92
    }
    hl_res_list[[length(hl_res_list)+1]] <- run_rma_summary(sub_np, "Using NP-adjusted Model 3 (Vasan & Wang)", ds, "REML")
    hl_res_list[[length(hl_res_list)+1]] <- run_rma_summary(sub_np[sub_np$study_id %in% c("S11","S22","S25"), ], "Strictly NP-adjusted cohorts only", ds, "REML")
  }

  for (sg_col in c("dialysis_grp", "true_hs_assay", "continent_fixed", "matrix_clean", "chronic_stable_ckd")) {
    vals <- unique(sub_pri[[sg_col]])
    vals <- vals[!is.na(vals) & vals != "" & vals != "NR"]
    if (length(vals) >= 2) {
      sub_sg <- sub_pri[!is.na(sub_pri[[sg_col]]) & sub_pri[[sg_col]] != "" & sub_pri[[sg_col]] != "NR", ]
      mod_sg <- tryCatch(rma(yi = ln, sei = se, mods = as.formula(paste("~ factor(", sg_col, ")")),
                             data = sub_sg, method = "REML"), error = function(e) NULL)
      qb_p <- if (!is.null(mod_sg)) mod_sg$QMp else NA_real_
      for (v in vals) {
        r_v <- run_rma_summary(sub_sg[sub_sg[[sg_col]] == v, ], paste0(sg_col, ": ", v), ds, "REML")
        r_v$subgroup_var <- sg_col; r_v$subgroup_level <- v; r_v$p_interaction <- qb_p
        hl_sub_list[[length(hl_sub_list)+1]] <- r_v
      }
    }
  }

  for (cov in c("age_years", "female_pct", "followup_years", "egfr_num", "hf_num", "cad_num")) {
    sub_cov <- sub_pri[!is.na(sub_pri[[cov]]), ]
    if (nrow(sub_cov) >= 4) {
      mr <- tryCatch(rma(yi = ln, sei = se, mods = as.formula(paste("~", cov)),
                         data = sub_cov, method = "REML"), error = function(e) NULL)
      if (!is.null(mr)) {
        hl_metareg_list[[length(hl_metareg_list)+1]] <- data.frame(
          dataset = ds, covariate = cov, k = nrow(sub_cov),
          beta = as.numeric(mr$beta[2]), se = mr$se[2],
          p_val = mr$pval[2], r2 = mr$R2, i2_res = mr$I2, stringsAsFactors = FALSE
        )
      }
    }
  }
}

hl_summary_df <- do.call(rbind, hl_res_list)
hl_sub_df <- do.call(rbind, hl_sub_list)
hl_mr_df <- do.call(rbind, hl_metareg_list)
write.csv(hl_summary_df, file.path(res_dir, "pairwise_primary_and_sensitivity.csv"), row.names = FALSE)
write.csv(hl_sub_df, file.path(res_dir, "pairwise_subgroups.csv"), row.names = FALSE)
write.csv(hl_mr_df, file.path(res_dir, "pairwise_metaregression.csv"), row.names = FALSE)

# ==============================================================================
# SECTION 2 (BLOCK B): 1-STAGE DOSE-RESPONSE (ML COMPARISON + REML SPLINES)
# ==============================================================================
fit_1stage_suite <- function(df, ds_label, ref_ngL, pred_ngLs, knots_probs = c(0.10, 0.50, 0.90),
                             cov_method = "gl", scale_div = 100) {
  df <- df[order(df$arm_id, df$dose_ngL), ]
  df$dose_s <- df$dose_ngL / scale_div
  k_arms <- length(unique(df$arm_id))
  n_cats <- nrow(df)

  run_drm <- function(form, est_meth) {
    tryCatch({
      if (cov_method == "diag") {
        dosresmeta(formula = form, id = arm_id, data = df, type = "ci", se = se,
                   covariance = "indep", proc = "1stage", method = est_meth, control = list(maxiter = 5000))
      } else {
        dosresmeta(formula = form, id = arm_id, data = df, type = "ci", se = se,
                   cases = deaths, n = participants, covariance = cov_method,
                   proc = "1stage", method = est_meth, control = list(maxiter = 5000))
      }
    }, error = function(e) {
      tryCatch({
        dosresmeta(formula = form, id = arm_id, data = df, type = "ci", se = se,
                   cases = deaths, n = participants, proc = "1stage", method = est_meth,
                   control = list(maxiter = 5000))
      }, error = function(e2) NULL)
    })
  }

  k_vals <- as.numeric(quantile(df$dose_s, probs = knots_probs, na.rm = TRUE))
  if (length(unique(round(k_vals, 5))) < 3) return(NULL)

  m_lin_ml    <- run_drm(ln ~ dose_s, "ml")
  m_lin_reml  <- run_drm(ln ~ dose_s, "reml")
  m_quad_ml   <- run_drm(ln ~ dose_s + I(dose_s^2), "ml")
  m_quad_reml <- run_drm(ln ~ dose_s + I(dose_s^2), "reml")
  form_rcs    <- as.formula(paste0("ln ~ rcs(dose_s, c(", paste(round(k_vals, 6), collapse=","), "))"))
  m_rcs_ml    <- run_drm(form_rcs, "ml")
  m_rcs_reml  <- run_drm(form_rcs, "reml")

  extract_fit <- function(m_ml, m_re, mod_name) {
    if (is.null(m_ml) && is.null(m_re)) {
      return(data.frame(dataset=ds_label, model=mod_name, k=k_arms, n_cat=n_cats,
                        logLik_ML=NA, AIC_ML=NA, BIC_ML=NA, p_nonlin_ML=NA, p_nonlin_REML=NA,
                        converged=FALSE, stringsAsFactors=FALSE))
    }
    p_nl_ml <- if (!is.null(m_ml) && length(coef(m_ml)) >= 2) tryCatch(wald_test(coef(m_ml), vcov(m_ml), matrix(c(0,1),1,2))$p, error = function(e) NA_real_) else NA_real_
    p_nl_re <- if (!is.null(m_re) && length(coef(m_re)) >= 2) tryCatch(wald_test(coef(m_re), vcov(m_re), matrix(c(0,1),1,2))$p, error = function(e) NA_real_) else NA_real_
    data.frame(
      dataset = ds_label, model = mod_name, k = k_arms, n_cat = n_cats,
      logLik_ML = if (!is.null(m_ml)) as.numeric(logLik(m_ml)) else NA_real_,
      AIC_ML = if (!is.null(m_ml)) AIC(m_ml) else NA_real_,
      BIC_ML = if (!is.null(m_ml)) BIC(m_ml) else NA_real_,
      p_nonlin_ML = p_nl_ml, p_nonlin_REML = p_nl_re, converged = TRUE, stringsAsFactors = FALSE
    )
  }

  fit_tab <- rbind(
    extract_fit(m_lin_ml, m_lin_reml, "Linear"),
    extract_fit(m_quad_ml, m_quad_reml, "Quadratic"),
    extract_fit(m_rcs_ml, m_rcs_reml, "RCS")
  )

  nd <- data.frame(dose_s = sort(unique(c(ref_ngL, pred_ngLs))) / scale_div)
  xref_idx <- which.min(abs(nd$dose_s * scale_div - ref_ngL))
  pred_list <- list()
  for (mname in c("Linear", "RCS")) {
    m_obj <- if (mname == "Linear") m_lin_reml else m_rcs_reml
    if (!is.null(m_obj)) {
      pr <- tryCatch(predict(m_obj, newdata = nd, xref_pos = xref_idx, expo = TRUE, order = FALSE), error = function(e) NULL)
      if (!is.null(pr) && nrow(pr) == nrow(nd)) {
        pred_list[[mname]] <- data.frame(
          dataset = ds_label, model = mname, ref_ngL = ref_ngL,
          dose_ngL = nd$dose_s * scale_div, hr = pr$pred, ci_lb = pr$ci.lb, ci_ub = pr$ci.ub,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  list(fit = fit_tab, pred = do.call(rbind, pred_list),
       m_lin_reml = m_lin_reml, m_rcs_reml = m_rcs_reml, knots_s = k_vals)
}

dr_pri_t_all <- dr[dr$dataset == "all_t" & dr$primary_eligible == "Yes", ]
dr_pri_t_cv  <- dr[dr$dataset == "cv_t"  & dr$primary_eligible == "Yes", ]
dr_pri_i_all <- dr[dr$dataset == "all_i" & dr$primary_eligible == "Yes", ]
dr_pri_i_cv  <- dr[dr$dataset == "cv_i"  & dr$primary_eligible == "Yes", ]

t_grid <- c(0, 5, 10, 14, 20, 30, 50, 100)
i_grid <- c(0, 2, 5, 10, 20, 30, 50, 100)

res_all_t <- fit_1stage_suite(dr_pri_t_all, "all_t", ref_ngL = 5, pred_ngLs = t_grid)
res_cv_t  <- fit_1stage_suite(dr_pri_t_cv,  "cv_t",  ref_ngL = 5, pred_ngLs = t_grid)
res_all_i <- fit_1stage_suite(dr_pri_i_all, "all_i", ref_ngL = 2, pred_ngLs = i_grid)
res_cv_i  <- fit_1stage_suite(dr_pri_i_cv,  "cv_i",  ref_ngL = 2, pred_ngLs = i_grid)

dr_fit_primary <- rbind(res_all_t$fit, res_cv_t$fit, res_all_i$fit, res_cv_i$fit)
dr_pred_primary <- rbind(res_all_t$pred, res_cv_t$pred, res_all_i$pred, res_cv_i$pred)

alt_preds <- list()
for (info in list(
  list(obj=res_all_t, ds="all_t", refs=c(0, 14), grid=t_grid),
  list(obj=res_cv_t,  ds="cv_t",  refs=c(0, 14), grid=t_grid),
  list(obj=res_all_i, ds="all_i", refs=c(0, 5),  grid=i_grid),
  list(obj=res_cv_i,  ds="cv_i",  refs=c(0, 5),  grid=i_grid)
)) {
  for (rf in info$refs) {
    nd <- data.frame(dose_s = sort(unique(c(rf, info$grid))) / 100)
    xref_idx <- which.min(abs(nd$dose_s * 100 - rf))
    for (mname in c("Linear", "RCS")) {
      m_obj <- if (mname == "Linear") info$obj$m_lin_reml else info$obj$m_rcs_reml
      if (!is.null(m_obj)) {
        pr <- tryCatch(predict(m_obj, newdata = nd, xref_pos = xref_idx, expo = TRUE, order = FALSE), error = function(e) NULL)
        if (!is.null(pr) && nrow(pr) == nrow(nd)) {
          alt_preds[[length(alt_preds)+1]] <- data.frame(
            dataset = info$ds, model = mname, ref_ngL = rf,
            dose_ngL = nd$dose_s * 100, hr = pr$pred, ci_lb = pr$ci.lb, ci_ub = pr$ci.ub,
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
}
dr_pred_alt <- do.call(rbind, alt_preds)

write.csv(dr_fit_primary, file.path(res_dir, "dose_response_model_fit_ML_REML.csv"), row.names = FALSE)
write.csv(rbind(dr_pred_primary, dr_pred_alt), file.path(res_dir, "dose_response_predictions.csv"), row.names = FALSE)

# Sensitivity Suite
sens_rows <- list()
add_sens <- function(df_sub, ds_nm, sens_lbl, ref_val, eval_vals, knots_p = c(0.10, 0.50, 0.90),
                     cov_m = "gl", scale_d = 100, use_xurl = FALSE) {
  if (nrow(df_sub) < 4 || length(unique(df_sub$arm_id)) < 2) return(NULL)
  if (use_xurl) {
    df_sub <- df_sub[!is.na(df_sub$dose_xURL), ]
    df_sub$dose_ngL <- df_sub$dose_xURL
  }
  out <- tryCatch(fit_1stage_suite(df_sub, ds_nm, ref_ngL = ref_val, pred_ngLs = eval_vals,
                                   knots_probs = knots_p, cov_method = cov_m, scale_div = scale_d),
                  error = function(e) NULL)
  if (is.null(out) || is.null(out$pred) || nrow(out$pred) == 0) return(NULL)
  rcs_row <- out$fit[out$fit$model == "RCS", ]
  pr_rcs <- out$pred[out$pred$model == "RCS" & out$pred$dose_ngL %in% eval_vals, ]
  pr_lin <- out$pred[out$pred$model == "Linear" & out$pred$dose_ngL %in% eval_vals, ]
  for (ev in eval_vals) {
    r1 <- pr_rcs[abs(pr_rcs$dose_ngL - ev) < 1e-6, ]
    r2 <- pr_lin[abs(pr_lin$dose_ngL - ev) < 1e-6, ]
    sens_rows[[length(sens_rows)+1]] <<- data.frame(
      dataset = ds_nm, sensitivity = sens_lbl, k = rcs_row$k, n_cat = rcs_row$n_cat,
      ref_val = ref_val, eval_val = ev,
      rcs_hr = if (nrow(r1)>0) r1$hr[1] else NA_real_,
      rcs_lb = if (nrow(r1)>0) r1$ci_lb[1] else NA_real_,
      rcs_ub = if (nrow(r1)>0) r1$ci_ub[1] else NA_real_,
      lin_hr = if (nrow(r2)>0) r2$hr[1] else NA_real_,
      lin_lb = if (nrow(r2)>0) r2$ci_lb[1] else NA_real_,
      lin_ub = if (nrow(r2)>0) r2$ci_ub[1] else NA_real_,
      p_nonlin_ML = rcs_row$p_nonlin_ML, p_nonlin_REML = rcs_row$p_nonlin_REML,
      stringsAsFactors = FALSE
    )
  }
}

add_sens(dr_pri_t_all[dr_pri_t_all$adjusted_hr == "Yes", ], "all_t", "Adjusted HRs only", 5, c(10, 20, 50))
add_sens(dr_pri_t_all[dr_pri_t_all$true_hs_assay == "Yes", ], "all_t", "Verified IFCC hs-cTnT only", 5, c(10, 20, 50))
add_sens(dr_pri_t_all[dr_pri_t_all$chronic_stable_ckd == "Yes", ], "all_t", "Chronic stable CKD/dialysis only", 5, c(10, 20, 50))
add_sens(dr_pri_t_all[dr_pri_t_all$non_acute_setting == "Yes", ], "all_t", "Excluding postoperative (Liem 2018)", 5, c(10, 20, 50))
add_sens(dr_pri_t_all[dr_pri_t_all$non_overlapping_cohort == "Yes", ], "all_t", "Excluding overlapping Cheikh Hassan", 5, c(10, 20, 50))
add_sens(dr_pri_t_all[!is.na(dr_pri_t_all$dialysis_grp) & dr_pri_t_all$dialysis_grp == "Dialysis (HD/PD)", ], "all_t", "Subgroup: Dialysis (HD/PD)", 5, c(10, 20, 50))
add_sens(dr_pri_t_all[!is.na(dr_pri_t_all$dialysis_grp) & dr_pri_t_all$dialysis_grp == "Non-dialysis CKD", ], "all_t", "Subgroup: Non-dialysis CKD", 5, c(10, 20, 50))
add_sens(dr_pri_t_all[!is.na(dr_pri_t_all$yuan_category) & dr_pri_t_all$yuan_category == "In Yuan 2023", ], "all_t", "Yuan-bridge: Pre-2021 studies", 5, c(10, 20, 50))
add_sens(dr_pri_t_all[!is.na(dr_pri_t_all$yuan_category) & dr_pri_t_all$yuan_category == "Post-2021 newly published", ], "all_t", "Yuan-bridge: Post-2021 new studies", 5, c(10, 20, 50))
add_sens(dr_pri_t_all, "all_t", "Knots 5th/50th/95th", 5, c(10, 20, 50), knots_p = c(0.05, 0.50, 0.95))
add_sens(dr_pri_t_all, "all_t", "Knots 25th/50th/75th", 5, c(10, 20, 50), knots_p = c(0.25, 0.50, 0.75))

dr_t_12 <- dr_pri_t_all; dr_t_15 <- dr_pri_t_all
for (aid in unique(dr_t_12$arm_id)) {
  idx <- which(dr_t_12$arm_id == aid)
  imax <- idx[which.max(dr_t_12$dose_ngL[idx])]
  rng <- dr_t_12$dose_range[imax]
  nums <- suppressWarnings(as.numeric(unlist(regmatches(rng, gregexpr("[0-9]+\\.?[0-9]*", rng)))))
  if (length(nums) >= 1 && (grepl(">|≥", rng) || (length(nums) >= 2 && nums[2] > 5 * nums[1]))) {
    lb <- nums[1]
    dr_t_12$dose_ngL[imax] <- lb * 1.2
    dr_t_15$dose_ngL[imax] <- lb * 1.5
  }
}
add_sens(dr_t_12, "all_t", "Open-ended top tier = 1.2x lower bound", 5, c(10, 20, 50))
add_sens(dr_t_15, "all_t", "Open-ended top tier = 1.5x lower bound", 5, c(10, 20, 50))
add_sens(dr_pri_t_all, "all_t", "Covariance: Hamling (covh)", 5, c(10, 20, 50), cov_m = "h")
add_sens(dr_pri_t_all, "all_t", "Covariance: Independence (diagonal)", 5, c(10, 20, 50), cov_m = "diag")

add_sens(dr_pri_t_cv[dr_pri_t_cv$true_hs_assay == "Yes", ], "cv_t", "Verified IFCC hs-cTnT only", 5, c(10, 20, 50))
add_sens(dr_pri_t_cv, "cv_t", "Knots 25th/50th/75th", 5, c(10, 20, 50), knots_p = c(0.25, 0.50, 0.75))

add_sens(dr_pri_i_all[dr_pri_i_all$true_hs_assay == "Yes", ], "all_i", "Verified IFCC hs-cTnI only", 2, c(5, 10, 20))
add_sens(dr_pri_i_all[dr_pri_i_all$adjusted_hr == "Yes", ], "all_i", "Adjusted HRs only (excl. age/sex-only Geerse)", 2, c(5, 10, 20))
add_sens(dr_pri_i_all[!is.na(dr_pri_i_all$dose_xURL), ], "all_i", "URL-normalized (multiples of 99th URL; ref=0.2xURL)",
         0.2, c(0.5, 1.0, 2.0, 3.0), scale_d = 1, use_xurl = TRUE)
add_sens(dr_pri_i_all, "all_i", "Knots 25th/50th/75th", 2, c(5, 10, 20), knots_p = c(0.25, 0.50, 0.75))

dr_sens_df <- do.call(rbind, sens_rows)
write.csv(dr_sens_df, file.path(res_dir, "dose_response_sensitivities.csv"), row.names = FALSE)

# ==============================================================================
# SECTION 3 (BLOCK C): 2-STAGE DOSE-RESPONSE MODERATORS (RAW P + BH FDR Q)
# ==============================================================================
run_2stage_mods <- function(df, ds_label) {
  df <- df[order(df$arm_id, df$dose_ngL), ]
  df$dose_s <- df$dose_ngL / 100
  out_list <- list()

  m_reml <- dosresmeta(ln ~ dose_s, id = arm_id, data = df, cases = deaths, n = participants, type = "ci", se = se, proc = "2stage", method = "reml")
  m_dl   <- dosresmeta(ln ~ dose_s, id = arm_id, data = df, cases = deaths, n = participants, type = "ci", se = se, proc = "2stage", method = "mm")

  fit_rma <- rma(yi = as.numeric(m_reml$bi), vi = sapply(m_reml$Si, as.numeric), method = "REML")
  fit_dl  <- rma(yi = as.numeric(m_reml$bi), vi = sapply(m_reml$Si, as.numeric), method = "DL")

  out_list[[1]] <- data.frame(
    dataset = ds_label, type = "Overall", moderator = "Overall (REML)", level = "All",
    k = nrow(m_reml$bi), hr_10 = exp(0.1 * as.numeric(fit_rma$beta)),
    ci_lb = exp(0.1 * fit_rma$ci.lb), ci_ub = exp(0.1 * fit_rma$ci.ub),
    i2 = fit_rma$I2, p_interaction = NA_real_, stringsAsFactors = FALSE
  )
  out_list[[2]] <- data.frame(
    dataset = ds_label, type = "Overall", moderator = "Overall (DL)", level = "All",
    k = nrow(m_dl$bi), hr_10 = exp(0.1 * as.numeric(fit_dl$beta)),
    ci_lb = exp(0.1 * fit_dl$ci.lb), ci_ub = exp(0.1 * fit_dl$ci.ub),
    i2 = fit_dl$I2, p_interaction = NA_real_, stringsAsFactors = FALSE
  )

  study_meta <- df %>%
    group_by(arm_id) %>%
    summarise(
      study_id = first(study_id), author_year = first(author_year),
      age_years = first(age_years), female_pct = first(female_pct),
      followup_years = first(followup_years), egfr_num = first(egfr_num),
      hf_num = first(hf_num), cad_num = first(cad_num),
      continent_fixed = first(continent_fixed), matrix_clean = first(matrix_clean),
      dialysis_grp = first(dialysis_grp), mfg_clean = first(mfg_clean),
      true_hs_assay = first(true_hs_assay), yuan_category = first(yuan_category),
      .groups = "drop"
    )
  study_meta <- study_meta[match(rownames(m_reml$bi), study_meta$arm_id), ]
  study_meta$yi <- as.numeric(m_reml$bi)
  study_meta$vi <- sapply(m_reml$Si, as.numeric)

  cont_specs <- list(
    list(var="age_years", levels=c(50, 70), lbl=c("50 y", "70 y")),
    list(var="female_pct", levels=c(30, 50), lbl=c("30%", "50%")),
    list(var="followup_years", levels=c(1, 3), lbl=c("1 y", "3 y")),
    list(var="egfr_num", levels=c(20, 60), lbl=c("eGFR 20", "eGFR 60")),
    list(var="hf_num", levels=c(10, 40), lbl=c("HF 10%", "HF 40%")),
    list(var="cad_num", levels=c(20, 50), lbl=c("CAD 20%", "CAD 50%"))
  )
  for (sp in cont_specs) {
    sub_m <- study_meta[!is.na(study_meta[[sp$var]]), ]
    if (nrow(sub_m) >= 4) {
      mr <- tryCatch(rma(yi = yi, vi = vi, mods = as.formula(paste("~", sp$var)), data = sub_m, method = "REML"), error = function(e) NULL)
      if (!is.null(mr)) {
        for (idx in 1:2) {
          pr <- predict(mr, newmods = sp$levels[idx])
          out_list[[length(out_list)+1]] <- data.frame(
            dataset = ds_label, type = "Continuous Meta-Regression", moderator = sp$var,
            level = sp$lbl[idx], k = nrow(sub_m),
            hr_10 = exp(0.1 * pr$pred), ci_lb = exp(0.1 * pr$ci.lb), ci_ub = exp(0.1 * pr$ci.ub),
            i2 = mr$I2, p_interaction = mr$QMp, stringsAsFactors = FALSE
          )
        }
      }
    }
  }

  cat_vars <- c("continent_fixed", "matrix_clean", "dialysis_grp", "true_hs_assay", "yuan_category")
  if (ds_label == "all_i") cat_vars <- c(cat_vars, "mfg_clean")
  for (cv in cat_vars) {
    sub_c <- study_meta[!is.na(study_meta[[cv]]) & study_meta[[cv]] != "" & study_meta[[cv]] != "NR", ]
    tab_c <- table(sub_c[[cv]])
    valid_lvls <- names(tab_c)[tab_c >= 2]
    all_lvls <- names(tab_c)
    p_int <- NA_real_
    if (length(valid_lvls) >= 2) {
      sub_int <- sub_c[sub_c[[cv]] %in% valid_lvls, ]
      mr_c <- tryCatch(rma(yi = yi, vi = vi, mods = as.formula(paste("~ factor(", cv, ")")), data = sub_int, method = "REML"), error = function(e) NULL)
      if (!is.null(mr_c)) p_int <- mr_c$QMp
    }
    for (lv in all_lvls) {
      sub_lv <- sub_c[sub_c[[cv]] == lv, ]
      if (nrow(sub_lv) >= 2) {
        fit_lv <- rma(yi = yi, vi = vi, data = sub_lv, method = "REML")
        out_list[[length(out_list)+1]] <- data.frame(
          dataset = ds_label, type = "Subgroup", moderator = cv, level = lv, k = nrow(sub_lv),
          hr_10 = exp(0.1 * as.numeric(fit_lv$beta)), ci_lb = exp(0.1 * fit_lv$ci.lb), ci_ub = exp(0.1 * fit_lv$ci.ub),
          i2 = fit_lv$I2, p_interaction = p_int, stringsAsFactors = FALSE
        )
      } else {
        out_list[[length(out_list)+1]] <- data.frame(
          dataset = ds_label, type = "Subgroup (k=1)", moderator = cv, level = lv, k = 1,
          hr_10 = exp(0.1 * sub_lv$yi[1]),
          ci_lb = exp(0.1 * (sub_lv$yi[1] - 1.96 * sqrt(sub_lv$vi[1]))),
          ci_ub = exp(0.1 * (sub_lv$yi[1] + 1.96 * sqrt(sub_lv$vi[1]))),
          i2 = NA_real_, p_interaction = p_int, stringsAsFactors = FALSE
        )
      }
    }
  }
  res_2s <- do.call(rbind, out_list)
  mod_p <- res_2s %>% filter(!is.na(p_interaction)) %>% group_by(moderator) %>% summarise(p = first(p_interaction), .groups="drop")
  mod_p$q_fdr <- p.adjust(mod_p$p, method = "BH")
  res_2s$q_fdr <- mod_p$q_fdr[match(res_2s$moderator, mod_p$moderator)]
  res_2s
}

mr_2s_t <- run_2stage_mods(dr_pri_t_all, "all_t")
mr_2s_i <- run_2stage_mods(dr_pri_i_all, "all_i")
write.csv(rbind(mr_2s_t, mr_2s_i), file.path(res_dir, "dose_response_2stage_moderators.csv"), row.names = FALSE)

# Jiang 2025 Influence Sensitivity Report for 2-Stage Meta-Regression
sink(file.path(res_dir, "metareg_influence_check.txt"))
for (ds in c("all_t", "all_i")) {
  sub_full <- dr[dr$dataset == ds & dr$primary_eligible == "Yes", ]
  sub_noj  <- sub_full[sub_full$study_id != "S08", ]
  cat(sprintf("\n==================== %s ====================\n", ds))
  for (lbl in c("All studies", "Excluding Jiang 2025 (S08)")) {
    d <- if (lbl == "All studies") sub_full else sub_noj
    d <- d[order(d$arm_id, d$dose_ngL), ]; d$dose_s <- d$dose_ngL / 100
    cat(sprintf("\n--- %s ---\n", lbl))
    for (cov in c("age_years", "female_pct", "followup_years")) {
      sc <- d[!is.na(d[[cov]]), ]
      m_2s <- dosresmeta(ln ~ dose_s, id = arm_id, data = sc, cases = deaths, n = participants,
                         type = "ci", se = se, proc = "2stage", method = "reml")
      smeta <- sc %>% group_by(arm_id) %>% summarise(val = first(.data[[cov]]), auth = first(author_year), .groups = "drop")
      smeta <- smeta[match(rownames(m_2s$bi), smeta$arm_id), ]
      smeta$yi <- as.numeric(m_2s$bi); smeta$vi <- sapply(m_2s$Si, as.numeric)
      fit <- rma(yi = yi, vi = vi, mods = ~ val, data = smeta, method = "REML")
      lvls <- if (cov == "age_years") c(50, 70) else if (cov == "female_pct") c(30, 50) else c(1, 3)
      pr1 <- predict(fit, newmods = lvls[1]); pr2 <- predict(fit, newmods = lvls[2])
      cat(sprintf("  %-14s (k=%2d): beta=%.4f, p=%.4f | %g->HR=%.2f (%.2f-%.2f) vs %g->HR=%.2f (%.2f-%.2f)\n",
                  cov, nrow(smeta), as.numeric(fit$beta[2]), fit$pval[2],
                  lvls[1], exp(0.1*pr1$pred), exp(0.1*pr1$ci.lb), exp(0.1*pr1$ci.ub),
                  lvls[2], exp(0.1*pr2$pred), exp(0.1*pr2$ci.lb), exp(0.1*pr2$ci.ub)))
    }
  }
}
cat("\n--- Per-study 2-stage slopes in all_t (check leverage) ---\n")
d_t <- dr[dr$dataset == "all_t" & dr$primary_eligible == "Yes", ]
d_t <- d_t[order(d_t$arm_id, d_t$dose_ngL), ]; d_t$dose_s <- d_t$dose_ngL / 100
m_t <- dosresmeta(ln ~ dose_s, id = arm_id, data = d_t, cases = deaths, n = participants, type = "ci", se = se, proc = "2stage", method = "reml")
sm <- d_t %>% group_by(arm_id) %>% summarise(author = first(author_year), age=first(age_years), fem=first(female_pct), fup=first(followup_years), .groups="drop")
sm <- sm[match(rownames(m_t$bi), sm$arm_id), ]
sm$hr_10 <- round(exp(0.1 * as.numeric(m_t$bi)), 3)
sm$se_10 <- round(0.1 * sqrt(sapply(m_t$Si, as.numeric)), 4)
print(as.data.frame(sm[order(-sm$hr_10), ]), row.names = FALSE)
sink()

# ==============================================================================
# SECTION 4 (BLOCK D): DIRECT HEAD-TO-HEAD DUAL-BIOMARKER COMPARISON
# ==============================================================================
dual_ids <- c("S08", "S10", "S20")
dual_rows <- list()
for (sid in dual_ids) {
  for (ep in c("all", "cv")) {
    ds_t <- paste0(ep, "_t"); ds_i <- paste0(ep, "_i")
    sub_t <- dr[dr$dataset == ds_t & dr$study_id == sid, ]
    sub_i <- dr[dr$dataset == ds_i & dr$study_id == sid, ]
    if (nrow(sub_t) >= 2 && nrow(sub_i) >= 2) {
      fit_one <- function(d, use_url = FALSE) {
        d <- d[order(d$dose_ngL), ]
        d$x <- if (use_url) d$dose_xURL else (d$dose_ngL / 10)
        m <- tryCatch(dosresmeta(ln ~ x, id = arm_id, data = d, cases = deaths, n = participants, type = "ci", se = se, proc = "2stage"),
                      error = function(e) NULL)
        if (is.null(m)) return(rep(NA_real_, 5))
        b <- as.numeric(coef(m)); s <- sqrt(as.numeric(vcov(m)))
        c(b, s, exp(b), exp(b - 1.96*s), exp(b + 1.96*s))
      }
      st_t10 <- fit_one(sub_t, FALSE); st_i10 <- fit_one(sub_i, FALSE)
      st_tu  <- fit_one(sub_t, TRUE);  st_iu  <- fit_one(sub_i, TRUE)
      dual_rows[[length(dual_rows)+1]] <- data.frame(
        study_id = sid, author_year = sub_t$author_year[1], endpoint = ep,
        tnt_b_10ngL = st_t10[1], tnt_se_10ngL = st_t10[2], tnt_hr_10ngL = st_t10[3], tnt_lb_10ngL = st_t10[4], tnt_ub_10ngL = st_t10[5],
        tni_b_10ngL = st_i10[1], tni_se_10ngL = st_i10[2], tni_hr_10ngL = st_i10[3], tni_lb_10ngL = st_i10[4], tni_ub_10ngL = st_i10[5],
        tnt_b_1url = st_tu[1], tnt_se_1url = st_tu[2], tnt_hr_1url = st_tu[3], tnt_lb_1url = st_tu[4], tnt_ub_1url = st_tu[5],
        tni_b_1url = st_iu[1], tni_se_1url = st_iu[2], tni_hr_1url = st_iu[3], tni_lb_1url = st_iu[4], tni_ub_1url = st_iu[5],
        stringsAsFactors = FALSE
      )
    }
  }
}
write.csv(do.call(rbind, dual_rows), file.path(res_dir, "dual_biomarker_head_to_head.csv"), row.names = FALSE)

h2h_hl <- hl[hl$study_id %in% c("S10", "S20") & hl$dataset %in% c("all_t", "all_i"), ]
h2h_t <- rma(yi = ln, sei = se, data = h2h_hl[h2h_hl$dataset == "all_t", ], method = "REML")
h2h_i <- rma(yi = ln, sei = se, data = h2h_hl[h2h_hl$dataset == "all_i", ], method = "REML")

# ==============================================================================
# SECTION 5 (BLOCK E): PROGNOSTIC GRADE CERTAINTY SUMMARY
# ==============================================================================
grade_rows <- list()
for (ds in c("all_t", "cv_t", "all_i", "cv_i")) {
  r <- hl_summary_df[hl_summary_df$dataset == ds & hl_summary_df$analysis == "Primary (Adjusted within-CKD)", ]
  incons <- ifelse(r$i2 >= 50, "Serious", "Not serious")
  indir  <- ifelse(ds %in% c("all_t", "all_i", "cv_i"), "Serious (assay/setting mix)", "Not serious")
  imprec <- ifelse(r$k < 5 | r$total_n < 1500, "Serious (small k / sample size)", "Not serious")
  pub_b  <- ifelse(r$k < 10, "Not formally assessed (k < 10)", ifelse(!is.na(r$egger_p) && r$egger_p < 0.05, "Suspected", "Undetected"))
  large_eff <- ifelse(r$hr >= 2.0 & r$ci_lb >= 1.5, "Yes (HR >= 2.0; not upgraded above High)", "No")
  dr_grad <- "Yes (monotonic gradient; not upgraded above High)"
  down <- (incons != "Not serious") + (indir != "Not serious") + (imprec != "Not serious")
  cert <- switch(as.character(min(3, down)), "0" = "High", "1" = "Moderate", "2" = "Low", "3" = "Very Low")
  grade_rows[[length(grade_rows)+1]] <- data.frame(
    outcome = ds, k = r$k, total_n = r$total_n,
    pooled_hr = sprintf("%.2f (%.2f-%.2f)", r$hr, r$ci_lb, r$ci_ub),
    i2_pct = round(r$i2, 1),
    risk_of_bias = "Not serious (all NOS 7-9)", inconsistency = incons, indirectness = indir,
    imprecision = imprec, publication_bias = pub_b, large_effect = large_eff,
    dose_response = dr_grad, certainty_prognostic_grade = cert, stringsAsFactors = FALSE
  )
}
grade_df <- do.call(rbind, grade_rows)
write.csv(grade_df, file.path(res_dir, "grade_summary.csv"), row.names = FALSE)

cat("=== STANDALONE VERIFICATION COMPLETE ===\n")
cat("1. Primary High-vs-Low (REML):\n")
print(hl_summary_df[hl_summary_df$analysis == "Primary (Adjusted within-CKD)", c("dataset","k","total_n","hr","ci_lb","ci_ub","i2","tau2","egger_p")])
cat("\n2. Primary 1-Stage Dose-Response Model Fit (ML vs REML):\n")
print(dr_fit_primary)
cat("\n3. Head-to-Head High-vs-Low (Lamb + Sandoval): cTnT HR =",
    round(exp(as.numeric(h2h_t$beta)), 2), "vs cTnI HR =", round(exp(as.numeric(h2h_i$beta)), 2), "\n")
cat("\n4. GRADE Summary:\n")
print(grade_df[, c("outcome","k","total_n","pooled_hr","publication_bias","certainty_prognostic_grade")])
