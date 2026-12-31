# NEO JASP Linear Modeling analysis (`linmod`) — R NG port of Classic `jaspVisualModeling::linmod`.
# Uses native `stats::lm()`, exact Flexplot `estimates()` math (R^2 + CI, semi-partial R^2,
# BIC-based Bayes factor, standardized beta, categorical reference means & pairwise Cohen's d
# with 95% CIs, baseline vs reduced vs full model comparisons + predicted difference quantiles),
# Flexplot model visualization, Added Variable Plot (AVP), and 4-panel diagnostics.

LinmodOptions <- jaspNg::jasp_options(
  dependent    = jaspNg::opt_var(default = NULL, min_numeric_levels = 2L),
  variables    = jaspNg::opt_vars(default = character(0)),
  interactions = jaspNg::opt_any(default = list()),
  polynoms     = jaspNg::opt_any(default = list()),
  linetype     = jaspNg::opt_enum(c("Regression", "Quadratic", "Cubic"), default = "Regression"),
  # Plot toggles
  model        = jaspNg::opt_bool(default = TRUE),
  univariate   = jaspNg::opt_bool(default = FALSE),
  residuals    = jaspNg::opt_bool(default = FALSE),
  avp          = jaspNg::opt_bool(default = FALSE),
  # Estimation toggles
  modinf       = jaspNg::opt_bool(default = TRUE),
  means        = jaspNg::opt_bool(default = TRUE),
  diff         = jaspNg::opt_bool(default = TRUE),
  sl           = jaspNg::opt_bool(default = TRUE),
  ci           = jaspNg::opt_bool(default = TRUE),
  pval         = jaspNg::opt_bool(default = FALSE),
  # Plot controls
  alpha        = jaspNg::opt_number(default = 0.4, min = 0.0, max = 1.0),
  jitx         = jaspNg::opt_number(default = 0.1, min = 0.0, max = 0.5),
  jity         = jaspNg::opt_number(default = 0.0, min = 0.0, max = 0.5),
  theme        = jaspNg::opt_enum(c("JASP", "Black and white", "Minimal", "Classic", "Dark"), default = "JASP"),
  bw           = jaspNg::opt_bool(default = FALSE),
  ghost        = jaspNg::opt_bool(default = TRUE),
  plot_width   = jaspNg::opt_int(default = 480L, min = 100L, max = 2400L, alias = "plotWidth"),
  plot_height  = jaspNg::opt_int(default = 320L, min = 100L, max = 2400L, alias = "plotHeight")
)

# Build reference-profile predictions and pairwise Cohen's d for categorical predictors
.linmod_factor_estimates <- function(fit, df_mod, cat_orig, amap, display_names, level_orders, numeric_cols, variables) {
  means_rows <- list()
  diff_rows <- list()
  df_res <- stats::df.residual(fit)
  sigma <- summary(fit)$sigma
  if (length(cat_orig) == 0L || !is.finite(df_res) || df_res <= 0 || !is.finite(sigma)) {
    return(list(means = means_rows, diffs = diff_rows))
  }

  t_crit <- stats::qt(0.975, df = df_res)
  coefs <- stats::coef(fit)
  inc <- !is.na(coefs)
  V <- stats::vcov(fit, complete = FALSE)
  fitted_mm <- stats::model.matrix(fit)
  is_rank_def <- fit$rank < ncol(fitted_mm)
  qr_basis <- NULL
  if (is_rank_def) {
    qd <- qr(t(fitted_mm))
    qr_basis <- qr.Q(qd)[, seq_len(qd$rank), drop = FALSE]
  }
  tt_del <- stats::delete.response(stats::terms(fit))

  # Base reference row: numeric predictors at mean, categorical predictors at mode
  base_ref <- df_mod[1L, , drop = FALSE]
  for (v in variables) {
    vs <- amap$to_safe[[v]]
    if (isTRUE(numeric_cols[[v]])) {
      base_ref[[vs]] <- mean(df_mod[[vs]])
    } else {
      lvls_v <- level_orders[[v]]
      mode_lv <- .vm_mode_level(df_mod[[vs]], lvls_v)
      base_ref[[vs]] <- factor(mode_lv, levels = lvls_v)
    }
  }

  check_est <- function(L_mat) {
    if (!is_rank_def) return(rep(TRUE, nrow(L_mat)))
    proj <- L_mat %*% qr_basis %*% t(qr_basis)
    err <- apply(abs(L_mat - proj), 1L, max)
    err < 1e-8 * pmax(1.0, apply(abs(L_mat), 1L, max))
  }

  for (cv in cat_orig) {
    cs <- amap$to_safe[[cv]]
    disp <- display_names[[cv]]
    lvls <- level_orders[[cv]]
    if (length(lvls) < 2L) next

    prof <- base_ref[rep(1L, length(lvls)), , drop = FALSE]
    prof[[cs]] <- factor(lvls, levels = lvls)
    L_lvls <- stats::model.matrix(tt_del, data = prof, contrasts.arg = fit$contrasts, xlev = fit$xlevels)
    est_ok <- check_est(L_lvls)

    for (k in seq_along(lvls)) {
      if (!est_ok[k]) {
        means_rows[[length(means_rows) + 1L]] <- list(
          var = disp, level = lvls[k], est = NULL, se = NULL, lwr = NULL, upr = NULL
        )
        next
      }
      lk <- L_lvls[k, inc, drop = FALSE]
      est_k <- as.numeric(lk %*% coefs[inc])
      se_k <- sqrt(max(0.0, as.numeric(lk %*% V %*% t(lk))))
      means_rows[[length(means_rows) + 1L]] <- list(
        var   = disp,
        level = lvls[k],
        est   = est_k,
        se    = se_k,
        lwr   = est_k - t_crit * se_k,
        upr   = est_k + t_crit * se_k
      )
    }

    # Pairwise comparisons (level j - level i for j > i in canonical factor order)
    for (i in seq_len(length(lvls) - 1L)) {
      for (j in seq.int(i + 1L, length(lvls))) {
        L_diff <- L_lvls[j, , drop = FALSE] - L_lvls[i, , drop = FALSE]
        ok_d <- check_est(L_diff)[1L]
        cmp_lbl <- paste0(lvls[j], " - ", lvls[i])
        if (!ok_d) {
          diff_rows[[length(diff_rows) + 1L]] <- list(
            var = disp, comparison = cmp_lbl, diff = NULL, se = NULL,
            lwr = NULL, upr = NULL, cohensd = NULL, d_lwr = NULL, d_upr = NULL,
            t = NULL, p = NULL
          )
          next
        }
        ld <- L_diff[, inc, drop = FALSE]
        d_est <- as.numeric(ld %*% coefs[inc])
        d_se <- sqrt(max(0.0, as.numeric(ld %*% V %*% t(ld))))
        d_lwr <- d_est - t_crit * d_se
        d_upr <- d_est + t_crit * d_se
        t_val <- if (is.finite(d_se) && d_se > 0.0) d_est / d_se else NA_real_
        p_val <- if (is.finite(t_val)) 2.0 * stats::pt(-abs(t_val), df = df_res) else NA_real_
        cd <- if (sigma > 0.0) d_est / sigma else NA_real_
        cd_lwr <- if (sigma > 0.0) d_lwr / sigma else NA_real_
        cd_upr <- if (sigma > 0.0) d_upr / sigma else NA_real_
        diff_rows[[length(diff_rows) + 1L]] <- list(
          var        = disp,
          comparison = cmp_lbl,
          diff       = d_est,
          se         = d_se,
          lwr        = d_lwr,
          upr        = d_upr,
          cohensd    = .clean_num(cd),
          d_lwr      = .clean_num(cd_lwr),
          d_upr      = .clean_num(cd_upr),
          t          = .clean_num(t_val),
          p          = .clean_num(p_val)
        )
      }
    }
  }

  list(means = means_rows, diffs = diff_rows)
}

# Precompute fitted model response curves for up to 4 Flexplot variables (X, color, col panel, row panel)
.linmod_compute_curves <- function(fit, df_mod, variables, amap, numeric_cols, level_orders) {
  if (length(variables) == 0L) return(NULL)
  x_var <- variables[1L]
  if (!isTRUE(numeric_cols[[x_var]])) return(NULL)
  x_safe <- amap$to_safe[[x_var]]
  x_vals <- df_mod[[x_safe]]
  x_min <- min(x_vals); x_max <- max(x_vals)
  if (!is.finite(x_min) || !is.finite(x_max) || x_max <= x_min) return(NULL)
  x_grid <- seq(x_min, x_max, length.out = 80L)

  bin_or_lvls <- function(orig_col) {
    sc <- amap$to_safe[[orig_col]]
    if (isTRUE(numeric_cols[[orig_col]])) {
      bn <- jaspGraphsNg::jg_bin_continuous(df_mod[[sc]], n_bins = 3L)
      reps <- stats::setNames(vapply(bn$labels, function(bl) {
        sub_v <- df_mod[[sc]][bn$values == bl]
        if (length(sub_v) > 0L) stats::median(sub_v) else mean(df_mod[[sc]])
      }, numeric(1L)), bn$labels)
      return(list(labels = bn$labels, reps = as.list(reps), is_num = TRUE))
    }
    lvls <- level_orders[[orig_col]]
    list(labels = lvls, reps = stats::setNames(as.list(lvls), lvls), is_num = FALSE)
  }

  grp_var <- if (length(variables) >= 2L) variables[2L] else ""
  col_var <- if (length(variables) >= 3L) variables[3L] else ""
  row_var <- if (length(variables) >= 4L) variables[4L] else ""

  g_info <- if (nzchar(grp_var)) bin_or_lvls(grp_var) else list(labels = "__all__", reps = list(`__all__` = NULL), is_num = FALSE)
  c_info <- if (nzchar(col_var)) bin_or_lvls(col_var) else list(labels = "__all__", reps = list(`__all__` = NULL), is_num = FALSE)
  r_info <- if (nzchar(row_var)) bin_or_lvls(row_var) else list(labels = "__all__", reps = list(`__all__` = NULL), is_num = FALSE)

  base_row <- df_mod[1L, , drop = FALSE]
  for (v in variables) {
    vs <- amap$to_safe[[v]]
    if (isTRUE(numeric_cols[[v]])) {
      base_row[[vs]] <- mean(df_mod[[vs]])
    } else {
      lvls_v <- level_orders[[v]]
      base_row[[vs]] <- factor(.vm_mode_level(df_mod[[vs]], lvls_v), levels = lvls_v)
    }
  }

  curves <- list()
  for (rl in r_info$labels) {
    for (cl in c_info$labels) {
      for (gl in g_info$labels) {
        nd <- base_row[rep(1L, length(x_grid)), , drop = FALSE]
        nd[[x_safe]] <- x_grid
        if (nzchar(grp_var)) {
          gs <- amap$to_safe[[grp_var]]
          nd[[gs]] <- if (g_info$is_num) rep(g_info$reps[[gl]], length(x_grid)) else factor(rep(gl, length(x_grid)), levels = level_orders[[grp_var]])
        }
        if (nzchar(col_var)) {
          cs <- amap$to_safe[[col_var]]
          nd[[cs]] <- if (c_info$is_num) rep(c_info$reps[[cl]], length(x_grid)) else factor(rep(cl, length(x_grid)), levels = level_orders[[col_var]])
        }
        if (nzchar(row_var)) {
          rs <- amap$to_safe[[row_var]]
          nd[[rs]] <- if (r_info$is_num) rep(r_info$reps[[rl]], length(x_grid)) else factor(rep(rl, length(x_grid)), levels = level_orders[[row_var]])
        }
        yh <- suppressWarnings(as.numeric(stats::predict(fit, newdata = nd)))
        if (any(is.finite(yh))) {
          curves[[paste(rl, cl, gl, sep = "|")]] <- list(x = x_grid, y = yh)
        }
      }
    }
  }
  curves
}

.fit_linmod_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(sub,
           dependent,
           dep_type_decl,
           variables,
           var_types_decl,
           terms_key,
           parsed_terms,
           linetype) {
    .with_null_pdf({
      used_cols <- unique(c(dependent, variables))
      decl_map <- stats::setNames(rep("", length(used_cols)), used_cols)
      decl_map[[dependent]] <- as.character(dep_type_decl %||% "")[1L]
      for (i in seq_along(variables)) {
        if (i <= length(var_types_decl)) decl_map[[variables[i]]] <- as.character(var_types_decl[i] %||% "")[1L]
      }

      ext <- .vm_extract_complete_df(sub, used_cols, decl_types = decl_map, allow_ordinal_labels_for = dependent)
      if (nrow(ext$df) < 3L) {
        return(list(error = "At least 3 complete observations are required for Linear Modeling."))
      }

      df_raw <- ext$df
      rids <- ext$row_ids
      display_names <- ext$display_names
      numeric_cols <- ext$numeric_cols
      level_orders <- ext$level_orders

      y_vec <- .vm_coerce_numeric(df_raw[[dependent]], allow_ordinal_labels = TRUE)
      if (any(!is.finite(y_vec))) {
        return(list(error = "Dependent variable must be numeric with finite observations."))
      }
      if (length(unique(y_vec)) < 2L) {
        return(list(error = "Dependent variable has zero variability (at least 2 distinct values required)."))
      }

      # Build safe aliased data.frame preserving JASP factor level ordering
      amap <- jaspNg::jasp_alias_map(used_cols, prefix = "vm_")
      df_mod <- data.frame(row.names = seq_len(nrow(df_raw)))
      y_safe <- amap$to_safe[[dependent]]
      df_mod[[y_safe]] <- y_vec

      valid_vars <- character(0)
      for (v in variables) {
        vs <- amap$to_safe[[v]]
        if (isTRUE(numeric_cols[[v]])) {
          vn <- .vm_coerce_numeric(df_raw[[v]], allow_ordinal_labels = TRUE)
          df_mod[[vs]] <- vn
          valid_vars <- c(valid_vars, v)
        } else {
          lvls <- level_orders[[v]]
          if (length(lvls) < 2L) next
          df_mod[[vs]] <- .vm_coerce_factor(df_raw[[v]], levels = lvls)
          valid_vars <- c(valid_vars, v)
        }
      }

      # Assemble RHS terms with interactions & optional polynomials
      rhs_parts <- character(0)
      poly_deg <- switch(as.character(linetype)[1L], Quadratic = 2L, Cubic = 3L, 1L)
      if (length(valid_vars) > 0L) {
        for (tm in parsed_terms) {
          comps <- tm$components[tm$components %in% valid_vars]
          if (length(comps) == 0L) next
          safe_c <- unname(amap$to_safe[comps])
          rhs_parts <- c(rhs_parts, paste(safe_c, collapse = "*"))
          if (isTRUE(tm$flag) && poly_deg >= 2L && length(comps) == 1L && isTRUE(numeric_cols[[comps[1L]]])) {
            rhs_parts <- c(rhs_parts, paste0("I(", safe_c[1L], "^2)"))
            if (poly_deg >= 3L) {
              rhs_parts <- c(rhs_parts, paste0("I(", safe_c[1L], "^3)"))
            }
          }
        }
        rhs_parts <- unique(rhs_parts)
      }
      rhs_str <- if (length(rhs_parts) > 0L) paste(rhs_parts, collapse = " + ") else "1"
      fml <- stats::as.formula(paste(y_safe, "~", rhs_str), env = baseenv())

      fit <- tryCatch(
        stats::lm(fml, data = df_mod),
        error = function(e) list(error = conditionMessage(e))
      )
      if (is.list(fit) && !inherits(fit, "lm")) return(fit)

      # Ensure model has residual degrees of freedom
      df_res <- stats::df.residual(fit)
      if (!is.finite(df_res) || df_res < 1L) {
        return(list(error = sprintf("Insufficient observations (N=%d) for %d model parameters.", nrow(df_mod), fit$rank)))
      }

      smry <- summary(fit)
      n_obs <- nrow(df_mod)
      sigma <- as.numeric(smry$sigma)
      r2 <- as.numeric(smry$r.squared)
      adj_r2 <- as.numeric(smry$adj.r.squared)
      aic_full <- stats::AIC(fit)
      bic_full <- stats::BIC(fit)
      fitted_full <- as.numeric(stats::fitted(fit))
      resid_full <- as.numeric(stats::residuals(fit))

      # Exact Cohen-Cohen-West-Aiken R^2 95% CI from Flexplot `compute_r_squared()`
      r2_lwr <- NA_real_; r2_upr <- NA_real_
      if (n_obs > 3L && is.finite(r2) && length(valid_vars) > 0L) {
        se_r <- sqrt((4.0 * r2 * (1.0 - r2)^2 * (n_obs - 2.0)^2) / ((n_obs^2 - 1.0) * (n_obs + 3.0)))
        tc_r <- stats::qt(0.975, df = n_obs - 2L)
        r2_lwr <- r2 - tc_r * se_r
        r2_upr <- r2 + tc_r * se_r
      }

      term_labels <- attr(stats::terms(fit), "term.labels")
      has_interactions <- any(grepl(":", term_labels, fixed = TRUE))

      # Baseline model comparison (Zero model if 0 terms, Mean/Intercept model otherwise)
      fml_base <- if (length(term_labels) == 0L) {
        stats::as.formula(paste(y_safe, "~ 0"), env = baseenv())
      } else {
        stats::as.formula(paste(y_safe, "~ 1"), env = baseenv())
      }
      fit_base <- stats::lm(fml_base, data = df_mod)
      aic_base <- stats::AIC(fit_base)
      bic_base <- stats::BIC(fit_base)
      bf_vs_base <- .vm_bf_bic(bic_full, bic_base)
      pred_q_base <- .vm_pred_diff_quantiles(fitted_full, stats::fitted(fit_base))

      f_stat <- NA_real_; df_mod_num <- 0L; f_pval <- NA_real_
      if (!is.null(smry$fstatistic)) {
        f_stat <- as.numeric(smry$fstatistic["value"])
        df_mod_num <- as.integer(round(smry$fstatistic["numdf"]))
        f_pval <- stats::pf(f_stat, smry$fstatistic["numdf"], smry$fstatistic["dendf"], lower.tail = FALSE)
      }

      # ── Drop-one Model Comparisons (exact Flexplot `return_tabdata` + `compute_semi_partial`) ──
      modcomp_rows <- list()
      mm_full <- stats::model.matrix(fit)
      assign_full <- attr(mm_full, "assign")
      drop_eligible <- stats::drop.scope(stats::terms(fit))
      anova_tbl <- stats::anova(fit)
      coef_mat <- smry$coefficients

      if (length(term_labels) == 0L) {
        # Intercept-only vs Zero Model
        modcomp_rows[[1L]] <- list(
          term = "Baseline: Zero Model", rsq = NULL, bayes = NULL, bayesinv = NULL,
          delta_aic = NULL, delta_bic = NULL, pred_med = NULL,
          teststat = "", statval = NULL, df_num = "0", df_denom = as.character(n_obs), p = NULL
        )
        modcomp_rows[[2L]] <- list(
          term      = display_names[[dependent]],
          rsq       = NULL,
          bayes     = .clean_num(bf_vs_base),
          bayesinv  = .clean_num(if (is.finite(bf_vs_base) && bf_vs_base > 0) 1.0 / bf_vs_base else NA_real_),
          delta_aic = aic_base - aic_full,
          delta_bic = bic_base - bic_full,
          pred_med  = .clean_num(pred_q_base[["50%"]]),
          teststat  = "t",
          statval   = as.numeric(coef_mat[1L, "t value"]),
          df_num    = "1",
          df_denom  = as.character(df_res),
          p         = as.numeric(coef_mat[1L, "Pr(>|t|)"])
        )
      } else if (length(term_labels) == 1L) {
        # Single-term model vs Mean Model
        t1 <- term_labels[1L]
        t1_disp <- .vm_format_term_label(t1, amap, display_names)
        df_t1 <- as.integer(anova_tbl[t1, "Df"])
        # Determine r / t / F matching Classic `complete_teststat_when_one_var`
        if (t1 %in% names(amap$to_orig) && isTRUE(numeric_cols[[amap$to_orig[[t1]]]])) {
          tstat <- "r"
          sval <- stats::cor(df_mod[[y_safe]], df_mod[[t1]])
          pval_1 <- as.numeric(coef_mat[2L, "Pr(>|t|)"])
        } else if (df_t1 == 1L) {
          tstat <- "t"
          sval <- as.numeric(coef_mat[2L, "t value"])
          pval_1 <- as.numeric(coef_mat[2L, "Pr(>|t|)"])
        } else {
          tstat <- "F"
          sval <- as.numeric(anova_tbl[t1, "F value"])
          pval_1 <- as.numeric(anova_tbl[t1, "Pr(>F)"])
        }
        modcomp_rows[[1L]] <- list(
          term = "Baseline: Mean Model", rsq = NULL, bayes = NULL, bayesinv = NULL,
          delta_aic = NULL, delta_bic = NULL, pred_med = NULL,
          teststat = "", statval = NULL, df_num = "1", df_denom = as.character(df_res + df_t1), p = NULL
        )
        modcomp_rows[[2L]] <- list(
          term      = t1_disp,
          rsq       = r2,
          bayes     = .clean_num(bf_vs_base),
          bayesinv  = .clean_num(if (is.finite(bf_vs_base) && bf_vs_base > 0) 1.0 / bf_vs_base else NA_real_),
          delta_aic = aic_base - aic_full,
          delta_bic = bic_base - bic_full,
          pred_med  = .clean_num(pred_q_base[["50%"]]),
          teststat  = tstat,
          statval   = .clean_num(sval),
          df_num    = as.character(df_t1),
          df_denom  = as.character(df_res),
          p         = .clean_num(pval_1)
        )
      } else {
        # Multi-term model: Full Model baseline + drop-one terms respecting marginality
        model_df_tot <- sum(anova_tbl[-nrow(anova_tbl), "Df"])
        modcomp_rows[[1L]] <- list(
          term = "Baseline: Full Model", rsq = r2, bayes = NULL, bayesinv = NULL,
          delta_aic = NULL, delta_bic = NULL, pred_med = NULL,
          teststat = "F", statval = .clean_num(f_stat),
          df_num = as.character(as.integer(model_df_tot + 1L)),
          df_denom = as.character(df_res),
          p = .clean_num(f_pval)
        )
        for (ti in seq_along(term_labels)) {
          tl <- term_labels[ti]
          tl_disp <- .vm_format_term_label(tl, amap, display_names)
          if (!(tl %in% drop_eligible)) {
            modcomp_rows[[length(modcomp_rows) + 1L]] <- list(
              term = tl_disp, rsq = NULL, bayes = NULL, bayesinv = NULL,
              delta_aic = NULL, delta_bic = NULL, pred_med = NULL,
              teststat = "", statval = NULL, df_num = "", df_denom = "", p = NULL
            )
            next
          }
          drop_fml <- stats::formula(stats::drop.terms(stats::terms(fit), dropx = ti, keep.response = TRUE))
          environment(drop_fml) <- baseenv()
          fit_red <- stats::lm(drop_fml, data = df_mod)
          r2_red <- as.numeric(summary(fit_red)$r.squared)
          semi_r2 <- max(0.0, r2 - r2_red)
          aic_red <- stats::AIC(fit_red)
          bic_red <- stats::BIC(fit_red)
          bf_t <- .vm_bf_bic(bic_full, bic_red)
          pq_t <- .vm_pred_diff_quantiles(fitted_full, stats::fitted(fit_red))
          an_cmp <- stats::anova(fit_red, fit)
          df_t <- as.integer(an_cmp$Df[2L])
          f_t <- as.numeric(an_cmp$F[2L])
          p_t <- as.numeric(an_cmp$`Pr(>F)`[2L])
          cols_t <- which(assign_full == ti)
          if (df_t == 1L && length(cols_t) == 1L && colnames(mm_full)[cols_t] %in% rownames(coef_mat)) {
            tstat <- "t"
            sval <- as.numeric(coef_mat[colnames(mm_full)[cols_t], "t value"])
            p_t <- as.numeric(coef_mat[colnames(mm_full)[cols_t], "Pr(>|t|)"])
          } else {
            tstat <- "F"
            sval <- f_t
          }
          modcomp_rows[[length(modcomp_rows) + 1L]] <- list(
            term      = tl_disp,
            rsq       = semi_r2,
            bayes     = .clean_num(bf_t),
            bayesinv  = .clean_num(if (is.finite(bf_t) && bf_t > 0) 1.0 / bf_t else NA_real_),
            delta_aic = aic_red - aic_full,
            delta_bic = bic_red - bic_full,
            pred_med  = .clean_num(pq_t[["50%"]]),
            teststat  = tstat,
            statval   = .clean_num(sval),
            df_num    = as.character(df_t),
            df_denom  = as.character(df_res),
            p         = .clean_num(p_t)
          )
        }
      }

      # ── Coefficients & Standardized Slopes (exact Flexplot `standardized.beta`) ──
      t_crit <- stats::qt(0.975, df = df_res)
      sy <- stats::sd(y_vec)
      all_coefs <- stats::coef(fit)
      has_aliasing <- any(is.na(all_coefs))
      sx_all <- apply(mm_full, 2L, stats::sd)
      slopes_rows <- list()

      for (cn in names(all_coefs)) {
        lbl <- .vm_format_coef_label(cn, fit$xlevels, amap, display_names)
        if (is.na(all_coefs[[cn]]) || !(cn %in% rownames(coef_mat))) {
          slopes_rows[[length(slopes_rows) + 1L]] <- list(
            var = lbl, val = NULL, se = NULL, lwr = NULL, upr = NULL,
            std = NULL, slwr = NULL, supr = NULL, t = NULL, p = NULL
          )
          next
        }
        est_c <- as.numeric(coef_mat[cn, "Estimate"])
        se_c  <- as.numeric(coef_mat[cn, "Std. Error"])
        t_c   <- as.numeric(coef_mat[cn, "t value"])
        p_c   <- as.numeric(coef_mat[cn, "Pr(>|t|)"])
        if (identical(cn, "(Intercept)")) {
          std_b <- 0.0; std_lwr <- 0.0; std_upr <- 0.0
        } else {
          ratio <- if (is.finite(sy) && sy > 0.0 && cn %in% names(sx_all)) sx_all[[cn]] / sy else NA_real_
          std_b <- est_c * ratio
          std_se <- se_c * ratio
          std_lwr <- std_b - t_crit * std_se
          std_upr <- std_b + t_crit * std_se
        }
        slopes_rows[[length(slopes_rows) + 1L]] <- list(
          var  = lbl,
          val  = est_c,
          se   = se_c,
          lwr  = est_c - t_crit * se_c,
          upr  = est_c + t_crit * se_c,
          std  = .clean_num(std_b),
          slwr = .clean_num(std_lwr),
          supr = .clean_num(std_upr),
          t    = .clean_num(t_c),
          p    = .clean_num(p_c)
        )
      }

      # ── Categorical Group Means & Pairwise Differences + Cohen's d ──
      cat_vars <- valid_vars[!vapply(valid_vars, function(v) isTRUE(numeric_cols[[v]]), logical(1L))]
      num_vars <- valid_vars[vapply(valid_vars, function(v) isTRUE(numeric_cols[[v]]), logical(1L))]

      if (length(valid_vars) == 0L) {
        ci_m <- as.numeric(stats::predict(fit, interval = "confidence")[1L, ])
        means_rows <- list(list(
          var   = display_names[[dependent]],
          level = "",
          est   = ci_m[1L],
          se    = as.numeric(coef_mat[1L, "Std. Error"]),
          lwr   = ci_m[2L],
          upr   = ci_m[3L]
        ))
        diff_rows <- list()
        intercept_ci <- ci_m
      } else {
        fac_res <- .linmod_factor_estimates(fit, df_mod, cat_vars, amap, display_names, level_orders, numeric_cols, valid_vars)
        means_rows <- fac_res$means
        diff_rows <- fac_res$diffs
        intercept_ci <- NULL
      }

      # ── Exact Fitted Model Curves for Model Plot ──
      model_curves <- .linmod_compute_curves(fit, df_mod, valid_vars, amap, numeric_cols, level_orders)

      # ── Added Variable Plot (AVP) vectors when >= 2 predictors ──
      avp_info <- NULL
      if (length(valid_vars) >= 2L) {
        last_v <- valid_vars[length(valid_vars)]
        prev_vs <- valid_vars[-length(valid_vars)]
        prev_safe <- unname(amap$to_safe[prev_vs])
        fml_prev <- stats::as.formula(paste(y_safe, "~", paste(prev_safe, collapse = " + ")), env = baseenv())
        fit_prev <- stats::lm(fml_prev, data = df_mod)
        y_avp <- as.numeric(stats::residuals(fit_prev)) + mean(y_vec)
        prev_lbls <- vapply(prev_vs, function(v) display_names[[v]], character(1L))
        avp_info <- list(
          x_is_num = isTRUE(numeric_cols[[last_v]]),
          x_label  = display_names[[last_v]],
          y_label  = paste0(display_names[[dependent]], " | ", paste(prev_lbls, collapse = ", ")),
          x        = if (isTRUE(numeric_cols[[last_v]])) as.numeric(df_mod[[amap$to_safe[[last_v]]]]) else as.character(df_mod[[amap$to_safe[[last_v]]]]),
          levels   = if (isTRUE(numeric_cols[[last_v]])) character(0) else level_orders[[last_v]],
          y        = y_avp,
          row_ids  = rids
        )
      }

      # Strip environment from fitted model (not returned raw; all summaries are plain serializable R objects)
      fit_stripped <- jaspNg::jasp_strip_model_env(fit)
      rm(fit_stripped)

      list(
        n_obs            = n_obs,
        df_model         = df_mod_num,
        df_resid         = as.integer(df_res),
        r2               = r2,
        r2_lwr           = .clean_num(r2_lwr),
        r2_upr           = .clean_num(r2_upr),
        adj_r2           = adj_r2,
        rmse             = sigma,
        f_stat           = .clean_num(f_stat),
        f_pval           = .clean_num(f_pval),
        aic_base         = aic_base,
        bic_base         = bic_base,
        aic_full         = aic_full,
        bic_full         = bic_full,
        bf_vs_base       = .clean_num(bf_vs_base),
        pred_diff_q      = as.numeric(pred_q_base),
        baseline_label   = if (length(term_labels) == 0L) "Baseline: Zero Model" else "Baseline: Mean Model",
        dep_label        = display_names[[dependent]],
        valid_vars       = valid_vars,
        has_num_vars     = length(num_vars) > 0L,
        has_cat_vars     = length(cat_vars) > 0L,
        has_interactions = has_interactions,
        has_aliasing     = has_aliasing,
        modcomp_rows     = modcomp_rows,
        slopes_rows      = slopes_rows,
        means_rows       = means_rows,
        diff_rows        = diff_rows,
        fitted           = fitted_full,
        resid            = resid_full,
        y_vals           = y_vec,
        row_ids          = rids,
        intercept_ci     = intercept_ci,
        model_curves     = model_curves,
        avp_info         = avp_info
      )
    })
  }

.build_linmod_model_plot_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(sub, dependent, dep_type_decl, variables, var_types_decl,
           fit_summary, linetype, alpha, jitx, jity, bw, ghost, width, height) {
    .with_null_pdf({
      valid_vars <- fit_summary$valid_vars
      if (length(valid_vars) == 0L) {
        ci_m <- fit_summary$intercept_ci
        return(.vm_build_intercept_only_plot(
          y_vals    = fit_summary$y_vals,
          row_ids   = fit_summary$row_ids,
          dep_label = fit_summary$dep_label,
          mean_est  = ci_m[1L],
          ci_lo     = ci_m[2L],
          ci_hi     = ci_m[3L],
          alpha     = alpha,
          jitx      = jitx,
          jity      = jity,
          bw        = bw,
          width     = width,
          height    = height
        ))
      }

      used_cols <- unique(c(dependent, valid_vars))
      decl_map <- stats::setNames(rep("", length(used_cols)), used_cols)
      decl_map[[dependent]] <- as.character(dep_type_decl %||% "")[1L]
      for (i in seq_along(variables)) {
        if (variables[i] %in% used_cols && i <= length(var_types_decl)) {
          decl_map[[variables[i]]] <- as.character(var_types_decl[i] %||% "")[1L]
        }
      }
      ext <- .vm_extract_complete_df(sub, used_cols, decl_types = decl_map, allow_ordinal_labels_for = dependent)
      df_work <- ext$df
      for (c_nm in used_cols) {
        if (isTRUE(ext$numeric_cols[[c_nm]])) {
          df_work[[c_nm]] <- .vm_coerce_numeric(df_work[[c_nm]], allow_ordinal_labels = TRUE)
        }
      }

      plot_vars <- valid_vars[seq_len(min(2L, length(valid_vars)))]
      panel_vars <- if (length(valid_vars) >= 3L) valid_vars[3:min(4L, length(valid_vars))] else character(0)

      res <- jaspGraphsNg::jg_render_flexplot(
        df                     = df_work,
        dependent              = dependent,
        variables              = plot_vars,
        paneled_vars           = panel_vars,
        display_names          = ext$display_names,
        numeric_cols           = ext$numeric_cols,
        level_orders           = ext$level_orders,
        row_ids                = ext$row_ids,
        selectable             = TRUE,
        alpha                  = as.numeric(alpha),
        jitx                   = as.numeric(jitx),
        jity                   = as.numeric(jity),
        confidence             = FALSE,
        fit_type               = as.character(linetype),
        intervals              = "Standard errors",
        palette                = "GGplot Default",
        bw                     = isTRUE(bw),
        ghost                  = isTRUE(ghost) && length(panel_vars) > 0L && length(valid_vars) < 4L,
        width                  = as.integer(width),
        height                 = as.integer(height),
        smoother_fn            = .vm_fit_smoother_1d,
        override_smooth_curves = fit_summary$model_curves
      )
      if (length(valid_vars) > 4L) {
        res$note <- "Showing the first 4 independent variables in the model plot."
      }
      res
    })
  }

.build_linmod_uni_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(sub, dependent, dep_type_decl, variables, var_types_decl, bw, width, height) {
    .with_null_pdf({
      cols <- unique(c(dependent, variables))
      decl_map <- stats::setNames(rep("", length(cols)), cols)
      decl_map[[dependent]] <- as.character(dep_type_decl %||% "")[1L]
      for (i in seq_along(variables)) {
        if (i <= length(var_types_decl)) decl_map[[variables[i]]] <- as.character(var_types_decl[i] %||% "")[1L]
      }
      ext <- .vm_extract_complete_df(sub, cols, decl_types = decl_map, allow_ordinal_labels_for = dependent)
      if (nrow(ext$df) == 0L) return(NULL)
      .vm_build_univariate_grid(ext$df, cols, ext$display_names, ext$numeric_cols, ext$level_orders,
                                bw = bw, width = width, height = height)
    })
  }

.build_linmod_diag_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fitted, resid, alpha, bw, width, height) {
    .with_null_pdf({
      .vm_build_diagnostics_4panel(fitted, resid, alpha = alpha, bw = bw, width = max(560L, as.integer(width)), height = max(440L, as.integer(height)))
    })
  }

.build_linmod_avp_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(avp_info, linetype, alpha, jitx, jity, bw, width, height) {
    .with_null_pdf({
      if (is.null(avp_info)) return(NULL)
      .vm_build_avp_plot(avp_info, linetype = linetype, alpha = alpha, jitx = jitx, jity = jity, bw = bw, width = width, height = height)
    })
  }

#' Linear Modeling analysis (`jaspVisualModelingNg`).
#' @export
linmod <- jaspNg::jasp_analysis(
  "linmod",
  options    = LinmodOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  dep <- opts$dependent
  if (is.null(dep) || !nzchar(dep)) {
    report$callout(
      id      = "linmod_empty",
      content = "Assign a Dependent Variable to run Linear Modeling.",
      level   = "info",
      title   = "Linear Modeling"
    )
    return(report)
  }

  variables <- unique(as.character(opts$variables))
  variables <- variables[!is.na(variables) & nzchar(variables) & variables != dep]
  proj_cols <- unique(c(dep, variables))
  sub <- data$select(proj_cols)

  dep_type_decl <- jaspNg::jasp_qml_type(opts, "dependent", default = "") %||% ""
  var_types_all <- jaspNg::jasp_qml_types(opts, "variables")
  var_types_decl <- if (length(variables) > 0L && length(var_types_all) > 0L) {
    var_types_all[seq_len(min(length(variables), length(var_types_all)))]
  } else {
    character(0)
  }

  parsed_terms <- .vm_parse_interaction_terms(
    raw_interactions = opts$interactions,
    variables        = variables,
    flag_key         = "polynoms",
    parallel_flags   = opts$polynoms
  )
  terms_key <- .vm_terms_cas_key(parsed_terms)

  fit <- .fit_linmod_step(
    sub            = sub,
    dependent      = dep,
    dep_type_decl  = dep_type_decl,
    variables      = variables,
    var_types_decl = var_types_decl,
    terms_key      = terms_key,
    parsed_terms   = parsed_terms,
    linetype       = opts$linetype
  )

  if (!is.null(fit$error)) {
    report$callout(
      id      = "linmod_err",
      content = as.character(fit$error),
      level   = "warning",
      title   = "Linear Modeling"
    )
    return(report)
  }

  # ── 1. Model Fit & Baseline Comparison Table + Drop-One Comparisons (`opts$modinf`) ──
  if (isTRUE(opts$modinf)) {
    fit_cols <- list(
      jaspNg::jasp_col("model",    "Model",       "string"),
      jaspNg::jasp_col("rsq",      "R\u00b2",     "number"),
      jaspNg::jasp_col("adj_rsq",  "Adjusted R\u00b2", "number"),
      jaspNg::jasp_col("rmse",     "RMSE",        "number"),
      jaspNg::jasp_col("aic",      "AIC",         "number"),
      jaspNg::jasp_col("bic",      "BIC",         "number"),
      jaspNg::jasp_col("bf",       "BF (vs. Baseline)", "number"),
      jaspNg::jasp_col("delta_r2", "\u0394R\u00b2", "number")
    )
    if (isTRUE(opts$ci)) {
      fit_cols <- c(
        fit_cols[1:2],
        list(
          jaspNg::jasp_col("r2_lwr", "Lower", "number", overtitle = "95% CI (R\u00b2)"),
          jaspNg::jasp_col("r2_upr", "Upper", "number", overtitle = "95% CI (R\u00b2)")
        ),
        fit_cols[3:length(fit_cols)]
      )
    }
    if (isTRUE(opts$pval)) {
      fit_cols <- c(fit_cols, list(
        jaspNg::jasp_col("f_stat", "F", "number"),
        jaspNg::jasp_col("p",      "p", "pvalue")
      ))
    }

    base_row <- list(
      model = fit$baseline_label, rsq = 0.0, adj_rsq = 0.0, rmse = NULL,
      aic = fit$aic_base, bic = fit$bic_base, bf = NULL, delta_r2 = NULL
    )
    full_row <- list(
      model = "Full Model", rsq = fit$r2, adj_rsq = fit$adj_r2, rmse = fit$rmse,
      aic = fit$aic_full, bic = fit$bic_full, bf = fit$bf_vs_base, delta_r2 = fit$r2
    )
    if (isTRUE(opts$ci)) {
      base_row$r2_lwr <- NULL; base_row$r2_upr <- NULL
      full_row$r2_lwr <- fit$r2_lwr; full_row$r2_upr <- fit$r2_upr
    }
    if (isTRUE(opts$pval)) {
      base_row$f_stat <- NULL; base_row$p <- NULL
      full_row$f_stat <- fit$f_stat; full_row$p <- fit$f_pval
    }

    pq <- fit$pred_diff_q
    pq_note <- if (length(pq) == 5L && all(is.finite(pq))) {
      sprintf(
        "Predicted difference quantiles (Full vs. Baseline): Min = %.3f, Q1 = %.3f, Median = %.3f, Q3 = %.3f, Max = %.3f.",
        pq[1L], pq[2L], pq[3L], pq[4L], pq[5L]
      )
    } else {
      NULL
    }
    report$table(
      id        = "linmod_table_fit",
      title     = "Model Fit & Baseline Comparison",
      columns   = fit_cols,
      rows      = list(base_row, full_row),
      footnotes = jaspNg::jasp_make_footnotes(c(
        "Bayes factors are computed using the BIC approximation: exp((BIC_baseline - BIC_full) / 2).",
        pq_note
      ), prefix = "linmod_fit_fn")
    )

    # Drop-one term comparisons
    mc_cols <- list(
      jaspNg::jasp_col("term",      "Term",                     "string"),
      jaspNg::jasp_col("rsq",       "Semi-partial R\u00b2",     "number"),
      jaspNg::jasp_col("bayes",     "Semi-partial Bayes Factor","number"),
      jaspNg::jasp_col("bayesinv",  "Inverted Bayes Factor",    "number"),
      jaspNg::jasp_col("delta_aic", "\u0394AIC",                "number"),
      jaspNg::jasp_col("delta_bic", "\u0394BIC",                "number"),
      jaspNg::jasp_col("pred_med",  "Pred. Diff. Median",       "number")
    )
    if (isTRUE(opts$pval)) {
      mc_cols <- c(mc_cols, list(
        jaspNg::jasp_col("teststat", "Test Statistic", "string", overtitle = "Statistical Significance"),
        jaspNg::jasp_col("statval",  "Value",          "number", overtitle = "Statistical Significance"),
        jaspNg::jasp_col("df_num",   "df (spent)",     "string", overtitle = "Statistical Significance"),
        jaspNg::jasp_col("df_denom", "df (remaining)", "string", overtitle = "Statistical Significance"),
        jaspNg::jasp_col("p",        "p",              "pvalue", overtitle = "Statistical Significance")
      ))
    }
    mc_keys <- vapply(mc_cols, function(c) c$key, character(1L))
    mc_rows_clean <- lapply(fit$modcomp_rows, function(r) r[mc_keys])
    mc_notes <- c(
      "Semi-partials indicate the effect of removing each term from the model. Bayes factors are computed using the BIC."
    )
    if (isTRUE(fit$has_interactions)) {
      mc_notes <- c(mc_notes, "Main-effect semi-partial R\u00b2 and BF values are suppressed for terms involved in higher-order interactions.")
    }
    report$table(
      id        = "linmod_table_modcomp",
      title     = "Model Comparisons (Estimating the Effect of Removing Terms)",
      columns   = mc_cols,
      rows      = mc_rows_clean,
      footnotes = jaspNg::jasp_make_footnotes(mc_notes, prefix = "linmod_mc_fn")
    )
  }

  # ── 2. Regression Slopes & Intercept (`opts$sl`) ──
  if (isTRUE(opts$sl) && length(fit$valid_vars) > 0L && length(fit$slopes_rows) > 0L) {
    sl_cols <- list(
      jaspNg::jasp_col("var", "Variable", "string"),
      jaspNg::jasp_col("val", "Estimate", "number"),
      jaspNg::jasp_col("se",  "SE",       "number")
    )
    if (isTRUE(opts$ci)) {
      sl_cols <- c(sl_cols, list(
        jaspNg::jasp_col("lwr", "Lower", "number", overtitle = "95% Confidence Interval"),
        jaspNg::jasp_col("upr", "Upper", "number", overtitle = "95% Confidence Interval")
      ))
    }
    sl_cols <- c(sl_cols, list(
      jaspNg::jasp_col("std", "Standardized Slope (\u03b2)", "number")
    ))
    if (isTRUE(opts$ci)) {
      sl_cols <- c(sl_cols, list(
        jaspNg::jasp_col("slwr", "Lower \u03b2", "number", overtitle = "95% Standardized CI"),
        jaspNg::jasp_col("supr", "Upper \u03b2", "number", overtitle = "95% Standardized CI")
      ))
    }
    if (isTRUE(opts$pval)) {
      sl_cols <- c(sl_cols, list(
        jaspNg::jasp_col("t", "t", "number"),
        jaspNg::jasp_col("p", "p", "pvalue")
      ))
    }
    sl_keys <- vapply(sl_cols, function(c) c$key, character(1L))
    sl_notes <- c("All estimates are conditional estimates with 95% pointwise t confidence intervals.")
    if (isTRUE(fit$has_aliasing)) {
      sl_notes <- c(sl_notes, "One or more linearly dependent terms were aliased and omitted from estimation.")
    }
    report$table(
      id        = "linmod_table_slopes",
      title     = "Regression Slopes and Intercept",
      columns   = sl_cols,
      rows      = lapply(fit$slopes_rows, function(r) r[sl_keys]),
      footnotes = jaspNg::jasp_make_footnotes(sl_notes, prefix = "linmod_sl_fn")
    )
  }

  # ── 3. Means of Categorical Variables / Intercept Mean (`opts$means`) ──
  if (isTRUE(opts$means) && length(fit$means_rows) > 0L) {
    m_cols <- list(
      jaspNg::jasp_col("var",   "Variable", "string", combine_above = TRUE),
      jaspNg::jasp_col("level", "Level",    "string"),
      jaspNg::jasp_col("est",   "Estimate", "number"),
      jaspNg::jasp_col("se",    "SE",       "number")
    )
    if (isTRUE(opts$ci)) {
      m_cols <- c(m_cols, list(
        jaspNg::jasp_col("lwr", "Lower", "number", overtitle = "95% Confidence Interval"),
        jaspNg::jasp_col("upr", "Upper", "number", overtitle = "95% Confidence Interval")
      ))
    }
    m_keys <- vapply(m_cols, function(c) c$key, character(1L))
    report$table(
      id      = "linmod_table_means",
      title   = "Means of Categorical Variables",
      columns = m_cols,
      rows    = lapply(fit$means_rows, function(r) r[m_keys]),
      footnotes = jaspNg::jasp_make_footnotes(
        "Model-based conditional predictions evaluated at means of numeric covariates and modal levels of other factors.",
        prefix = "linmod_means_fn"
      )
    )
  }

  # ── 4. Mean Differences Between Groups & Cohen's d (`opts$diff`) ──
  if (isTRUE(opts$diff) && length(fit$diff_rows) > 0L) {
    d_cols <- list(
      jaspNg::jasp_col("var",        "Variable",   "string", combine_above = TRUE),
      jaspNg::jasp_col("comparison", "Comparison", "string"),
      jaspNg::jasp_col("diff",       "Difference", "number")
    )
    if (isTRUE(opts$ci)) {
      d_cols <- c(d_cols, list(
        jaspNg::jasp_col("lwr", "Lower", "number", overtitle = "95% CI (Difference)"),
        jaspNg::jasp_col("upr", "Upper", "number", overtitle = "95% CI (Difference)")
      ))
    }
    d_cols <- c(d_cols, list(
      jaspNg::jasp_col("cohensd", "Cohen's d", "number")
    ))
    if (isTRUE(opts$ci)) {
      d_cols <- c(d_cols, list(
        jaspNg::jasp_col("d_lwr", "Lower", "number", overtitle = "95% CI (Cohen's d)"),
        jaspNg::jasp_col("d_upr", "Upper", "number", overtitle = "95% CI (Cohen's d)")
      ))
    }
    if (isTRUE(opts$pval)) {
      d_cols <- c(d_cols, list(
        jaspNg::jasp_col("t", "t", "number"),
        jaspNg::jasp_col("p", "p", "pvalue")
      ))
    }
    d_keys <- vapply(d_cols, function(c) c$key, character(1L))
    report$table(
      id      = "linmod_table_differences",
      title   = "Mean Differences Between Groups",
      columns = d_cols,
      rows    = lapply(fit$diff_rows, function(r) r[d_keys]),
      footnotes = jaspNg::jasp_make_footnotes(
        "Cohen's d is computed as the conditional difference divided by the full-model residual standard deviation (sigma).",
        prefix = "linmod_diff_fn"
      )
    )
  }

  # ── 5. Plots ──
  if (isTRUE(opts$model)) {
    mp <- .build_linmod_model_plot_step(
      sub, dep, dep_type_decl, variables, var_types_decl,
      fit, opts$linetype, opts$alpha, opts$jitx, opts$jity,
      opts$bw, opts$ghost, opts$plot_width, opts$plot_height
    )
    if (!is.null(mp) && is.null(mp$error)) {
      report$plot(
        id            = "linmod_model_plot",
        title         = "Plot of the Statistical Model",
        spec_or_chart = mp$chart,
        caption       = mp$note,
        width         = mp$width,
        height        = mp$height
      )
    }
  }

  if (isTRUE(opts$univariate)) {
    up <- .build_linmod_uni_step(sub, dep, dep_type_decl, variables, var_types_decl,
                                 opts$bw, opts$plot_width, opts$plot_height)
    if (!is.null(up)) {
      report$plot(
        id            = "linmod_univariate_plot",
        title         = "Univariate Plots",
        spec_or_chart = up$chart,
        width         = up$width,
        height        = up$height
      )
    }
  }

  if (isTRUE(opts$residuals)) {
    dp <- .build_linmod_diag_step(fit$fitted, fit$resid, opts$alpha, opts$bw, opts$plot_width, opts$plot_height)
    if (!is.null(dp)) {
      report$plot(
        id            = "linmod_diagnostics_plot",
        title         = "Diagnostic Plots",
        spec_or_chart = dp$chart,
        width         = dp$width,
        height        = dp$height
      )
    }
  }

  if (isTRUE(opts$avp) && !is.null(fit$avp_info)) {
    ap <- .build_linmod_avp_step(fit$avp_info, opts$linetype, opts$alpha, opts$jitx, opts$jity,
                                 opts$bw, opts$plot_width, opts$plot_height)
    if (!is.null(ap)) {
      report$plot(
        id            = "linmod_avp_plot",
        title         = "Added Variable Plot",
        spec_or_chart = ap$chart,
        caption       = "Outcome residualized on preceding predictors with the grand mean restored.",
        width         = ap$width,
        height        = ap$height
      )
    }
  }

  report
}
