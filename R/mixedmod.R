# NEO JASP Mixed Modeling analysis (`mixedmod`) — R NG port of Classic `jaspVisualModeling::mixedmod`.
# Uses native `lme4::lmer()` (REML/ML), exact Flexplot ICC & design effect, Nakagawa-Schielzeth
# marginal/conditional R^2 + residual variance change, ML refit model comparison (AIC, BIC, BF,
# chi-sq, p), cluster-sampled random-effects visualization, and `jaspGraphsNg::jg_residual_diagnostics()`.

MixedmodOptions <- jaspNg::jasp_options(
  dependent    = jaspNg::opt_var(default = NULL, min_numeric_levels = 2L),
  variables    = jaspNg::opt_vars(default = character(0)),
  rvariables   = jaspNg::opt_var(default = NULL),
  interactions = jaspNg::opt_any(default = list()),
  randeff2     = jaspNg::opt_any(default = list()),
  reml         = jaspNg::opt_bool(default = TRUE),
  # Results displays
  model        = jaspNg::opt_bool(default = TRUE),
  univariates  = jaspNg::opt_bool(default = TRUE),
  residuals    = jaspNg::opt_bool(default = FALSE),
  fixeff       = jaspNg::opt_bool(default = TRUE),
  randeff      = jaspNg::opt_bool(default = FALSE),
  # Plot controls
  alpha        = jaspNg::opt_number(default = 0.4, min = 0.0, max = 1.0),
  jitx         = jaspNg::opt_number(default = 0.1, min = 0.0, max = 0.5),
  jity         = jaspNg::opt_number(default = 0.0, min = 0.0, max = 0.5),
  theme        = jaspNg::opt_enum(c("JASP", "Black and white", "Minimal", "Classic", "Dark"), default = "JASP"),
  nsamp        = jaspNg::opt_int(default = 3L, min = 1L, max = 20L),
  plot_width   = jaspNg::opt_int(default = 480L, min = 100L, max = 2400L, alias = "plotWidth"),
  plot_height  = jaspNg::opt_int(default = 320L, min = 100L, max = 2400L, alias = "plotHeight")
)

.mixedmod_nakagawa_r2 <- function(fit, g_safe) {
  X <- as.matrix(lme4::getME(fit, "X"))
  var_fixed <- jaspStatsNg::js_safe_var(as.numeric(X %*% as.numeric(lme4::fixef(fit))))
  if (!is.finite(var_fixed)) var_fixed <- 0.0

  G <- as.matrix(lme4::VarCorr(fit)[[g_safe]])
  Z_list <- lme4::getME(fit, "mmList")
  var_rand <- if (length(Z_list) >= 1L && ncol(as.matrix(Z_list[[1L]])) == nrow(G)) {
    Z_obs <- as.matrix(Z_list[[1L]])
    mean(rowSums((Z_obs %*% G) * Z_obs))
  } else {
    as.numeric(G[1L, 1L])
  }
  if (!is.finite(var_rand) || var_rand < 0.0) var_rand <- 0.0
  var_resid <- stats::sigma(fit)^2
  denom <- var_fixed + var_rand + var_resid
  if (!is.finite(denom) || denom <= 0.0) {
    return(list(r2_marg = NA_real_, r2_cond = NA_real_, var_resid = var_resid))
  }
  list(r2_marg = var_fixed / denom, r2_cond = (var_fixed + var_rand) / denom, var_resid = var_resid)
}

# Scale-invariant Satterthwaite denominator degrees of freedom for an `lme4::lmerMod`
# fit (matching `lmerTest` / `jasp_stats.lmm` without requiring extra packages).
.mixedmod_satterthwaite_df <- function(fit, fml, df_mod, reml, ctrl) {
  vcov_beta <- as.matrix(stats::vcov(fit))
  p <- nrow(vcov_beta)
  n_obs <- nrow(df_mod)
  fallback_df <- rep(max(as.numeric(n_obs - p), 1.0), p)
  if (p == 0L) return(numeric(0))

  theta <- as.numeric(lme4::getME(fit, "theta"))
  sigma_hat <- as.numeric(stats::sigma(fit))
  m <- length(theta)
  if (m == 0L || !is.finite(sigma_hat) || sigma_hat <= 0) {
    return(fallback_df)
  }

  devfun <- tryCatch(
    suppressMessages(suppressWarnings(
      lme4::lmer(fml, data = df_mod, REML = isTRUE(reml), control = ctrl, devFunOnly = TRUE)
    )),
    error = function(e) NULL
  )
  if (!is.function(devfun)) return(fallback_df)

  reml_flag <- isTRUE(reml)
  k <- m + 1L
  # Dimensionless parameterization vp = c(theta, s) with sigma = s * sigma_hat.
  # Omitting the constant df_r * log(2 * pi * sigma_hat^2) keeps the Hessian
  # and Satterthwaite df invariant to rescaling of y or X.
  vp0 <- c(theta, 1.0)
  h <- vapply(seq_len(k), function(i) 1e-4 * max(1.0, abs(vp0[i])), numeric(1L))
  sigma2_hat <- sigma_hat^2

  devfun_vp <- function(vp) {
    th <- vp[seq_len(m)]
    s_sq <- vp[k]^2
    devfun(th)
    env <- environment(devfun)
    n_ev <- nrow(env$pp$V)
    pwrss_rel <- (env$resp$wrss() + env$pp$sqrL(1)) / sigma2_hat
    if (!reml_flag) {
      return(as.numeric(env$pp$ldL2() + pwrss_rel / s_sq + n_ev * log(s_sq)))
    }
    RX <- env$pp$RX()
    df_r <- n_ev - ncol(RX)
    as.numeric(
      env$pp$ldL2() +
        2.0 * as.numeric(determinant(RX, logarithm = TRUE)$modulus) +
        pwrss_rel / s_sq +
        df_r * log(s_sq)
    )
  }

  f0 <- tryCatch(devfun_vp(vp0), error = function(e) NA_real_)
  if (!is.finite(f0)) return(fallback_df)

  H <- matrix(0.0, nrow = k, ncol = k)
  for (i in seq_len(k)) {
    ei <- numeric(k); ei[i] <- h[i]
    fp <- tryCatch(devfun_vp(vp0 + ei), error = function(e) NA_real_)
    fm <- tryCatch(devfun_vp(vp0 - ei), error = function(e) NA_real_)
    H[i, i] <- (fp - 2.0 * f0 + fm) / (h[i]^2)
    if (i < k) {
      for (j in (i + 1L):k) {
        ej <- numeric(k); ej[j] <- h[j]
        fpp <- tryCatch(devfun_vp(vp0 + ei + ej), error = function(e) NA_real_)
        fpm <- tryCatch(devfun_vp(vp0 + ei - ej), error = function(e) NA_real_)
        fmp <- tryCatch(devfun_vp(vp0 - ei + ej), error = function(e) NA_real_)
        fmm <- tryCatch(devfun_vp(vp0 - ei - ej), error = function(e) NA_real_)
        val <- (fpp - fpm - fmp + fmm) / (4.0 * h[i] * h[j])
        H[i, j] <- val
        H[j, i] <- val
      }
    }
  }
  H <- 0.5 * (H + t(H))
  if (any(!is.finite(H))) return(fallback_df)

  eig <- eigen(H, symmetric = TRUE)
  max_eig <- max(abs(eig$values))
  if (!is.finite(max_eig) || max_eig <= 0) return(fallback_df)
  tol <- max(1e-8, 1e-9 * max_eig)
  pos <- eig$values > tol
  if (!any(pos)) return(fallback_df)
  V_pos <- eig$vectors[, pos, drop = FALSE]
  cov_vp <- 2.0 * (V_pos %*% (t(V_pos) / eig$values[pos]))

  diag_unscaled <- function(th) {
    devfun(th)
    RXi <- as.matrix(environment(devfun)$pp$RXi())
    rowSums(RXi^2)
  }

  u0 <- tryCatch(diag_unscaled(theta), error = function(e) NULL)
  if (is.null(u0) || length(u0) != p || any(!is.finite(u0))) return(fallback_df)

  # Relative gradient R[j, i] = (d u_j / d theta_i) / u_j; R[j, k] = 2 (exact wrt s = 1)
  R_mat <- matrix(0.0, nrow = p, ncol = k)
  for (i in seq_len(m)) {
    ei <- numeric(m); ei[i] <- h[i]
    up <- tryCatch(diag_unscaled(theta + ei), error = function(e) NULL)
    um <- tryCatch(diag_unscaled(theta - ei), error = function(e) NULL)
    if (is.null(up) || is.null(um) || length(up) != p || length(um) != p) return(fallback_df)
    ok <- u0 > 0
    R_mat[ok, i] <- (up[ok] - um[ok]) / (2.0 * h[i] * u0[ok])
  }
  R_mat[, k] <- 2.0

  dfs <- numeric(p)
  for (j in seq_len(p)) {
    rj <- R_mat[j, ]
    denom <- as.numeric(crossprod(rj, cov_vp %*% rj))
    if (is.finite(denom) && denom > 1e-18 && is.finite(u0[j]) && u0[j] > 0) {
      dfs[j] <- max(2.0 / denom, 1.0)
    } else {
      dfs[j] <- fallback_df[j]
    }
  }
  dfs
}

.fit_mixedmod_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(sub, dependent, variables, rvar, decl_map, terms_key, parsed_terms, reml) {
    jaspNg::jasp_with_sandbox_guards({
      used_cols <- unique(c(dependent, rvar, variables))
      ext <- .vm_extract_complete_df(sub, used_cols, decl_types = decl_map, allow_ordinal_labels_for = dependent)
      if (nrow(ext$df) < 4L) {
        return(list(error = "At least 4 complete observations are required for Mixed Modeling."))
      }

      df_raw <- ext$df; rids <- ext$row_ids
      display_names <- ext$display_names; numeric_cols <- ext$numeric_cols; level_orders <- ext$level_orders

      y_vec <- jaspNg::jasp_to_numeric(df_raw[[dependent]])
      if (any(!is.finite(y_vec)) || length(unique(y_vec)) < 2L) {
        return(list(error = "Dependent variable must be numeric with at least 2 distinct finite values."))
      }

      cluster_lvls <- level_orders[[rvar]] %||% jaspNg::jasp_factor_levels(df_raw[[rvar]], observed_only = TRUE)
      if (length(cluster_lvls) < 2L) {
        return(list(error = sprintf("Random variable '%s' must have at least 2 distinct clusters.", display_names[[rvar]])))
      }

      prep <- .vm_prepare_aliased_model_df(df_raw, dependent, y_vec, variables, numeric_cols, level_orders, extra_factors = rvar)
      amap <- prep$amap; y_safe <- prep$y_safe; g_safe <- amap$to_safe[[rvar]]
      df_mod <- prep$df_mod; valid_vars <- prep$valid_vars; xlevels_map <- prep$xlevels_map

      fixed_parts <- character(0); rand_slopes <- character(0)
      for (tm in parsed_terms) {
        comps <- tm$components[tm$components %in% valid_vars]
        if (length(comps) == 0L) next
        safe_c <- unname(amap$to_safe[comps])
        fixed_parts <- c(fixed_parts, paste(safe_c, collapse = "*"))
        if (isTRUE(tm$flag)) rand_slopes <- c(rand_slopes, paste(safe_c, collapse = ":"))
      }
      fixed_parts <- unique(fixed_parts); rand_slopes <- unique(rand_slopes)

      fixed_rhs <- if (length(fixed_parts) > 0L) paste(fixed_parts, collapse = " + ") else "1"
      rand_rhs <- if (length(rand_slopes) > 0L) paste(c("1", rand_slopes), collapse = " + ") else "1"
      fml_full <- stats::as.formula(sprintf("%s ~ %s + (%s | %s)", y_safe, fixed_rhs, rand_rhs, g_safe), env = baseenv())
      fml_base <- stats::as.formula(sprintf("%s ~ 1 + (1 | %s)", y_safe, g_safe), env = baseenv())

      notes <- character(0)
      ctrl <- lme4::lmerControl(check.conv.singular = lme4::.makeCC(action = "ignore", tol = 1e-4))
      run_lmer <- function(f) {
        tryCatch(
          suppressMessages(suppressWarnings(lme4::lmer(f, data = df_mod, REML = isTRUE(reml), control = ctrl))),
          error = function(e) list(error = conditionMessage(e))
        )
      }

      fit_base <- run_lmer(fml_base)
      if (is.list(fit_base) && !inherits(fit_base, "merMod")) return(fit_base)

      is_same_as_base <- length(fixed_parts) == 0L && length(rand_slopes) == 0L
      fml_used <- if (is_same_as_base) fml_base else fml_full
      fit <- if (is_same_as_base) {
        fit_base
      } else {
        f_try <- run_lmer(fml_full)
        if (is.list(f_try) && !inherits(f_try, "merMod") && length(rand_slopes) > 0L) {
          notes <- c(notes, paste0(
            "Random slope(s) could not be estimated (", f_try$error,
            "); refitted with random intercept only."
          ))
          fml_used <- stats::as.formula(sprintf("%s ~ %s + (1 | %s)", y_safe, fixed_rhs, g_safe), env = baseenv())
          run_lmer(fml_used)
        } else {
          f_try
        }
      }
      if (is.list(fit) && !inherits(fit, "merMod")) return(fit)

      if (isTRUE(lme4::isSingular(fit))) {
        notes <- c(notes, "Boundary (singular) fit: one or more random-effect variance components are near zero.")
      }
      conv_msgs <- fit@optinfo$conv$lme4$messages
      if (length(conv_msgs) > 0L) notes <- c(notes, paste(as.character(conv_msgs), collapse = " "))

      # ── Exact Classic Flexplot ICC, Design Effect, and Nakagawa R^2 ──
      n_obs <- nrow(df_mod); n_clusters <- length(cluster_lvls)
      avg_cluster_size <- n_obs / n_clusters
      vc_base_df <- as.data.frame(lme4::VarCorr(fit_base))
      tau0_base <- vc_base_df$vcov[1L]
      sig2_base <- vc_base_df$vcov[nrow(vc_base_df)]
      icc_val <- tau0_base / sum(vc_base_df$vcov)
      design_eff <- 1.0 + icc_val * (avg_cluster_size - 1.0)

      r2_full <- .mixedmod_nakagawa_r2(fit, g_safe)
      r2_base <- .mixedmod_nakagawa_r2(fit_base, g_safe)
      resid_var_change <- if (sig2_base > 0.0) (sig2_base - r2_full$var_resid) / sig2_base else NA_real_

      # ── Model Comparison via ML refit ──
      to_ml <- function(m) if (lme4::isREML(m)) suppressMessages(suppressWarnings(lme4::refitML(m))) else m
      base_ml <- to_ml(fit_base)
      full_ml <- if (is_same_as_base) base_ml else to_ml(fit)
      aic_base <- stats::AIC(base_ml); bic_base <- stats::BIC(base_ml)
      aic_full <- stats::AIC(full_ml); bic_full <- stats::BIC(full_ml)
      bf_full_vs_base <- if (is_same_as_base) 1.0 else jaspStatsNg::js_bic_bayes_factor(bic_base, bic_full)

      lrt_chisq <- NA_real_; lrt_df <- NA_integer_; lrt_p <- NA_real_
      if (!is_same_as_base) {
        lrt <- suppressMessages(suppressWarnings(stats::anova(base_ml, full_ml)))
        if (nrow(lrt) >= 2L) {
          lrt_chisq <- as.numeric(lrt$Chisq[2L])
          lrt_df <- as.integer(lrt$Df[2L])
          lrt_p <- as.numeric(lrt$`Pr(>Chisq)`[2L])
        }
      }
      pred_q <- .vm_pred_diff_quantiles(stats::fitted(full_ml), stats::fitted(base_ml))

      # ── Fixed Effects Table (Satterthwaite df, t-based p-values & 95% CI) ──
      fe_mat <- summary(fit, correlation = FALSE)$coefficients
      fe_dfs <- .mixedmod_satterthwaite_df(fit, fml_used, df_mod, reml = isTRUE(reml), ctrl = ctrl)
      if (length(fe_dfs) != nrow(fe_mat)) {
        fe_dfs <- rep(max(as.numeric(n_obs - nrow(fe_mat)), 1.0), nrow(fe_mat))
      }
      fe_rns <- rownames(fe_mat)
      fe_rows <- lapply(seq_len(nrow(fe_mat)), function(idx) {
        rn    <- fe_rns[idx]
        est_f <- as.numeric(fe_mat[idx, "Estimate"])
        se_f  <- as.numeric(fe_mat[idx, "Std. Error"])
        df_f  <- as.numeric(fe_dfs[idx])
        t_f   <- as.numeric(fe_mat[idx, "t value"])
        p_f   <- if (is.finite(t_f) && is.finite(df_f) && df_f > 0) {
          2.0 * stats::pt(-abs(t_f), df = df_f)
        } else {
          NA_real_
        }
        crit  <- if (is.finite(df_f) && df_f > 0) stats::qt(0.975, df = df_f) else stats::qnorm(0.975)
        list(
          var   = .vm_format_model_label(rn, amap, display_names, xlevels = xlevels_map),
          est   = est_f,
          sterr = se_f,
          df    = jaspNg::jasp_cell_num(df_f),
          t     = t_f,
          p     = jaspNg::jasp_cell_num(p_f),
          lwr   = est_f - crit * se_f,
          upr   = est_f + crit * se_f
        )
      })

      # ── Random Effects Table ──
      vc_obj <- lme4::VarCorr(fit)
      vc_grp <- vc_obj[[g_safe]]
      re_params <- colnames(vc_grp)
      re_sds <- as.numeric(attr(vc_grp, "stddev"))
      re_corr <- attr(vc_grp, "correlation")
      re_rows <- lapply(seq_along(re_params), function(k) {
        corr_str <- if (k > 1L && is.matrix(re_corr) && nrow(re_corr) >= k && is.finite(re_corr[k, 1L])) {
          sprintf("%.3f", re_corr[k, 1L])
        } else {
          ""
        }
        list(
          source = if (k == 1L) display_names[[rvar]] else "",
          param  = .vm_format_model_label(re_params[k], amap, display_names, xlevels = xlevels_map),
          var    = re_sds[k]^2, std = re_sds[k], corr = corr_str
        )
      })
      sig_resid <- as.numeric(attr(vc_obj, "sc"))
      re_rows[[length(re_rows) + 1L]] <- list(source = "Residual", param = "", var = sig_resid^2, std = sig_resid, corr = "")

      # ── Precompute Plot Trajectories for ALL Clusters & Panels (so `nsamp` changes hit CAS!) ──
      base_row <- .vm_reference_row(df_mod, valid_vars, amap, numeric_cols, level_orders)
      plot_data <- list(
        y_all = y_vec, clusters_all = as.character(df_mod[[g_safe]]),
        cluster_levels = cluster_lvls, row_ids = rids,
        y_label = display_names[[dependent]], r_label = display_names[[rvar]]
      )
      if (length(valid_vars) == 0L) {
        re_blups <- stats::coef(fit)[[g_safe]][["(Intercept)"]]
        names(re_blups) <- rownames(stats::coef(fit)[[g_safe]])
        plot_data$has_x <- FALSE
        plot_data$pop_intercept <- as.numeric(lme4::fixef(fit)["(Intercept)"])
        plot_data$cluster_intercepts <- re_blups
      } else {
        # Classic Flexplot `make_formula_mixed`: v1 -> x, rvar -> color/lines, v2 -> col panels, v3 -> row panels
        x_var <- valid_vars[1L]; x_safe <- amap$to_safe[[x_var]]; x_is_num <- isTRUE(numeric_cols[[x_var]])
        col_var <- if (length(valid_vars) >= 2L) valid_vars[2L] else ""
        row_var <- if (length(valid_vars) >= 3L) valid_vars[3L] else ""

        panel_info <- function(v_nm) {
          if (!nzchar(v_nm)) {
            return(list(values = rep("__all__", nrow(df_mod)), labels = "__all__", reps = list(`__all__` = NULL), is_num = FALSE, title = ""))
          }
          vs <- amap$to_safe[[v_nm]]
          if (isTRUE(numeric_cols[[v_nm]])) {
            bn <- jaspGraphsNg::jg_bin_continuous(as.numeric(df_mod[[vs]]), n_bins = 3L)
            reps <- stats::setNames(lapply(bn$labels, function(bl) {
              sub_v <- as.numeric(df_mod[[vs]])[bn$values == bl]
              if (length(sub_v) > 0L) mean(sub_v) else mean(as.numeric(df_mod[[vs]]))
            }), bn$labels)
            return(list(values = bn$values, labels = bn$labels, reps = reps, is_num = TRUE, title = display_names[[v_nm]]))
          }
          lvls_p <- level_orders[[v_nm]]
          list(values = as.character(df_mod[[vs]]), labels = lvls_p,
               reps = stats::setNames(as.list(lvls_p), lvls_p), is_num = FALSE, title = display_names[[v_nm]])
        }

        c_info <- panel_info(col_var)
        r_info <- panel_info(row_var)

        plot_data$has_x      <- TRUE
        plot_data$x_is_num   <- x_is_num
        plot_data$x_label    <- display_names[[x_var]]
        plot_data$col_var    <- col_var
        plot_data$col_title  <- c_info$title
        plot_data$col_vals   <- c_info$values
        plot_data$col_levels <- c_info$labels
        plot_data$row_var    <- row_var
        plot_data$row_title  <- r_info$title
        plot_data$row_vals   <- r_info$values
        plot_data$row_levels <- r_info$labels

        if (x_is_num) {
          x_all <- as.numeric(df_mod[[x_safe]])
          x_grid_global <- seq(min(x_all), max(x_all), length.out = 60L)
          plot_data$x_all <- x_all
          plot_data$x_grid <- x_grid_global
        } else {
          x_lvls <- level_orders[[x_var]]
          plot_data$x_all <- as.character(df_mod[[x_safe]])
          plot_data$x_levels <- x_lvls
        }

        set_panel_col <- function(nd, v_nm, info, lbl) {
          if (!nzchar(v_nm)) return(nd)
          vs <- amap$to_safe[[v_nm]]
          nd[[vs]] <- if (isTRUE(info$is_num)) {
            rep(as.numeric(info$reps[[lbl]]), nrow(nd))
          } else {
            factor(rep(lbl, nrow(nd)), levels = level_orders[[v_nm]])
          }
          nd
        }

        panels_out <- list()
        for (rl in r_info$labels) {
          for (cl in c_info$labels) {
            pkey <- paste(rl, cl, sep = "|")
            idx_p <- which(r_info$values == rl & c_info$values == cl)
            if (x_is_num) {
              x_grid_p <- if (length(idx_p) >= 2L && max(x_all[idx_p]) > min(x_all[idx_p])) {
                seq(min(x_all[idx_p]), max(x_all[idx_p]), length.out = 60L)
              } else {
                x_grid_global
              }
              nd_pop <- base_row[rep(1L, length(x_grid_p)), , drop = FALSE]
              nd_pop[[x_safe]] <- x_grid_p
            } else {
              x_grid_p <- NULL
              nd_pop <- base_row[rep(1L, length(x_lvls)), , drop = FALSE]
              nd_pop[[x_safe]] <- factor(x_lvls, levels = x_lvls)
            }
            nd_pop <- set_panel_col(nd_pop, col_var, c_info, cl)
            nd_pop <- set_panel_col(nd_pop, row_var, r_info, rl)

            pop_c <- as.numeric(stats::predict(fit, newdata = nd_pop, re.form = NA))
            cl_c <- stats::setNames(lapply(cluster_lvls, function(c_nm) {
              nd_c <- nd_pop
              nd_c[[g_safe]] <- factor(rep(c_nm, nrow(nd_pop)), levels = cluster_lvls)
              as.numeric(stats::predict(fit, newdata = nd_c, re.form = NULL))
            }), cluster_lvls)
            panels_out[[pkey]] <- list(x_grid = x_grid_p, pop_curve = pop_c, cluster_curves = cl_c)
          }
        }
        plot_data$panels <- panels_out
      }

      list(
        n_obs            = n_obs,
        n_clusters       = n_clusters,
        avg_cluster_size = avg_cluster_size,
        reml_used        = isTRUE(reml),
        is_same_as_base  = is_same_as_base,
        icc              = icc_val,
        design_effect    = design_eff,
        r2_marg_base     = r2_base$r2_marg,
        r2_cond_base     = r2_base$r2_cond,
        r2_marg          = r2_full$r2_marg,
        r2_cond          = r2_full$r2_cond,
        resid_var_change = jaspNg::jasp_cell_num(resid_var_change),
        aic_base         = aic_base,
        bic_base         = bic_base,
        aic_full         = aic_full,
        bic_full         = bic_full,
        bf_full_vs_base  = jaspNg::jasp_cell_num(bf_full_vs_base),
        lrt_chisq        = jaspNg::jasp_cell_num(lrt_chisq),
        lrt_df           = jaspNg::jasp_cell_int(lrt_df),
        lrt_p            = jaspNg::jasp_cell_num(lrt_p),
        pred_diff_q      = as.numeric(pred_q),
        notes            = notes,
        fe_rows          = fe_rows,
        re_rows          = re_rows,
        fitted_cond      = as.numeric(stats::fitted(fit)),
        resid_cond       = as.numeric(stats::residuals(fit)),
        plot_data        = plot_data
      )
    })
  }

.build_mixedmod_model_plot_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(plot_data, nsamp, alpha, jitx, jity, width, height) {
    jaspNg::jasp_with_sandbox_guards({
      .vm_build_mixed_model_plot(plot_data, nsamp = nsamp, alpha = alpha, jitx = jitx, jity = jity, width = width, height = height)
    })
  }

#' Mixed Modeling analysis (`jaspVisualModelingNg`).
#' @export
mixedmod <- jaspNg::jasp_analysis(
  "mixedmod",
  options    = MixedmodOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  dep <- opts$dependent; rvar <- opts$rvariables
  if (is.null(dep) || !nzchar(dep) || is.null(rvar) || !nzchar(rvar)) {
    report$callout(
      id = "mixedmod_empty",
      content = "Assign a Dependent Variable and a Random (clustering) Variable to run Mixed Modeling.",
      level = "info", title = "Mixed Modeling"
    )
    return(report)
  }

  variables <- unique(as.character(opts$variables))
  variables <- variables[!is.na(variables) & nzchar(variables) & variables != dep & variables != rvar]
  proj_cols <- unique(c(dep, rvar, variables))
  sub <- data$select(proj_cols)
  decl_map <- .vm_build_decl_map(opts, proj_cols, fields = c("dependent", "variables"),
                                 forced = stats::setNames("nominal", rvar))

  parsed_terms <- .vm_parse_interaction_terms(
    raw_interactions = opts$interactions, variables = variables,
    flag_key = "randeff2", parallel_flags = opts$randeff2
  )
  fit <- .fit_mixedmod_step(
    sub = sub, dependent = dep, variables = variables, rvar = rvar, decl_map = decl_map,
    terms_key = .vm_terms_cas_key(parsed_terms), parsed_terms = parsed_terms, reml = opts$reml
  )
  if (!is.null(fit$error)) {
    report$callout(id = "mixedmod_err", content = as.character(fit$error), level = "warning", title = "Mixed Modeling")
    return(report)
  }

  # ── 1. ICC & Design Effect Table ──
  report$table(
    id      = "mixedmod_table_icc",
    title   = "ICC & Design Effect",
    columns = list(
      jaspNg::jasp_col("n_obs",      "N",                    "int"),
      jaspNg::jasp_col("n_clusters", "Clusters",             "int"),
      jaspNg::jasp_col("avg_size",   "Avg. Cluster Size",    "number"),
      jaspNg::jasp_col("icc",        "ICC",                  "number"),
      jaspNg::jasp_col("design_eff", "Design Effect",        "number"),
      jaspNg::jasp_col("r2_marg",    "Marginal R\u00b2",     "number"),
      jaspNg::jasp_col("r2_cond",    "Conditional R\u00b2",  "number"),
      jaspNg::jasp_col("resid_chg",  "Residual Var. Change", "number")
    ),
    rows = list(list(
      n_obs = fit$n_obs, n_clusters = fit$n_clusters, avg_size = fit$avg_cluster_size,
      icc = fit$icc, design_eff = fit$design_effect, r2_marg = fit$r2_marg,
      r2_cond = fit$r2_cond, resid_chg = fit$resid_var_change
    )),
    footnotes = jaspNg::jasp_make_footnotes(c(
      sprintf("Model fitted via %s using lme4::lmer(). ICC and design effect are computed from the random-intercept baseline model.",
              if (isTRUE(fit$reml_used)) "REML" else "ML"),
      fit$notes
    ), prefix = "mixedmod_icc_fn")
  )

  # ── 2. Model Comparison (Baseline vs Full via ML refit) ──
  report$table(
    id      = "mixedmod_table_modcomp",
    title   = "Model Comparison (ML Refit vs. Random-Intercept Baseline)",
    columns = list(
      jaspNg::jasp_col("model",     "Model",                "string"),
      jaspNg::jasp_col("aic",       "AIC",                  "number"),
      jaspNg::jasp_col("bic",       "BIC",                  "number"),
      jaspNg::jasp_col("bf",        "BF (vs. Baseline)",    "number"),
      jaspNg::jasp_col("chisq",     "\u03c7\u00b2",         "number"),
      jaspNg::jasp_col("df",        "df",                   "int"),
      jaspNg::jasp_col("p",         "p",                    "pvalue"),
      jaspNg::jasp_col("r2_marg",   "Marginal R\u00b2",     "number"),
      jaspNg::jasp_col("r2_cond",   "Conditional R\u00b2",  "number"),
      jaspNg::jasp_col("resid_chg", "Residual Var. Change", "number")
    ),
    rows = list(
      list(model = "Baseline: Random Intercept", aic = fit$aic_base, bic = fit$bic_base, bf = NULL,
           chisq = NULL, df = NULL, p = NULL, r2_marg = fit$r2_marg_base, r2_cond = fit$r2_cond_base, resid_chg = NULL),
      list(model = "Full Model", aic = fit$aic_full, bic = fit$bic_full, bf = fit$bf_full_vs_base,
           chisq = fit$lrt_chisq, df = fit$lrt_df, p = fit$lrt_p, r2_marg = fit$r2_marg, r2_cond = fit$r2_cond,
           resid_chg = fit$resid_var_change)
    ),
    footnotes = jaspNg::jasp_make_footnotes(c(
      "Models are refitted via Maximum Likelihood (ML) for AIC, BIC, Bayes factor, and likelihood-ratio chi-square comparisons.",
      if (!isTRUE(fit$is_same_as_base)) .vm_pred_diff_note(fit$pred_diff_q)
    ), prefix = "mixedmod_mc_fn")
  )

  # ── 3. Fixed Effects (`opts$fixeff`) ──
  if (isTRUE(opts$fixeff)) {
    report$table(
      id      = "mixedmod_table_fixed",
      title   = "Fixed Effects",
      columns = list(
        jaspNg::jasp_col("var",   "Variable",       "string"),
        jaspNg::jasp_col("est",   "Estimate",       "number"),
        jaspNg::jasp_col("sterr", "Standard Error", "number"),
        jaspNg::jasp_col("df",    "df",             "number"),
        jaspNg::jasp_col("t",     "t-statistic",    "number"),
        jaspNg::jasp_col("lwr",   "Lower",          "number", overtitle = "95% CI"),
        jaspNg::jasp_col("upr",   "Upper",          "number", overtitle = "95% CI"),
        jaspNg::jasp_col("p",     "p",              "pvalue")
      ),
      rows      = fit$fe_rows,
      footnotes = jaspNg::jasp_make_footnotes(
        sprintf(
          "Denominator degrees of freedom, p-values, and 95%% confidence intervals use the Satterthwaite approximation (%s).",
          if (isTRUE(fit$reml_used)) "REML" else "ML"
        ),
        prefix = "mixedmod_fe_fn"
      )
    )
  }

  # ── 4. Random Effects (`opts$randeff`) ──
  if (isTRUE(opts$randeff)) {
    report$table(
      id      = "mixedmod_table_random",
      title   = "Variability of Random Effects",
      columns = list(
        jaspNg::jasp_col("source", "Source",              "string"),
        jaspNg::jasp_col("param",  "Parameter",           "string"),
        jaspNg::jasp_col("var",    "Variance",            "number"),
        jaspNg::jasp_col("std",    "Standard Deviation",  "number"),
        jaspNg::jasp_col("corr",   "Corr (w/ Intercept)", "string")
      ),
      rows = fit$re_rows
    )
  }

  # ── 5. Plots ──
  if (isTRUE(opts$model)) {
    mp <- .build_mixedmod_model_plot_step(
      fit$plot_data, opts$nsamp, opts$alpha, opts$jitx, opts$jity, opts$plot_width, opts$plot_height
    )
    report$plot(
      id = "mixedmod_model_plot", title = "Plot of the Statistical Model",
      spec_or_chart = mp$chart,
      caption = sprintf("Solid black line shows population-average fixed effect; dashed colored lines show %d sampled cluster trajectories.", mp$n_shown),
      width = mp$width, height = mp$height
    )
  }

  if (isTRUE(opts$univariates)) {
    uni_cols <- unique(c(dep, variables, rvar))
    up <- .vm_univariate_plot_step(sub, uni_cols, decl_map, allow_ord_for = dep,
                                   width = opts$plot_width, height = opts$plot_height)
    if (!is.null(up)) {
      report$plot(id = "mixedmod_univariate_plot", title = "Univariate Plots",
                  spec_or_chart = up$chart, width = up$width, height = up$height)
    }
  }

  if (isTRUE(opts$residuals)) {
    dp <- .vm_diagnostics_plot_step(fit$fitted_cond, fit$resid_cond, width = opts$plot_width, height = opts$plot_height)
    if (!is.null(dp)) {
      report$plot(id = "mixedmod_diagnostics_plot", title = "Diagnostic Plots",
                  spec_or_chart = dp$chart, width = dp$width, height = dp$height)
    }
  }

  report
}
