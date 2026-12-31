# NEO JASP Mixed Modeling analysis (`mixedmod`) — R NG port of Classic `jaspVisualModeling::mixedmod`.
# Uses native `lme4::lmer()` (REML/ML) + `reformulas`, exact Flexplot ICC & design effect,
# Nakagawa-Schielzeth marginal/conditional R^2 + residual variance change, ML refit model
# comparison (AIC, BIC, BF, chi-sq, p), cluster-sampled random-effects Flexplot, and 4-panel diagnostics.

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
  beta <- as.numeric(lme4::fixef(fit))
  var_fixed <- stats::var(as.numeric(X %*% beta))
  if (!is.finite(var_fixed)) var_fixed <- 0.0

  vc <- lme4::VarCorr(fit)
  G <- as.matrix(vc[[g_safe]])
  # Extract observation-level random design matrix fromZt / Zlist
  Z_list <- lme4::getME(fit, "mmList")
  var_rand <- if (length(Z_list) >= 1L) {
    Z_obs <- as.matrix(Z_list[[1L]])
    if (ncol(Z_obs) == nrow(G)) {
      mean(rowSums((Z_obs %*% G) * Z_obs))
    } else {
      as.numeric(G[1L, 1L])
    }
  } else {
    as.numeric(G[1L, 1L])
  }
  if (!is.finite(var_rand) || var_rand < 0.0) var_rand <- 0.0
  var_resid <- stats::sigma(fit)^2
  denom <- var_fixed + var_rand + var_resid
  if (!is.finite(denom) || denom <= 0.0) {
    return(list(r2_marg = NA_real_, r2_cond = NA_real_, var_fixed = var_fixed, var_rand = var_rand, var_resid = var_resid))
  }
  list(
    r2_marg   = var_fixed / denom,
    r2_cond   = (var_fixed + var_rand) / denom,
    var_fixed = var_fixed,
    var_rand  = var_rand,
    var_resid = var_resid
  )
}

.fit_mixedmod_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(sub,
           dependent,
           dep_type_decl,
           variables,
           var_types_decl,
           rvar,
           terms_key,
           parsed_terms,
           reml) {
    .with_null_pdf({
      used_cols <- unique(c(dependent, rvar, variables))
      decl_map <- stats::setNames(rep("", length(used_cols)), used_cols)
      decl_map[[dependent]] <- as.character(dep_type_decl %||% "")[1L]
      decl_map[[rvar]] <- "nominal"
      for (i in seq_along(variables)) {
        if (variables[i] != rvar && i <= length(var_types_decl)) {
          decl_map[[variables[i]]] <- as.character(var_types_decl[i] %||% "")[1L]
        }
      }

      ext <- .vm_extract_complete_df(sub, used_cols, decl_types = decl_map, allow_ordinal_labels_for = dependent)
      if (nrow(ext$df) < 4L) {
        return(list(error = "At least 4 complete observations are required for Mixed Modeling."))
      }

      df_raw <- ext$df
      rids <- ext$row_ids
      display_names <- ext$display_names
      numeric_cols <- ext$numeric_cols
      level_orders <- ext$level_orders

      y_vec <- .vm_coerce_numeric(df_raw[[dependent]], allow_ordinal_labels = TRUE)
      if (any(!is.finite(y_vec)) || length(unique(y_vec)) < 2L) {
        return(list(error = "Dependent variable must be numeric with at least 2 distinct finite values."))
      }

      cluster_lvls <- level_orders[[rvar]] %||% .vm_ordered_levels(df_raw[[rvar]], observed_only = TRUE)
      if (length(cluster_lvls) < 2L) {
        return(list(error = sprintf("Random variable '%s' must have at least 2 distinct clusters.", display_names[[rvar]])))
      }

      amap <- jaspNg::jasp_alias_map(used_cols, prefix = "vm_")
      y_safe <- amap$to_safe[[dependent]]
      g_safe <- amap$to_safe[[rvar]]

      df_mod <- data.frame(row.names = seq_len(nrow(df_raw)))
      df_mod[[y_safe]] <- y_vec
      df_mod[[g_safe]] <- .vm_coerce_factor(df_raw[[rvar]], levels = cluster_lvls)

      valid_vars <- character(0)
      xlevels_map <- list()
      xlevels_map[[g_safe]] <- cluster_lvls
      for (v in variables) {
        if (identical(v, rvar)) next
        vs <- amap$to_safe[[v]]
        if (isTRUE(numeric_cols[[v]])) {
          df_mod[[vs]] <- .vm_coerce_numeric(df_raw[[v]], allow_ordinal_labels = TRUE)
          valid_vars <- c(valid_vars, v)
        } else {
          lvls <- level_orders[[v]]
          if (length(lvls) < 2L) next
          df_mod[[vs]] <- .vm_coerce_factor(df_raw[[v]], levels = lvls)
          xlevels_map[[vs]] <- lvls
          valid_vars <- c(valid_vars, v)
        }
      }

      fixed_parts <- character(0)
      rand_slopes <- character(0)
      if (length(valid_vars) > 0L) {
        for (tm in parsed_terms) {
          comps <- tm$components[tm$components %in% valid_vars]
          if (length(comps) == 0L) next
          safe_c <- unname(amap$to_safe[comps])
          term_str <- paste(safe_c, collapse = "*")
          fixed_parts <- c(fixed_parts, term_str)
          if (isTRUE(tm$flag)) {
            rand_slopes <- c(rand_slopes, paste(safe_c, collapse = ":"))
          }
        }
      }
      fixed_parts <- unique(fixed_parts)
      rand_slopes <- unique(rand_slopes)

      fixed_rhs <- if (length(fixed_parts) > 0L) paste(fixed_parts, collapse = " + ") else "1"
      rand_rhs <- if (length(rand_slopes) > 0L) paste(c("1", rand_slopes), collapse = " + ") else "1"

      fml_full <- stats::as.formula(
        sprintf("%s ~ %s + (%s | %s)", y_safe, fixed_rhs, rand_rhs, g_safe),
        env = baseenv()
      )
      fml_base <- stats::as.formula(
        sprintf("%s ~ 1 + (1 | %s)", y_safe, g_safe),
        env = baseenv()
      )

      notes <- character(0)
      # Confirm random-effect structure parsed cleanly via reformulas
      bars <- reformulas::findbars(fml_full)
      if (length(bars) == 0L) {
        return(list(error = "Failed to construct valid random-effects formula."))
      }

      ctrl <- lme4::lmerControl(check.conv.singular = lme4::.makeCC(action = "ignore", tol = 1e-4))
      fit_base <- tryCatch(
        suppressMessages(suppressWarnings(lme4::lmer(fml_base, data = df_mod, REML = isTRUE(reml), control = ctrl))),
        error = function(e) list(error = conditionMessage(e))
      )
      if (is.list(fit_base) && !inherits(fit_base, "merMod")) return(fit_base)

      is_same_as_base <- length(fixed_parts) == 0L && length(rand_slopes) == 0L
      if (is_same_as_base) {
        fit <- fit_base
      } else {
        fit <- tryCatch(
          suppressMessages(suppressWarnings(lme4::lmer(fml_full, data = df_mod, REML = isTRUE(reml), control = ctrl))),
          error = function(e) {
            if (length(rand_slopes) > 0L) {
              # Retry random-intercept only if random slopes exceed cluster capacity
              fml_ri <- stats::as.formula(sprintf("%s ~ %s + (1 | %s)", y_safe, fixed_rhs, g_safe), env = baseenv())
              notes <<- c(notes, paste0(
                "Random slope(s) could not be estimated (", conditionMessage(e),
                "); refitted with random intercept only."
              ))
              tryCatch(
                suppressMessages(suppressWarnings(lme4::lmer(fml_ri, data = df_mod, REML = isTRUE(reml), control = ctrl))),
                error = function(e2) list(error = conditionMessage(e2))
              )
            } else {
              list(error = conditionMessage(e))
            }
          }
        )
        if (is.list(fit) && !inherits(fit, "merMod")) return(fit)
      }

      if (isTRUE(lme4::isSingular(fit))) {
        notes <- c(notes, "Boundary (singular) fit: one or more random-effect variance components are near zero.")
      }
      conv_msgs <- fit@optinfo$conv$lme4$messages
      if (length(conv_msgs) > 0L) {
        notes <- c(notes, paste(as.character(conv_msgs), collapse = " "))
      }

      # ── Exact Classic Flexplot ICC & Design Effect (from baseline model, `icc.R`) ──
      n_obs <- nrow(df_mod)
      n_clusters <- length(cluster_lvls)
      avg_cluster_size <- n_obs / n_clusters
      vc_base_df <- as.data.frame(lme4::VarCorr(fit_base))
      tau0_base <- vc_base_df$vcov[1L]
      sig2_base <- vc_base_df$vcov[nrow(vc_base_df)]
      icc_val <- tau0_base / sum(vc_base_df$vcov)
      design_eff <- 1.0 + icc_val * (avg_cluster_size - 1.0)

      # ── Marginal / Conditional R^2 & Classic `rsq_change` variance reduction ──
      r2_full <- .mixedmod_nakagawa_r2(fit, g_safe)
      r2_base <- .mixedmod_nakagawa_r2(fit_base, g_safe)
      resid_var_change <- if (sig2_base > 0.0) (sig2_base - r2_full$var_resid) / sig2_base else NA_real_
      vc_full_df <- as.data.frame(lme4::VarCorr(fit))
      tau0_full <- vc_full_df$vcov[vc_full_df$grp == g_safe & vc_full_df$var1 == "(Intercept)" & is.na(vc_full_df$var2)][1L]
      intercept_var_change <- if (is.finite(tau0_base) && tau0_base > 0.0 && is.finite(tau0_full)) {
        (tau0_base - tau0_full) / tau0_base
      } else {
        NA_real_
      }

      # ── Model Comparison via ML refit (`model.comparison.R`) ──
      base_ml <- if (lme4::isREML(fit_base)) suppressMessages(suppressWarnings(lme4::refitML(fit_base))) else fit_base
      full_ml <- if (is_same_as_base) base_ml else if (lme4::isREML(fit)) suppressMessages(suppressWarnings(lme4::refitML(fit))) else fit
      aic_base <- stats::AIC(base_ml); bic_base <- stats::BIC(base_ml)
      aic_full <- stats::AIC(full_ml); bic_full <- stats::BIC(full_ml)
      ll_base <- as.numeric(stats::logLik(base_ml)); ll_full <- as.numeric(stats::logLik(full_ml))
      bf_full_vs_base <- if (is_same_as_base) 1.0 else .vm_bf_bic(bic_full, bic_base)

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

      # ── Fixed Effects Table ──
      fe_mat <- summary(fit, correlation = FALSE)$coefficients
      fe_rows <- list()
      for (rn in rownames(fe_mat)) {
        est_f <- as.numeric(fe_mat[rn, "Estimate"])
        se_f <- as.numeric(fe_mat[rn, "Std. Error"])
        t_f <- as.numeric(fe_mat[rn, "t value"])
        p_f <- 2.0 * stats::pnorm(-abs(t_f))
        fe_rows[[length(fe_rows) + 1L]] <- list(
          var   = .vm_format_coef_label(rn, xlevels_map, amap, display_names),
          est   = est_f,
          sterr = se_f,
          t     = t_f,
          p     = .clean_num(p_f),
          lwr   = est_f - 1.96 * se_f,
          upr   = est_f + 1.96 * se_f
        )
      }

      # ── Random Effects Table (SD, Variance, Correlation) ──
      vc_obj <- lme4::VarCorr(fit)
      vc_grp <- vc_obj[[g_safe]]
      re_params <- colnames(vc_grp)
      re_sds <- as.numeric(attr(vc_grp, "stddev"))
      re_vars <- re_sds^2
      re_corr <- attr(vc_grp, "correlation")
      re_rows <- list()
      for (k in seq_along(re_params)) {
        corr_str <- ""
        if (k > 1L && is.matrix(re_corr) && nrow(re_corr) >= k && is.finite(re_corr[k, 1L])) {
          corr_str <- sprintf("%.3f", re_corr[k, 1L])
        }
        re_rows[[length(re_rows) + 1L]] <- list(
          source = if (k == 1L) display_names[[rvar]] else "",
          param  = .vm_format_coef_label(re_params[k], xlevels_map, amap, display_names),
          var    = re_vars[k],
          std    = re_sds[k],
          corr   = corr_str
        )
      }
      sig_resid <- as.numeric(attr(vc_obj, "sc"))
      re_rows[[length(re_rows) + 1L]] <- list(
        source = "Residual",
        param  = "",
        var    = sig_resid^2,
        std    = sig_resid,
        corr   = ""
      )

      # ── Precompute Plot Trajectories for ALL Clusters (so `nsamp` changes hit CAS!) ──
      base_row <- df_mod[1L, , drop = FALSE]
      for (v in valid_vars) {
        vs <- amap$to_safe[[v]]
        if (isTRUE(numeric_cols[[v]])) {
          base_row[[vs]] <- mean(df_mod[[vs]])
        } else {
          lvls_v <- level_orders[[v]]
          base_row[[vs]] <- factor(.vm_mode_level(df_mod[[vs]], lvls_v), levels = lvls_v)
        }
      }

      if (length(valid_vars) == 0L) {
        re_blups <- stats::coef(fit)[[g_safe]][["(Intercept)"]]
        names(re_blups) <- rownames(stats::coef(fit)[[g_safe]])
        plot_data <- list(
          has_x              = FALSE,
          y_all              = y_vec,
          clusters_all       = as.character(df_mod[[g_safe]]),
          cluster_levels     = cluster_lvls,
          row_ids            = rids,
          y_label            = display_names[[dependent]],
          r_label            = display_names[[rvar]],
          pop_intercept      = as.numeric(lme4::fixef(fit)["(Intercept)"]),
          cluster_intercepts = re_blups
        )
      } else {
        x_var <- valid_vars[1L]
        x_safe <- amap$to_safe[[x_var]]
        x_is_num <- isTRUE(numeric_cols[[x_var]])
        if (x_is_num) {
          x_all <- as.numeric(df_mod[[x_safe]])
          x_grid <- seq(min(x_all), max(x_all), length.out = 60L)
          nd_pop <- base_row[rep(1L, length(x_grid)), , drop = FALSE]
          nd_pop[[x_safe]] <- x_grid
          pop_curve <- as.numeric(stats::predict(fit, newdata = nd_pop, re.form = NA))
          cl_curves <- stats::setNames(vector("list", length(cluster_lvls)), cluster_lvls)
          for (cl in cluster_lvls) {
            nd_c <- nd_pop
            nd_c[[g_safe]] <- factor(rep(cl, length(x_grid)), levels = cluster_lvls)
            cl_curves[[cl]] <- as.numeric(stats::predict(fit, newdata = nd_c, re.form = NULL))
          }
          plot_data <- list(
            has_x          = TRUE,
            x_is_num       = TRUE,
            x_label        = display_names[[x_var]],
            y_label        = display_names[[dependent]],
            r_label        = display_names[[rvar]],
            x_all          = x_all,
            y_all          = y_vec,
            clusters_all   = as.character(df_mod[[g_safe]]),
            cluster_levels = cluster_lvls,
            row_ids        = rids,
            x_grid         = x_grid,
            pop_curve      = pop_curve,
            cluster_curves = cl_curves
          )
        } else {
          x_lvls <- level_orders[[x_var]]
          nd_pop <- base_row[rep(1L, length(x_lvls)), , drop = FALSE]
          nd_pop[[x_safe]] <- factor(x_lvls, levels = x_lvls)
          pop_curve <- as.numeric(stats::predict(fit, newdata = nd_pop, re.form = NA))
          cl_curves <- stats::setNames(vector("list", length(cluster_lvls)), cluster_lvls)
          for (cl in cluster_lvls) {
            nd_c <- nd_pop
            nd_c[[g_safe]] <- factor(rep(cl, length(x_lvls)), levels = cluster_lvls)
            cl_curves[[cl]] <- as.numeric(stats::predict(fit, newdata = nd_c, re.form = NULL))
          }
          plot_data <- list(
            has_x          = TRUE,
            x_is_num       = FALSE,
            x_label        = display_names[[x_var]],
            y_label        = display_names[[dependent]],
            r_label        = display_names[[rvar]],
            x_all          = as.character(df_mod[[x_safe]]),
            x_levels       = x_lvls,
            y_all          = y_vec,
            clusters_all   = as.character(df_mod[[g_safe]]),
            cluster_levels = cluster_lvls,
            row_ids        = rids,
            pop_curve      = pop_curve,
            cluster_curves = cl_curves
          )
        }
      }

      fitted_cond <- as.numeric(stats::fitted(fit))
      resid_cond <- as.numeric(stats::residuals(fit))

      # Strip environments before releasing model objects; return pure serializable summary
      fit_stripped <- jaspNg::jasp_strip_model_env(fit)
      rm(fit_stripped)

      list(
        n_obs                = n_obs,
        n_clusters           = n_clusters,
        avg_cluster_size     = avg_cluster_size,
        reml_used            = isTRUE(reml),
        is_same_as_base      = is_same_as_base,
        icc                  = icc_val,
        design_effect        = design_eff,
        r2_marg_base         = r2_base$r2_marg,
        r2_cond_base         = r2_base$r2_cond,
        r2_marg              = r2_full$r2_marg,
        r2_cond              = r2_full$r2_cond,
        resid_var_change     = .clean_num(resid_var_change),
        intercept_var_change = .clean_num(intercept_var_change),
        aic_base             = aic_base,
        bic_base             = bic_base,
        ll_base              = ll_base,
        aic_full             = aic_full,
        bic_full             = bic_full,
        ll_full              = ll_full,
        bf_full_vs_base      = .clean_num(bf_full_vs_base),
        lrt_chisq            = .clean_num(lrt_chisq),
        lrt_df               = .clean_int(lrt_df),
        lrt_p                = .clean_num(lrt_p),
        pred_diff_q          = as.numeric(pred_q),
        notes                = notes,
        fe_rows              = fe_rows,
        re_rows              = re_rows,
        fitted_cond          = fitted_cond,
        resid_cond           = resid_cond,
        plot_data            = plot_data
      )
    })
  }

.build_mixedmod_model_plot_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(plot_data, nsamp, alpha, jitx, jity, width, height) {
    .with_null_pdf({
      .vm_build_mixed_model_plot(plot_data, nsamp = nsamp, alpha = alpha, jitx = jitx, jity = jity, width = width, height = height)
    })
  }

.build_mixedmod_uni_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(sub, dependent, dep_type_decl, variables, var_types_decl, rvar, width, height) {
    .with_null_pdf({
      cols <- unique(c(dependent, variables, rvar))
      decl_map <- stats::setNames(rep("", length(cols)), cols)
      decl_map[[dependent]] <- as.character(dep_type_decl %||% "")[1L]
      decl_map[[rvar]] <- "nominal"
      for (i in seq_along(variables)) {
        if (variables[i] != rvar && i <= length(var_types_decl)) {
          decl_map[[variables[i]]] <- as.character(var_types_decl[i] %||% "")[1L]
        }
      }
      ext <- .vm_extract_complete_df(sub, cols, decl_types = decl_map, allow_ordinal_labels_for = dependent)
      if (nrow(ext$df) == 0L) return(NULL)
      .vm_build_univariate_grid(ext$df, cols, ext$display_names, ext$numeric_cols, ext$level_orders,
                                bw = FALSE, width = width, height = height)
    })
  }

.build_mixedmod_diag_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fitted, resid, alpha, width, height) {
    .with_null_pdf({
      .vm_build_diagnostics_4panel(fitted, resid, alpha = alpha, bw = FALSE,
                                   width = max(560L, as.integer(width)), height = max(440L, as.integer(height)))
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

  dep <- opts$dependent
  rvar <- opts$rvariables
  if (is.null(dep) || !nzchar(dep) || is.null(rvar) || !nzchar(rvar)) {
    report$callout(
      id      = "mixedmod_empty",
      content = "Assign a Dependent Variable and a Random (clustering) Variable to run Mixed Modeling.",
      level   = "info",
      title   = "Mixed Modeling"
    )
    return(report)
  }

  variables <- unique(as.character(opts$variables))
  variables <- variables[!is.na(variables) & nzchar(variables) & variables != dep & variables != rvar]
  proj_cols <- unique(c(dep, rvar, variables))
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
    flag_key         = "randeff2",
    parallel_flags   = opts$randeff2
  )
  terms_key <- .vm_terms_cas_key(parsed_terms)

  fit <- .fit_mixedmod_step(
    sub            = sub,
    dependent      = dep,
    dep_type_decl  = dep_type_decl,
    variables      = variables,
    var_types_decl = var_types_decl,
    rvar           = rvar,
    terms_key      = terms_key,
    parsed_terms   = parsed_terms,
    reml           = opts$reml
  )

  if (!is.null(fit$error)) {
    report$callout(
      id      = "mixedmod_err",
      content = as.character(fit$error),
      level   = "warning",
      title   = "Mixed Modeling"
    )
    return(report)
  }

  # ── 1. ICC & Design Effect Table ──
  icc_notes <- c(
    sprintf("Model fitted via %s using lme4::lmer(). ICC and design effect are computed from the random-intercept baseline model.",
            if (isTRUE(fit$reml_used)) "REML" else "ML"),
    fit$notes
  )
  report$table(
    id      = "mixedmod_table_icc",
    title   = "ICC & Design Effect",
    columns = list(
      jaspNg::jasp_col("n_obs",       "N",                 "int"),
      jaspNg::jasp_col("n_clusters",  "Clusters",          "int"),
      jaspNg::jasp_col("avg_size",    "Avg. Cluster Size", "number"),
      jaspNg::jasp_col("icc",         "ICC",               "number"),
      jaspNg::jasp_col("design_eff",  "Design Effect",     "number"),
      jaspNg::jasp_col("r2_marg",     "Marginal R\u00b2",  "number"),
      jaspNg::jasp_col("r2_cond",     "Conditional R\u00b2","number"),
      jaspNg::jasp_col("resid_chg",   "Residual Var. Change","number")
    ),
    rows = list(list(
      n_obs      = fit$n_obs,
      n_clusters = fit$n_clusters,
      avg_size   = fit$avg_cluster_size,
      icc        = fit$icc,
      design_eff = fit$design_effect,
      r2_marg    = fit$r2_marg,
      r2_cond    = fit$r2_cond,
      resid_chg  = fit$resid_var_change
    )),
    footnotes = jaspNg::jasp_make_footnotes(icc_notes, prefix = "mixedmod_icc_fn")
  )

  # ── 2. Model Comparison (Baseline vs Full via ML refit) ──
  pq <- fit$pred_diff_q
  pq_note <- if (!isTRUE(fit$is_same_as_base) && length(pq) == 5L && all(is.finite(pq))) {
    sprintf(
      "Predicted difference quantiles (Full vs. Baseline): Min = %.3f, Q1 = %.3f, Median = %.3f, Q3 = %.3f, Max = %.3f.",
      pq[1L], pq[2L], pq[3L], pq[4L], pq[5L]
    )
  } else {
    NULL
  }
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
      list(
        model = "Baseline: Random Intercept",
        aic = fit$aic_base, bic = fit$bic_base, bf = NULL,
        chisq = NULL, df = NULL, p = NULL,
        r2_marg = fit$r2_marg_base, r2_cond = fit$r2_cond_base, resid_chg = NULL
      ),
      list(
        model = "Full Model",
        aic = fit$aic_full, bic = fit$bic_full, bf = fit$bf_full_vs_base,
        chisq = fit$lrt_chisq, df = fit$lrt_df, p = fit$lrt_p,
        r2_marg = fit$r2_marg, r2_cond = fit$r2_cond, resid_chg = fit$resid_var_change
      )
    ),
    footnotes = jaspNg::jasp_make_footnotes(c(
      "Models are refitted via Maximum Likelihood (ML) for AIC, BIC, Bayes factor, and likelihood-ratio chi-square comparisons.",
      pq_note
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
        jaspNg::jasp_col("t",     "t-statistic",    "number"),
        jaspNg::jasp_col("lwr",   "Lower",          "number", overtitle = "95% Wald CI"),
        jaspNg::jasp_col("upr",   "Upper",          "number", overtitle = "95% Wald CI"),
        jaspNg::jasp_col("p",     "p",              "pvalue")
      ),
      rows      = fit$fe_rows,
      footnotes = jaspNg::jasp_make_footnotes(
        "Confidence intervals and p-values use the asymptotic normal (Wald) approximation from lme4 t-statistics.",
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
        jaspNg::jasp_col("source", "Source",             "string"),
        jaspNg::jasp_col("param",  "Parameter",          "string"),
        jaspNg::jasp_col("var",    "Variance",           "number"),
        jaspNg::jasp_col("std",    "Standard Deviation", "number"),
        jaspNg::jasp_col("corr",   "Corr (w/ Intercept)","string")
      ),
      rows = fit$re_rows
    )
  }

  # ── 5. Plots ──
  if (isTRUE(opts$model)) {
    mp <- .build_mixedmod_model_plot_step(
      fit$plot_data, opts$nsamp, opts$alpha, opts$jitx, opts$jity,
      opts$plot_width, opts$plot_height
    )
    report$plot(
      id            = "mixedmod_model_plot",
      title         = "Plot of the Statistical Model",
      spec_or_chart = mp$chart,
      caption       = sprintf(
        "Solid black line shows population-average fixed effect; dashed colored lines show %d sampled cluster trajectories.",
        mp$n_shown
      ),
      width         = mp$width,
      height        = mp$height
    )
  }

  if (isTRUE(opts$univariates)) {
    up <- .build_mixedmod_uni_step(sub, dep, dep_type_decl, variables, var_types_decl,
                                   rvar, opts$plot_width, opts$plot_height)
    if (!is.null(up)) {
      report$plot(
        id            = "mixedmod_univariate_plot",
        title         = "Univariate Plots",
        spec_or_chart = up$chart,
        width         = up$width,
        height        = up$height
      )
    }
  }

  if (isTRUE(opts$residuals)) {
    dp <- .build_mixedmod_diag_step(fit$fitted_cond, fit$resid_cond, opts$alpha,
                                    opts$plot_width, opts$plot_height)
    if (!is.null(dp)) {
      report$plot(
        id            = "mixedmod_diagnostics_plot",
        title         = "Diagnostic Plots",
        spec_or_chart = dp$chart,
        width         = dp$width,
        height        = dp$height
      )
    }
  }

  report
}
