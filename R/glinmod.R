# NEO JASP Generalized Linear Modeling analysis (`glinmod`) — R NG port of Classic `jaspVisualModeling::glinmod`.
# Uses native `stats::glm()` (Normal/Logistic/Poisson/Gamma), `MASS::glm.nb()` (negativebinomial),
# `MASS::rlm()` (Robust), `mgcv::gam()` (GAM), Polynomial, and `stats::loess()` (Loess),
# with raw + exponentiated OR/IRR parameter estimates, CIs, p-values, AIC/BIC/BF/deviance
# model comparison, aligned/overlay response-scale Flexplot visualization, and 4-panel diagnostics.

GlinmodOptions <- jaspNg::jasp_options(
  dependent    = jaspNg::opt_var(default = NULL),
  variables    = jaspNg::opt_vars(default = character(0)),
  family       = jaspNg::opt_enum(
    c("Normal", "Logistic", "Poisson", "negativebinomial", "Gamma",
      "Robust", "GAM", "Polynomial", "Loess"),
    default = "Normal"
  ),
  link         = jaspNg::opt_string(default = ""),
  interactions = jaspNg::opt_any(default = list()),
  # Displays
  model        = jaspNg::opt_bool(default = TRUE),
  univariates  = jaspNg::opt_bool(default = FALSE),
  residuals    = jaspNg::opt_bool(default = FALSE),
  ests         = jaspNg::opt_bool(default = TRUE),
  # Plot controls
  alpha        = jaspNg::opt_number(default = 0.4, min = 0.0, max = 1.0),
  jitx         = jaspNg::opt_number(default = 0.0, min = 0.0, max = 0.5),
  jity         = jaspNg::opt_number(default = 0.0, min = 0.0, max = 0.5),
  theme        = jaspNg::opt_enum(c("JASP", "Black and white", "Minimal", "Classic", "Dark"), default = "JASP"),
  ghost        = jaspNg::opt_bool(default = TRUE),
  plot_width   = jaspNg::opt_int(default = 480L, min = 100L, max = 2400L, alias = "plotWidth"),
  plot_height  = jaspNg::opt_int(default = 320L, min = 100L, max = 2400L, alias = "plotHeight")
)

.glinmod_default_link <- function(family) {
  switch(as.character(family)[1L],
    Normal           = "identity",
    Logistic         = "logit",
    Poisson          = "log",
    negativebinomial = "log",
    Gamma            = "inverse",
    Robust           = "identity",
    GAM              = "identity",
    Polynomial       = "identity",
    Loess            = "identity",
    "identity"
  )
}

.glinmod_prepare_response <- function(raw_vec, is_num, dep_label, level_order, family) {
  if (identical(family, "Logistic")) {
    if (!isTRUE(is_num)) {
      lvls <- level_order %||% .vm_ordered_levels(raw_vec, observed_only = TRUE)
      if (length(lvls) != 2L) {
        return(list(error = sprintf(
          "Logistic regression requires a numeric 0/1 outcome or a categorical outcome with exactly two observed levels (found %d).",
          length(lvls)
        )))
      }
      y <- as.numeric(as.character(raw_vec) == lvls[2L])
      return(list(
        y      = y,
        y_note = sprintf("Modeling P(%s = %s) vs. reference '%s'.", dep_label, lvls[2L], lvls[1L])
      ))
    }
    y <- .vm_coerce_numeric(raw_vec, allow_ordinal_labels = TRUE)
    uniq <- sort(unique(y[is.finite(y)]))
    if (length(uniq) != 2L) {
      return(list(error = "Logistic regression requires a binary outcome with exactly two observed values (e.g. 0 and 1)."))
    }
    if (!all(uniq %in% c(0, 1))) {
      y_bin <- as.numeric(y == uniq[2L])
      return(list(
        y      = y_bin,
        y_note = sprintf("Recoded binary outcome: %g -> 0 (reference), %g -> 1.", uniq[1L], uniq[2L])
      ))
    }
    return(list(y = y, y_note = NULL))
  }

  y <- .vm_coerce_numeric(raw_vec, allow_ordinal_labels = TRUE)
  if (any(!is.finite(y))) {
    return(list(error = sprintf("Family '%s' requires a numeric Dependent Variable with finite observations.", family)))
  }
  if (family %in% c("Poisson", "negativebinomial") && any(y < 0)) {
    return(list(error = sprintf("Family '%s' requires non-negative count values (>= 0).", family)))
  }
  if (identical(family, "Gamma") && any(y <= 0)) {
    return(list(error = "Gamma family requires strictly positive values (> 0)."))
  }
  y_note <- NULL
  if (family %in% c("Poisson", "negativebinomial") && any(abs(y - round(y)) > 1e-8)) {
    y_note <- "Dependent variable contains non-integer values; count likelihood approximations may be inaccurate."
  }
  list(y = y, y_note = y_note)
}

# Precompute response-scale model prediction curves across (row_panel, col_panel, grp)
.glinmod_compute_curves <- function(fit, df_mod, variables, amap, numeric_cols, level_orders, family) {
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
        yh <- tryCatch({
          if (inherits(fit, "glm") || inherits(fit, "gam")) {
            as.numeric(stats::predict(fit, newdata = nd, type = "response"))
          } else {
            as.numeric(stats::predict(fit, newdata = nd))
          }
        }, error = function(e) rep(NA_real_, length(x_grid)))
        ok <- is.finite(yh)
        if (any(ok)) {
          curves[[paste(rl, cl, gl, sep = "|")]] <- list(x = x_grid[ok], y = yh[ok])
        }
      }
    }
  }
  curves
}

# Binned logit residuals for Logistic diagnostic plots (matching `visualize.glm.R`)
.glinmod_logistic_binned_resids <- function(eta, y_bin, n_bins = 10L) {
  n <- length(eta)
  if (n < 6L) return(NULL)
  nb <- min(as.integer(n_bins), max(3L, as.integer(n %/% 5L)))
  brks <- unique(stats::quantile(eta, probs = seq(0, 1, length.out = nb + 1L), names = FALSE))
  if (length(brks) < 3L) return(NULL)
  b_id <- findInterval(eta, brks, rightmost.closed = TRUE)
  x_c <- numeric(0); r_b <- numeric(0)
  for (bi in sort(unique(b_id))) {
    idx <- which(b_id == bi)
    if (length(idx) == 0L) next
    p_obs <- mean(y_bin[idx])
    n_b <- length(idx)
    p_c <- max(0.5 / n_b, min((n_b - 0.5) / n_b, p_obs))
    obs_logit <- log(p_c / (1.0 - p_c))
    xc <- mean(eta[idx])
    x_c <- c(x_c, xc)
    r_b <- c(r_b, obs_logit - xc)
  }
  list(x = x_c, r = r_b)
}

.fit_glinmod_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(sub,
           dependent,
           dep_type_decl,
           variables,
           var_types_decl,
           family,
           link_override,
           terms_key,
           parsed_terms) {
    .with_null_pdf({
      used_cols <- unique(c(dependent, variables))
      decl_map <- stats::setNames(rep("", length(used_cols)), used_cols)
      decl_map[[dependent]] <- as.character(dep_type_decl %||% "")[1L]
      for (i in seq_along(variables)) {
        if (i <= length(var_types_decl)) decl_map[[variables[i]]] <- as.character(var_types_decl[i] %||% "")[1L]
      }

      ext <- .vm_extract_complete_df(
        sub, used_cols, decl_types = decl_map,
        allow_ordinal_labels_for = if (identical(family, "Logistic")) character(0) else dependent
      )
      if (nrow(ext$df) < 3L) {
        return(list(error = "At least 3 complete observations are required for Generalized Linear Modeling."))
      }

      df_raw <- ext$df
      rids <- ext$row_ids
      display_names <- ext$display_names
      numeric_cols <- ext$numeric_cols
      level_orders <- ext$level_orders

      resp <- .glinmod_prepare_response(
        df_raw[[dependent]], isTRUE(numeric_cols[[dependent]]),
        display_names[[dependent]], level_orders[[dependent]], family
      )
      if (!is.null(resp$error)) return(list(error = resp$error))
      y_vec <- resp$y

      amap <- jaspNg::jasp_alias_map(used_cols, prefix = "vm_")
      y_safe <- amap$to_safe[[dependent]]
      df_mod <- data.frame(row.names = seq_len(nrow(df_raw)))
      df_mod[[y_safe]] <- y_vec

      valid_vars <- character(0)
      xlevels_map <- list()
      for (v in variables) {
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
      if (length(valid_vars) == 0L) {
        return(list(error = "Assign at least one Independent Variable with >= 2 distinct values."))
      }

      rhs_parts <- character(0)
      for (tm in parsed_terms) {
        comps <- tm$components[tm$components %in% valid_vars]
        if (length(comps) == 0L) next
        rhs_parts <- c(rhs_parts, paste(unname(amap$to_safe[comps]), collapse = "*"))
      }
      rhs_parts <- unique(rhs_parts)
      if (length(rhs_parts) == 0L) rhs_parts <- unname(amap$to_safe[valid_vars])

      def_link <- .glinmod_default_link(family)
      req_link <- tolower(trimws(as.character(link_override %||% "")[1L]))
      allowed_links <- switch(family,
        Normal   = c("identity", "log", "inverse"),
        Logistic = c("logit", "probit", "cloglog", "cauchit", "log"),
        Poisson  = c("log", "identity", "sqrt"),
        Gamma    = c("inverse", "identity", "log"),
        c(def_link)
      )
      eff_link <- if (nzchar(req_link) && req_link %in% allowed_links) req_link else def_link

      fml <- stats::as.formula(paste(y_safe, "~", paste(rhs_parts, collapse = " + ")), env = baseenv())
      fml_null <- stats::as.formula(paste(y_safe, "~ 1"), env = baseenv())

      notes <- character(0)
      if (!is.null(resp$y_note)) notes <- c(notes, resp$y_note)
      if (identical(eff_link, def_link)) {
        notes <- c(notes, sprintf("Note: the default link for %s was used (the %s function).", tolower(family), eff_link))
      } else {
        notes <- c(notes, sprintf("Custom link '%s' was used for %s family.", eff_link, family))
      }

      n_obs <- nrow(df_mod)
      est_rows <- list()
      smooth_rows <- list()
      stat_label <- "z"
      use_exp <- FALSE
      exp_label <- NULL
      use_inv <- FALSE
      theta_val <- NULL; theta_se <- NULL
      disp_val <- NULL
      null_dev <- NA_real_; resid_dev <- NA_real_
      df_null <- n_obs - 1L; df_resid <- NA_integer_
      aic_val <- NA_real_; bic_val <- NA_real_
      bf_null <- NA_real_; dev_stat <- NA_real_; dev_df <- NA_integer_; dev_p <- NA_real_
      r2_like <- NA_real_
      fitted_resp <- numeric(0); resid_diag <- numeric(0)
      binned_diag <- NULL

      # ── Dispatch by Engine / Family ──
      if (family %in% c("Normal", "Logistic", "Poisson", "Gamma", "Polynomial")) {
        if (identical(family, "Polynomial")) {
          poly_terms <- character(0)
          for (v in valid_vars) {
            vs <- amap$to_safe[[v]]
            if (isTRUE(numeric_cols[[v]]) && length(unique(df_mod[[vs]])) >= 3L) {
              poly_terms <- c(poly_terms, paste0("I(", vs, "^2)"))
            }
          }
          if (length(poly_terms) > 0L) {
            fml <- stats::as.formula(paste(y_safe, "~", paste(unique(c(rhs_parts, poly_terms)), collapse = " + ")), env = baseenv())
          }
        }
        fam_obj <- switch(family,
          Normal     = stats::gaussian(link = eff_link),
          Polynomial = stats::gaussian(link = "identity"),
          Logistic   = stats::binomial(link = eff_link),
          Poisson    = stats::poisson(link = eff_link),
          Gamma      = stats::Gamma(link = eff_link)
        )
        fit <- tryCatch(
          suppressWarnings(stats::glm(fml, data = df_mod, family = fam_obj)),
          error = function(e) list(error = conditionMessage(e))
        )
        if (is.list(fit) && !inherits(fit, "glm")) return(fit)
        fit_null <- suppressWarnings(stats::glm(fml_null, data = df_mod, family = fam_obj))

        smry <- summary(fit)
        coef_mat <- smry$coefficients
        stat_label <- if (family %in% c("Normal", "Gamma", "Polynomial")) "t" else "z"
        use_exp <- (identical(family, "Logistic") && identical(eff_link, "logit")) ||
                   (identical(family, "Poisson") && identical(eff_link, "log"))
        exp_label <- if (identical(family, "Logistic")) "Odds Ratio" else if (identical(family, "Poisson")) "Rate Ratio" else NULL
        use_inv <- identical(family, "Gamma") && identical(eff_link, "inverse")

        df_resid <- as.integer(fit$df.residual)
        df_null <- as.integer(fit$df.null)
        crit <- if (identical(stat_label, "t") && is.finite(df_resid) && df_resid > 0L) stats::qt(0.975, df = df_resid) else stats::qnorm(0.975)

        for (rn in rownames(coef_mat)) {
          b <- as.numeric(coef_mat[rn, 1L])
          se <- as.numeric(coef_mat[rn, 2L])
          st <- as.numeric(coef_mat[rn, 3L])
          pv <- as.numeric(coef_mat[rn, 4L])
          lo <- b - crit * se; hi <- b + crit * se
          row_e <- list(
            term = .vm_format_coef_label(rn, fit$xlevels, amap, display_names),
            est = b, se = se, stat = st, p = .clean_num(pv), lwr = lo, upr = hi
          )
          if (use_exp) {
            row_e$exp_est <- exp(max(-30.0, min(30.0, b)))
            row_e$exp_lwr <- exp(max(-30.0, min(30.0, lo)))
            row_e$exp_upr <- exp(max(-30.0, min(30.0, hi)))
          } else if (use_inv) {
            row_e$inv_est <- if (abs(b) > 1e-12) 1.0 / b else NA_real_
          }
          est_rows[[length(est_rows) + 1L]] <- row_e
        }

        null_dev <- as.numeric(fit$null.deviance)
        resid_dev <- as.numeric(fit$deviance)
        disp_val <- if (family %in% c("Normal", "Gamma", "Polynomial")) as.numeric(smry$dispersion) else NULL
        aic_val <- stats::AIC(fit); bic_val <- stats::BIC(fit)
        bf_null <- .vm_bf_bic(bic_val, stats::BIC(fit_null))
        ll_f <- as.numeric(stats::logLik(fit)); ll_0 <- as.numeric(stats::logLik(fit_null))
        r2_like <- if (family %in% c("Normal", "Polynomial")) {
          if (null_dev > 0) 1.0 - resid_dev / null_dev else 0.0
        } else if (is.finite(ll_0) && abs(ll_0) > 1e-12) {
          1.0 - ll_f / ll_0
        } else {
          if (null_dev > 0) 1.0 - resid_dev / null_dev else NA_real_
        }
        test_type <- if (family %in% c("Normal", "Gamma", "Polynomial")) "F" else "Chisq"
        an <- tryCatch(suppressWarnings(stats::anova(fit_null, fit, test = test_type)), error = function(e) NULL)
        if (!is.null(an) && nrow(an) >= 2L) {
          dev_df <- as.integer(an$Df[2L])
          dev_stat <- if (identical(test_type, "F")) as.numeric(an$F[2L]) else as.numeric(an$Deviance[2L])
          p_col <- grep("^Pr\\(", colnames(an), value = TRUE)[1L]
          if (!is.na(p_col)) dev_p <- as.numeric(an[[p_col]][2L])
        }
        fitted_resp <- as.numeric(stats::fitted(fit))
        resid_diag <- as.numeric(stats::residuals(fit, type = "deviance"))
        if (identical(family, "Logistic")) {
          eta_fit <- as.numeric(stats::predict(fit, type = "link"))
          binned_diag <- .glinmod_logistic_binned_resids(eta_fit, y_vec)
        }
      } else if (identical(family, "negativebinomial")) {
        fit <- tryCatch(
          suppressWarnings(MASS::glm.nb(fml, data = df_mod)),
          error = function(e) list(error = conditionMessage(e))
        )
        if (is.list(fit) && !inherits(fit, "glm")) return(fit)
        fit_null <- tryCatch(
          suppressWarnings(MASS::glm.nb(fml_null, data = df_mod)),
          error = function(e) suppressWarnings(stats::glm(fml_null, data = df_mod, family = stats::poisson()))
        )
        smry <- summary(fit)
        coef_mat <- smry$coefficients
        stat_label <- "z"; use_exp <- TRUE; exp_label <- "Rate Ratio"
        crit <- stats::qnorm(0.975)
        for (rn in rownames(coef_mat)) {
          b <- as.numeric(coef_mat[rn, 1L]); se <- as.numeric(coef_mat[rn, 2L])
          st <- as.numeric(coef_mat[rn, 3L]); pv <- as.numeric(coef_mat[rn, 4L])
          lo <- b - crit * se; hi <- b + crit * se
          est_rows[[length(est_rows) + 1L]] <- list(
            term = .vm_format_coef_label(rn, fit$xlevels, amap, display_names),
            est = b, se = se, stat = st, p = .clean_num(pv), lwr = lo, upr = hi,
            exp_est = exp(max(-30.0, min(30.0, b))),
            exp_lwr = exp(max(-30.0, min(30.0, lo))),
            exp_upr = exp(max(-30.0, min(30.0, hi)))
          )
        }
        theta_val <- as.numeric(fit$theta)
        theta_se <- as.numeric(fit$SE.theta)
        null_dev <- as.numeric(fit$null.deviance)
        resid_dev <- as.numeric(fit$deviance)
        df_resid <- as.integer(fit$df.residual)
        df_null <- as.integer(fit$df.null)
        aic_val <- stats::AIC(fit); bic_val <- stats::BIC(fit)
        bf_null <- .vm_bf_bic(bic_val, stats::BIC(fit_null))
        ll_f <- as.numeric(stats::logLik(fit)); ll_0 <- as.numeric(stats::logLik(fit_null))
        r2_like <- if (is.finite(ll_0) && abs(ll_0) > 1e-12) 1.0 - ll_f / ll_0 else NA_real_
        dev_stat <- max(0.0, 2.0 * (ll_f - ll_0))
        dev_df <- max(1L, as.integer(attr(stats::logLik(fit), "df") - attr(stats::logLik(fit_null), "df")))
        dev_p <- stats::pchisq(dev_stat, df = dev_df, lower.tail = FALSE)
        fitted_resp <- as.numeric(stats::fitted(fit))
        resid_diag <- as.numeric(stats::residuals(fit, type = "deviance"))
      } else if (identical(family, "Robust")) {
        fit <- tryCatch(
          suppressWarnings(MASS::rlm(fml, data = df_mod)),
          error = function(e) list(error = conditionMessage(e))
        )
        if (is.list(fit) && !inherits(fit, "rlm")) return(fit)
        fit_null <- suppressWarnings(MASS::rlm(fml_null, data = df_mod))
        smry <- summary(fit)
        coef_mat <- smry$coefficients
        stat_label <- "t"
        df_resid <- as.integer(n_obs - nrow(coef_mat))
        crit <- if (df_resid > 0L) stats::qt(0.975, df = df_resid) else 1.96
        for (rn in rownames(coef_mat)) {
          b <- as.numeric(coef_mat[rn, "Value"])
          se <- as.numeric(coef_mat[rn, "Std. Error"])
          st <- as.numeric(coef_mat[rn, "t value"])
          pv <- if (df_resid > 0L) 2.0 * stats::pt(-abs(st), df = df_resid) else 2.0 * stats::pnorm(-abs(st))
          est_rows[[length(est_rows) + 1L]] <- list(
            term = .vm_format_coef_label(rn, fit$xlevels, amap, display_names),
            est = b, se = se, stat = st, p = .clean_num(pv),
            lwr = b - crit * se, upr = b + crit * se
          )
        }
        fitted_resp <- as.numeric(stats::fitted(fit))
        resid_diag <- as.numeric(stats::residuals(fit))
        r0 <- as.numeric(stats::residuals(fit_null))
        null_dev <- sum(r0^2); resid_dev <- sum(resid_diag^2)
        disp_val <- as.numeric(smry$sigma)^2
        aic_val <- stats::AIC(fit); bic_val <- stats::BIC(fit)
        bf_null <- .vm_bf_bic(bic_val, stats::BIC(fit_null))
        r2_like <- if (null_dev > 0) 1.0 - resid_dev / null_dev else 0.0
        dev_df <- max(1L, nrow(coef_mat) - 1L)
        dev_stat <- if (df_resid > 0L && resid_dev > 0) ((null_dev - resid_dev) / dev_df) / (resid_dev / df_resid) else NA_real_
        dev_p <- if (is.finite(dev_stat)) stats::pf(dev_stat, dev_df, df_resid, lower.tail = FALSE) else NA_real_
      } else if (identical(family, "GAM")) {
        gam_parts <- character(0)
        for (v in valid_vars) {
          vs <- amap$to_safe[[v]]
          if (isTRUE(numeric_cols[[v]])) {
            nu <- length(unique(df_mod[[vs]]))
            if (nu >= 5L) {
              k_val <- min(10L, max(3L, nu - 1L))
              gam_parts <- c(gam_parts, sprintf("s(%s, k = %d)", vs, k_val))
            } else {
              gam_parts <- c(gam_parts, vs)
            }
          } else {
            gam_parts <- c(gam_parts, vs)
          }
        }
        fml_gam <- stats::as.formula(paste(y_safe, "~", paste(gam_parts, collapse = " + ")), env = baseenv())
        fit <- tryCatch(
          suppressWarnings(mgcv::gam(fml_gam, data = df_mod)),
          error = function(e) list(error = conditionMessage(e))
        )
        if (is.list(fit) && !inherits(fit, "gam")) return(fit)
        fit_null <- suppressWarnings(mgcv::gam(fml_null, data = df_mod))
        smry <- summary(fit)
        p_mat <- smry$p.table
        stat_label <- "t"
        df_resid <- as.integer(round(fit$df.residual))
        crit <- if (is.finite(fit$df.residual) && fit$df.residual > 1) stats::qt(0.975, df = fit$df.residual) else 1.96
        for (rn in rownames(p_mat)) {
          b <- as.numeric(p_mat[rn, 1L]); se <- as.numeric(p_mat[rn, 2L])
          st <- as.numeric(p_mat[rn, 3L]); pv <- as.numeric(p_mat[rn, 4L])
          est_rows[[length(est_rows) + 1L]] <- list(
            term = .vm_format_coef_label(rn, xlevels_map, amap, display_names),
            est = b, se = se, stat = st, p = .clean_num(pv),
            lwr = b - crit * se, upr = b + crit * se
          )
        }
        if (!is.null(smry$s.table) && nrow(smry$s.table) > 0L) {
          for (sn in rownames(smry$s.table)) {
            smooth_rows[[length(smooth_rows) + 1L]] <- list(
              term   = .vm_format_term_label(sn, amap, display_names),
              edf    = as.numeric(smry$s.table[sn, "edf"]),
              ref_df = as.numeric(smry$s.table[sn, "Ref.df"]),
              f      = as.numeric(smry$s.table[sn, "F"]),
              p      = .clean_num(as.numeric(smry$s.table[sn, "p-value"]))
            )
          }
        }
        null_dev <- as.numeric(fit$null.deviance)
        resid_dev <- as.numeric(fit$deviance)
        disp_val <- as.numeric(smry$scale)
        aic_val <- stats::AIC(fit); bic_val <- stats::BIC(fit)
        bf_null <- .vm_bf_bic(bic_val, stats::BIC(fit_null))
        r2_like <- as.numeric(smry$dev.expl)
        an <- tryCatch(suppressWarnings(stats::anova(fit_null, fit, test = "F")), error = function(e) NULL)
        if (!is.null(an) && nrow(an) >= 2L) {
          dev_df <- as.integer(round(an$Df[2L]))
          dev_stat <- as.numeric(an$F[2L])
          p_col <- grep("^Pr\\(", colnames(an), value = TRUE)[1L]
          if (!is.na(p_col)) dev_p <- as.numeric(an[[p_col]][2L])
        }
        fitted_resp <- as.numeric(stats::fitted(fit))
        resid_diag <- as.numeric(stats::residuals(fit, type = "deviance"))
      } else if (identical(family, "Loess")) {
        num_vars <- valid_vars[vapply(valid_vars, function(v) isTRUE(numeric_cols[[v]]), logical(1L))]
        if (length(num_vars) == 0L || length(num_vars) > 4L) {
          return(list(error = "Loess modeling requires 1 to 4 numeric independent variables."))
        }
        fml_lo <- stats::as.formula(paste(y_safe, "~", paste(unname(amap$to_safe[num_vars]), collapse = " + ")), env = baseenv())
        fit <- tryCatch(
          suppressWarnings(stats::loess(fml_lo, data = df_mod, control = stats::loess.control(surface = "direct"))),
          error = function(e) list(error = conditionMessage(e))
        )
        if (is.list(fit) && !inherits(fit, "loess")) return(fit)
        fitted_resp <- as.numeric(stats::fitted(fit))
        resid_diag <- as.numeric(stats::residuals(fit))
        null_dev <- sum((y_vec - mean(y_vec))^2)
        resid_dev <- sum(resid_diag^2)
        df_resid <- as.integer(round(n_obs - fit$enp))
        r2_like <- if (null_dev > 0) 1.0 - resid_dev / null_dev else 0.0
        disp_val <- fit$s^2
        # Gaussian-approx AIC/BIC using equivalent number of parameters
        k_lo <- fit$enp + 1.0
        ll_lo <- -0.5 * n_obs * (log(2 * pi) + 1.0 - log(n_obs) + log(max(resid_dev, 1e-300)))
        aic_val <- -2.0 * ll_lo + 2.0 * k_lo
        bic_val <- -2.0 * ll_lo + log(n_obs) * k_lo
        ll_0 <- -0.5 * n_obs * (log(2 * pi) + 1.0 - log(n_obs) + log(max(null_dev, 1e-300)))
        bic_0 <- -2.0 * ll_0 + log(n_obs) * 2.0
        bf_null <- .vm_bf_bic(bic_val, bic_0)
        notes <- c(notes, sprintf("Non-parametric LOESS fit with equivalent number of parameters (ENP) = %.2f.", fit$enp))
      } else {
        return(list(error = sprintf("Unsupported GLM family '%s'.", family)))
      }

      model_curves <- .glinmod_compute_curves(fit, df_mod, valid_vars, amap, numeric_cols, level_orders, family)

      # Strip environments from fit before returning pure serializable summary
      fit_stripped <- jaspNg::jasp_strip_model_env(fit)
      rm(fit_stripped)

      list(
        family       = family,
        link         = eff_link,
        stat_label   = stat_label,
        use_exp      = use_exp,
        exp_label    = exp_label,
        use_inv      = use_inv,
        n_obs        = n_obs,
        null_dev     = .clean_num(null_dev),
        resid_dev    = .clean_num(resid_dev),
        df_null      = .clean_int(df_null),
        df_resid     = .clean_int(df_resid),
        dispersion   = .clean_num(disp_val),
        theta        = .clean_num(theta_val),
        theta_se     = .clean_num(theta_se),
        aic          = .clean_num(aic_val),
        bic          = .clean_num(bic_val),
        bf_null      = .clean_num(bf_null),
        dev_stat     = .clean_num(dev_stat),
        dev_df       = .clean_int(dev_df),
        dev_p        = .clean_num(dev_p),
        r2_like      = .clean_num(r2_like),
        est_rows     = est_rows,
        smooth_rows  = smooth_rows,
        notes        = notes,
        valid_vars   = valid_vars,
        y_vec        = y_vec,
        row_ids      = rids,
        dep_label    = display_names[[dependent]],
        dep_is_num   = isTRUE(numeric_cols[[dependent]]),
        fitted_resp  = fitted_resp,
        resid_diag   = resid_diag,
        binned_diag  = binned_diag,
        model_curves = model_curves
      )
    })
  }

.build_glinmod_model_plot_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(sub, dependent, dep_type_decl, variables, var_types_decl,
           fit_summary, alpha, jitx, jity, ghost, width, height) {
    .with_null_pdf({
      valid_vars <- fit_summary$valid_vars
      used_cols <- unique(c(dependent, valid_vars))
      decl_map <- stats::setNames(rep("", length(used_cols)), used_cols)
      decl_map[[dependent]] <- as.character(dep_type_decl %||% "")[1L]
      for (i in seq_along(variables)) {
        if (variables[i] %in% used_cols && i <= length(var_types_decl)) {
          decl_map[[variables[i]]] <- as.character(var_types_decl[i] %||% "")[1L]
        }
      }
      ext <- .vm_extract_complete_df(
        sub, used_cols, decl_types = decl_map,
        allow_ordinal_labels_for = if (identical(fit_summary$family, "Logistic")) character(0) else dependent
      )
      df_work <- ext$df
      for (c_nm in used_cols) {
        if (isTRUE(ext$numeric_cols[[c_nm]])) {
          df_work[[c_nm]] <- .vm_coerce_numeric(df_work[[c_nm]], allow_ordinal_labels = TRUE)
        }
      }

      # Logistic with numeric primary predictor: aligned/overlay probability plot
      if (identical(fit_summary$family, "Logistic") && length(valid_vars) >= 1L && isTRUE(ext$numeric_cols[[valid_vars[1L]]])) {
        x_var <- valid_vars[1L]
        x_all <- as.numeric(df_work[[x_var]])
        bin_or_cat <- function(col_nm) {
          if (isTRUE(ext$numeric_cols[[col_nm]])) {
            jaspGraphsNg::jg_bin_continuous(as.numeric(df_work[[col_nm]]), n_bins = 3L)
          } else {
            lvls <- ext$level_orders[[col_nm]] %||% .vm_ordered_levels(df_work[[col_nm]], observed_only = TRUE)
            list(values = as.character(df_work[[col_nm]]), labels = lvls)
          }
        }
        grp_var <- if (length(valid_vars) >= 2L) valid_vars[2L] else ""
        col_var <- if (length(valid_vars) >= 3L) valid_vars[3L] else ""
        row_var <- if (length(valid_vars) >= 4L) valid_vars[4L] else ""

        g_ext <- if (nzchar(grp_var)) bin_or_cat(grp_var) else list(values = rep("__all__", length(x_all)), labels = "__all__")
        c_ext <- if (nzchar(col_var)) bin_or_cat(col_var) else list(values = rep("__all__", length(x_all)), labels = "__all__")
        r_ext <- if (nzchar(row_var)) bin_or_cat(row_var) else list(values = rep("__all__", length(x_all)), labels = "__all__")

        return(.vm_build_logistic_overlay_plot(
          x_all      = x_all,
          y_bin      = fit_summary$y_vec,
          row_ids    = fit_summary$row_ids,
          x_label    = ext$display_names[[x_var]],
          y_label    = sprintf("P(%s)", fit_summary$dep_label),
          grp_vals   = g_ext$values,
          grp_levels = g_ext$labels,
          grp_label  = if (nzchar(grp_var)) ext$display_names[[grp_var]] else "",
          col_vals   = c_ext$values,
          col_levels = c_ext$labels,
          col_title  = if (nzchar(col_var)) ext$display_names[[col_var]] else "",
          row_vals   = r_ext$values,
          row_levels = r_ext$labels,
          row_title  = if (nzchar(row_var)) ext$display_names[[row_var]] else "",
          curves     = fit_summary$model_curves,
          alpha      = as.numeric(alpha),
          jitx       = as.numeric(jitx),
          jity       = as.numeric(jity),
          ghost      = isTRUE(ghost) && length(valid_vars) >= 3L && length(valid_vars) < 4L,
          width      = as.integer(width),
          height     = as.integer(height)
        ))
      }

      # Replace DV column with numeric y_vec for response-scale plotting (e.g., Logistic w/ categorical X)
      df_work[[dependent]] <- fit_summary$y_vec
      num_cols_plot <- ext$numeric_cols
      num_cols_plot[[dependent]] <- TRUE

      plot_vars <- valid_vars[seq_len(min(2L, length(valid_vars)))]
      panel_vars <- if (length(valid_vars) >= 3L) valid_vars[3:min(4L, length(valid_vars))] else character(0)

      jaspGraphsNg::jg_render_flexplot(
        df                     = df_work,
        dependent              = dependent,
        variables              = plot_vars,
        paneled_vars           = panel_vars,
        display_names          = ext$display_names,
        numeric_cols           = num_cols_plot,
        level_orders           = ext$level_orders,
        row_ids                = fit_summary$row_ids,
        selectable             = TRUE,
        alpha                  = as.numeric(alpha),
        jitx                   = as.numeric(jitx),
        jity                   = as.numeric(jity),
        confidence             = FALSE,
        fit_type               = "None",
        intervals              = "Standard errors",
        palette                = "GGplot Default",
        bw                     = FALSE,
        ghost                  = isTRUE(ghost) && length(panel_vars) > 0L && length(valid_vars) < 4L,
        width                  = as.integer(width),
        height                 = as.integer(height),
        override_smooth_curves = fit_summary$model_curves
      )
    })
  }

.build_glinmod_uni_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(sub, dependent, dep_type_decl, variables, var_types_decl, width, height) {
    .with_null_pdf({
      cols <- unique(c(dependent, variables))
      decl_map <- stats::setNames(rep("", length(cols)), cols)
      decl_map[[dependent]] <- as.character(dep_type_decl %||% "")[1L]
      for (i in seq_along(variables)) {
        if (i <= length(var_types_decl)) decl_map[[variables[i]]] <- as.character(var_types_decl[i] %||% "")[1L]
      }
      ext <- .vm_extract_complete_df(sub, cols, decl_types = decl_map)
      if (nrow(ext$df) == 0L) return(NULL)
      .vm_build_univariate_grid(ext$df, cols, ext$display_names, ext$numeric_cols, ext$level_orders,
                                bw = FALSE, width = width, height = height)
    })
  }

.build_glinmod_diag_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fitted, resid, binned_diag, alpha, width, height) {
    .with_null_pdf({
      .vm_build_diagnostics_4panel(
        fitted       = fitted,
        residuals    = resid,
        alpha        = alpha,
        bw           = FALSE,
        width        = max(560L, as.integer(width)),
        height       = max(440L, as.integer(height)),
        resid_label  = "Deviance Residuals",
        fitted_label = "Fitted Response",
        binned_x     = if (!is.null(binned_diag)) binned_diag$x else NULL,
        binned_r     = if (!is.null(binned_diag)) binned_diag$r else NULL
      )
    })
  }

#' Generalized Linear Modeling analysis (`jaspVisualModelingNg`).
#' @export
glinmod <- jaspNg::jasp_analysis(
  "glinmod",
  options    = GlinmodOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  dep <- opts$dependent
  variables <- unique(as.character(opts$variables))
  variables <- variables[!is.na(variables) & nzchar(variables) & variables != dep]

  if (is.null(dep) || !nzchar(dep) || length(variables) == 0L) {
    report$callout(
      id      = "glinmod_empty",
      content = "Assign a Dependent Variable and at least one Independent Variable to run Generalized Linear Modeling.",
      level   = "info",
      title   = "Generalized Linear Modeling"
    )
    return(report)
  }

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
    variables        = variables
  )
  terms_key <- .vm_terms_cas_key(parsed_terms)

  fit <- .fit_glinmod_step(
    sub            = sub,
    dependent      = dep,
    dep_type_decl  = dep_type_decl,
    variables      = variables,
    var_types_decl = var_types_decl,
    family         = opts$family,
    link_override  = opts$link,
    terms_key      = terms_key,
    parsed_terms   = parsed_terms
  )

  if (!is.null(fit$error)) {
    report$callout(
      id      = "glinmod_err",
      content = as.character(fit$error),
      level   = "warning",
      title   = "Generalized Linear Modeling"
    )
    return(report)
  }

  # ── 1. Model Summary & Comparison vs. Null ──
  r2_lbl <- if (fit$family %in% c("Normal", "Polynomial", "Robust", "Loess")) {
    "R\u00b2"
  } else if (identical(fit$family, "GAM")) {
    "Deviance Expl."
  } else {
    "McFadden R\u00b2"
  }
  stat_cmp_lbl <- if (fit$family %in% c("Normal", "Gamma", "Polynomial", "Robust", "GAM")) "F" else "Deviance \u03c7\u00b2"

  sum_cols <- list(
    jaspNg::jasp_col("family",    "Family",            "string"),
    jaspNg::jasp_col("link",      "Link",              "string"),
    jaspNg::jasp_col("n_obs",     "N",                 "int"),
    jaspNg::jasp_col("null_dev",  "Null Deviance",     "number"),
    jaspNg::jasp_col("resid_dev", "Residual Deviance", "number"),
    jaspNg::jasp_col("df_resid",  "df",                "int"),
    jaspNg::jasp_col("r2_like",   r2_lbl,              "number"),
    jaspNg::jasp_col("aic",       "AIC",               "number"),
    jaspNg::jasp_col("bic",       "BIC",               "number"),
    jaspNg::jasp_col("bf_null",   "BF (vs. Null)",     "number"),
    jaspNg::jasp_col("dev_stat",  stat_cmp_lbl,        "number"),
    jaspNg::jasp_col("dev_df",    "df (model)",        "int"),
    jaspNg::jasp_col("dev_p",     "p",                 "pvalue")
  )
  sum_row <- list(
    family    = fit$family,
    link      = fit$link,
    n_obs     = fit$n_obs,
    null_dev  = fit$null_dev,
    resid_dev = fit$resid_dev,
    df_resid  = fit$df_resid,
    r2_like   = fit$r2_like,
    aic       = fit$aic,
    bic       = fit$bic,
    bf_null   = fit$bf_null,
    dev_stat  = fit$dev_stat,
    dev_df    = fit$dev_df,
    dev_p     = fit$dev_p
  )
  if (!is.null(fit$theta)) {
    sum_cols <- c(sum_cols, list(jaspNg::jasp_col("theta", "NB \u03b8", "number")))
    sum_row$theta <- fit$theta
  } else if (!is.null(fit$dispersion)) {
    sum_cols <- c(sum_cols, list(jaspNg::jasp_col("dispersion", "Dispersion", "number")))
    sum_row$dispersion <- fit$dispersion
  }
  report$table(
    id        = "glinmod_table_summary",
    title     = "GLM Model Summary & Comparison",
    columns   = sum_cols,
    rows      = list(sum_row),
    footnotes = jaspNg::jasp_make_footnotes(fit$notes, prefix = "glinmod_sum_fn")
  )

  # ── 2. Parameter Estimates (`opts$ests`) ──
  if (isTRUE(opts$ests) && length(fit$est_rows) > 0L) {
    est_cols <- list(
      jaspNg::jasp_col("term", "Variable",       "string"),
      jaspNg::jasp_col("est",  "Estimate",       "number"),
      jaspNg::jasp_col("se",   "Standard Error", "number"),
      jaspNg::jasp_col("stat", paste0(fit$stat_label, "-statistic"), "number"),
      jaspNg::jasp_col("p",    "p",              "pvalue"),
      jaspNg::jasp_col("lwr",  "Lower",          "number", overtitle = "95% CI"),
      jaspNg::jasp_col("upr",  "Upper",          "number", overtitle = "95% CI")
    )
    if (isTRUE(fit$use_exp) && !is.null(fit$exp_label)) {
      est_cols <- c(est_cols, list(
        jaspNg::jasp_col("exp_est", fit$exp_label, "number"),
        jaspNg::jasp_col("exp_lwr", "Lower", "number", overtitle = paste0("95% CI (", fit$exp_label, ")")),
        jaspNg::jasp_col("exp_upr", "Upper", "number", overtitle = paste0("95% CI (", fit$exp_label, ")"))
      ))
    } else if (isTRUE(fit$use_inv)) {
      est_cols <- c(est_cols, list(
        jaspNg::jasp_col("inv_est", "Inverse Coef (1/\u03b2)", "number")
      ))
    }
    e_keys <- vapply(est_cols, function(c) c$key, character(1L))
    report$table(
      id        = "glinmod_table_fixed",
      title     = sprintf("Parameter Estimates (%s link)", fit$link),
      columns   = est_cols,
      rows      = lapply(fit$est_rows, function(r) r[e_keys]),
      footnotes = jaspNg::jasp_make_footnotes(
        sprintf("Estimates are on the %s link scale.", fit$link),
        prefix = "glinmod_est_fn"
      )
    )

    if (length(fit$smooth_rows) > 0L) {
      report$table(
        id      = "glinmod_table_smooth",
        title   = "GAM Smooth Terms",
        columns = list(
          jaspNg::jasp_col("term",   "Smooth Term", "string"),
          jaspNg::jasp_col("edf",    "edf",         "number"),
          jaspNg::jasp_col("ref_df", "Ref. df",     "number"),
          jaspNg::jasp_col("f",      "F",           "number"),
          jaspNg::jasp_col("p",      "p",           "pvalue")
        ),
        rows = fit$smooth_rows
      )
    }
  }

  # ── 3. Plots ──
  if (isTRUE(opts$model)) {
    mp <- .build_glinmod_model_plot_step(
      sub, dep, dep_type_decl, variables, var_types_decl,
      fit, opts$alpha, opts$jitx, opts$jity, opts$ghost,
      opts$plot_width, opts$plot_height
    )
    if (!is.null(mp) && is.null(mp$error)) {
      report$plot(
        id            = "glinmod_model_plot",
        title         = "Plot of the Statistical Model",
        spec_or_chart = mp$chart,
        caption       = sprintf("Curves show %s predicted values on the response scale (%s link).", fit$family, fit$link),
        width         = mp$width,
        height        = mp$height
      )
    }
  }

  if (isTRUE(opts$univariates)) {
    up <- .build_glinmod_uni_step(sub, dep, dep_type_decl, variables, var_types_decl,
                                  opts$plot_width, opts$plot_height)
    if (!is.null(up)) {
      report$plot(
        id            = "glinmod_univariate_plot",
        title         = "Univariate Plots",
        spec_or_chart = up$chart,
        width         = up$width,
        height        = up$height
      )
    }
  }

  if (isTRUE(opts$residuals)) {
    dp <- .build_glinmod_diag_step(fit$fitted_resp, fit$resid_diag, fit$binned_diag,
                                   opts$alpha, opts$plot_width, opts$plot_height)
    if (!is.null(dp)) {
      report$plot(
        id            = "glinmod_diagnostics_plot",
        title         = "Diagnostic Plots",
        spec_or_chart = dp$chart,
        width         = dp$width,
        height        = dp$height
      )
    }
  }

  report
}
