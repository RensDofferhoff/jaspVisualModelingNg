# Shared statistical, data coercion, D11 aliasing, model-curve, and extended smoother helpers
# for `jaspVisualModelingNg`.

`%||%` <- function(a, b) if (is.null(a)) b else a

# Build a deterministic col -> QML measurement-type map via `jaspNg::jasp_qml_type_map()`.
.vm_build_decl_map <- function(opts, cols, fields = c("dependent", "variables"), forced = NULL) {
  cols <- unique(as.character(cols))
  cols <- cols[!is.na(cols) & nzchar(cols)]
  out <- stats::setNames(rep("", length(cols)), cols)
  for (f in fields) {
    mp <- jaspNg::jasp_qml_type_map(opts, f)
    for (nm in intersect(names(mp), cols)) {
      if (!nzchar(out[[nm]])) out[[nm]] <- mp[[nm]]
    }
  }
  for (nm in intersect(names(forced), cols)) {
    out[[nm]] <- as.character(forced[[nm]])[1L]
  }
  out
}

.vm_is_numeric_col <- function(vec, meta = NULL, decl_type = "", allow_ordinal_labels = FALSE) {
  decl <- tolower(trimws(as.character(decl_type %||% "")[1L]))
  if (decl %in% c("nominal", "ordinal", "categorical", "factor", "string")) return(FALSE)
  if (decl %in% c("scale", "continuous", "numeric")) {
    if (is.numeric(vec) || is.integer(vec)) return(TRUE)
    if (is.factor(vec) || is.character(vec)) {
      non_na <- trimws(as.character(vec))
      non_na <- non_na[!is.na(non_na) & nzchar(non_na)]
      if (length(non_na) > 0L) {
        return(all(is.finite(suppressWarnings(as.numeric(non_na)))))
      }
    }
  }
  if (!is.null(meta) && is.list(meta)) {
    m <- tolower(trimws(as.character(meta$measure %||% "")[1L]))
    if (m %in% c("nominal", "ordinal", "unstructured")) {
      return(isTRUE(allow_ordinal_labels) && (is.numeric(vec) || is.integer(vec)))
    }
    if (identical(m, "scale")) {
      return((is.numeric(vec) || is.integer(vec)) && !is.factor(vec))
    }
  }
  (is.numeric(vec) || is.integer(vec)) && !is.factor(vec)
}

# Mode level for reference profiles (most frequent level; tie-break by canonical factor order).
.vm_mode_level <- function(vec, levels_ord) {
  s <- as.character(vec)
  levels_ord[which.max(vapply(levels_ord, function(lv) sum(s == lv), integer(1L)))]
}

#' Extract complete finite rows and column metadata from a projected `jasp_dataset_view`.
#' Numeric columns are coerced to double via `jaspNg::jasp_to_numeric()`.
.vm_extract_complete_df <- function(sub, cols, decl_types = character(0), allow_ordinal_labels_for = character(0)) {
  used_cols <- unique(as.character(cols))
  used_cols <- used_cols[!is.na(used_cols) & nzchar(used_cols)]
  df_raw <- sub$to_data_frame(include_row_id = TRUE)
  if (nrow(df_raw) == 0L || length(used_cols) == 0L) {
    return(list(
      df            = df_raw[0L, intersect(used_cols, names(df_raw)), drop = FALSE],
      row_ids       = integer(0),
      display_names = stats::setNames(character(0), character(0)),
      numeric_cols  = stats::setNames(logical(0), character(0)),
      level_orders  = list()
    ))
  }

  decl_map <- stats::setNames(rep("", length(used_cols)), used_cols)
  if (length(decl_types) > 0L) {
    if (!is.null(names(decl_types))) {
      for (nm in intersect(names(decl_types), used_cols)) {
        decl_map[[nm]] <- as.character(decl_types[[nm]] %||% "")[1L]
      }
    } else {
      n_m <- min(length(used_cols), length(decl_types))
      decl_map[seq_len(n_m)] <- as.character(decl_types[seq_len(n_m)])
    }
  }

  display_names <- stats::setNames(
    vapply(used_cols, function(c_nm) sub$display_name(c_nm), character(1L)),
    used_cols
  )

  numeric_cols <- stats::setNames(
    vapply(used_cols, function(c_nm) {
      meta <- tryCatch(sub$column_meta(c_nm), error = function(e) NULL)
      .vm_is_numeric_col(
        df_raw[[c_nm]], meta = meta, decl_type = decl_map[[c_nm]],
        allow_ordinal_labels = c_nm %in% allow_ordinal_labels_for
      )
    }, logical(1L)),
    used_cols
  )

  # Preserve pre-filter canonical factor level orders and coerce numeric columns once
  level_orders <- list()
  num_cache <- list()
  keep <- rep(TRUE, nrow(df_raw))
  for (c_nm in used_cols) {
    v <- df_raw[[c_nm]]
    if (isTRUE(numeric_cols[[c_nm]])) {
      vn <- jaspNg::jasp_to_numeric(v)
      num_cache[[c_nm]] <- vn
      keep <- keep & !is.na(vn) & is.finite(vn)
    } else {
      level_orders[[c_nm]] <- jaspNg::jasp_factor_levels(v, observed_only = TRUE)
      keep <- keep & !is.na(v) & nzchar(as.character(v))
    }
  }

  df_out <- df_raw[keep, used_cols, drop = FALSE]
  rids <- as.integer(df_raw[["__row_id"]][keep])

  for (c_nm in used_cols) {
    if (isTRUE(numeric_cols[[c_nm]])) {
      df_out[[c_nm]] <- num_cache[[c_nm]][keep]
    } else {
      obs <- unique(as.character(df_out[[c_nm]]))
      orig_ord <- level_orders[[c_nm]]
      level_orders[[c_nm]] <- c(orig_ord[orig_ord %in% obs], setdiff(obs, orig_ord))
    }
  }

  list(
    df            = df_out,
    row_ids       = rids,
    display_names = display_names,
    numeric_cols  = numeric_cols,
    level_orders  = level_orders
  )
}

#' Build a safe aliased modeling `data.frame`, `jasp_alias_map`, `valid_vars`, and `xlevels_map`.
.vm_prepare_aliased_model_df <- function(df_raw, dependent, y_vec, variables,
                                         numeric_cols, level_orders,
                                         extra_factors = character(0)) {
  used_cols <- unique(c(dependent, extra_factors, variables))
  amap <- jaspNg::jasp_alias_map(used_cols, prefix = "vm_")
  y_safe <- amap$to_safe[[dependent]]
  df_mod <- data.frame(row.names = seq_len(nrow(df_raw)))
  df_mod[[y_safe]] <- y_vec

  xlevels_map <- list()
  for (ef in extra_factors) {
    lvls <- level_orders[[ef]] %||% jaspNg::jasp_factor_levels(df_raw[[ef]], observed_only = TRUE)
    es <- amap$to_safe[[ef]]
    df_mod[[es]] <- jaspNg::jasp_to_factor(df_raw[[ef]], levels = lvls)
    xlevels_map[[es]] <- lvls
  }

  valid_vars <- character(0)
  for (v in setdiff(variables, extra_factors)) {
    vs <- amap$to_safe[[v]]
    if (isTRUE(numeric_cols[[v]])) {
      df_mod[[vs]] <- jaspNg::jasp_to_numeric(df_raw[[v]])
      valid_vars <- c(valid_vars, v)
    } else {
      lvls <- level_orders[[v]]
      if (length(lvls) < 2L) next
      df_mod[[vs]] <- jaspNg::jasp_to_factor(df_raw[[v]], levels = lvls)
      xlevels_map[[vs]] <- lvls
      valid_vars <- c(valid_vars, v)
    }
  }

  list(
    amap        = amap,
    y_safe      = y_safe,
    df_mod      = df_mod,
    valid_vars  = valid_vars,
    xlevels_map = xlevels_map
  )
}

# Base reference profile: numeric predictors at sample mean, categorical predictors at modal level.
.vm_reference_row <- function(df_mod, variables, amap, numeric_cols, level_orders) {
  ref <- df_mod[1L, , drop = FALSE]
  for (v in variables) {
    vs <- amap$to_safe[[v]]
    if (isTRUE(numeric_cols[[v]])) {
      ref[[vs]] <- jaspStatsNg::js_safe_mean(df_mod[[vs]])
    } else {
      lvls_v <- level_orders[[v]]
      ref[[vs]] <- factor(.vm_mode_level(df_mod[[vs]], lvls_v), levels = lvls_v)
    }
  }
  ref
}

#' Precompute response-scale model curves across up to 4 Flexplot variables (X, group, col, row).
.vm_compute_model_curves <- function(fit, df_mod, variables, amap, numeric_cols, level_orders) {
  if (length(variables) == 0L) return(NULL)
  x_var <- variables[1L]
  if (!isTRUE(numeric_cols[[x_var]])) return(NULL)
  x_safe <- amap$to_safe[[x_var]]
  x_vals <- df_mod[[x_safe]]
  x_min <- min(x_vals); x_max <- max(x_vals)
  if (!is.finite(x_min) || !is.finite(x_max) || x_max <= x_min) return(NULL)
  x_grid <- seq(x_min, x_max, length.out = 80L)

  bin_or_lvls <- function(orig_col) {
    if (!nzchar(orig_col)) {
      return(list(labels = "__all__", reps = list(`__all__` = NULL), is_num = FALSE))
    }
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

  g_info <- bin_or_lvls(grp_var)
  c_info <- bin_or_lvls(col_var)
  r_info <- bin_or_lvls(row_var)
  base_row <- .vm_reference_row(df_mod, variables, amap, numeric_cols, level_orders)

  set_mod_col <- function(nd, var_nm, info, lbl) {
    if (!nzchar(var_nm)) return(nd)
    sc <- amap$to_safe[[var_nm]]
    nd[[sc]] <- if (info$is_num) {
      rep(info$reps[[lbl]], nrow(nd))
    } else {
      factor(rep(lbl, nrow(nd)), levels = level_orders[[var_nm]])
    }
    nd
  }

  use_resp <- inherits(fit, "glm") || inherits(fit, "gam")
  curves <- list()
  for (rl in r_info$labels) {
    for (cl in c_info$labels) {
      for (gl in g_info$labels) {
        nd <- base_row[rep(1L, length(x_grid)), , drop = FALSE]
        nd[[x_safe]] <- x_grid
        nd <- set_mod_col(nd, grp_var, g_info, gl)
        nd <- set_mod_col(nd, col_var, c_info, cl)
        nd <- set_mod_col(nd, row_var, r_info, rl)
        yh <- tryCatch(
          suppressWarnings(as.numeric(
            if (use_resp) stats::predict(fit, newdata = nd, type = "response") else stats::predict(fit, newdata = nd)
          )),
          error = function(e) rep(NA_real_, length(x_grid))
        )
        ok <- is.finite(yh)
        if (any(ok)) curves[[paste(rl, cl, gl, sep = "|")]] <- list(x = x_grid[ok], y = yh[ok])
      }
    }
  }
  curves
}

#' Parse JASP QML `interactions` (with optional `polynoms` or `randeff2` rowComponent flags)
#' into a deduplicated list of `list(components = chr, flag = lgl)`.
.vm_parse_interaction_terms <- function(raw_interactions,
                                        variables,
                                        flag_key = "polynoms",
                                        parallel_flags = NULL) {
  vars <- unique(as.character(variables))
  vars <- vars[!is.na(vars) & nzchar(vars)]
  if (length(vars) == 0L) return(list())
  var_pos <- stats::setNames(seq_along(vars), vars)

  items <- jaspNg::jasp_unwrap_qml(raw_interactions)
  pflags_raw <- jaspNg::jasp_unwrap_qml(parallel_flags)
  pflags <- if (is.logical(pflags_raw)) {
    pflags_raw
  } else if (is.list(pflags_raw) && length(pflags_raw) > 0L) {
    vapply(pflags_raw, function(el) isTRUE(as.logical(jaspNg::jasp_unwrap_scalar(el))[1L]), logical(1L))
  } else {
    logical(0)
  }

  if (is.data.frame(items)) {
    items <- lapply(seq_len(nrow(items)), function(ri) as.list(items[ri, , drop = FALSE]))
  } else if (is.character(items) && length(items) > 0L) {
    items <- as.list(items)
  } else if (is.list(items) && !is.null(names(items)) && any(c("components", "value") %in% names(items))) {
    items <- list(items)
  }

  extract_comps <- function(raw_c) {
    u <- jaspNg::jasp_unwrap_qml_recursive(raw_c)
    if (is.null(u) || length(u) == 0L) return(character(0))
    s <- as.character(unlist(u, recursive = TRUE, use.names = FALSE))
    s <- s[!is.na(s) & nzchar(s)]
    if (length(s) == 1L && !(s %in% vars) && grepl("[:*\u00d7]", s)) {
      s <- trimws(strsplit(s, "[:*\u00d7]", perl = TRUE)[[1L]])
    }
    s <- unique(s[s %in% vars])
    if (length(s) > 1L) s <- s[order(unname(var_pos[s]))]
    s
  }

  parsed <- list()
  seen <- character(0)
  if (is.list(items) && length(items) > 0L) {
    for (idx in seq_along(items)) {
      item <- items[[idx]]
      flag_v <- if (idx <= length(pflags)) isTRUE(pflags[idx]) else FALSE
      if (is.list(item) && !is.null(names(item))) {
        comps <- extract_comps(item$components %||% item$value)
        if (!is.null(item[[flag_key]])) {
          fv <- unlist(jaspNg::jasp_unwrap_scalar(item[[flag_key]]), use.names = FALSE)
          flag_v <- isTRUE(suppressWarnings(as.logical(fv)[1L]))
        }
      } else {
        comps <- extract_comps(item)
      }
      if (length(comps) == 0L) next
      sig <- paste(comps, collapse = "\x1f")
      if (sig %in% seen) {
        if (isTRUE(flag_v)) parsed[[match(sig, seen)]]$flag <- TRUE
        next
      }
      seen <- c(seen, sig)
      parsed[[length(parsed) + 1L]] <- list(components = comps, flag = flag_v)
    }
  }

  if (length(parsed) == 0L) {
    parsed <- lapply(seq_along(vars), function(i) {
      list(components = vars[i], flag = i <= length(pflags) && isTRUE(pflags[i]))
    })
  }
  parsed
}

# Canonical scalar CAS key for parsed interaction terms
.vm_terms_cas_key <- function(parsed_terms) {
  if (length(parsed_terms) == 0L) return("")
  paste(vapply(parsed_terms, function(t) {
    paste0(paste(t$components, collapse = "*"), "|", if (isTRUE(t$flag)) "1" else "0")
  }, character(1L)), collapse = ";")
}

#' Format a formula term or `model.matrix` coefficient label cleanly using `xlevels`, `amap`,
#' `display_names`, and `jaspNg::jasp_decode_model_term()`.
.vm_format_model_label <- function(label, amap, display_names, xlevels = NULL) {
  s <- as.character(label)[1L]
  if (identical(s, "(Intercept)")) return("(Intercept)")

  safe_keys <- names(amap$to_orig)
  safe_keys <- safe_keys[order(nchar(safe_keys), decreasing = TRUE)]

  resolve_disp <- function(sk) {
    orig <- jaspNg::jasp_safe_lookup(amap$to_orig, sk, default = sk)
    jaspNg::jasp_safe_lookup(display_names, orig, default = jaspNg::jasp_decode(orig))
  }

  fmt_part <- function(part) {
    p <- gsub("`", "", trimws(part), fixed = TRUE)
    if (!nzchar(p)) return("")
    if (p %in% safe_keys) return(resolve_disp(p))

    m_poly <- regexec("^I\\(\\s*([^\\^\\s)]+)\\s*\\^\\s*([0-9]+)\\s*\\)$", p, perl = TRUE)
    reg_poly <- regmatches(p, m_poly)[[1L]]
    if (length(reg_poly) == 3L) return(paste0(resolve_disp(reg_poly[2L]), "^", reg_poly[3L]))

    m_gam <- regexec("^s\\(\\s*([^`,\\s)]+).*\\)$", p, perl = TRUE)
    reg_gam <- regmatches(p, m_gam)[[1L]]
    if (length(reg_gam) == 2L) return(paste0("s(", resolve_disp(reg_gam[2L]), ")"))

    # Factor dummy with contrast reference level (also handles numeric-labeled levels like "0"/"1")
    if (!is.null(xlevels)) {
      for (sk in safe_keys) {
        if (startsWith(p, sk)) {
          lv <- substr(p, nchar(sk) + 1L, nchar(p))
          xlv <- xlevels[[sk]]
          if (!is.null(xlv) && lv %in% xlv) {
            return(sprintf("%s (%s - %s)", resolve_disp(sk), lv, xlv[1L]))
          }
        }
      }
    }
    jaspNg::jasp_decode_model_term(p, alias_map = amap, data = display_names, sep = " \u00d7 ")
  }

  paste(vapply(strsplit(s, ":", fixed = TRUE)[[1L]], fmt_part, character(1L)), collapse = " \u00d7 ")
}

#' Five-number quantiles of `abs(pred_full - pred_reduced)` matching `model.comparison()`.
.vm_pred_diff_quantiles <- function(pred_full, pred_reduced) {
  d <- abs(as.numeric(pred_full) - as.numeric(pred_reduced))
  d <- d[is.finite(d)]
  if (length(d) == 0L) {
    return(stats::setNames(rep(NA_real_, 5L), c("0%", "25%", "50%", "75%", "100%")))
  }
  stats::quantile(d, probs = c(0.0, 0.25, 0.50, 0.75, 1.0), names = TRUE)
}

.vm_pred_diff_note <- function(pq) {
  if (length(pq) == 5L && all(is.finite(pq))) {
    sprintf(
      "Predicted difference quantiles (Full vs. Baseline): Min = %.3f, Q1 = %.3f, Median = %.3f, Q3 = %.3f, Max = %.3f.",
      pq[1L], pq[2L], pq[3L], pq[4L], pq[5L]
    )
  } else {
    NULL
  }
}

.vm_select_row_cols <- function(rows, cols) {
  keys <- vapply(cols, function(c) c$key, character(1L))
  lapply(rows, function(r) r[keys])
}

#' Extended Flexplot 1D smoothers not built into `jaspGraphsNg::jg_render_flexplot`:
#' logistic, poisson, gamma, robust (`MASS::rlm`), and GAM (`mgcv::gam`), with LM fallback.
.vm_fit_extended_smoother <- function(x, y, method, ci_level = 0.95, n_grid = 80L) {
  x_arr <- as.numeric(x); y_arr <- as.numeric(y)
  ok <- is.finite(x_arr) & is.finite(y_arr)
  x_arr <- x_arr[ok]; y_arr <- y_arr[ok]
  n <- length(x_arr)
  if (n < 2L) return(NULL)
  x_min <- min(x_arr); x_max <- max(x_arr)
  if (!is.finite(x_min) || !is.finite(x_max) || x_max <= x_min) return(NULL)

  m <- tolower(trimws(as.character(method)[1L]))
  x_grid <- seq(x_min, x_max, length.out = as.integer(n_grid))
  xs <- (x_arr - 0.5 * (x_min + x_max)) / (0.5 * (x_max - x_min))
  xg <- (x_grid - 0.5 * (x_min + x_max)) / (0.5 * (x_max - x_min))
  z_crit <- stats::qnorm(0.5 + 0.5 * ci_level)

  # Unified GLM smoothers (logistic / poisson / gamma) on original y scale
  if (m %in% c("logistic", "poisson", "gamma")) {
    yg <- y_arr
    fam <- if (identical(m, "logistic")) {
      uniq_y <- sort(unique(y_arr))
      if (length(uniq_y) != 2L) return(NULL)
      if (!all(uniq_y %in% c(0, 1))) yg <- as.numeric(y_arr == uniq_y[2L])
      stats::binomial(link = "logit")
    } else if (identical(m, "poisson")) {
      if (any(y_arr < 0)) return(NULL)
      stats::poisson(link = "log")
    } else {
      if (any(y_arr <= 0)) return(NULL)
      stats::Gamma(link = "log")
    }
    inv_fn <- if (identical(m, "logistic")) stats::plogis else function(e) exp(pmin(e, 50.0))
    return(tryCatch({
      fit <- suppressWarnings(stats::glm(yg ~ xs, family = fam))
      pr <- suppressWarnings(stats::predict(fit, newdata = data.frame(xs = xg), type = "link", se.fit = TRUE))
      eta <- as.numeric(pr$fit); se_e <- as.numeric(pr$se.fit); se_e[!is.finite(se_e)] <- 0.0
      if (!all(is.finite(eta))) return(NULL)
      list(x = x_grid, y = inv_fn(eta), lo = inv_fn(eta - z_crit * se_e), hi = inv_fn(eta + z_crit * se_e))
    }, error = function(e) NULL))
  }

  # Rescale Y to O(1) for numerical stability on continuous smoothers (rlm / gam)
  y_mid <- jaspStatsNg::js_safe_mean(y_arr)
  if (!is.finite(y_mid)) y_mid <- 0.5 * (min(y_arr) + max(y_arr))
  y_sc <- max(abs(y_arr - y_mid))
  if (!is.finite(y_sc) || y_sc == 0.0) {
    yc <- rep(y_mid, length(x_grid))
    return(list(x = x_grid, y = yc, lo = yc, hi = yc))
  }
  ys <- (y_arr - y_mid) / y_sc

  if (m %in% c("rlm", "robust")) {
    res <- tryCatch({
      fit_r <- suppressWarnings(MASS::rlm(ys ~ xs))
      Xg <- cbind(1.0, xg)
      fv <- as.numeric(Xg %*% as.numeric(stats::coef(fit_r)))
      se_v <- sqrt(pmax(0.0, rowSums((Xg %*% stats::vcov(fit_r)) * Xg)))
      se_v[!is.finite(se_v)] <- 0.0
      hw <- stats::qt(0.5 + 0.5 * ci_level, df = max(1L, n - 2L)) * se_v * y_sc
      yh <- y_mid + fv * y_sc
      list(x = x_grid, y = yh, lo = yh - hw, hi = yh + hw)
    }, error = function(e) NULL)
    if (!is.null(res)) return(res)
  }

  if (identical(m, "gam") && n >= 6L && length(unique(x_arr)) >= 4L) {
    k_gam <- min(10L, max(3L, length(unique(x_arr)) - 1L))
    res <- tryCatch({
      fit_g <- suppressWarnings(mgcv::gam(ys ~ s(xs, k = k_gam), data = data.frame(ys = ys, xs = xs)))
      pr <- suppressWarnings(stats::predict(fit_g, newdata = data.frame(xs = xg), se.fit = TRUE))
      fv <- as.numeric(pr$fit); se_v <- as.numeric(pr$se.fit); se_v[!is.finite(se_v)] <- 0.0
      if (!all(is.finite(fv))) return(NULL)
      hw <- stats::qt(0.5 + 0.5 * ci_level, df = max(1.0, fit_g$df.residual)) * se_v * y_sc
      yh <- y_mid + fv * y_sc
      list(x = x_grid, y = yh, lo = yh - hw, hi = yh + hw)
    }, error = function(e) NULL)
    if (!is.null(res)) return(res)
  }

  # Scale-safe linear fallback when rlm/gam cannot fit
  fit_lm <- suppressWarnings(stats::lm(ys ~ xs, data = data.frame(ys = ys, xs = xs)))
  pr <- suppressWarnings(stats::predict(fit_lm, newdata = data.frame(xs = xg), se.fit = TRUE))
  fv <- as.numeric(pr$fit)
  if (!all(is.finite(fv))) return(NULL)
  se_v <- as.numeric(pr$se.fit); se_v[!is.finite(se_v)] <- 0.0
  yh <- y_mid + fv * y_sc
  hw <- if (n > 2L) stats::qt(0.5 + 0.5 * ci_level, df = max(1L, as.integer(fit_lm$df.residual))) * se_v * y_sc else 0.0
  list(x = x_grid, y = yh, lo = yh - hw, hi = yh + hw)
}
