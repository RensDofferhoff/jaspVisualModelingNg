# Shared statistical, data coercion, D11 aliasing, and smoother helpers for `jaspVisualModelingNg`.

`%||%` <- function(a, b) if (is.null(a)) b else a

# Execute an expression under a null PDF device guard if needed so Rplots.pdf is never written.
.with_null_pdf <- function(expr) {
  before <- grDevices::dev.list()
  grDevices::pdf(NULL)
  null_dev <- grDevices::dev.cur()
  on.exit({
    cur_list <- grDevices::dev.list()
    if (null_dev %in% cur_list) {
      try(grDevices::dev.off(which = null_dev), silent = TRUE)
    }
    after <- grDevices::dev.list()
    leaked <- setdiff(after, before)
    for (d in leaked) {
      try(grDevices::dev.off(which = d), silent = TRUE)
    }
  }, add = TRUE)
  force(expr)
}

# Convert scalar numeric NA (not NaN) to NULL so JSON emits blank cell `null`.
.clean_num <- function(x) {
  if (is.null(x) || length(x) == 0L) return(NULL)
  v <- as.numeric(x)[1L]
  if (is.nan(v)) return(NaN)
  if (is.na(v)) return(NULL)
  v
}

.clean_int <- function(x) {
  if (is.null(x) || length(x) == 0L) return(NULL)
  v <- suppressWarnings(as.numeric(x)[1L])
  if (is.na(v) || !is.finite(v)) return(NULL)
  as.integer(round(v))
}

.vm_safe_col_meta <- function(ds_or_view, col) {
  if (is.null(col) || !nzchar(col)) return(NULL)
  tryCatch(ds_or_view$column_meta(col), error = function(e) NULL)
}

.vm_is_numeric_col <- function(vec, meta = NULL, decl_type = "", allow_ordinal_labels = FALSE) {
  decl <- tolower(trimws(as.character(decl_type %||% "")[1L]))
  if (decl %in% c("nominal", "ordinal", "categorical", "factor", "string")) return(FALSE)
  if (decl %in% c("scale", "continuous", "numeric")) {
    if (is.numeric(vec) || is.integer(vec)) return(TRUE)
    if (is.factor(vec) || is.character(vec)) {
      non_na <- as.character(vec)
      non_na <- trimws(non_na[!is.na(non_na) & nzchar(trimws(non_na))])
      if (length(non_na) > 0L) {
        parsed <- suppressWarnings(as.numeric(non_na))
        return(all(is.finite(parsed)))
      }
    }
  }
  if (!is.null(meta) && is.list(meta)) {
    m <- tolower(trimws(as.character(meta$measure %||% "")[1L]))
    if (m %in% c("nominal", "ordinal", "unstructured")) {
      if (isTRUE(allow_ordinal_labels) && (is.numeric(vec) || is.integer(vec))) {
        return(TRUE)
      }
      return(FALSE)
    }
    if (identical(m, "scale")) {
      return((is.numeric(vec) || is.integer(vec)) && !is.factor(vec))
    }
  }
  (is.numeric(vec) || is.integer(vec)) && !is.factor(vec)
}

#' Coerce a column to numeric float, safely parsing numeric-labeled factors/ordinals when
#' `allow_ordinal_labels = TRUE` (never returning internal factor integer codes).
.vm_coerce_numeric <- function(vec, meta = NULL, allow_ordinal_labels = TRUE) {
  if (is.null(vec) || length(vec) == 0L) return(numeric(0))
  if (is.numeric(vec) || is.integer(vec)) {
    if (is.factor(vec)) {
      if (!isTRUE(allow_ordinal_labels)) return(rep(NA_real_, length(vec)))
      return(jaspNg::jasp_to_numeric(vec))
    }
    return(as.numeric(vec))
  }
  if (is.logical(vec)) return(as.numeric(vec))
  if (is.factor(vec) || is.character(vec)) {
    if (!isTRUE(allow_ordinal_labels)) return(rep(NA_real_, length(vec)))
    return(jaspNg::jasp_to_numeric(vec))
  }
  suppressWarnings(as.numeric(vec))
}

#' Return canonical JASP factor level order (never alphabetically scrambling explicit factor levels).
.vm_ordered_levels <- function(vec, observed_only = TRUE) {
  jaspNg::jasp_factor_levels(vec, observed_only = observed_only)
}

#' Coerce a vector to an unordered factor preserving canonical JASP factor level order.
.vm_coerce_factor <- function(vec, levels = NULL) {
  lvls <- if (is.null(levels)) .vm_ordered_levels(vec, observed_only = TRUE) else as.character(levels)
  f <- jaspNg::jasp_to_factor(vec, levels = lvls, ordered = FALSE)
  attr(f, "contrasts") <- NULL
  f
}

# Mode level for reference profiles (most frequent level; tie-break by canonical factor order).
.vm_mode_level <- function(vec, levels_ord) {
  s <- as.character(vec)
  cnts <- vapply(levels_ord, function(lv) sum(s == lv), integer(1L))
  levels_ord[which.max(cnts)]
}

#' Extract complete finite rows and column metadata from a projected `jasp_dataset_view`.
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
      for (i in seq_along(used_cols)) {
        if (i <= length(decl_types)) {
          decl_map[[used_cols[i]]] <- as.character(decl_types[i] %||% "")[1L]
        }
      }
    }
  }

  display_names <- stats::setNames(
    vapply(used_cols, function(c_nm) sub$display_name(c_nm), character(1L)),
    used_cols
  )

  numeric_cols <- stats::setNames(
    vapply(used_cols, function(c_nm) {
      meta <- .vm_safe_col_meta(sub, c_nm)
      allow_ord <- c_nm %in% allow_ordinal_labels_for
      .vm_is_numeric_col(df_raw[[c_nm]], meta = meta, decl_type = decl_map[[c_nm]], allow_ordinal_labels = allow_ord)
    }, logical(1L)),
    used_cols
  )

  # Preserve pre-filter factor level orders before dropping rows
  level_orders <- list()
  for (c_nm in used_cols) {
    if (!isTRUE(numeric_cols[[c_nm]])) {
      level_orders[[c_nm]] <- .vm_ordered_levels(df_raw[[c_nm]], observed_only = TRUE)
    }
  }

  keep <- rep(TRUE, nrow(df_raw))
  for (c_nm in used_cols) {
    v <- df_raw[[c_nm]]
    if (isTRUE(numeric_cols[[c_nm]])) {
      vn <- .vm_coerce_numeric(v, allow_ordinal_labels = TRUE)
      keep <- keep & !is.na(vn) & is.finite(vn)
    } else {
      vs <- as.character(v)
      keep <- keep & !is.na(v) & nzchar(vs)
    }
  }

  df_out <- df_raw[keep, used_cols, drop = FALSE]
  rids <- as.integer(df_raw[["__row_id"]][keep])

  # Update observed level orders after complete-case filtering, keeping original order
  for (c_nm in used_cols) {
    if (!isTRUE(numeric_cols[[c_nm]])) {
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

# Pure-R histogram bin counts (never opens a graphics device / never leaks Rplots.pdf)
.vm_hist_counts <- function(x, edges) {
  arr <- as.numeric(x)
  arr <- arr[is.finite(arr)]
  nb <- max(0L, length(edges) - 1L)
  if (nb == 0L) return(integer(0))
  if (length(arr) == 0L) return(integer(nb))
  idx <- findInterval(arr, edges, rightmost.closed = TRUE, all.inside = FALSE)
  idx <- idx[idx >= 1L & idx <= nb]
  as.integer(tabulate(idx, nbins = nb))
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

  # Handle data.frame from jsonlite::fromJSON
  if (is.data.frame(items)) {
    row_list <- vector("list", nrow(items))
    for (ri in seq_len(nrow(items))) {
      row_list[[ri]] <- as.list(items[ri, , drop = FALSE])
    }
    items <- row_list
  }

  parsed <- list()
  seen <- character(0)

  extract_comps <- function(raw_c) {
    u <- jaspNg::jasp_unwrap_qml_recursive(raw_c)
    if (is.null(u) || length(u) == 0L) return(character(0))
    if (is.list(u)) u <- unlist(u, recursive = TRUE, use.names = FALSE)
    s <- as.character(u)
    s <- s[!is.na(s) & nzchar(s)]
    if (length(s) == 1L && !(s %in% vars) && grepl("[:*\u00d7]", s)) {
      s <- trimws(strsplit(s, "[:*\u00d7]", perl = TRUE)[[1L]])
    }
    s <- unique(s[s %in% vars])
    if (length(s) > 1L) s <- s[order(unname(var_pos[s]))]
    s
  }

  if (is.list(items) && length(items) > 0L) {
    # Single record object `list(components = ..., polynoms = ...)` vs list of records
    if (!is.null(names(items)) && any(c("components", "value") %in% names(items))) {
      items <- list(items)
    }
    for (idx in seq_along(items)) {
      item <- items[[idx]]
      comps <- character(0)
      flag_v <- FALSE
      if (is.list(item) && !is.null(names(item))) {
        comps <- extract_comps(item$components %||% item$value)
        if (!is.null(item[[flag_key]])) {
          fv <- jaspNg::jasp_unwrap_scalar(item[[flag_key]])
          if (is.list(fv)) fv <- unlist(fv, use.names = FALSE)
          flag_v <- isTRUE(suppressWarnings(as.logical(fv)[1L]))
        } else if (idx <= length(pflags)) {
          flag_v <- isTRUE(pflags[idx])
        }
      } else {
        comps <- extract_comps(item)
        if (idx <= length(pflags)) flag_v <- isTRUE(pflags[idx])
      }
      if (length(comps) == 0L) next
      sig <- paste(comps, collapse = "\x1f")
      if (sig %in% seen) {
        # Merge TRUE flag if duplicate appears
        pos_s <- match(sig, seen)
        if (isTRUE(flag_v)) parsed[[pos_s]]$flag <- TRUE
        next
      }
      seen <- c(seen, sig)
      parsed[[length(parsed) + 1L]] <- list(components = comps, flag = flag_v)
    }
  } else if (is.character(items) && length(items) > 0L) {
    for (idx in seq_along(items)) {
      comps <- extract_comps(items[idx])
      if (length(comps) == 0L) next
      sig <- paste(comps, collapse = "\x1f")
      if (sig %in% seen) next
      seen <- c(seen, sig)
      flag_v <- if (idx <= length(pflags)) isTRUE(pflags[idx]) else FALSE
      parsed[[length(parsed) + 1L]] <- list(components = comps, flag = flag_v)
    }
  }

  if (length(parsed) == 0L) {
    for (i in seq_along(vars)) {
      flag_v <- if (i <= length(pflags)) isTRUE(pflags[i]) else FALSE
      parsed[[i]] <- list(components = vars[i], flag = flag_v)
    }
  }
  parsed
}

# Canonical scalar CAS key for parsed interaction terms
.vm_terms_cas_key <- function(parsed_terms) {
  if (length(parsed_terms) == 0L) return("")
  parts <- vapply(parsed_terms, function(t) {
    paste0(paste(t$components, collapse = "*"), "|", if (isTRUE(t$flag)) "1" else "0")
  }, character(1L))
  paste(parts, collapse = ";")
}

# Decode a single formula term piece (e.g. `vm_1`, `I(vm_1^2)`, `s(vm_1, k = 5)`) into clean display text
.vm_format_formula_piece <- function(piece, amap, display_names) {
  s <- trimws(as.character(piece)[1L])
  if (!nzchar(s)) return("")
  if (identical(s, "(Intercept)")) return("(Intercept)")

  resolve_safe <- function(tok) {
    tok_clean <- gsub("`", "", tok, fixed = TRUE)
    orig <- jaspNg::jasp_safe_lookup(amap$to_orig, tok_clean, default = tok_clean)
    jaspNg::jasp_safe_lookup(display_names, orig, default = jaspNg::jasp_decode(orig))
  }

  # Polynomial `I(vm_1^2)`
  m_poly <- regexec("^I\\(\\s*`?([^`^\\s)]+)`?\\s*\\^\\s*([0-9]+)\\s*\\)$", s, perl = TRUE)
  reg_poly <- regmatches(s, m_poly)[[1L]]
  if (length(reg_poly) == 3L) {
    return(paste0(resolve_safe(reg_poly[2L]), "^", reg_poly[3L]))
  }

  # GAM smooth `s(vm_1, ...)`
  m_gam <- regexec("^s\\(\\s*`?([^`,\\s)]+)`?.*\\)$", s, perl = TRUE)
  reg_gam <- regmatches(s, m_gam)[[1L]]
  if (length(reg_gam) == 2L) {
    return(paste0("s(", resolve_safe(reg_gam[2L]), ")"))
  }

  # Plain aliased variable
  s_clean <- gsub("`", "", s, fixed = TRUE)
  if (s_clean %in% names(amap$to_orig)) {
    return(resolve_safe(s_clean))
  }

  jaspNg::jasp_decode(jaspNg::jasp_decode_aliases(s, amap, data = display_names))
}

#' Format a formula term label (e.g., `vm_1:vm_2`, `I(vm_1^2)`) with ` × ` separators and display names.
.vm_format_term_label <- function(term_label, amap, display_names) {
  s <- as.character(term_label)[1L]
  if (identical(s, "(Intercept)")) return("(Intercept)")
  parts <- strsplit(s, ":", fixed = TRUE)[[1L]]
  formatted <- vapply(parts, .vm_format_formula_piece, character(1L),
                      amap = amap, display_names = display_names)
  paste(formatted, collapse = " \u00d7 ")
}

#' Format a single `model.matrix` coefficient name cleanly using `xlevels` + `amap` + `display_names`.
#' Never produces raw `vm_2Level` or leaked D11 tokens.
.vm_format_coef_label <- function(coef_name, xlevels, amap, display_names) {
  s <- as.character(coef_name)[1L]
  if (identical(s, "(Intercept)")) return("(Intercept)")

  safe_keys <- names(amap$to_orig)
  safe_keys <- safe_keys[order(nchar(safe_keys), decreasing = TRUE)]

  fmt_part <- function(part) {
    p <- gsub("`", "", trimws(part), fixed = TRUE)
    # Polynomial `I(vm_1^2)`
    m_poly <- regexec("^I\\(\\s*([^\\^\\s)]+)\\s*\\^\\s*([0-9]+)\\s*\\)$", p, perl = TRUE)
    reg_poly <- regmatches(p, m_poly)[[1L]]
    if (length(reg_poly) == 3L) {
      orig <- jaspNg::jasp_safe_lookup(amap$to_orig, reg_poly[2L], default = reg_poly[2L])
      disp <- jaspNg::jasp_safe_lookup(display_names, orig, default = jaspNg::jasp_decode(orig))
      return(paste0(disp, "^", reg_poly[3L]))
    }
    # Exact match to numeric alias
    if (p %in% safe_keys) {
      orig <- amap$to_orig[[p]]
      return(jaspNg::jasp_safe_lookup(display_names, orig, default = jaspNg::jasp_decode(orig)))
    }
    # Factor dummy: `<safe_alias><level>`
    for (sk in safe_keys) {
      if (startsWith(p, sk)) {
        lv <- substr(p, nchar(sk) + 1L, nchar(p))
        xlv <- xlevels[[sk]]
        if (!is.null(xlv) && lv %in% xlv) {
          orig <- amap$to_orig[[sk]]
          disp <- jaspNg::jasp_safe_lookup(display_names, orig, default = jaspNg::jasp_decode(orig))
          ref_lv <- xlv[1L]
          return(sprintf("%s (%s - %s)", disp, lv, ref_lv))
        }
      }
    }
    # Fallback longest-prefix match
    for (sk in safe_keys) {
      if (startsWith(p, sk) && nchar(p) > nchar(sk)) {
        lv <- substr(p, nchar(sk) + 1L, nchar(p))
        orig <- amap$to_orig[[sk]]
        disp <- jaspNg::jasp_safe_lookup(display_names, orig, default = jaspNg::jasp_decode(orig))
        return(sprintf("%s (%s)", disp, lv))
      }
    }
    jaspNg::jasp_decode(jaspNg::jasp_decode_aliases(p, amap, data = display_names))
  }

  parts <- strsplit(s, ":", fixed = TRUE)[[1L]]
  paste(vapply(parts, fmt_part, character(1L)), collapse = " \u00d7 ")
}

#' Exact BIC-based Bayes Factor matching Classic `bf.bic(full, reduced)`:
#' `exp((BIC_reduced - BIC_full) / 2)` (> 1 favors full model).
.vm_bf_bic <- function(bic_full, bic_reduced) {
  bf <- suppressWarnings(exp((as.numeric(bic_reduced) - as.numeric(bic_full)) / 2.0))
  if (is.na(bf) || is.nan(bf)) return(NA_real_)
  bf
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

#' Scale-safe 1D smoother supporting loess, lm/regression, quadratic, cubic,
#' robust (MASS::rlm), gam (mgcv::gam), logistic, poisson, gamma, and none.
#' Returns `list(x = numeric(), y = numeric(), lo = numeric(), hi = numeric())` or `NULL`.
.vm_fit_smoother_1d <- function(x, y, method = "loess", ci_level = 0.95, n_grid = 80L, span = 0.75) {
  x_arr <- as.numeric(x)
  y_arr <- as.numeric(y)
  if (length(x_arr) != length(y_arr)) return(NULL)
  ok <- is.finite(x_arr) & is.finite(y_arr)
  x_arr <- x_arr[ok]
  y_arr <- y_arr[ok]
  n <- length(x_arr)
  if (n < 2L) return(NULL)

  x_min <- min(x_arr)
  x_max <- max(x_arr)
  if (!is.finite(x_min) || !is.finite(x_max) || x_max <= x_min) return(NULL)

  m <- tolower(trimws(as.character(method)[1L]))
  if (identical(m, "none")) return(NULL)

  x_grid <- seq(x_min, x_max, length.out = as.integer(n_grid))
  n_uniq <- length(unique(x_arr))
  x_mid <- 0.5 * (x_min + x_max)
  x_half <- 0.5 * (x_max - x_min)
  xs <- (x_arr - x_mid) / x_half
  xg <- (x_grid - x_mid) / x_half
  z_crit <- stats::qnorm(0.5 + 0.5 * ci_level)

  # GLM smoothers stay on original y scale (binary / count / positive)
  if (identical(m, "logistic")) {
    uniq_y <- sort(unique(y_arr))
    yb <- if (all(uniq_y %in% c(0, 1))) {
      y_arr
    } else if (length(uniq_y) == 2L) {
      as.numeric(y_arr == uniq_y[2L])
    } else {
      return(NULL)
    }
    return(tryCatch({
      fit <- suppressWarnings(stats::glm(yb ~ xs, family = stats::binomial(link = "logit")))
      pr <- suppressWarnings(stats::predict(fit, newdata = data.frame(xs = xg), type = "link", se.fit = TRUE))
      eta <- as.numeric(pr$fit)
      se_e <- as.numeric(pr$se.fit)
      se_e[!is.finite(se_e)] <- 0.0
      if (!all(is.finite(eta))) return(NULL)
      list(
        x  = x_grid,
        y  = stats::plogis(eta),
        lo = stats::plogis(eta - z_crit * se_e),
        hi = stats::plogis(eta + z_crit * se_e)
      )
    }, error = function(e) NULL))
  }

  if (identical(m, "poisson")) {
    if (any(y_arr < 0)) return(NULL)
    return(tryCatch({
      fit <- suppressWarnings(stats::glm(y_arr ~ xs, family = stats::poisson(link = "log")))
      pr <- suppressWarnings(stats::predict(fit, newdata = data.frame(xs = xg), type = "link", se.fit = TRUE))
      eta <- as.numeric(pr$fit)
      se_e <- as.numeric(pr$se.fit)
      se_e[!is.finite(se_e)] <- 0.0
      if (!all(is.finite(eta))) return(NULL)
      list(
        x  = x_grid,
        y  = exp(pmin(eta, 50.0)),
        lo = exp(pmin(eta - z_crit * se_e, 50.0)),
        hi = exp(pmin(eta + z_crit * se_e, 50.0))
      )
    }, error = function(e) NULL))
  }

  if (identical(m, "gamma")) {
    if (any(y_arr <= 0)) return(NULL)
    return(tryCatch({
      fit <- suppressWarnings(stats::glm(y_arr ~ xs, family = stats::Gamma(link = "log")))
      pr <- suppressWarnings(stats::predict(fit, newdata = data.frame(xs = xg), type = "link", se.fit = TRUE))
      eta <- as.numeric(pr$fit)
      se_e <- as.numeric(pr$se.fit)
      se_e[!is.finite(se_e)] <- 0.0
      if (!all(is.finite(eta))) return(NULL)
      list(
        x  = x_grid,
        y  = exp(pmin(eta, 50.0)),
        lo = exp(pmin(eta - z_crit * se_e, 50.0)),
        hi = exp(pmin(eta + z_crit * se_e, 50.0))
      )
    }, error = function(e) NULL))
  }

  # Rescale Y to O(1) for numerical stability on continuous smoothers
  y_mid <- jaspStatsNg::js_safe_mean(y_arr)
  if (!is.finite(y_mid)) y_mid <- 0.5 * (min(y_arr) + max(y_arr))
  y_sc <- max(abs(y_arr - y_mid))
  if (!is.finite(y_sc) || y_sc == 0.0) {
    y_const <- rep(y_mid, length(x_grid))
    return(list(x = x_grid, y = y_const, lo = y_const, hi = y_const))
  }
  ys <- (y_arr - y_mid) / y_sc

  if (m %in% c("rlm", "robust")) {
    rlm_res <- tryCatch({
      fit_r <- suppressWarnings(MASS::rlm(ys ~ xs))
      b <- as.numeric(stats::coef(fit_r))
      V <- stats::vcov(fit_r)
      Xg <- cbind(1.0, xg)
      fv <- as.numeric(Xg %*% b)
      se_v <- sqrt(pmax(0.0, rowSums((Xg %*% V) * Xg)))
      se_v[!is.finite(se_v)] <- 0.0
      df_r <- max(1L, n - 2L)
      crit <- stats::qt(0.5 + 0.5 * ci_level, df = df_r)
      yh <- y_mid + fv * y_sc
      hw <- crit * se_v * y_sc
      list(x = x_grid, y = yh, lo = yh - hw, hi = yh + hw)
    }, error = function(e) NULL)
    if (!is.null(rlm_res)) return(rlm_res)
    m <- "lm"
  }

  if (identical(m, "gam")) {
    if (n >= 6L && n_uniq >= 4L) {
      k_gam <- min(10L, max(3L, n_uniq - 1L))
      gam_res <- tryCatch({
        df_g <- data.frame(ys = ys, xs = xs)
        fit_g <- suppressWarnings(mgcv::gam(ys ~ s(xs, k = k_gam), data = df_g))
        pr <- suppressWarnings(stats::predict(fit_g, newdata = data.frame(xs = xg), se.fit = TRUE))
        fv <- as.numeric(pr$fit)
        se_v <- as.numeric(pr$se.fit)
        se_v[!is.finite(se_v)] <- 0.0
        if (!all(is.finite(fv))) return(NULL)
        df_g <- max(1.0, fit_g$df.residual)
        crit <- stats::qt(0.5 + 0.5 * ci_level, df = df_g)
        yh <- y_mid + fv * y_sc
        hw <- crit * se_v * y_sc
        list(x = x_grid, y = yh, lo = yh - hw, hi = yh + hw)
      }, error = function(e) NULL)
      if (!is.null(gam_res)) return(gam_res)
    }
    m <- "loess"
  }

  if (m %in% c("loess", "smooth")) {
    if (n >= 4L && n_uniq >= 3L) {
      deg_l <- if (n >= 6L && n_uniq >= 4L) 2L else 1L
      lo_res <- tryCatch({
        fit_lo <- suppressWarnings(stats::loess(
          ys ~ xs,
          span = span,
          degree = deg_l,
          control = stats::loess.control(surface = "direct")
        ))
        pr <- suppressWarnings(stats::predict(fit_lo, newdata = data.frame(xs = xg), se = TRUE))
        fv <- as.numeric(pr$fit)
        se_v <- as.numeric(pr$se.fit)
        df_l <- as.numeric(pr$df)
        if (!is.finite(df_l) || df_l < 1.0) df_l <- max(1.0, n - 3.0)
        if (all(is.finite(fv))) {
          se_v[!is.finite(se_v)] <- 0.0
          crit <- stats::qt(0.5 + 0.5 * ci_level, df = df_l)
          yh <- y_mid + fv * y_sc
          hw <- crit * se_v * y_sc
          list(x = x_grid, y = yh, lo = yh - hw, hi = yh + hw)
        } else {
          NULL
        }
      }, error = function(e) NULL)
      if (!is.null(lo_res)) return(lo_res)
    }
    m <- "lm"
  }

  deg <- 1L
  if (identical(m, "quadratic")) deg <- min(2L, n_uniq - 1L)
  if (identical(m, "cubic")) deg <- min(3L, n_uniq - 1L)

  df_fit <- data.frame(ys = ys, xs = xs)
  form_lm <- if (deg <= 1L) {
    ys ~ xs
  } else if (deg == 2L) {
    ys ~ xs + I(xs^2)
  } else {
    ys ~ xs + I(xs^2) + I(xs^3)
  }
  fit_lm <- suppressWarnings(stats::lm(form_lm, data = df_fit))
  pr <- suppressWarnings(stats::predict(fit_lm, newdata = data.frame(xs = xg), se.fit = TRUE))
  fv <- as.numeric(pr$fit)
  if (!all(is.finite(fv))) return(NULL)
  yh <- y_mid + fv * y_sc
  if (n <= deg + 1L) {
    return(list(x = x_grid, y = yh, lo = yh, hi = yh))
  }
  se_v <- as.numeric(pr$se.fit)
  se_v[!is.finite(se_v)] <- 0.0
  df_res <- max(1L, as.integer(fit_lm$df.residual))
  crit <- stats::qt(0.5 + 0.5 * ci_level, df = df_res)
  hw <- crit * se_v * y_sc
  list(x = x_grid, y = yh, lo = yh - hw, hi = yh + hw)
}
