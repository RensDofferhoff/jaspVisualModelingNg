# Theme-free Vega-Lite v6 chart builders & shared plot steps for `jaspVisualModelingNg`.
# Delegates canonical plots to `jaspGraphsNg` (`jg_render_flexplot`, `jg_residual_diagnostics`,
# `jg_histogram`, `jg_frequency_bar`, `jg_qq_plot`) with pure Vega-Lite v6, zero `jasp_zoom`,
# `clip = TRUE`, `vl_text()`, and guaranteed shared legends (`legends.length >= 1`).

# Recursively apply optional log / reverse scale transforms on quantitative X/Y encodings.
.vm_apply_axis_transforms <- function(spec, log_x = FALSE, log_y = FALSE,
                                      reverse_x = FALSE, reverse_y = FALSE,
                                      x_pos_ok = TRUE, y_pos_ok = TRUE) {
  if (!isTRUE(log_x) && !isTRUE(log_y) && !isTRUE(reverse_x) && !isTRUE(reverse_y)) return(spec)
  was_spec <- inherits(spec, "jasp_vl_spec")
  patch_ch <- function(ch, do_log, do_rev) {
    if (!is.list(ch) || !identical(ch$type, "quantitative") || !is.null(ch$bin)) return(ch)
    sc <- if (is.list(ch$scale)) ch$scale else list()
    if (isTRUE(do_log)) {
      sc$type <- "log"; sc$zero <- NULL
      if (!is.null(sc$domain)) {
        dom <- as.numeric(unlist(sc$domain, use.names = FALSE))
        if (length(dom) == 2L && any(!is.finite(dom) | dom <= 0)) sc$domain <- NULL
      }
    }
    if (isTRUE(do_rev)) sc$reverse <- TRUE
    if (length(sc) > 0L) ch$scale <- sc
    ch
  }
  walk <- function(node) {
    if (!is.list(node) || is.data.frame(node)) return(node)
    if (is.list(node$encoding)) {
      if (!is.null(node$encoding$x)) node$encoding$x <- patch_ch(node$encoding$x, isTRUE(log_x) && isTRUE(x_pos_ok), isTRUE(reverse_x))
      if (!is.null(node$encoding$y)) node$encoding$y <- patch_ch(node$encoding$y, isTRUE(log_y) && isTRUE(y_pos_ok), isTRUE(reverse_y))
    }
    for (k in c("layer", "hconcat", "vconcat", "concat")) {
      if (is.list(node[[k]])) node[[k]] <- lapply(node[[k]], walk)
    }
    if (is.list(node$spec)) node$spec <- walk(node$spec)
    node
  }
  out <- walk(if (was_spec) unclass(spec) else spec)
  if (was_spec) structure(out, class = "jasp_vl_spec") else out
}

# ── Shared VL6 building blocks ───────────────────────────────────────────────

.vm_bin_or_cat <- function(df, col_nm, numeric_cols, level_orders, n_bins = 3L) {
  if (!nzchar(col_nm)) return(list(values = rep("__all__", nrow(df)), labels = "__all__"))
  if (isTRUE(numeric_cols[[col_nm]])) {
    jaspGraphsNg::jg_bin_continuous(jaspNg::jasp_to_numeric(df[[col_nm]]), n_bins = n_bins)
  } else {
    lvls <- level_orders[[col_nm]] %||% jaspNg::jasp_factor_levels(df[[col_nm]], observed_only = TRUE)
    list(values = as.character(df[[col_nm]]), labels = lvls)
  }
}

.vm_discrete_x <- function(levels, title) {
  list(
    axis  = jaspGraphsNg::vl_axis(
      values    = seq.int(0L, length.out = length(levels)),
      labelExpr = jaspGraphsNg::jg_build_label_expr(levels),
      grid      = FALSE,
      title     = title
    ),
    scale = jaspGraphsNg::vl_scale(domain = c(-0.5, length(levels) - 0.5))
  )
}

.vm_points_layer <- function(pdf, x_enc, y_enc, color_enc, tooltips, selectable, alpha,
                             size_sel = 40, size_plain = 34) {
  if (isTRUE(selectable)) {
    jaspGraphsNg::vl_chart(pdf) |>
      jaspGraphsNg::vl_mark_circle(size = size_sel, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = x_enc,
        y       = y_enc,
        color   = color_enc,
        opacity = jaspGraphsNg::vl_cond("jasp_select", max(0.15, alpha), max(0.05, alpha * 0.25)),
        tooltip = tooltips
      ) |>
      jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE))
  } else {
    jaspGraphsNg::vl_chart(pdf) |>
      jaspGraphsNg::vl_mark_circle(size = size_plain, opacity = max(0.15, alpha), clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = color_enc, tooltip = tooltips)
  }
}

.vm_finalize_grid <- function(vrows, has_grp, cell_w, cell_h, n_col, n_row) {
  chart <- if (length(vrows) > 1L) jaspGraphsNg::vl_vconcat(vrows, spacing = 12L) else vrows[[1L]]
  if (isTRUE(has_grp)) {
    chart <- chart |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  list(chart = chart, width = cell_w * n_col + 80L, height = cell_h * n_row + 60L)
}

# ── 1. Categorical-predictor Boxplot Flexplot (`intervals = "Boxplot"`) ──────

.vm_build_boxplot_flexplot <- function(df, dependent, x_var, grp_var = "",
                                       paneled_vars = character(0),
                                       display_names, numeric_cols, level_orders,
                                       row_ids = NULL, alpha = 0.4, jitx = 0.1, jity = 0.0,
                                       palette = "GGplot Default", bw = FALSE,
                                       name_x = "", name_y = "", name_legend = "",
                                       name_cols = "", name_rows = "",
                                       n_bins = 3L, width = 600L, height = 450L, seed = 42L) {
  y_all <- jaspNg::jasp_to_numeric(df[[dependent]])
  y_min <- min(y_all); y_max <- max(y_all)
  y_span <- if (y_max > y_min) (y_max - y_min) else 1.0
  y_scale <- jaspGraphsNg::vl_scale(domain = c(y_min - 0.08 * y_span, y_max + 0.08 * y_span), zero = FALSE)

  lbl_or <- function(ov, fb) {
    s <- trimws(as.character(ov %||% "")[1L])
    jaspNg::jasp_decode(if (nzchar(s)) s else fb)
  }
  x_label <- lbl_or(name_x, display_names[[x_var]])
  y_label <- lbl_or(name_y, display_names[[dependent]])

  x_ext <- .vm_bin_or_cat(df, x_var, numeric_cols, level_orders, n_bins)
  x_vals <- x_ext$values; x_levels <- x_ext$labels

  has_grp <- nzchar(grp_var)
  g_ext <- .vm_bin_or_cat(df, grp_var, numeric_cols, level_orders, n_bins)
  grp_vals <- g_ext$values; grp_levels <- g_ext$labels
  grp_label <- if (has_grp) lbl_or(name_legend, display_names[[grp_var]]) else ""
  grp_c_enc <- if (has_grp) {
    c_scale <- jaspGraphsNg::jg_discrete_color_scale(grp_levels, palette, grayscale = isTRUE(bw))
    jaspGraphsNg::vl_n("grp", title = grp_label, sort = grp_levels, scale = c_scale,
                       legend = jaspGraphsNg::vl_legend(title = grp_label))
  } else {
    NULL
  }

  col_var <- if (length(paneled_vars) >= 1L) paneled_vars[1L] else ""
  row_var <- if (length(paneled_vars) >= 2L) paneled_vars[2L] else ""
  col_title <- if (nzchar(col_var)) lbl_or(name_cols, display_names[[col_var]]) else ""
  row_title <- if (nzchar(row_var)) lbl_or(name_rows, display_names[[row_var]]) else ""
  c_ext <- .vm_bin_or_cat(df, col_var, numeric_cols, level_orders, n_bins)
  r_ext <- .vm_bin_or_cat(df, row_var, numeric_cols, level_orders, n_bins)
  col_vals <- c_ext$values; col_levels <- c_ext$labels
  row_vals <- r_ext$values; row_levels <- r_ext$labels

  multi_panel <- length(col_levels) > 1L || length(row_levels) > 1L
  eff_sel <- !is.null(row_ids) && !multi_panel
  dx <- .vm_discrete_x(x_levels, x_label)
  b_col <- if (!is.null(grp_c_enc)) grp_c_enc else jaspGraphsNg::vl_value(if (isTRUE(bw)) "#333333" else "#4C78A8")
  cell_w <- if (!multi_panel) as.integer(width) else max(220L, min(360L, as.integer(width %/% max(1L, length(col_levels)))))
  cell_h <- if (!multi_panel) as.integer(height) else max(200L, min(320L, as.integer(height %/% max(1L, length(row_levels)))))

  n_g <- max(1L, length(grp_levels))
  box_half <- min(0.18, 0.34 / n_g)
  vrows <- list()
  seed_step <- 0L
  jaspNg::jasp_with_seed(as.integer(seed), {
    for (rl in row_levels) {
      hcells <- list()
      for (cl in col_levels) {
        idx_p <- which(row_vals == rl & col_vals == cl)
        pt_parts <- list(); box_parts <- list()
        for (g_i in seq_along(grp_levels)) {
          gl <- grp_levels[g_i]
          dodge <- if (has_grp) ((g_i - 1L) - 0.5 * (n_g - 1.0)) * (0.45 / max(1.0, n_g - 0.3)) else 0.0
          for (xi in seq_along(x_levels)) {
            xl <- x_levels[xi]
            cell_i <- idx_p[x_vals[idx_p] == xl & grp_vals[idx_p] == gl]
            if (length(cell_i) == 0L) next
            gv <- y_all[cell_i]; cx <- (xi - 1.0) + dodge
            qs <- unname(stats::quantile(gv, probs = c(0.25, 0.50, 0.75), type = 7L, names = FALSE))
            iqr <- qs[3L] - qs[1L]
            inliers <- gv[gv >= qs[1L] - 1.5 * iqr & gv <= qs[3L] + 1.5 * iqr]
            w_lo <- if (length(inliers) > 0L) min(inliers) else qs[1L]
            w_hi <- if (length(inliers) > 0L) max(inliers) else qs[3L]
            box_parts[[length(box_parts) + 1L]] <- data.frame(
              x_pos = cx, x0 = cx - box_half, x1 = cx + box_half, x_lbl = xl, grp = gl,
              q1 = qs[1L], med = qs[2L], q3 = qs[3L], w_lo = w_lo, w_hi = w_hi,
              stringsAsFactors = FALSE
            )
            seed_step <- seed_step + 1L
            jx <- jaspGraphsNg::jg_beeswarm_offsets(gv, min(box_half * 0.85, as.numeric(jitx)), seed = as.integer(seed) + seed_step)
            jy <- if (jity > 0.0) stats::runif(length(cell_i), -jity * 0.08 * y_span, jity * 0.08 * y_span) else numeric(length(cell_i))
            pt_df <- data.frame(
              x_pos = cx + jx, x_lbl = rep(xl, length(cell_i)),
              y = gv + jy, raw_y = gv, grp = rep(gl, length(cell_i)),
              stringsAsFactors = FALSE
            )
            if (eff_sel) pt_df[["_row_id"]] <- as.integer(row_ids[cell_i])
            pt_parts[[length(pt_parts) + 1L]] <- pt_df
          }
        }

        layers <- list()
        x_enc_pos <- jaspGraphsNg::vl_q("x_pos", axis = dx$axis, scale = dx$scale, title = x_label)
        x_enc_0   <- jaspGraphsNg::vl_q("x0",    axis = dx$axis, scale = dx$scale, title = x_label)
        if (length(box_parts) > 0L) {
          bdf <- do.call(rbind, box_parts)
          layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(bdf) |>
            jaspGraphsNg::vl_mark_rule(strokeWidth = 1.5, clip = TRUE) |>
            jaspGraphsNg::vl_encode(x = x_enc_pos, y = jaspGraphsNg::vl_q("w_lo", scale = y_scale, title = y_label),
                                    y2 = jaspGraphsNg::vl_field("w_hi"), color = b_col)
          layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(bdf) |>
            jaspGraphsNg::vl_mark_rect(opacity = 0.35, strokeWidth = 1.5, clip = TRUE) |>
            jaspGraphsNg::vl_encode(
              x = x_enc_0, x2 = jaspGraphsNg::vl_field("x1"),
              y = jaspGraphsNg::vl_q("q1", scale = y_scale, title = y_label), y2 = jaspGraphsNg::vl_field("q3"),
              color = b_col,
              tooltip = list(
                jaspGraphsNg::vl_tooltip("x_lbl:N", title = x_label),
                jaspGraphsNg::vl_tooltip("q1:Q", format = ".3f", title = "Q1"),
                jaspGraphsNg::vl_tooltip("med:Q", format = ".3f", title = "Median"),
                jaspGraphsNg::vl_tooltip("q3:Q", format = ".3f", title = "Q3")
              )
            )
          layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(bdf) |>
            jaspGraphsNg::vl_mark_rule(strokeWidth = 2.4, clip = TRUE) |>
            jaspGraphsNg::vl_encode(x = x_enc_0, x2 = jaspGraphsNg::vl_field("x1"),
                                    y = jaspGraphsNg::vl_q("med", scale = y_scale, title = y_label), color = b_col)
        }
        if (length(pt_parts) > 0L) {
          tt <- list(jaspGraphsNg::vl_tooltip("x_lbl:N", title = x_label),
                     jaspGraphsNg::vl_tooltip("raw_y:Q", format = ".3f", title = y_label))
          if (eff_sel) tt <- c(list(jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row")), tt)
          if (has_grp) tt[[length(tt) + 1L]] <- jaspGraphsNg::vl_tooltip("grp:N", title = grp_label)
          layers[[length(layers) + 1L]] <- .vm_points_layer(
            do.call(rbind, pt_parts), x_enc_pos, jaspGraphsNg::vl_q("y", scale = y_scale, title = y_label),
            b_col, tt, eff_sel, alpha, size_sel = 38, size_plain = 34
          )
        }
        p_ch <- jaspGraphsNg::vl_layer(layers) |> jaspGraphsNg::vl_properties(width = cell_w, height = cell_h)
        parts_t <- c(if (nzchar(col_var)) sprintf("%s: %s", col_title, cl),
                     if (nzchar(row_var)) sprintf("%s: %s", row_title, rl))
        if (length(parts_t) > 0L) p_ch <- p_ch |> jaspGraphsNg::vl_properties(title = paste(parts_t, collapse = " | "))
        hcells[[length(hcells) + 1L]] <- p_ch
      }
      vrows[[length(vrows) + 1L]] <- if (length(hcells) > 1L) jaspGraphsNg::vl_hconcat(hcells, spacing = 12L) else hcells[[1L]]
    }
  })

  .vm_finalize_grid(vrows, has_grp, cell_w, cell_h, length(col_levels), length(row_levels))
}

# ── 2. Univariate Distribution Grid (`jg_histogram` + `jg_frequency_bar`) ────

.vm_build_univariate_grid <- function(df, cols, display_names, numeric_cols, level_orders,
                                      width = 480L, height = 320L) {
  cols <- unique(as.character(cols))
  cols <- cols[cols %in% names(df)]
  if (length(cols) == 0L) return(NULL)

  n_cols <- if (length(cols) <= 2L) length(cols) else if ((length(cols) %% 2L) == 0L) 2L else 3L
  cell_w <- max(200L, min(300L, as.integer(width %/% max(1L, min(n_cols, 2L)))))
  cell_h <- max(170L, min(240L, as.integer(round(height * 0.72))))

  panels <- lapply(cols, function(c_nm) {
    disp <- display_names[[c_nm]] %||% jaspNg::jasp_decode(c_nm)
    if (isTRUE(numeric_cols[[c_nm]])) {
      arr <- jaspNg::jasp_to_numeric(df[[c_nm]])
      arr <- arr[is.finite(arr)]
      if (length(arr) == 0L) {
        return(
          jaspGraphsNg::vl_chart(data.frame(t = "No data", stringsAsFactors = FALSE)) |>
            jaspGraphsNg::vl_mark_text(size = 11) |>
            jaspGraphsNg::vl_encode(text = jaspGraphsNg::vl_text("t")) |>
            jaspGraphsNg::vl_properties(width = cell_w, height = cell_h, title = disp)
        )
      }
      edges <- jaspGraphsNg::jg_histogram_bin_edges(arr, bin_width_type = "sturges")$edges
      jaspGraphsNg::jg_histogram(arr, breaks = edges, x_label = disp, y_label = "Count",
                                 width = cell_w, height = cell_h) |>
        jaspGraphsNg::vl_properties(title = disp)
    } else {
      vals <- as.character(df[[c_nm]])
      vals <- vals[!is.na(vals) & nzchar(vals)]
      cats <- level_orders[[c_nm]] %||% jaspNg::jasp_factor_levels(df[[c_nm]], observed_only = TRUE)
      cnts <- vapply(cats, function(lv) sum(vals == lv), integer(1L))
      jaspGraphsNg::jg_frequency_bar(cats, cnts, category_order = cats, category_label = disp,
                                     y_label = "Count", width = cell_w, height = cell_h) |>
        jaspGraphsNg::vl_properties(title = disp)
    }
  })

  vrows <- lapply(seq.int(1L, length(panels), by = n_cols), function(i) {
    chunk <- panels[i:min(length(panels), i + n_cols - 1L)]
    if (length(chunk) > 1L) jaspGraphsNg::vl_hconcat(chunk, spacing = 14L) else chunk[[1L]]
  })
  chart <- if (length(vrows) > 1L) jaspGraphsNg::vl_vconcat(vrows, spacing = 14L) else vrows[[1L]]
  if (length(panels) > 1L) {
    chart <- chart |> jaspGraphsNg::vl_resolve_scale(x = "independent", y = "independent")
  }
  list(chart = chart, width = cell_w * min(n_cols, length(panels)) + 60L, height = cell_h * length(vrows) + 60L)
}

# ── 3. 4-Panel Residual Diagnostics Grid (`jg_residual_diagnostics`) ─────────

.vm_build_diagnostics_4panel <- function(fitted, residuals,
                                         width = 640L, height = 480L,
                                         binned_x = NULL, binned_r = NULL) {
  f <- as.numeric(fitted); r <- as.numeric(residuals)
  ok <- is.finite(f) & is.finite(r)
  f <- f[ok]; r <- r[ok]
  if (length(r) < 2L) return(NULL)

  cell_w <- max(240L, min(340L, as.integer(round(width * 0.52))))
  cell_h <- max(200L, min(280L, as.integer(round(height * 0.48))))

  use_binned <- !is.null(binned_x) && !is.null(binned_r) && length(binned_r) >= 3L
  f_diag <- if (use_binned) as.numeric(binned_x) else f
  r_diag <- if (use_binned) as.numeric(binned_r) else r
  ok_d <- is.finite(f_diag) & is.finite(r_diag)
  f_diag <- f_diag[ok_d]; r_diag <- r_diag[ok_d]
  if (length(r_diag) < 2L) {
    f_diag <- f; r_diag <- r; use_binned <- FALSE
  }

  if (!use_binned) {
    chart <- jaspGraphsNg::jg_residual_diagnostics(
      fitted = f, residuals = r, width = cell_w, height = cell_h
    )
  } else {
    # Logistic GLM: panels 1-3 use binned logit residuals; panel 4 uses full deviance residuals Q-Q
    d3 <- jaspGraphsNg::jg_residual_diagnostics(
      fitted = f_diag, residuals = r_diag,
      panels = c("histogram", "resid_fitted", "scale_location"),
      width = cell_w, height = cell_h
    )
    p_qq <- jaspGraphsNg::jg_qq_plot(
      residuals = r, x_label = "Theoretical Quantiles", y_label = "Standardized Residuals",
      standardize = TRUE, ci_level = 0.95, selectable = FALSE, width = cell_w, height = cell_h
    ) |> jaspGraphsNg::vl_properties(title = "Normal Q-Q")
    bot_row <- jaspGraphsNg::vl_hconcat(d3$vconcat[[2L]], p_qq, spacing = 14L)
    chart <- jaspGraphsNg::vl_vconcat(d3$vconcat[[1L]], bot_row, spacing = 14L) |>
      jaspGraphsNg::vl_resolve_scale(x = "independent", y = "independent")
  }
  list(chart = chart, width = cell_w * 2L + 70L, height = cell_h * 2L + 70L)
}

# ── 4. Classic `linmod` Intercept-Only Plot & Added Variable Plot ────────────

.vm_build_intercept_only_plot <- function(y_vals, row_ids, dep_label, mean_est, ci_lo, ci_hi,
                                          alpha = 0.4, jitx = 0.1, jity = 0.0, bw = FALSE,
                                          width = 480L, height = 320L) {
  y_arr <- as.numeric(y_vals)
  y_min <- min(y_arr, ci_lo, 0.0, na.rm = TRUE); y_max <- max(y_arr, ci_hi, 0.0, na.rm = TRUE)
  y_span <- if (y_max > y_min) (y_max - y_min) else 1.0
  y_scale <- jaspGraphsNg::vl_scale(domain = c(y_min - 0.08 * y_span, y_max + 0.08 * y_span), zero = FALSE)
  x_scale <- jaspGraphsNg::vl_scale(domain = c(0.5, 1.5))
  x_axis <- jaspGraphsNg::vl_axis(values = as.list(1.0), labelExpr = "''", grid = FALSE, ticks = FALSE, title = "")
  x_enc <- jaspGraphsNg::vl_q("x", axis = x_axis, scale = x_scale, title = "")

  jaspNg::jasp_with_seed(42L, {
    jx <- jaspGraphsNg::jg_beeswarm_offsets(y_arr, min(0.25, max(0.02, as.numeric(jitx))), seed = 42L)
    jy <- if (jity > 0.0) stats::runif(length(y_arr), -jity * 0.08 * y_span, jity * 0.08 * y_span) else numeric(length(y_arr))
  })
  pdf <- data.frame(`_row_id` = as.integer(row_ids), x = 1.0 + jx, y = y_arr + jy, raw_y = y_arr, check.names = FALSE)
  sdf <- data.frame(x = 1.0, mean = mean_est, lo = ci_lo, hi = ci_hi)
  sum_col <- if (isTRUE(bw)) "#111111" else "#BF0303"

  layers <- list(
    jaspGraphsNg::vl_chart(data.frame(y = 0.0)) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), color = "#888888", opacity = 0.7, strokeWidth = 1.2, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", title = dep_label, scale = y_scale)),
    .vm_points_layer(
      pdf, x_enc, jaspGraphsNg::vl_q("y", title = dep_label, scale = y_scale),
      jaspGraphsNg::vl_value(if (isTRUE(bw)) "#444444" else "#333333"),
      list(jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
           jaspGraphsNg::vl_tooltip("raw_y:Q", format = ".3f", title = dep_label)),
      selectable = TRUE, alpha = alpha, size_sel = 42
    ),
    jaspGraphsNg::vl_chart(sdf) |>
      jaspGraphsNg::vl_mark_errorbar(ticks = list(size = 14), rule = list(strokeWidth = 2.2), color = sum_col, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("lo", title = dep_label, scale = y_scale),
                              y2 = jaspGraphsNg::vl_field("hi")),
    jaspGraphsNg::vl_chart(sdf) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 100, color = sum_col, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_enc, y = jaspGraphsNg::vl_q("mean", title = dep_label, scale = y_scale),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("mean:Q", format = ".3f", title = "Mean"),
          jaspGraphsNg::vl_tooltip("lo:Q", format = ".3f", title = "95% CI Lower"),
          jaspGraphsNg::vl_tooltip("hi:Q", format = ".3f", title = "95% CI Upper")
        )
      )
  )
  chart <- jaspGraphsNg::vl_layer(layers) |> jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  list(chart = chart, width = as.integer(width), height = as.integer(height))
}

#' Added Variable Plot (AVP) via `jaspGraphsNg::jg_render_flexplot`.
.vm_build_avp_plot <- function(avp_info, linetype = "Regression", alpha = 0.4,
                               jitx = 0.1, jity = 0.0, bw = FALSE,
                               width = 480L, height = 320L) {
  x_is_num <- isTRUE(avp_info$x_is_num)
  df_avp <- data.frame(
    y = as.numeric(avp_info$y),
    x = if (x_is_num) as.numeric(avp_info$x) else as.character(avp_info$x),
    stringsAsFactors = FALSE
  )
  jaspGraphsNg::jg_render_flexplot(
    df            = df_avp,
    dependent     = "y",
    variables     = "x",
    display_names = c(y = avp_info$y_label, x = avp_info$x_label),
    numeric_cols  = c(y = TRUE, x = x_is_num),
    level_orders  = if (!x_is_num) list(x = as.character(avp_info$levels)) else NULL,
    row_ids       = as.integer(avp_info$row_ids),
    selectable    = TRUE,
    alpha         = as.numeric(alpha),
    jitx          = as.numeric(jitx),
    jity          = as.numeric(jity),
    confidence    = TRUE,
    fit_type      = as.character(linetype),
    intervals     = "Standard errors",
    bw            = isTRUE(bw),
    ghost         = FALSE,
    width         = as.integer(width),
    height        = as.integer(height)
  )
}

# ── 5. Mixed Model Cluster-Sampled Visualization (with Classic Flexplot Faceting) ──

.vm_select_stratified_clusters <- function(all_lvls, clusters_all, panel_keys, ordered_pkeys, nsamp) {
  n_samp_eff <- max(1L, min(as.integer(nsamp), length(all_lvls)))
  if (length(all_lvls) <= n_samp_eff) return(all_lvls)

  even_pick <- function(pool, k) {
    if (length(pool) <= k) return(pool)
    if (k == 1L) return(pool[1L])
    pool[unique(as.integer(round(seq(1, length(pool), length.out = k))))]
  }

  base_sel <- even_pick(all_lvls, n_samp_eff)
  if (length(ordered_pkeys) <= 1L) return(base_sel)

  panel_clusters <- list()
  for (pk in ordered_pkeys) {
    present <- unique(clusters_all[panel_keys == pk])
    if (length(present) > 0L) {
      panel_clusters[[length(panel_clusters) + 1L]] <- all_lvls[all_lvls %in% present]
    }
  }
  if (length(panel_clusters) == 0L) return(base_sel)

  if (all(vapply(panel_clusters, function(pc) any(pc %in% base_sel), logical(1L)))) {
    return(base_sel)
  }

  per_panel <- max(1L, as.integer(n_samp_eff %/% length(panel_clusters)))
  picked <- character(0)
  for (pc in panel_clusters) {
    unseen <- setdiff(pc, picked)
    cand <- if (length(unseen) > 0L) unseen else pc
    picked <- unique(c(picked, even_pick(cand, per_panel)))
  }
  if (length(picked) < n_samp_eff) {
    rem <- setdiff(all_lvls, picked)
    picked <- unique(c(picked, even_pick(rem, n_samp_eff - length(picked))))
  }
  all_lvls[all_lvls %in% picked][seq_len(min(n_samp_eff, sum(all_lvls %in% picked)))]
}

.vm_build_mixed_model_plot <- function(plot_data, nsamp = 3L, alpha = 0.4,
                                       jitx = 0.1, jity = 0.0,
                                       width = 480L, height = 320L) {
  y_all <- as.numeric(plot_data$y_all)
  clusters_all <- as.character(plot_data$clusters_all)
  all_lvls <- as.character(plot_data$cluster_levels)
  rids <- as.integer(plot_data$row_ids)
  y_label <- plot_data$y_label; r_label <- plot_data$r_label

  y_min <- min(y_all, na.rm = TRUE); y_max <- max(y_all, na.rm = TRUE)
  y_span <- if (y_max > y_min) (y_max - y_min) else 1.0
  y_scale <- jaspGraphsNg::vl_scale(domain = c(y_min - 0.08 * y_span, y_max + 0.08 * y_span), zero = FALSE)
  y_enc <- jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale)

  # Case A: Random-intercept-only (0 fixed predictors)
  if (!isTRUE(plot_data$has_x)) {
    sel_clusters <- .vm_select_stratified_clusters(
      all_lvls, clusters_all, rep("__all__|__all__", length(clusters_all)), "__all__|__all__", nsamp
    )
    sel_idx <- which(clusters_all %in% sel_clusters)
    c_enc <- jaspGraphsNg::vl_n(
      "cluster", title = r_label, sort = sel_clusters,
      scale  = jaspGraphsNg::jg_discrete_color_scale(sel_clusters, "GGplot Default"),
      legend = jaspGraphsNg::vl_legend(title = r_label)
    )
    dx <- .vm_discrete_x(sel_clusters, r_label)
    x_enc <- jaspGraphsNg::vl_q("x", axis = dx$axis, scale = dx$scale, title = r_label)
    jaspNg::jasp_with_seed(42L, {
      jx <- if (jitx > 0.0) stats::runif(length(sel_idx), -min(0.25, jitx), min(0.25, jitx)) else numeric(length(sel_idx))
      jy <- if (jity > 0.0) stats::runif(length(sel_idx), -jity * 0.08 * y_span, jity * 0.08 * y_span) else numeric(length(sel_idx))
    })
    pdf <- data.frame(
      `_row_id` = rids[sel_idx], x = (match(clusters_all[sel_idx], sel_clusters) - 1.0) + jx,
      y = y_all[sel_idx] + jy, raw_y = y_all[sel_idx], cluster = clusters_all[sel_idx],
      check.names = FALSE, stringsAsFactors = FALSE
    )
    bdf <- data.frame(x = seq.int(0L, length.out = length(sel_clusters)),
                      y = as.numeric(plot_data$cluster_intercepts[sel_clusters]),
                      cluster = sel_clusters, stringsAsFactors = FALSE)
    ch <- jaspGraphsNg::vl_layer(list(
      .vm_points_layer(pdf, x_enc, y_enc, c_enc, list(
        jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
        jaspGraphsNg::vl_tooltip("cluster:N", title = r_label),
        jaspGraphsNg::vl_tooltip("raw_y:Q", format = ".3f", title = y_label)
      ), selectable = TRUE, alpha = alpha, size_sel = 42),
      jaspGraphsNg::vl_chart(data.frame(y = as.numeric(plot_data$pop_intercept))) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), strokeWidth = 2.0, color = "#111111", clip = TRUE) |>
        jaspGraphsNg::vl_encode(y = y_enc),
      jaspGraphsNg::vl_chart(bdf) |>
        jaspGraphsNg::vl_mark_point(filled = TRUE, size = 100, clip = TRUE) |>
        jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = c_enc, tooltip = list(
          jaspGraphsNg::vl_tooltip("cluster:N", title = r_label),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = "Cluster Mean (BLUP)")
        ))
    )) |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared") |>
      jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    return(list(chart = ch, width = as.integer(width), height = as.integer(height), n_shown = length(sel_clusters)))
  }

  col_var    <- plot_data$col_var %||% ""
  col_title  <- plot_data$col_title %||% ""
  col_vals   <- as.character(plot_data$col_vals %||% rep("__all__", length(y_all)))
  col_levels <- as.character(plot_data$col_levels %||% "__all__")
  row_var    <- plot_data$row_var %||% ""
  row_title  <- plot_data$row_title %||% ""
  row_vals   <- as.character(plot_data$row_vals %||% rep("__all__", length(y_all)))
  row_levels <- as.character(plot_data$row_levels %||% "__all__")

  multi_panel <- (length(col_levels) > 1L) || (length(row_levels) > 1L)
  eff_sel <- !multi_panel
  ordered_pkeys <- unlist(lapply(row_levels, function(rl) paste(rl, col_levels, sep = "|")), use.names = FALSE)
  row_pkeys <- paste(row_vals, col_vals, sep = "|")

  sel_clusters <- .vm_select_stratified_clusters(all_lvls, clusters_all, row_pkeys, ordered_pkeys, nsamp)
  c_enc <- jaspGraphsNg::vl_n(
    "cluster", title = r_label, sort = sel_clusters,
    scale  = jaspGraphsNg::jg_discrete_color_scale(sel_clusters, "GGplot Default"),
    legend = jaspGraphsNg::vl_legend(title = r_label)
  )

  cell_w <- if (!multi_panel) as.integer(width) else max(220L, min(320L, as.integer(width %/% max(1L, length(col_levels)))))
  cell_h <- if (!multi_panel) as.integer(height) else max(200L, min(320L, as.integer(height %/% max(1L, length(row_levels)))))

  panel_title_str <- function(cl, rl) {
    parts <- c(if (nzchar(col_var)) sprintf("%s: %s", col_title, cl),
               if (nzchar(row_var)) sprintf("%s: %s", row_title, rl))
    if (length(parts) > 0L) paste(parts, collapse = " | ") else ""
  }

  get_panel_pred <- function(rl, cl) {
    pkey <- paste(rl, cl, sep = "|")
    if (!is.null(plot_data$panels) && pkey %in% names(plot_data$panels)) {
      return(plot_data$panels[[pkey]])
    }
    list(x_grid = plot_data$x_grid, pop_curve = plot_data$pop_curve, cluster_curves = plot_data$cluster_curves)
  }

  finalize_mixed <- function(vrows) {
    ch <- if (length(vrows) > 1L) jaspGraphsNg::vl_vconcat(vrows, spacing = 12L) else vrows[[1L]]
    ch <- ch |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
    out_w <- if (!multi_panel) as.integer(width) else cell_w * length(col_levels) + 80L
    out_h <- if (!multi_panel) as.integer(height) else cell_h * length(row_levels) + 60L
    list(chart = ch, width = out_w, height = out_h, n_shown = length(sel_clusters))
  }

  x_label <- plot_data$x_label
  # Case B: Continuous primary fixed predictor
  if (isTRUE(plot_data$x_is_num)) {
    x_all <- as.numeric(plot_data$x_all)
    x_min <- min(x_all, na.rm = TRUE); x_max <- max(x_all, na.rm = TRUE)
    x_span <- if (x_max > x_min) (x_max - x_min) else 1.0
    x_enc <- jaspGraphsNg::vl_q("x", title = x_label,
                                scale = jaspGraphsNg::vl_scale(domain = c(x_min - 0.05 * x_span, x_max + 0.05 * x_span), zero = FALSE))

    vrows <- list()
    jaspNg::jasp_with_seed(42L, {
      for (rl in row_levels) {
        hcells <- list()
        for (cl in col_levels) {
          idx_p_sel <- which(row_vals == rl & col_vals == cl & clusters_all %in% sel_clusters)
          active_cl <- if (multi_panel) sel_clusters[sel_clusters %in% unique(clusters_all[idx_p_sel])] else sel_clusters
          if (length(active_cl) == 0L) active_cl <- sel_clusters

          pp <- get_panel_pred(rl, cl)
          xg_p <- as.numeric(pp$x_grid)
          layers_p <- list()

          if (length(idx_p_sel) > 0L) {
            jx <- if (jitx > 0.0) stats::runif(length(idx_p_sel), -jitx * 0.08 * x_span, jitx * 0.08 * x_span) else numeric(length(idx_p_sel))
            jy <- if (jity > 0.0) stats::runif(length(idx_p_sel), -jity * 0.08 * y_span, jity * 0.08 * y_span) else numeric(length(idx_p_sel))
            pdf <- data.frame(
              x = x_all[idx_p_sel] + jx, y = y_all[idx_p_sel] + jy,
              raw_x = x_all[idx_p_sel], raw_y = y_all[idx_p_sel], cluster = clusters_all[idx_p_sel],
              check.names = FALSE, stringsAsFactors = FALSE
            )
            tt <- list(
              jaspGraphsNg::vl_tooltip("cluster:N", title = r_label),
              jaspGraphsNg::vl_tooltip("raw_x:Q", format = ".3f", title = x_label),
              jaspGraphsNg::vl_tooltip("raw_y:Q", format = ".3f", title = y_label)
            )
            if (eff_sel) {
              pdf[["_row_id"]] <- rids[idx_p_sel]
              tt <- c(list(jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row")), tt)
            }
            layers_p[[length(layers_p) + 1L]] <- .vm_points_layer(
              pdf, x_enc, y_enc, c_enc, tt, selectable = eff_sel, alpha = alpha, size_sel = 42, size_plain = 34
            )
          }

          l_parts <- Filter(Negate(is.null), lapply(active_cl, function(c_nm) {
            yc <- pp$cluster_curves[[c_nm]]
            if (is.null(yc)) NULL else data.frame(x = xg_p, y = as.numeric(yc), cluster = rep(c_nm, length(xg_p)), stringsAsFactors = FALSE)
          }))
          if (length(l_parts) > 0L) {
            layers_p[[length(layers_p) + 1L]] <- jaspGraphsNg::vl_chart(do.call(rbind, l_parts)) |>
              jaspGraphsNg::vl_mark_line(strokeDash = c(5, 3), strokeWidth = 1.8, opacity = 0.9, clip = TRUE) |>
              jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = c_enc)
          }
          pop_df <- data.frame(x = xg_p, y = as.numeric(pp$pop_curve))
          layers_p[[length(layers_p) + 1L]] <- jaspGraphsNg::vl_chart(pop_df) |>
            jaspGraphsNg::vl_mark_line(strokeWidth = 2.8, color = "#111111", clip = TRUE) |>
            jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)

          pch <- jaspGraphsNg::vl_layer(layers_p) |> jaspGraphsNg::vl_properties(width = cell_w, height = cell_h)
          pt <- panel_title_str(cl, rl)
          if (nzchar(pt)) pch <- pch |> jaspGraphsNg::vl_properties(title = pt)
          hcells[[length(hcells) + 1L]] <- pch
        }
        vrows[[length(vrows) + 1L]] <- if (length(hcells) > 1L) jaspGraphsNg::vl_hconcat(hcells, spacing = 12L) else hcells[[1L]]
      }
    })
    return(finalize_mixed(vrows))
  }

  # Case C: Categorical primary fixed predictor
  x_lvls <- as.character(plot_data$x_levels); x_vals <- as.character(plot_data$x_all)
  dx <- .vm_discrete_x(x_lvls, x_label)
  x_enc <- jaspGraphsNg::vl_q("x_pos", axis = dx$axis, scale = dx$scale, title = x_label)
  x_seq <- seq.int(0L, length.out = length(x_lvls))

  vrows <- list()
  seed_step <- 0L
  jaspNg::jasp_with_seed(42L, {
    for (rl in row_levels) {
      hcells <- list()
      for (cl in col_levels) {
        idx_p_sel <- which(row_vals == rl & col_vals == cl & clusters_all %in% sel_clusters)
        active_cl <- if (multi_panel) sel_clusters[sel_clusters %in% unique(clusters_all[idx_p_sel])] else sel_clusters
        if (length(active_cl) == 0L) active_cl <- sel_clusters

        pp <- get_panel_pred(rl, cl)
        pt_parts <- list()
        for (xi in seq_along(x_lvls)) {
          cell_i <- idx_p_sel[x_vals[idx_p_sel] == x_lvls[xi]]
          if (length(cell_i) == 0L) next
          seed_step <- seed_step + 1L
          jx <- jaspGraphsNg::jg_beeswarm_offsets(y_all[cell_i], min(0.28, max(0.02, jitx)), seed = 42L + seed_step)
          jy <- if (jity > 0.0) stats::runif(length(cell_i), -jity * 0.08 * y_span, jity * 0.08 * y_span) else numeric(length(cell_i))
          pdf_c <- data.frame(
            x_pos = (xi - 1.0) + jx, x_lbl = rep(x_lvls[xi], length(cell_i)),
            y = y_all[cell_i] + jy, raw_y = y_all[cell_i], cluster = clusters_all[cell_i],
            check.names = FALSE, stringsAsFactors = FALSE
          )
          if (eff_sel) pdf_c[["_row_id"]] <- rids[cell_i]
          pt_parts[[length(pt_parts) + 1L]] <- pdf_c
        }

        layers_p <- list()
        if (length(pt_parts) > 0L) {
          tt <- list(
            jaspGraphsNg::vl_tooltip("cluster:N", title = r_label),
            jaspGraphsNg::vl_tooltip("x_lbl:N", title = x_label),
            jaspGraphsNg::vl_tooltip("raw_y:Q", format = ".3f", title = y_label)
          )
          if (eff_sel) tt <- c(list(jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row")), tt)
          layers_p[[length(layers_p) + 1L]] <- .vm_points_layer(
            do.call(rbind, pt_parts), x_enc, y_enc, c_enc, tt, selectable = eff_sel, alpha = alpha, size_sel = 40, size_plain = 34
          )
        }

        l_parts <- Filter(Negate(is.null), lapply(active_cl, function(c_nm) {
          yc <- pp$cluster_curves[[c_nm]]
          if (is.null(yc)) NULL else data.frame(x_pos = x_seq, x_idx = x_seq, y = as.numeric(yc), cluster = rep(c_nm, length(x_lvls)), stringsAsFactors = FALSE)
        }))
        if (length(l_parts) > 0L) {
          layers_p[[length(layers_p) + 1L]] <- jaspGraphsNg::vl_chart(do.call(rbind, l_parts)) |>
            jaspGraphsNg::vl_mark_line(strokeDash = c(5, 3), strokeWidth = 1.8, opacity = 0.9, clip = TRUE) |>
            jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = c_enc, order = jaspGraphsNg::vl_q("x_idx"))
        }

        pop_df <- data.frame(x_pos = x_seq, x_idx = x_seq, x_lbl = x_lvls, y = as.numeric(pp$pop_curve), stringsAsFactors = FALSE)
        layers_p[[length(layers_p) + 1L]] <- jaspGraphsNg::vl_chart(pop_df) |>
          jaspGraphsNg::vl_mark_line(strokeWidth = 2.8, color = "#111111", clip = TRUE) |>
          jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, order = jaspGraphsNg::vl_q("x_idx"))
        layers_p[[length(layers_p) + 1L]] <- jaspGraphsNg::vl_chart(pop_df) |>
          jaspGraphsNg::vl_mark_point(filled = TRUE, size = 90, color = "#111111", clip = TRUE) |>
          jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, tooltip = list(
            jaspGraphsNg::vl_tooltip("x_lbl:N", title = x_label),
            jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = "Population Fixed Mean")
          ))

        pch <- jaspGraphsNg::vl_layer(layers_p) |> jaspGraphsNg::vl_properties(width = cell_w, height = cell_h)
        pt <- panel_title_str(cl, rl)
        if (nzchar(pt)) pch <- pch |> jaspGraphsNg::vl_properties(title = pt)
        hcells[[length(hcells) + 1L]] <- pch
      }
      vrows[[length(vrows) + 1L]] <- if (length(hcells) > 1L) jaspGraphsNg::vl_hconcat(hcells, spacing = 12L) else hcells[[1L]]
    }
  })
  finalize_mixed(vrows)
}

# ── 6. Logistic GLM Overlay Probability Plot ─────────────────────────────────

.vm_build_logistic_overlay_plot <- function(x_all, y_bin, row_ids, x_label, y_label,
                                            grp_vals = NULL, grp_levels = "__all__", grp_label = "",
                                            col_vals = NULL, col_levels = "__all__", col_title = "",
                                            row_vals = NULL, row_levels = "__all__", row_title = "",
                                            curves = list(), alpha = 0.4, jitx = 0.0, jity = 0.04,
                                            ghost = TRUE, n_bins_emp = 8L, width = 480L, height = 320L) {
  n <- length(x_all)
  grp_vals <- grp_vals %||% rep("__all__", n)
  col_vals <- col_vals %||% rep("__all__", n)
  row_vals <- row_vals %||% rep("__all__", n)

  has_grp <- length(grp_levels) > 1L || !identical(grp_levels, "__all__")
  multi_panel <- length(col_levels) > 1L || length(row_levels) > 1L
  eff_sel <- !multi_panel && !is.null(row_ids)

  x_min <- min(x_all, na.rm = TRUE); x_max <- max(x_all, na.rm = TRUE)
  x_span <- if (x_max > x_min) (x_max - x_min) else 1.0
  x_enc <- jaspGraphsNg::vl_q("x", title = x_label,
                              scale = jaspGraphsNg::vl_scale(domain = c(x_min - 0.05 * x_span, x_max + 0.05 * x_span), zero = FALSE))
  y_enc <- jaspGraphsNg::vl_q("y", title = y_label, scale = jaspGraphsNg::vl_scale(domain = c(-0.06, 1.06)))

  c_enc <- if (has_grp) {
    jaspGraphsNg::vl_n("grp", title = grp_label, sort = grp_levels,
                       scale = jaspGraphsNg::jg_discrete_color_scale(grp_levels, "GGplot Default"),
                       legend = jaspGraphsNg::vl_legend(title = grp_label))
  } else {
    NULL
  }

  cell_w <- if (!multi_panel) as.integer(width) else max(220L, min(360L, as.integer(width %/% max(1L, length(col_levels)))))
  cell_h <- if (!multi_panel) as.integer(height) else max(200L, min(320L, as.integer(height %/% max(1L, length(row_levels)))))

  panel_coords <- unlist(lapply(row_levels, function(rl) lapply(col_levels, function(cl) c(rl, cl))), recursive = FALSE)
  ref_panel <- panel_coords[[as.integer(length(panel_coords) %/% 2L) + 1L]]
  collect_curves <- function(rl, cl) {
    parts <- Filter(Negate(is.null), lapply(grp_levels, function(gl) {
      cv <- curves[[paste(rl, cl, gl, sep = "|")]]
      if (is.null(cv)) NULL else data.frame(x = as.numeric(cv$x), y = as.numeric(cv$y), grp = rep(gl, length(cv$x)), stringsAsFactors = FALSE)
    }))
    if (length(parts) > 0L) do.call(rbind, parts) else NULL
  }
  ghost_df <- if (isTRUE(ghost) && multi_panel) collect_curves(ref_panel[1L], ref_panel[2L]) else NULL

  vrows <- list()
  jaspNg::jasp_with_seed(42L, {
    for (rl in row_levels) {
      hcells <- list()
      for (cl in col_levels) {
        idx_p <- which(row_vals == rl & col_vals == cl)
        layers <- list()

        if (!is.null(ghost_df) && !(identical(rl, ref_panel[1L]) && identical(cl, ref_panel[2L]))) {
          layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ghost_df) |>
            jaspGraphsNg::vl_mark_line(color = "#C30000", opacity = 0.35, strokeDash = c(5, 4), strokeWidth = 1.8, clip = TRUE) |>
            jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, detail = jaspGraphsNg::vl_n("grp"))
        }

        if (length(idx_p) > 0L) {
          jx <- if (jitx > 0.0) stats::runif(length(idx_p), -jitx * 0.08 * x_span, jitx * 0.08 * x_span) else numeric(length(idx_p))
          jy_amp <- max(0.0, as.numeric(jity)) * 0.12
          jy <- if (jy_amp > 0.0) stats::runif(length(idx_p), -jy_amp, jy_amp) else numeric(length(idx_p))
          pdf <- data.frame(
            x = x_all[idx_p] + jx, y = pmin(1.04, pmax(-0.04, y_bin[idx_p] + jy)),
            raw_x = x_all[idx_p], raw_y = y_bin[idx_p], grp = grp_vals[idx_p], stringsAsFactors = FALSE
          )
          if (eff_sel) pdf[["_row_id"]] <- as.integer(row_ids[idx_p])
          tt <- list(jaspGraphsNg::vl_tooltip("raw_x:Q", format = ".3f", title = x_label),
                     jaspGraphsNg::vl_tooltip("raw_y:Q", format = ".1f", title = "Observed (0/1)"))
          if (eff_sel) tt <- c(list(jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row")), tt)
          if (has_grp) tt[[length(tt) + 1L]] <- jaspGraphsNg::vl_tooltip("grp:N", title = grp_label)
          layers[[length(layers) + 1L]] <- .vm_points_layer(
            pdf, x_enc, y_enc, if (!is.null(c_enc)) c_enc else jaspGraphsNg::vl_value("#444444"),
            tt, eff_sel, alpha, size_sel = 36, size_plain = 32
          )

          emp_parts <- list()
          for (gl in grp_levels) {
            gi <- idx_p[grp_vals[idx_p] == gl]
            if (length(gi) < 4L) next
            xg_v <- x_all[gi]; yg_v <- y_bin[gi]
            nb <- min(as.integer(n_bins_emp), max(2L, as.integer(length(gi) %/% 4L)))
            brks <- unique(stats::quantile(xg_v, probs = seq(0, 1, length.out = nb + 1L), names = FALSE))
            if (length(brks) < 2L) next
            b_id <- findInterval(xg_v, brks, rightmost.closed = TRUE)
            for (bi in sort(unique(b_id))) {
              sel_b <- which(b_id == bi)
              if (length(sel_b) > 0L) {
                emp_parts[[length(emp_parts) + 1L]] <- data.frame(
                  x = mean(xg_v[sel_b]), y = mean(yg_v[sel_b]), n = length(sel_b), grp = gl, stringsAsFactors = FALSE
                )
              }
            }
          }
          if (length(emp_parts) > 0L) {
            layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(do.call(rbind, emp_parts)) |>
              jaspGraphsNg::vl_mark_point(shape = "diamond", filled = TRUE, size = 70, opacity = 0.85, clip = TRUE) |>
              jaspGraphsNg::vl_encode(
                x = x_enc, y = y_enc,
                color = if (!is.null(c_enc)) c_enc else jaspGraphsNg::vl_value("#B22222"),
                tooltip = list(
                  jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "Bin Center"),
                  jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = "Empirical Prop."),
                  jaspGraphsNg::vl_tooltip("n:Q", title = "Bin N")
                )
              )
          }
        }

        cdf <- collect_curves(rl, cl)
        if (!is.null(cdf)) {
          layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cdf) |>
            jaspGraphsNg::vl_mark_line(strokeWidth = 2.4, clip = TRUE) |>
            jaspGraphsNg::vl_encode(x = x_enc, y = y_enc,
                                    color = if (!is.null(c_enc)) c_enc else jaspGraphsNg::vl_value("#1F5A9C"))
        }

        if (length(layers) == 0L) {
          layers[[1L]] <- jaspGraphsNg::vl_chart(data.frame(t = "No data", stringsAsFactors = FALSE)) |>
            jaspGraphsNg::vl_mark_text() |> jaspGraphsNg::vl_encode(text = jaspGraphsNg::vl_text("t"))
        }
        pch <- jaspGraphsNg::vl_layer(layers) |> jaspGraphsNg::vl_properties(width = cell_w, height = cell_h)
        pt <- c(if (length(col_levels) > 1L || !identical(col_levels, "__all__")) sprintf("%s: %s", col_title, cl),
                if (length(row_levels) > 1L || !identical(row_levels, "__all__")) sprintf("%s: %s", row_title, rl))
        if (length(pt) > 0L) pch <- pch |> jaspGraphsNg::vl_properties(title = paste(pt, collapse = " | "))
        hcells[[length(hcells) + 1L]] <- pch
      }
      vrows[[length(vrows) + 1L]] <- if (length(hcells) > 1L) jaspGraphsNg::vl_hconcat(hcells, spacing = 12L) else hcells[[1L]]
    }
  })

  .vm_finalize_grid(vrows, has_grp, cell_w, cell_h, length(col_levels), length(row_levels))
}

# ── 7. Shared CAS-Cached Univariate & Diagnostic Plot Steps ──────────────────

.vm_univariate_plot_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(sub, cols, decl_map, allow_ord_for = character(0), width = 480L, height = 320L) {
    jaspNg::jasp_with_sandbox_guards({
      ext <- .vm_extract_complete_df(sub, cols, decl_types = decl_map, allow_ordinal_labels_for = allow_ord_for)
      if (nrow(ext$df) == 0L) return(NULL)
      .vm_build_univariate_grid(ext$df, cols, ext$display_names, ext$numeric_cols, ext$level_orders,
                                width = width, height = height)
    })
  }

.vm_diagnostics_plot_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fitted, resid, binned_diag = NULL, width = 480L, height = 320L) {
    jaspNg::jasp_with_sandbox_guards({
      .vm_build_diagnostics_4panel(
        fitted    = fitted,
        residuals = resid,
        width     = max(560L, as.integer(width)),
        height    = max(440L, as.integer(height)),
        binned_x  = if (!is.null(binned_diag)) binned_diag$x else NULL,
        binned_r  = if (!is.null(binned_diag)) binned_diag$r else NULL
      )
    })
  }
