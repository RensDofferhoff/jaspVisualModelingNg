# Theme-free Vega-Lite v6 chart builders for `jaspVisualModelingNg`.
# Uses `jaspGraphsNg` DSL (`vl_*`, `jg_*`) with pure Vega-Lite v6, zero `jasp_zoom`,
# `clip = TRUE`, `vl_text()`, and guaranteed shared legends (`legends.length >= 1`).

# Recursively apply optional log / reverse scale transforms on quantitative X/Y encodings.
.vm_apply_axis_transforms <- function(spec,
                                      log_x = FALSE,
                                      log_y = FALSE,
                                      reverse_x = FALSE,
                                      reverse_y = FALSE,
                                      x_pos_ok = TRUE,
                                      y_pos_ok = TRUE) {
  if (!isTRUE(log_x) && !isTRUE(log_y) && !isTRUE(reverse_x) && !isTRUE(reverse_y)) {
    return(spec)
  }
  was_spec <- inherits(spec, "jasp_vl_spec")
  s <- if (was_spec) unclass(spec) else spec

  patch_ch <- function(ch, do_log, do_rev) {
    if (!is.list(ch) || !identical(ch$type, "quantitative")) return(ch)
    if (!is.null(ch$bin)) return(ch) # Do not log-scale binned histogram edges
    sc <- if (is.list(ch$scale)) ch$scale else list()
    if (isTRUE(do_log)) {
      sc$type <- "log"
      sc$zero <- NULL
      if (!is.null(sc$domain)) {
        dom <- as.numeric(unlist(sc$domain, use.names = FALSE))
        if (length(dom) == 2L && any(!is.finite(dom) | dom <= 0)) {
          sc$domain <- NULL
        }
      }
    }
    if (isTRUE(do_rev)) {
      sc$reverse <- TRUE
    }
    if (length(sc) > 0L) ch$scale <- sc
    ch
  }

  walk <- function(node) {
    if (!is.list(node) || is.data.frame(node)) return(node)
    if (is.list(node$encoding)) {
      if (!is.null(node$encoding$x)) {
        node$encoding$x <- patch_ch(node$encoding$x, isTRUE(log_x) && isTRUE(x_pos_ok), isTRUE(reverse_x))
      }
      if (!is.null(node$encoding$y)) {
        node$encoding$y <- patch_ch(node$encoding$y, isTRUE(log_y) && isTRUE(y_pos_ok), isTRUE(reverse_y))
      }
    }
    for (k in c("layer", "hconcat", "vconcat", "concat")) {
      if (is.list(node[[k]])) {
        node[[k]] <- lapply(node[[k]], walk)
      }
    }
    if (is.list(node$spec)) {
      node$spec <- walk(node$spec)
    }
    node
  }

  out <- walk(s)
  if (was_spec) structure(out, class = "jasp_vl_spec") else out
}

#' Categorical-predictor boxplot + jittered observations variant for Flexplot (`intervals = "Boxplot"`).
.vm_build_boxplot_flexplot <- function(df, dependent, x_var, grp_var = "",
                                       paneled_vars = character(0),
                                       display_names, numeric_cols, level_orders,
                                       row_ids = NULL, alpha = 0.4, jitx = 0.1, jity = 0.0,
                                       palette = "GGplot Default", bw = FALSE,
                                       name_x = "", name_y = "", name_legend = "",
                                       name_cols = "", name_rows = "",
                                       n_bins = 3L, width = 600L, height = 450L, seed = 42L) {
  y_all <- .vm_coerce_numeric(df[[dependent]], allow_ordinal_labels = TRUE)
  y_min <- min(y_all); y_max <- max(y_all)
  y_span <- if (y_max > y_min) (y_max - y_min) else 1.0
  y_scale <- jaspGraphsNg::vl_scale(domain = c(y_min - 0.08 * y_span, y_max + 0.08 * y_span), zero = FALSE)

  lbl_or <- function(ov, fallback) {
    s <- trimws(as.character(ov %||% "")[1L])
    if (nzchar(s)) jaspNg::jasp_decode(s) else jaspNg::jasp_decode(fallback)
  }
  x_label <- lbl_or(name_x, display_names[[x_var]])
  y_label <- lbl_or(name_y, display_names[[dependent]])

  extract_cat <- function(col_nm) {
    if (isTRUE(numeric_cols[[col_nm]])) {
      jaspGraphsNg::jg_bin_continuous(.vm_coerce_numeric(df[[col_nm]], allow_ordinal_labels = TRUE), n_bins = n_bins)
    } else {
      lvls <- level_orders[[col_nm]] %||% .vm_ordered_levels(df[[col_nm]], observed_only = TRUE)
      list(values = as.character(df[[col_nm]]), labels = lvls)
    }
  }

  x_ext <- extract_cat(x_var)
  x_vals <- x_ext$values; x_levels <- x_ext$labels
  has_grp <- nzchar(grp_var)
  if (has_grp) {
    g_ext <- extract_cat(grp_var)
    grp_vals <- g_ext$values; grp_levels <- g_ext$labels
    grp_label <- lbl_or(name_legend, display_names[[grp_var]])
    c_scale <- jaspGraphsNg::jg_discrete_color_scale(grp_levels, palette, grayscale = isTRUE(bw))
  } else {
    grp_vals <- rep("__all__", nrow(df)); grp_levels <- "__all__"
    grp_label <- ""
    c_scale <- NULL
  }

  col_var <- if (length(paneled_vars) >= 1L) paneled_vars[1L] else ""
  row_var <- if (length(paneled_vars) >= 2L) paneled_vars[2L] else ""
  col_title <- lbl_or(name_cols, if (nzchar(col_var)) display_names[[col_var]] else "")
  row_title <- lbl_or(name_rows, if (nzchar(row_var)) display_names[[row_var]] else "")

  if (nzchar(col_var)) {
    cv <- extract_cat(col_var); col_vals <- cv$values; col_levels <- cv$labels
  } else {
    col_vals <- rep("__all__", nrow(df)); col_levels <- "__all__"
  }
  if (nzchar(row_var)) {
    rv <- extract_cat(row_var); row_vals <- rv$values; row_levels <- rv$labels
  } else {
    row_vals <- rep("__all__", nrow(df)); row_levels <- "__all__"
  }

  multi_panel <- length(col_levels) > 1L || length(row_levels) > 1L
  eff_sel <- !is.null(row_ids) && !multi_panel
  tick_vals <- seq.int(0L, length.out = length(x_levels))
  x_axis <- jaspGraphsNg::vl_axis(
    values    = tick_vals,
    labelExpr = jaspGraphsNg::jg_build_label_expr(x_levels),
    grid      = FALSE,
    title     = x_label
  )
  x_scale <- jaspGraphsNg::vl_scale(domain = c(-0.5, length(x_levels) - 0.5))
  single_color <- if (isTRUE(bw)) "#333333" else "#4C78A8"
  cell_w <- if (!multi_panel) as.integer(width) else max(220L, min(360L, as.integer(width %/% max(1L, length(col_levels)))))
  cell_h <- if (!multi_panel) as.integer(height) else max(200L, min(320L, as.integer(height %/% max(1L, length(row_levels)))))

  grp_c_enc <- if (has_grp && !is.null(c_scale)) {
    jaspGraphsNg::vl_n("grp", title = grp_label, sort = grp_levels, scale = c_scale,
                       legend = jaspGraphsNg::vl_legend(title = grp_label))
  } else {
    NULL
  }

  n_g <- max(1L, length(grp_levels))
  box_half <- min(0.18, 0.34 / max(1L, n_g))
  vrows <- list()
  seed_step <- 0L
  jaspNg::jasp_with_seed(as.integer(seed), {
    for (rl in row_levels) {
      hcells <- list()
      for (cl in col_levels) {
        idx_p <- which(row_vals == rl & col_vals == cl)
        pt_parts <- list()
        box_parts <- list()
        for (g_i in seq_along(grp_levels)) {
          gl <- grp_levels[g_i]
          dodge <- if (has_grp) ((g_i - 1L) - 0.5 * (n_g - 1.0)) * (0.45 / max(1.0, n_g - 0.3)) else 0.0
          for (xi in seq_along(x_levels)) {
            xl <- x_levels[xi]
            cell_i <- idx_p[x_vals[idx_p] == xl & grp_vals[idx_p] == gl]
            if (length(cell_i) == 0L) next
            gv <- y_all[cell_i]
            cx <- (xi - 1.0) + dodge
            qs <- unname(stats::quantile(gv, probs = c(0.25, 0.50, 0.75), type = 7L, names = FALSE))
            iqr <- qs[3L] - qs[1L]
            w_lo <- min(gv[gv >= qs[1L] - 1.5 * iqr], na.rm = TRUE)
            w_hi <- max(gv[gv <= qs[3L] + 1.5 * iqr], na.rm = TRUE)
            if (!is.finite(w_lo)) w_lo <- qs[1L]
            if (!is.finite(w_hi)) w_hi <- qs[3L]
            box_parts[[length(box_parts) + 1L]] <- data.frame(
              x_pos = cx, x0 = cx - box_half, x1 = cx + box_half,
              x_lbl = xl, grp = gl,
              q1 = qs[1L], med = qs[2L], q3 = qs[3L], w_lo = w_lo, w_hi = w_hi,
              stringsAsFactors = FALSE
            )

            seed_step <- seed_step + 1L
            max_j <- min(box_half * 0.85, as.numeric(jitx))
            jx <- jaspGraphsNg::jg_beeswarm_offsets(gv, max_j, seed = as.integer(seed) + seed_step)
            jy <- if (jity > 0.0) stats::runif(length(cell_i), -jity * 0.08 * y_span, jity * 0.08 * y_span) else numeric(length(cell_i))
            if (eff_sel) {
              pt_parts[[length(pt_parts) + 1L]] <- data.frame(
                `_row_id` = as.integer(row_ids[cell_i]),
                x_pos = cx + jx, x_lbl = rep(xl, length(cell_i)),
                y = gv + jy, raw_y = gv, grp = rep(gl, length(cell_i)),
                check.names = FALSE, stringsAsFactors = FALSE
              )
            } else {
              pt_parts[[length(pt_parts) + 1L]] <- data.frame(
                x_pos = cx + jx, x_lbl = rep(xl, length(cell_i)),
                y = gv + jy, raw_y = gv, grp = rep(gl, length(cell_i)),
                stringsAsFactors = FALSE
              )
            }
          }
        }

        layers <- list()
        if (length(box_parts) > 0L) {
          bdf <- do.call(rbind, box_parts)
          b_col <- if (!is.null(grp_c_enc)) grp_c_enc else jaspGraphsNg::vl_value(single_color)
          # Whisker vertical line
          layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(bdf) |>
            jaspGraphsNg::vl_mark_rule(strokeWidth = 1.5, clip = TRUE) |>
            jaspGraphsNg::vl_encode(
              x     = jaspGraphsNg::vl_q("x_pos", axis = x_axis, scale = x_scale, title = x_label),
              y     = jaspGraphsNg::vl_q("w_lo", scale = y_scale, title = y_label),
              y2    = jaspGraphsNg::vl_field("w_hi"),
              color = b_col
            )
          # IQR box
          layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(bdf) |>
            jaspGraphsNg::vl_mark_rect(opacity = 0.35, strokeWidth = 1.5, clip = TRUE) |>
            jaspGraphsNg::vl_encode(
              x     = jaspGraphsNg::vl_q("x0", axis = x_axis, scale = x_scale, title = x_label),
              x2    = jaspGraphsNg::vl_field("x1"),
              y     = jaspGraphsNg::vl_q("q1", scale = y_scale, title = y_label),
              y2    = jaspGraphsNg::vl_field("q3"),
              color = b_col,
              tooltip = list(
                jaspGraphsNg::vl_tooltip("x_lbl:N", title = x_label),
                jaspGraphsNg::vl_tooltip("q1:Q", format = ".3f", title = "Q1"),
                jaspGraphsNg::vl_tooltip("med:Q", format = ".3f", title = "Median"),
                jaspGraphsNg::vl_tooltip("q3:Q", format = ".3f", title = "Q3")
              )
            )
          # Median bar
          layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(bdf) |>
            jaspGraphsNg::vl_mark_rule(strokeWidth = 2.4, clip = TRUE) |>
            jaspGraphsNg::vl_encode(
              x     = jaspGraphsNg::vl_q("x0", axis = x_axis, scale = x_scale, title = x_label),
              x2    = jaspGraphsNg::vl_field("x1"),
              y     = jaspGraphsNg::vl_q("med", scale = y_scale, title = y_label),
              color = b_col
            )
        }
        if (length(pt_parts) > 0L) {
          pdf <- do.call(rbind, pt_parts)
          tt <- list(
            jaspGraphsNg::vl_tooltip("x_lbl:N", title = x_label),
            jaspGraphsNg::vl_tooltip("raw_y:Q", format = ".3f", title = y_label)
          )
          if (eff_sel) tt <- c(list(jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row")), tt)
          if (has_grp) tt[[length(tt) + 1L]] <- jaspGraphsNg::vl_tooltip("grp:N", title = grp_label)
          if (eff_sel) {
            layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pdf) |>
              jaspGraphsNg::vl_mark_circle(size = 38, clip = TRUE) |>
              jaspGraphsNg::vl_encode(
                x       = jaspGraphsNg::vl_q("x_pos", axis = x_axis, scale = x_scale, title = x_label),
                y       = jaspGraphsNg::vl_q("y", scale = y_scale, title = y_label),
                color   = if (!is.null(grp_c_enc)) grp_c_enc else jaspGraphsNg::vl_value(single_color),
                opacity = jaspGraphsNg::vl_cond("jasp_select", max(0.15, alpha), max(0.05, alpha * 0.25)),
                tooltip = tt
              ) |>
              jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE))
          } else {
            layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pdf) |>
              jaspGraphsNg::vl_mark_circle(size = 34, opacity = max(0.15, alpha), clip = TRUE) |>
              jaspGraphsNg::vl_encode(
                x       = jaspGraphsNg::vl_q("x_pos", axis = x_axis, scale = x_scale, title = x_label),
                y       = jaspGraphsNg::vl_q("y", scale = y_scale, title = y_label),
                color   = if (!is.null(grp_c_enc)) grp_c_enc else jaspGraphsNg::vl_value(single_color),
                tooltip = tt
              )
          }
        }
        p_ch <- jaspGraphsNg::vl_layer(layers) |> jaspGraphsNg::vl_properties(width = cell_w, height = cell_h)
        parts_t <- character(0)
        if (nzchar(col_var)) parts_t <- c(parts_t, sprintf("%s: %s", col_title, cl))
        if (nzchar(row_var)) parts_t <- c(parts_t, sprintf("%s: %s", row_title, rl))
        if (length(parts_t) > 0L) p_ch <- p_ch |> jaspGraphsNg::vl_properties(title = paste(parts_t, collapse = " | "))
        hcells[[length(hcells) + 1L]] <- p_ch
      }
      vrows[[length(vrows) + 1L]] <- if (length(hcells) > 1L) jaspGraphsNg::vl_hconcat(hcells, spacing = 12L) else hcells[[1L]]
    }
  })

  chart <- if (length(vrows) > 1L) jaspGraphsNg::vl_vconcat(vrows, spacing = 12L) else vrows[[1L]]
  if (has_grp) {
    chart <- chart |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  list(chart = chart, width = cell_w * length(col_levels) + 80L, height = cell_h * length(row_levels) + 60L)
}

#' Build a theme-free VL6 grid of univariate distributions (histograms for numeric, bar charts for categorical).
.vm_build_univariate_grid <- function(df, cols, display_names, numeric_cols, level_orders,
                                      bw = FALSE, width = 480L, height = 320L) {
  cols <- unique(as.character(cols))
  cols <- cols[cols %in% names(df)]
  if (length(cols) == 0L) return(NULL)

  n_cols <- if (length(cols) <= 2L) length(cols) else if ((length(cols) %% 2L) == 0L) 2L else 3L
  cell_w <- max(200L, min(300L, as.integer(width %/% max(1L, min(n_cols, 2L)))))
  cell_h <- max(170L, min(240L, as.integer(round(height * 0.72))))
  bar_color <- if (isTRUE(bw)) "#555555" else "#4C78A8"

  panels <- list()
  for (c_nm in cols) {
    disp <- display_names[[c_nm]] %||% jaspNg::jasp_decode(c_nm)
    if (isTRUE(numeric_cols[[c_nm]])) {
      arr <- .vm_coerce_numeric(df[[c_nm]], allow_ordinal_labels = TRUE)
      arr <- arr[is.finite(arr)]
      if (length(arr) == 0L) {
        p <- jaspGraphsNg::vl_chart(data.frame(t = "No data", stringsAsFactors = FALSE)) |>
          jaspGraphsNg::vl_mark_text(size = 11) |>
          jaspGraphsNg::vl_encode(text = jaspGraphsNg::vl_text("t")) |>
          jaspGraphsNg::vl_properties(width = cell_w, height = cell_h, title = disp)
      } else {
        edges <- jaspGraphsNg::jg_histogram_bin_edges(arr, bin_width_type = "sturges")$edges
        cnts <- .vm_hist_counts(arr, edges)
        hdf <- data.frame(
          bin_start = edges[-length(edges)],
          bin_end   = edges[-1L],
          count     = cnts
        )
        p <- jaspGraphsNg::vl_chart(hdf) |>
          jaspGraphsNg::vl_mark_bar(opacity = 0.84, color = bar_color, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x  = jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = disp),
            x2 = jaspGraphsNg::vl_field("bin_end"),
            y  = jaspGraphsNg::vl_q("count", title = "Count"),
            tooltip = list(
              jaspGraphsNg::vl_tooltip("bin_start:Q", format = ".3f", title = "From"),
              jaspGraphsNg::vl_tooltip("bin_end:Q", format = ".3f", title = "To"),
              jaspGraphsNg::vl_tooltip("count:Q", title = "Count")
            )
          ) |>
          jaspGraphsNg::vl_properties(width = cell_w, height = cell_h, title = disp)
      }
    } else {
      vals <- as.character(df[[c_nm]])
      vals <- vals[!is.na(vals) & nzchar(vals)]
      cats <- level_orders[[c_nm]] %||% .vm_ordered_levels(df[[c_nm]], observed_only = TRUE)
      cnts <- vapply(cats, function(lv) sum(vals == lv), integer(1L))
      cdf <- data.frame(cat = cats, count = cnts, stringsAsFactors = FALSE)
      p <- jaspGraphsNg::vl_chart(cdf) |>
        jaspGraphsNg::vl_mark_bar(opacity = 0.85, color = bar_color, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_n("cat", title = disp, sort = cats),
          y = jaspGraphsNg::vl_q("count", title = "Count"),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("cat:N", title = disp),
            jaspGraphsNg::vl_tooltip("count:Q", title = "Count")
          )
        ) |>
        jaspGraphsNg::vl_properties(width = cell_w, height = cell_h, title = disp)
    }
    panels[[length(panels) + 1L]] <- p
  }

  vrows <- list()
  idx <- 1L
  while (idx <= length(panels)) {
    end_i <- min(length(panels), idx + n_cols - 1L)
    chunk <- panels[idx:end_i]
    vrows[[length(vrows) + 1L]] <- if (length(chunk) > 1L) {
      jaspGraphsNg::vl_hconcat(chunk, spacing = 14L)
    } else {
      chunk[[1L]]
    }
    idx <- end_i + 1L
  }
  chart <- if (length(vrows) > 1L) jaspGraphsNg::vl_vconcat(vrows, spacing = 14L) else vrows[[1L]]
  list(
    chart  = chart,
    width  = cell_w * min(n_cols, length(panels)) + 60L,
    height = cell_h * length(vrows) + 60L
  )
}

#' Build a 4-panel theme-free VL6 diagnostic grid:
#'   1. Histogram of Residuals
#'   2. Residual-Dependence Plot (Residuals vs. Fitted + LOESS)
#'   3. Scale-Location Plot (sqrt(|Std. Residuals|) vs. Fitted + LOESS)
#'   4. Normal Q-Q Plot (Standardized Residuals vs. Theoretical Quantiles)
.vm_build_diagnostics_4panel <- function(fitted, residuals,
                                         alpha = 0.5, bw = FALSE,
                                         width = 640L, height = 480L,
                                         resid_label = "Residuals",
                                         fitted_label = "Fitted Values",
                                         binned_x = NULL,
                                         binned_r = NULL) {
  f <- as.numeric(fitted)
  r <- as.numeric(residuals)
  ok <- is.finite(f) & is.finite(r)
  f <- f[ok]
  r <- r[ok]
  if (length(r) < 2L) return(NULL)

  cell_w <- max(240L, min(340L, as.integer(round(width * 0.52))))
  cell_h <- max(200L, min(280L, as.integer(round(height * 0.48))))
  pt_color <- if (isTRUE(bw)) "#222222" else "#333333"
  line_color <- if (isTRUE(bw)) "#111111" else "#1F5A9C"
  bar_color <- if (isTRUE(bw)) "#555555" else "#4C78A8"
  pt_alpha <- max(0.2, min(1.0, as.numeric(alpha)))

  # Use binned residuals for panels 1-3 when provided (e.g. Logistic GLM)
  use_binned <- !is.null(binned_x) && !is.null(binned_r) && length(binned_r) >= 3L
  f_diag <- if (use_binned) as.numeric(binned_x) else f
  r_diag <- if (use_binned) as.numeric(binned_r) else r
  ok_d <- is.finite(f_diag) & is.finite(r_diag)
  f_diag <- f_diag[ok_d]; r_diag <- r_diag[ok_d]
  if (length(r_diag) < 2L) {
    f_diag <- f; r_diag <- r; use_binned <- FALSE
  }
  r_title <- if (use_binned) "Binned Residuals (Logit)" else resid_label
  f_title <- if (use_binned) "Fitted Logit" else fitted_label

  # 1. Histogram of Residuals
  edges <- jaspGraphsNg::jg_histogram_bin_edges(r_diag, bin_width_type = "sturges")$edges
  cnts <- .vm_hist_counts(r_diag, edges)
  hdf <- data.frame(bin_start = edges[-length(edges)], bin_end = edges[-1L], count = cnts)
  p_hist <- jaspGraphsNg::vl_chart(hdf) |>
    jaspGraphsNg::vl_mark_bar(opacity = 0.82, color = bar_color, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x  = jaspGraphsNg::vl_q("bin_start", bin = list(binned = TRUE), title = r_title),
      x2 = jaspGraphsNg::vl_field("bin_end"),
      y  = jaspGraphsNg::vl_q("count", title = "Count"),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("bin_start:Q", format = ".3f", title = "From"),
        jaspGraphsNg::vl_tooltip("bin_end:Q", format = ".3f", title = "To"),
        jaspGraphsNg::vl_tooltip("count:Q", title = "Count")
      )
    ) |>
    jaspGraphsNg::vl_properties(width = cell_w, height = cell_h, title = "Histogram of Residuals")

  # 2. Residual-Dependence Plot (Residuals vs Fitted + LOESS)
  rdf <- data.frame(fitted = f_diag, resid = r_diag)
  rd_layers <- list(
    jaspGraphsNg::vl_chart(data.frame(y = 0.0)) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), opacity = 0.65, strokeWidth = 1.2, color = "#666666", clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", title = r_title)),
    jaspGraphsNg::vl_chart(rdf) |>
      jaspGraphsNg::vl_mark_circle(size = 38, opacity = pt_alpha, color = pt_color, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("fitted", title = f_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        y = jaspGraphsNg::vl_q("resid", title = r_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("fitted:Q", format = ".3f", title = f_title),
          jaspGraphsNg::vl_tooltip("resid:Q", format = ".3f", title = r_title)
        )
      )
  )
  sm_rd <- .vm_fit_smoother_1d(f_diag, r_diag, method = "loess")
  if (!is.null(sm_rd)) {
    rd_layers[[length(rd_layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(fitted = sm_rd$x, resid = sm_rd$y)) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, color = line_color, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("fitted", title = f_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        y = jaspGraphsNg::vl_q("resid", title = r_title, scale = jaspGraphsNg::vl_scale(zero = FALSE))
      )
  }
  p_rd <- jaspGraphsNg::vl_layer(rd_layers) |>
    jaspGraphsNg::vl_properties(width = cell_w, height = cell_h, title = "Residual-Dependence Plot")

  # 3. Scale-Location Plot (sqrt(|Std. Residuals|) vs Fitted + LOESS)
  r_sd <- stats::sd(r_diag)
  r_std <- if (is.finite(r_sd) && r_sd > 1e-12) r_diag / r_sd else rep(0.0, length(r_diag))
  sqrt_abs <- sqrt(abs(r_std))
  sldf <- data.frame(fitted = f_diag, sl = sqrt_abs)
  sl_layers <- list(
    jaspGraphsNg::vl_chart(sldf) |>
      jaspGraphsNg::vl_mark_circle(size = 38, opacity = pt_alpha, color = pt_color, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("fitted", title = f_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        y = jaspGraphsNg::vl_q("sl", title = "\u221a|Std. Residuals|", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("fitted:Q", format = ".3f", title = f_title),
          jaspGraphsNg::vl_tooltip("sl:Q", format = ".3f", title = "\u221a|Std. Resid|")
        )
      )
  )
  sm_sl <- .vm_fit_smoother_1d(f_diag, sqrt_abs, method = "loess")
  if (!is.null(sm_sl)) {
    sl_layers[[length(sl_layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(fitted = sm_sl$x, sl = pmax(0.0, sm_sl$y))) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, color = line_color, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("fitted", title = f_title, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        y = jaspGraphsNg::vl_q("sl", title = "\u221a|Std. Residuals|", scale = jaspGraphsNg::vl_scale(zero = TRUE))
      )
  }
  p_sl <- jaspGraphsNg::vl_layer(sl_layers) |>
    jaspGraphsNg::vl_properties(width = cell_w, height = cell_h, title = "Scale-Location Plot")

  # 4. Normal Q-Q Plot (no params inside concat!)
  p_qq <- jaspGraphsNg::jg_qq_plot(
    residuals   = r,
    x_label     = "Theoretical Quantiles",
    y_label     = "Standardized Residuals",
    standardize = TRUE,
    selectable  = FALSE,
    width       = cell_w,
    height      = cell_h
  ) |> jaspGraphsNg::vl_properties(title = "Normal Q-Q Plot")

  top_row <- jaspGraphsNg::vl_hconcat(list(p_hist, p_rd), spacing = 14L)
  bot_row <- jaspGraphsNg::vl_hconcat(list(p_sl, p_qq), spacing = 14L)
  chart <- jaspGraphsNg::vl_vconcat(list(top_row, bot_row), spacing = 14L)
  list(chart = chart, width = cell_w * 2L + 70L, height = cell_h * 2L + 70L)
}

#' Build Classic `linmod` intercept-only model plot (jittered points + grand mean + 95% CI).
.vm_build_intercept_only_plot <- function(y_vals, row_ids, dep_label, mean_est, ci_lo, ci_hi,
                                          alpha = 0.4, jitx = 0.1, jity = 0.0, bw = FALSE,
                                          width = 480L, height = 320L) {
  y_arr <- as.numeric(y_vals)
  y_min <- min(y_arr, ci_lo, 0.0, na.rm = TRUE)
  y_max <- max(y_arr, ci_hi, 0.0, na.rm = TRUE)
  y_span <- if (y_max > y_min) (y_max - y_min) else 1.0
  y_scale <- jaspGraphsNg::vl_scale(domain = c(y_min - 0.08 * y_span, y_max + 0.08 * y_span), zero = FALSE)
  x_scale <- jaspGraphsNg::vl_scale(domain = c(0.5, 1.5))
  x_axis <- jaspGraphsNg::vl_axis(values = as.list(1.0), labelExpr = "''", grid = FALSE, ticks = FALSE, title = "")

  jaspNg::jasp_with_seed(42L, {
    jx <- jaspGraphsNg::jg_beeswarm_offsets(y_arr, min(0.25, max(0.02, as.numeric(jitx))), seed = 42L)
    jy <- if (jity > 0.0) stats::runif(length(y_arr), -jity * 0.08 * y_span, jity * 0.08 * y_span) else numeric(length(y_arr))
  })
  pdf <- data.frame(
    `_row_id` = as.integer(row_ids),
    x         = 1.0 + jx,
    y         = y_arr + jy,
    raw_y     = y_arr,
    check.names = FALSE
  )
  sdf <- data.frame(x = 1.0, mean = mean_est, lo = ci_lo, hi = ci_hi)
  sum_col <- if (isTRUE(bw)) "#111111" else "#BF0303"
  pt_col <- if (isTRUE(bw)) "#444444" else "#333333"

  layers <- list(
    jaspGraphsNg::vl_chart(data.frame(y = 0.0)) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), color = "#888888", opacity = 0.7, strokeWidth = 1.2, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", title = dep_label, scale = y_scale)),
    jaspGraphsNg::vl_chart(pdf) |>
      jaspGraphsNg::vl_mark_circle(size = 42, color = pt_col, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x", axis = x_axis, scale = x_scale, title = ""),
        y       = jaspGraphsNg::vl_q("y", title = dep_label, scale = y_scale),
        opacity = jaspGraphsNg::vl_cond("jasp_select", max(0.15, alpha), max(0.05, alpha * 0.25)),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
          jaspGraphsNg::vl_tooltip("raw_y:Q", format = ".3f", title = dep_label)
        )
      ) |>
      jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE)),
    jaspGraphsNg::vl_chart(sdf) |>
      jaspGraphsNg::vl_mark_errorbar(ticks = list(size = 14), rule = list(strokeWidth = 2.2), color = sum_col, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("x", axis = x_axis, scale = x_scale, title = ""),
        y  = jaspGraphsNg::vl_q("lo", title = dep_label, scale = y_scale),
        y2 = jaspGraphsNg::vl_field("hi")
      ),
    jaspGraphsNg::vl_chart(sdf) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 100, color = sum_col, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", axis = x_axis, scale = x_scale, title = ""),
        y = jaspGraphsNg::vl_q("mean", title = dep_label, scale = y_scale),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("mean:Q", format = ".3f", title = "Mean"),
          jaspGraphsNg::vl_tooltip("lo:Q", format = ".3f", title = "95% CI Lower"),
          jaspGraphsNg::vl_tooltip("hi:Q", format = ".3f", title = "95% CI Upper")
        )
      )
  )
  chart <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  list(chart = chart, width = as.integer(width), height = as.integer(height))
}

#' Build Added Variable Plot (AVP) matching Classic `added.plot()`.
.vm_build_avp_plot <- function(avp_info, linetype = "Regression", alpha = 0.4,
                               jitx = 0.1, jity = 0.0, bw = FALSE,
                               width = 480L, height = 320L) {
  y_arr <- as.numeric(avp_info$y)
  rids <- as.integer(avp_info$row_ids)
  x_label <- avp_info$x_label
  y_label <- avp_info$y_label
  pt_col <- if (isTRUE(bw)) "#222222" else "#333333"
  line_col <- if (isTRUE(bw)) "#111111" else "#1F5A9C"

  if (isTRUE(avp_info$x_is_num)) {
    x_arr <- as.numeric(avp_info$x)
    x_min <- min(x_arr); x_max <- max(x_arr)
    x_span <- if (x_max > x_min) (x_max - x_min) else 1.0
    y_min <- min(y_arr); y_max <- max(y_arr)
    y_span <- if (y_max > y_min) (y_max - y_min) else 1.0

    jaspNg::jasp_with_seed(42L, {
      jx <- if (jitx > 0.0) stats::runif(length(x_arr), -jitx * 0.08 * x_span, jitx * 0.08 * x_span) else numeric(length(x_arr))
      jy <- if (jity > 0.0) stats::runif(length(y_arr), -jity * 0.08 * y_span, jity * 0.08 * y_span) else numeric(length(y_arr))
    })
    pdf <- data.frame(
      `_row_id` = rids,
      x = x_arr + jx, y = y_arr + jy,
      raw_x = x_arr, raw_y = y_arr,
      check.names = FALSE
    )
    x_scale <- jaspGraphsNg::vl_scale(domain = c(x_min - 0.05 * x_span, x_max + 0.05 * x_span), zero = FALSE)
    y_scale <- jaspGraphsNg::vl_scale(zero = FALSE)

    layers <- list(
      jaspGraphsNg::vl_chart(pdf) |>
        jaspGraphsNg::vl_mark_circle(size = 44, color = pt_col, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x       = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale),
          y       = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale),
          opacity = jaspGraphsNg::vl_cond("jasp_select", max(0.15, alpha), max(0.05, alpha * 0.25)),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
            jaspGraphsNg::vl_tooltip("raw_x:Q", format = ".3f", title = x_label),
            jaspGraphsNg::vl_tooltip("raw_y:Q", format = ".3f", title = y_label)
          )
        ) |>
        jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE))
    )
    method_m <- switch(tolower(as.character(linetype)[1L]),
      regression = "lm", quadratic = "quadratic", cubic = "cubic", "loess"
    )
    sm <- .vm_fit_smoother_1d(x_arr, y_arr, method = method_m)
    if (!is.null(sm)) {
      sdf <- data.frame(x = sm$x, y = sm$y, lo = sm$lo, hi = sm$hi)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(sdf) |>
        jaspGraphsNg::vl_mark_area(opacity = 0.18, color = line_col, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale),
          y  = jaspGraphsNg::vl_q("lo", title = y_label, scale = y_scale),
          y2 = jaspGraphsNg::vl_field("hi")
        )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(sdf) |>
        jaspGraphsNg::vl_mark_line(strokeWidth = 2.2, color = line_col, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale),
          y = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale)
        )
    }
    ch <- jaspGraphsNg::vl_layer(layers) |>
      jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    return(list(chart = ch, width = as.integer(width), height = as.integer(height)))
  }

  # Categorical AVP predictor: beeswarm + mean +/- 95% CI
  x_s <- as.character(avp_info$x)
  lvls <- as.character(avp_info$levels)
  y_span <- if (max(y_arr) > min(y_arr)) (max(y_arr) - min(y_arr)) else 1.0
  x_axis <- jaspGraphsNg::vl_axis(
    values    = seq.int(0L, length.out = length(lvls)),
    labelExpr = jaspGraphsNg::jg_build_label_expr(lvls),
    grid      = FALSE,
    title     = x_label
  )
  x_scale <- jaspGraphsNg::vl_scale(domain = c(-0.5, length(lvls) - 0.5))
  y_scale <- jaspGraphsNg::vl_scale(zero = FALSE)

  pt_parts <- list()
  sum_parts <- list()
  jaspNg::jasp_with_seed(42L, {
    for (xi in seq_along(lvls)) {
      lv <- lvls[xi]
      idx <- which(x_s == lv)
      if (length(idx) == 0L) next
      gv <- y_arr[idx]
      jx <- jaspGraphsNg::jg_beeswarm_offsets(gv, min(0.28, max(0.02, as.numeric(jitx))), seed = 42L + xi)
      jy <- if (jity > 0.0) stats::runif(length(idx), -jity * 0.08 * y_span, jity * 0.08 * y_span) else numeric(length(idx))
      pt_parts[[length(pt_parts) + 1L]] <- data.frame(
        `_row_id` = rids[idx],
        x_pos = (xi - 1.0) + jx, x_lbl = rep(lv, length(idx)),
        y = gv + jy, raw_y = gv,
        check.names = FALSE, stringsAsFactors = FALSE
      )
      sm <- jaspGraphsNg::jg_compute_panel_summary(gv, intervals = "Standard errors", ci_level = 0.95)
      sum_parts[[length(sum_parts) + 1L]] <- data.frame(
        x_pos = xi - 1.0, x_idx = xi - 1L, x_lbl = lv,
        center = sm$center, lo = sm$lo, hi = sm$hi, stringsAsFactors = FALSE
      )
    }
  })
  pdf <- do.call(rbind, pt_parts)
  sdf <- do.call(rbind, sum_parts)
  layers <- list(
    jaspGraphsNg::vl_chart(pdf) |>
      jaspGraphsNg::vl_mark_circle(size = 40, color = pt_col, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x_pos", axis = x_axis, scale = x_scale, title = x_label),
        y       = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale),
        opacity = jaspGraphsNg::vl_cond("jasp_select", max(0.15, alpha), max(0.05, alpha * 0.25)),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
          jaspGraphsNg::vl_tooltip("x_lbl:N", title = x_label),
          jaspGraphsNg::vl_tooltip("raw_y:Q", format = ".3f", title = y_label)
        )
      ) |>
      jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE)),
    jaspGraphsNg::vl_chart(sdf) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.2, color = line_col, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("x_pos", axis = x_axis, scale = x_scale, title = x_label),
        y  = jaspGraphsNg::vl_q("lo", title = y_label, scale = y_scale),
        y2 = jaspGraphsNg::vl_field("hi")
      ),
    jaspGraphsNg::vl_chart(sdf) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 90, color = line_col, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x_pos", axis = x_axis, scale = x_scale, title = x_label),
        y = jaspGraphsNg::vl_q("center", title = y_label, scale = y_scale),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x_lbl:N", title = x_label),
          jaspGraphsNg::vl_tooltip("center:Q", format = ".3f", title = "Adjusted Mean"),
          jaspGraphsNg::vl_tooltip("lo:Q", format = ".3f", title = "95% CI Lower"),
          jaspGraphsNg::vl_tooltip("hi:Q", format = ".3f", title = "95% CI Upper")
        )
      )
  )
  if (nrow(sdf) > 1L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(sdf) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 1.8, color = line_col, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x     = jaspGraphsNg::vl_q("x_pos", axis = x_axis, scale = x_scale, title = x_label),
        y     = jaspGraphsNg::vl_q("center", title = y_label, scale = y_scale),
        order = jaspGraphsNg::vl_q("x_idx")
      )
  }
  ch <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  list(chart = ch, width = as.integer(width), height = as.integer(height))
}

#' Build cluster-sampled random-effects Mixed Model visualization (theme-free VL6).
#' Always includes a shared cluster color legend (`legends.length >= 1`).
.vm_build_mixed_model_plot <- function(plot_data, nsamp = 3L, alpha = 0.4,
                                       jitx = 0.1, jity = 0.0,
                                       width = 480L, height = 320L) {
  y_all <- as.numeric(plot_data$y_all)
  clusters_all <- as.character(plot_data$clusters_all)
  all_lvls <- as.character(plot_data$cluster_levels)
  rids <- as.integer(plot_data$row_ids)
  y_label <- plot_data$y_label
  r_label <- plot_data$r_label
  has_x <- isTRUE(plot_data$has_x)

  n_samp_eff <- max(1L, min(as.integer(nsamp), length(all_lvls)))
  sel_clusters <- if (length(all_lvls) <= n_samp_eff) {
    all_lvls
  } else {
    idx_c <- unique(as.integer(round(seq(1, length(all_lvls), length.out = n_samp_eff))))
    all_lvls[idx_c]
  }
  sel_idx <- which(clusters_all %in% sel_clusters)
  c_scale <- jaspGraphsNg::jg_discrete_color_scale(sel_clusters, "GGplot Default")
  c_enc <- jaspGraphsNg::vl_n(
    "cluster", title = r_label, sort = sel_clusters,
    scale = c_scale, legend = jaspGraphsNg::vl_legend(title = r_label)
  )

  y_min <- min(y_all, na.rm = TRUE); y_max <- max(y_all, na.rm = TRUE)
  y_span <- if (y_max > y_min) (y_max - y_min) else 1.0
  y_scale <- jaspGraphsNg::vl_scale(domain = c(y_min - 0.08 * y_span, y_max + 0.08 * y_span), zero = FALSE)

  # Case A: Random-intercept-only (0 fixed predictors)
  if (!has_x) {
    x_axis <- jaspGraphsNg::vl_axis(
      values    = seq.int(0L, length.out = length(sel_clusters)),
      labelExpr = jaspGraphsNg::jg_build_label_expr(sel_clusters),
      grid      = FALSE,
      title     = r_label
    )
    x_scale <- jaspGraphsNg::vl_scale(domain = c(-0.5, length(sel_clusters) - 0.5))
    jaspNg::jasp_with_seed(42L, {
      jx <- if (jitx > 0.0) stats::runif(length(sel_idx), -min(0.25, jitx), min(0.25, jitx)) else numeric(length(sel_idx))
      jy <- if (jity > 0.0) stats::runif(length(sel_idx), -jity * 0.08 * y_span, jity * 0.08 * y_span) else numeric(length(sel_idx))
    })
    ci_pos <- match(clusters_all[sel_idx], sel_clusters) - 1.0
    pdf <- data.frame(
      `_row_id` = rids[sel_idx],
      x = ci_pos + jx, y = y_all[sel_idx] + jy, raw_y = y_all[sel_idx],
      cluster = clusters_all[sel_idx],
      check.names = FALSE, stringsAsFactors = FALSE
    )
    blups <- as.numeric(plot_data$cluster_intercepts[sel_clusters])
    bdf <- data.frame(
      x = seq.int(0L, length.out = length(sel_clusters)),
      y = blups,
      cluster = sel_clusters,
      stringsAsFactors = FALSE
    )
    layers <- list(
      jaspGraphsNg::vl_chart(pdf) |>
        jaspGraphsNg::vl_mark_circle(size = 42, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x       = jaspGraphsNg::vl_q("x", axis = x_axis, scale = x_scale, title = r_label),
          y       = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale),
          color   = c_enc,
          opacity = jaspGraphsNg::vl_cond("jasp_select", max(0.15, alpha), max(0.05, alpha * 0.25)),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
            jaspGraphsNg::vl_tooltip("cluster:N", title = r_label),
            jaspGraphsNg::vl_tooltip("raw_y:Q", format = ".3f", title = y_label)
          )
        ) |>
        jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE)),
      jaspGraphsNg::vl_chart(data.frame(y = as.numeric(plot_data$pop_intercept))) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), strokeWidth = 2.0, color = "#111111", clip = TRUE) |>
        jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale)),
      jaspGraphsNg::vl_chart(bdf) |>
        jaspGraphsNg::vl_mark_point(filled = TRUE, size = 100, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x     = jaspGraphsNg::vl_q("x", axis = x_axis, scale = x_scale, title = r_label),
          y     = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale),
          color = c_enc,
          tooltip = list(
            jaspGraphsNg::vl_tooltip("cluster:N", title = r_label),
            jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = "Cluster Mean (BLUP)")
          )
        )
    )
    ch <- jaspGraphsNg::vl_layer(layers) |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared") |>
      jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    return(list(chart = ch, width = as.integer(width), height = as.integer(height), n_shown = length(sel_clusters)))
  }

  x_label <- plot_data$x_label
  x_is_num <- isTRUE(plot_data$x_is_num)

  # Case B: Continuous primary fixed predictor
  if (x_is_num) {
    x_all <- as.numeric(plot_data$x_all)
    x_min <- min(x_all, na.rm = TRUE); x_max <- max(x_all, na.rm = TRUE)
    x_span <- if (x_max > x_min) (x_max - x_min) else 1.0
    x_scale <- jaspGraphsNg::vl_scale(domain = c(x_min - 0.05 * x_span, x_max + 0.05 * x_span), zero = FALSE)

    jaspNg::jasp_with_seed(42L, {
      jx <- if (jitx > 0.0) stats::runif(length(sel_idx), -jitx * 0.08 * x_span, jitx * 0.08 * x_span) else numeric(length(sel_idx))
      jy <- if (jity > 0.0) stats::runif(length(sel_idx), -jity * 0.08 * y_span, jity * 0.08 * y_span) else numeric(length(sel_idx))
    })
    pdf <- data.frame(
      `_row_id` = rids[sel_idx],
      x = x_all[sel_idx] + jx, y = y_all[sel_idx] + jy,
      raw_x = x_all[sel_idx], raw_y = y_all[sel_idx],
      cluster = clusters_all[sel_idx],
      check.names = FALSE, stringsAsFactors = FALSE
    )

    line_parts <- lapply(sel_clusters, function(cl) {
      yc <- plot_data$cluster_curves[[cl]]
      if (is.null(yc)) return(NULL)
      data.frame(x = plot_data$x_grid, y = as.numeric(yc), cluster = rep(cl, length(plot_data$x_grid)), stringsAsFactors = FALSE)
    })
    line_parts <- Filter(Negate(is.null), line_parts)
    ldf <- do.call(rbind, line_parts)
    pop_df <- data.frame(x = plot_data$x_grid, y = as.numeric(plot_data$pop_curve))

    layers <- list(
      jaspGraphsNg::vl_chart(pdf) |>
        jaspGraphsNg::vl_mark_circle(size = 42, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x       = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale),
          y       = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale),
          color   = c_enc,
          opacity = jaspGraphsNg::vl_cond("jasp_select", max(0.15, alpha), max(0.05, alpha * 0.25)),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
            jaspGraphsNg::vl_tooltip("cluster:N", title = r_label),
            jaspGraphsNg::vl_tooltip("raw_x:Q", format = ".3f", title = x_label),
            jaspGraphsNg::vl_tooltip("raw_y:Q", format = ".3f", title = y_label)
          )
        ) |>
        jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE)),
      jaspGraphsNg::vl_chart(ldf) |>
        jaspGraphsNg::vl_mark_line(strokeDash = c(5, 3), strokeWidth = 1.8, opacity = 0.9, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x     = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale),
          y     = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale),
          color = c_enc
        ),
      jaspGraphsNg::vl_chart(pop_df) |>
        jaspGraphsNg::vl_mark_line(strokeWidth = 2.8, color = "#111111", clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale),
          y = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale)
        )
    )
    ch <- jaspGraphsNg::vl_layer(layers) |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared") |>
      jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    return(list(chart = ch, width = as.integer(width), height = as.integer(height), n_shown = length(sel_clusters)))
  }

  # Case C: Categorical primary fixed predictor
  x_lvls <- as.character(plot_data$x_levels)
  x_vals <- as.character(plot_data$x_all)
  x_axis <- jaspGraphsNg::vl_axis(
    values    = seq.int(0L, length.out = length(x_lvls)),
    labelExpr = jaspGraphsNg::jg_build_label_expr(x_lvls),
    grid      = FALSE,
    title     = x_label
  )
  x_scale <- jaspGraphsNg::vl_scale(domain = c(-0.5, length(x_lvls) - 0.5))

  pt_parts <- list()
  jaspNg::jasp_with_seed(42L, {
    for (xi in seq_along(x_lvls)) {
      xl <- x_lvls[xi]
      cell_i <- sel_idx[x_vals[sel_idx] == xl]
      if (length(cell_i) == 0L) next
      jx <- jaspGraphsNg::jg_beeswarm_offsets(y_all[cell_i], min(0.28, max(0.02, jitx)), seed = 42L + xi)
      jy <- if (jity > 0.0) stats::runif(length(cell_i), -jity * 0.08 * y_span, jity * 0.08 * y_span) else numeric(length(cell_i))
      pt_parts[[length(pt_parts) + 1L]] <- data.frame(
        `_row_id` = rids[cell_i],
        x_pos = (xi - 1.0) + jx, x_lbl = rep(xl, length(cell_i)),
        y = y_all[cell_i] + jy, raw_y = y_all[cell_i],
        cluster = clusters_all[cell_i],
        check.names = FALSE, stringsAsFactors = FALSE
      )
    }
  })
  pdf <- do.call(rbind, pt_parts)
  line_parts <- lapply(sel_clusters, function(cl) {
    yc <- plot_data$cluster_curves[[cl]]
    if (is.null(yc)) return(NULL)
    data.frame(
      x_pos   = seq.int(0L, length.out = length(x_lvls)),
      x_idx   = seq.int(0L, length.out = length(x_lvls)),
      y       = as.numeric(yc),
      cluster = rep(cl, length(x_lvls)),
      stringsAsFactors = FALSE
    )
  })
  line_parts <- Filter(Negate(is.null), line_parts)
  ldf <- do.call(rbind, line_parts)
  pop_df <- data.frame(
    x_pos = seq.int(0L, length.out = length(x_lvls)),
    x_idx = seq.int(0L, length.out = length(x_lvls)),
    x_lbl = x_lvls,
    y     = as.numeric(plot_data$pop_curve),
    stringsAsFactors = FALSE
  )

  layers <- list(
    jaspGraphsNg::vl_chart(pdf) |>
      jaspGraphsNg::vl_mark_circle(size = 40, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x       = jaspGraphsNg::vl_q("x_pos", axis = x_axis, scale = x_scale, title = x_label),
        y       = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale),
        color   = c_enc,
        opacity = jaspGraphsNg::vl_cond("jasp_select", max(0.15, alpha), max(0.05, alpha * 0.25)),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
          jaspGraphsNg::vl_tooltip("cluster:N", title = r_label),
          jaspGraphsNg::vl_tooltip("x_lbl:N", title = x_label),
          jaspGraphsNg::vl_tooltip("raw_y:Q", format = ".3f", title = y_label)
        )
      ) |>
      jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE)),
    jaspGraphsNg::vl_chart(ldf) |>
      jaspGraphsNg::vl_mark_line(strokeDash = c(5, 3), strokeWidth = 1.8, opacity = 0.9, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x     = jaspGraphsNg::vl_q("x_pos", axis = x_axis, scale = x_scale, title = x_label),
        y     = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale),
        color = c_enc,
        order = jaspGraphsNg::vl_q("x_idx")
      ),
    jaspGraphsNg::vl_chart(pop_df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.8, color = "#111111", clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x     = jaspGraphsNg::vl_q("x_pos", axis = x_axis, scale = x_scale, title = x_label),
        y     = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale),
        order = jaspGraphsNg::vl_q("x_idx")
      ),
    jaspGraphsNg::vl_chart(pop_df) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 90, color = "#111111", clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x_pos", axis = x_axis, scale = x_scale, title = x_label),
        y = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x_lbl:N", title = x_label),
          jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = "Population Fixed Mean")
        )
      )
  )
  ch <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  list(chart = ch, width = as.integer(width), height = as.integer(height), n_shown = length(sel_clusters))
}

#' Build Logistic GLM aligned/overlay probability plot:
#' jittered 0/1 observations + quantile-binned empirical proportions + exact predicted logistic curve(s)
#' with optional grouping color legend, 1D/2D faceting, and ghost reference curves.
.vm_build_logistic_overlay_plot <- function(x_all, y_bin, row_ids, x_label, y_label,
                                            grp_vals = NULL, grp_levels = "__all__", grp_label = "",
                                            col_vals = NULL, col_levels = "__all__", col_title = "",
                                            row_vals = NULL, row_levels = "__all__", row_title = "",
                                            curves = list(),
                                            alpha = 0.4, jitx = 0.0, jity = 0.04,
                                            ghost = TRUE, n_bins_emp = 8L,
                                            width = 480L, height = 320L) {
  n <- length(x_all)
  if (is.null(grp_vals)) grp_vals <- rep("__all__", n)
  if (is.null(col_vals)) col_vals <- rep("__all__", n)
  if (is.null(row_vals)) row_vals <- rep("__all__", n)

  has_grp <- length(grp_levels) > 1L || !identical(grp_levels, "__all__")
  multi_panel <- length(col_levels) > 1L || length(row_levels) > 1L
  eff_sel <- !multi_panel && !is.null(row_ids)

  x_min <- min(x_all, na.rm = TRUE); x_max <- max(x_all, na.rm = TRUE)
  x_span <- if (x_max > x_min) (x_max - x_min) else 1.0
  x_scale <- jaspGraphsNg::vl_scale(domain = c(x_min - 0.05 * x_span, x_max + 0.05 * x_span), zero = FALSE)
  y_scale <- jaspGraphsNg::vl_scale(domain = c(-0.06, 1.06))

  c_scale <- if (has_grp) jaspGraphsNg::jg_discrete_color_scale(grp_levels, "GGplot Default") else NULL
  c_enc <- if (has_grp) {
    jaspGraphsNg::vl_n("grp", title = grp_label, sort = grp_levels, scale = c_scale,
                       legend = jaspGraphsNg::vl_legend(title = grp_label))
  } else {
    NULL
  }

  cell_w <- if (!multi_panel) as.integer(width) else max(220L, min(360L, as.integer(width %/% max(1L, length(col_levels)))))
  cell_h <- if (!multi_panel) as.integer(height) else max(200L, min(320L, as.integer(height %/% max(1L, length(row_levels)))))

  panel_coords <- list()
  for (rl in row_levels) {
    for (cl in col_levels) panel_coords[[length(panel_coords) + 1L]] <- c(rl, cl)
  }
  ref_panel <- panel_coords[[as.integer(length(panel_coords) %/% 2L) + 1L]]
  is_ref <- function(rl, cl) identical(rl, ref_panel[1L]) && identical(cl, ref_panel[2L])

  # Build reference ghost curves data frame if multi-panel
  ghost_df <- NULL
  if (isTRUE(ghost) && multi_panel) {
    g_parts <- list()
    for (gl in grp_levels) {
      ck <- paste(ref_panel[1L], ref_panel[2L], gl, sep = "|")
      cv <- curves[[ck]]
      if (!is.null(cv)) {
        g_parts[[length(g_parts) + 1L]] <- data.frame(
          x = as.numeric(cv$x), y = as.numeric(cv$y), grp = rep(gl, length(cv$x)), stringsAsFactors = FALSE
        )
      }
    }
    if (length(g_parts) > 0L) ghost_df <- do.call(rbind, g_parts)
  }

  vrows <- list()
  jaspNg::jasp_with_seed(42L, {
    for (rl in row_levels) {
      hcells <- list()
      for (cl in col_levels) {
        idx_p <- which(row_vals == rl & col_vals == cl)
        layers <- list()

        if (!is.null(ghost_df) && !is_ref(rl, cl)) {
          layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ghost_df) |>
            jaspGraphsNg::vl_mark_line(color = "#C30000", opacity = 0.35, strokeDash = c(5, 4), strokeWidth = 1.8, clip = TRUE) |>
            jaspGraphsNg::vl_encode(
              x      = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale),
              y      = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale),
              detail = jaspGraphsNg::vl_n("grp")
            )
        }

        # Raw 0/1 points
        if (length(idx_p) > 0L) {
          jx <- if (jitx > 0.0) stats::runif(length(idx_p), -jitx * 0.08 * x_span, jitx * 0.08 * x_span) else numeric(length(idx_p))
          jy_amp <- max(0.0, as.numeric(jity)) * 0.12
          jy <- if (jy_amp > 0.0) stats::runif(length(idx_p), -jy_amp, jy_amp) else numeric(length(idx_p))
          pdf <- if (eff_sel) {
            data.frame(
              `_row_id` = as.integer(row_ids[idx_p]),
              x = x_all[idx_p] + jx, y = pmin(1.04, pmax(-0.04, y_bin[idx_p] + jy)),
              raw_x = x_all[idx_p], raw_y = y_bin[idx_p], grp = grp_vals[idx_p],
              check.names = FALSE, stringsAsFactors = FALSE
            )
          } else {
            data.frame(
              x = x_all[idx_p] + jx, y = pmin(1.04, pmax(-0.04, y_bin[idx_p] + jy)),
              raw_x = x_all[idx_p], raw_y = y_bin[idx_p], grp = grp_vals[idx_p],
              stringsAsFactors = FALSE
            )
          }
          tt <- list(
            jaspGraphsNg::vl_tooltip("raw_x:Q", format = ".3f", title = x_label),
            jaspGraphsNg::vl_tooltip("raw_y:Q", format = ".1f", title = "Observed (0/1)")
          )
          if (eff_sel) tt <- c(list(jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row")), tt)
          if (has_grp) tt[[length(tt) + 1L]] <- jaspGraphsNg::vl_tooltip("grp:N", title = grp_label)

          if (eff_sel) {
            layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pdf) |>
              jaspGraphsNg::vl_mark_circle(size = 36, clip = TRUE) |>
              jaspGraphsNg::vl_encode(
                x       = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale),
                y       = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale),
                color   = if (!is.null(c_enc)) c_enc else jaspGraphsNg::vl_value("#444444"),
                opacity = jaspGraphsNg::vl_cond("jasp_select", max(0.15, alpha), max(0.05, alpha * 0.25)),
                tooltip = tt
              ) |>
              jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE))
          } else {
            layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pdf) |>
              jaspGraphsNg::vl_mark_circle(size = 32, opacity = max(0.15, alpha), clip = TRUE) |>
              jaspGraphsNg::vl_encode(
                x       = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale),
                y       = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale),
                color   = if (!is.null(c_enc)) c_enc else jaspGraphsNg::vl_value("#444444"),
                tooltip = tt
              )
          }

          # Binned empirical proportions overlay (aligned/overlay logistic visualization)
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
                  x = mean(xg_v[sel_b]), y = mean(yg_v[sel_b]), n = length(sel_b), grp = gl,
                  stringsAsFactors = FALSE
                )
              }
            }
          }
          if (length(emp_parts) > 0L) {
            edf <- do.call(rbind, emp_parts)
            layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(edf) |>
              jaspGraphsNg::vl_mark_point(shape = "diamond", filled = TRUE, size = 70, opacity = 0.85, clip = TRUE) |>
              jaspGraphsNg::vl_encode(
                x     = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale),
                y     = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale),
                color = if (!is.null(c_enc)) c_enc else jaspGraphsNg::vl_value("#B22222"),
                tooltip = list(
                  jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "Bin Center"),
                  jaspGraphsNg::vl_tooltip("y:Q", format = ".3f", title = "Empirical Prop."),
                  jaspGraphsNg::vl_tooltip("n:Q", title = "Bin N")
                )
              )
          }
        }

        # Fitted logistic curve(s)
        c_parts <- list()
        for (gl in grp_levels) {
          ck <- paste(rl, cl, gl, sep = "|")
          cv <- curves[[ck]]
          if (!is.null(cv)) {
            c_parts[[length(c_parts) + 1L]] <- data.frame(
              x = as.numeric(cv$x), y = as.numeric(cv$y), grp = rep(gl, length(cv$x)), stringsAsFactors = FALSE
            )
          }
        }
        if (length(c_parts) > 0L) {
          cdf <- do.call(rbind, c_parts)
          layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cdf) |>
            jaspGraphsNg::vl_mark_line(strokeWidth = 2.4, clip = TRUE) |>
            jaspGraphsNg::vl_encode(
              x     = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale),
              y     = jaspGraphsNg::vl_q("y", title = y_label, scale = y_scale),
              color = if (!is.null(c_enc)) c_enc else jaspGraphsNg::vl_value("#1F5A9C")
            )
        }

        if (length(layers) == 0L) {
          layers[[1L]] <- jaspGraphsNg::vl_chart(data.frame(t = "No data", stringsAsFactors = FALSE)) |>
            jaspGraphsNg::vl_mark_text() |>
            jaspGraphsNg::vl_encode(text = jaspGraphsNg::vl_text("t"))
        }
        pch <- jaspGraphsNg::vl_layer(layers) |> jaspGraphsNg::vl_properties(width = cell_w, height = cell_h)
        pt <- character(0)
        if (length(col_levels) > 1L || !identical(col_levels, "__all__")) pt <- c(pt, sprintf("%s: %s", col_title, cl))
        if (length(row_levels) > 1L || !identical(row_levels, "__all__")) pt <- c(pt, sprintf("%s: %s", row_title, rl))
        if (length(pt) > 0L) pch <- pch |> jaspGraphsNg::vl_properties(title = paste(pt, collapse = " | "))
        hcells[[length(hcells) + 1L]] <- pch
      }
      vrows[[length(vrows) + 1L]] <- if (length(hcells) > 1L) jaspGraphsNg::vl_hconcat(hcells, spacing = 12L) else hcells[[1L]]
    }
  })

  chart <- if (length(vrows) > 1L) jaspGraphsNg::vl_vconcat(vrows, spacing = 12L) else vrows[[1L]]
  if (has_grp) {
    chart <- chart |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  list(chart = chart, width = cell_w * length(col_levels) + 80L, height = cell_h * length(row_levels) + 60L)
}
