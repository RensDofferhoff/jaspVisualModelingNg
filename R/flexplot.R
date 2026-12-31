# NEO JASP Flexplot analysis (`flexplot`) — R NG port of Classic `jaspVisualModeling::flexplot`.
# Supports univariate (histogram/bar), bivariate (scatter + loess/lm/rlm/quadratic/cubic/
# logistic/poisson/gamma/gam smoothers with SE bands, categorical beeswarm + intervals/boxplot,
# cat x cat association bars), multivariate color/shape + 1D/2D panels + binned continuous
# moderators + ghost reference lines + jittering + confidence bands + log/reverse axes.

FlexplotOptions <- jaspNg::jasp_options(
  dependent    = jaspNg::opt_var(default = NULL),
  variables    = jaspNg::opt_vars(default = character(0)),
  paneled_vars = jaspNg::opt_vars(default = character(0), alias = "paneledVars"),
  # Point controls
  alpha        = jaspNg::opt_number(default = 0.4, min = 0.0, max = 1.0),
  jitx         = jaspNg::opt_number(default = 0.1, min = 0.0, max = 0.5),
  jity         = jaspNg::opt_number(default = 0.0, min = 0.0, max = 0.5),
  # Visual statistics
  confidence   = jaspNg::opt_bool(default = FALSE),
  type         = jaspNg::opt_enum(
    c("Loess", "Regression", "Quadratic", "Cubic", "None",
      "Robust", "Logistic", "Poisson", "Gamma", "GAM"),
    default = "Loess",
    alias   = "fittedLineType"
  ),
  intervals    = jaspNg::opt_enum(
    c("Quartiles", "Standard errors", "Standard deviations", "Boxplot"),
    default = "Quartiles"
  ),
  # Appearance & ghost lines
  theme        = jaspNg::opt_enum(
    c("JASP", "Black and white", "Minimal", "Classic", "Dark"),
    default = "JASP"
  ),
  palette      = jaspNg::opt_enum(
    c("GGplot Default", "Nature", "AAAS", "Lancet", "JCO", "Tron", "Dark"),
    default = "GGplot Default"
  ),
  bw           = jaspNg::opt_bool(default = FALSE),
  ghost        = jaspNg::opt_bool(default = TRUE, alias = "ghostLine"),
  # Programmatic binning & axis transform extensions
  n_bins       = jaspNg::opt_int(default = 3L, min = 2L, max = 10L, alias = "bins"),
  log_x        = jaspNg::opt_bool(default = FALSE, alias = "logX"),
  log_y        = jaspNg::opt_bool(default = FALSE, alias = "logY"),
  reverse_x    = jaspNg::opt_bool(default = FALSE, alias = "reverseX"),
  reverse_y    = jaspNg::opt_bool(default = FALSE, alias = "reverseY"),
  # Plot labels
  name_x       = jaspNg::opt_string(default = "", alias = "nameX"),
  name_y       = jaspNg::opt_string(default = "", alias = "nameY"),
  name_legend  = jaspNg::opt_string(default = "", alias = "nameLegend"),
  name_cols    = jaspNg::opt_string(default = "", alias = "nameCols"),
  name_rows    = jaspNg::opt_string(default = "", alias = "nameRows"),
  # Wrapper sizing
  plot_width   = jaspNg::opt_int(default = 600L, min = 100L, max = 2400L, alias = "plotWidth"),
  plot_height  = jaspNg::opt_int(default = 450L, min = 100L, max = 2400L, alias = "plotHeight")
)

.flexplot_normalize_method <- function(fit_type) {
  k <- tolower(trimws(as.character(fit_type)[1L]))
  switch(k,
    loess      = "loess",
    smooth     = "loess",
    regression = "lm",
    lm         = "lm",
    linear     = "lm",
    quadratic  = "quadratic",
    cubic      = "cubic",
    robust     = "rlm",
    rlm        = "rlm",
    logistic   = "logistic",
    poisson    = "poisson",
    gamma      = "gamma",
    gam        = "gam",
    none       = "none",
    "loess"
  )
}

.build_flexplot_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(sub,
           dependent,
           dep_type_decl,
           variables,
           var_types_decl,
           paneled_vars,
           panel_types_decl,
           alpha,
           jitx,
           jity,
           confidence,
           fit_type,
           intervals,
           palette,
           bw,
           ghost,
           n_bins,
           log_x,
           log_y,
           reverse_x,
           reverse_y,
           name_x,
           name_y,
           name_legend,
           name_cols,
           name_rows,
           width = 600L,
           height = 450L) {
    .with_null_pdf({
      used_cols <- unique(c(dependent, variables, paneled_vars))
      decl_map <- stats::setNames(rep("", length(used_cols)), used_cols)
      decl_map[[dependent]] <- as.character(dep_type_decl %||% "")[1L]
      for (i in seq_along(variables)) {
        c_nm <- variables[i]
        if (!nzchar(decl_map[[c_nm]]) && i <= length(var_types_decl)) {
          decl_map[[c_nm]] <- as.character(var_types_decl[i] %||% "")[1L]
        }
      }
      for (i in seq_along(paneled_vars)) {
        c_nm <- paneled_vars[i]
        if (!nzchar(decl_map[[c_nm]]) && i <= length(panel_types_decl)) {
          decl_map[[c_nm]] <- as.character(panel_types_decl[i] %||% "")[1L]
        }
      }

      ext <- .vm_extract_complete_df(sub, used_cols, decl_types = decl_map)
      if (nrow(ext$df) == 0L) {
        return(list(error = "No complete observations available for the selected variables."))
      }

      df_work <- ext$df
      rids <- ext$row_ids
      display_names <- ext$display_names
      numeric_cols <- ext$numeric_cols
      level_orders <- ext$level_orders

      # Coerce numeric columns cleanly (handles numeric-labeled factors when declared scale)
      for (c_nm in used_cols) {
        if (isTRUE(numeric_cols[[c_nm]])) {
          df_work[[c_nm]] <- .vm_coerce_numeric(df_work[[c_nm]], allow_ordinal_labels = TRUE)
        }
      }

      dep_is_num <- isTRUE(numeric_cols[[dependent]])
      x_var <- if (length(variables) >= 1L) variables[1L] else ""
      x_is_num <- if (nzchar(x_var)) isTRUE(numeric_cols[[x_var]]) else FALSE

      # Categorical primary X with Boxplot interval mode
      if (identical(intervals, "Boxplot") && dep_is_num && nzchar(x_var) && !x_is_num) {
        grp_var <- if (length(variables) >= 2L) variables[2L] else ""
        res <- .vm_build_boxplot_flexplot(
          df            = df_work,
          dependent     = dependent,
          x_var         = x_var,
          grp_var       = grp_var,
          paneled_vars  = paneled_vars,
          display_names = display_names,
          numeric_cols  = numeric_cols,
          level_orders  = level_orders,
          row_ids       = rids,
          alpha         = as.numeric(alpha),
          jitx          = as.numeric(jitx),
          jity          = as.numeric(jity),
          palette       = as.character(palette),
          bw            = isTRUE(bw),
          name_x        = as.character(name_x),
          name_y        = as.character(name_y),
          name_legend   = as.character(name_legend),
          name_cols     = as.character(name_cols),
          name_rows     = as.character(name_rows),
          n_bins        = as.integer(n_bins),
          width         = as.integer(width),
          height        = as.integer(height)
        )
      } else {
        actual_method <- .flexplot_normalize_method(fit_type)
        jg_fit_type <- if (identical(actual_method, "none")) "None" else "Loess"
        smoother_cb <- function(x, y, method = actual_method, ci_level = 0.95) {
          .vm_fit_smoother_1d(x, y, method = actual_method, ci_level = ci_level)
        }
        jg_intervals <- if (intervals %in% c("Quartiles", "Standard errors", "Standard deviations")) {
          intervals
        } else {
          "Quartiles"
        }

        res <- jaspGraphsNg::jg_render_flexplot(
          df            = df_work,
          dependent     = dependent,
          variables     = variables,
          paneled_vars  = paneled_vars,
          display_names = display_names,
          numeric_cols  = numeric_cols,
          level_orders  = level_orders,
          row_ids       = rids,
          selectable    = TRUE,
          alpha         = as.numeric(alpha),
          jitx          = as.numeric(jitx),
          jity          = as.numeric(jity),
          confidence    = isTRUE(confidence),
          fit_type      = jg_fit_type,
          intervals     = jg_intervals,
          palette       = as.character(palette),
          bw            = isTRUE(bw),
          ghost         = isTRUE(ghost),
          name_x        = as.character(name_x),
          name_y        = as.character(name_y),
          name_legend   = as.character(name_legend),
          name_cols     = as.character(name_cols),
          name_rows     = as.character(name_rows),
          n_bins        = as.integer(n_bins),
          width         = as.integer(width),
          height        = as.integer(height),
          smoother_fn   = smoother_cb
        )
      }

      if (!is.null(res$error)) return(res)

      # Optional log / reverse axis transforms
      notes <- character(0)
      y_pos_ok <- dep_is_num && all(df_work[[dependent]] > 0)
      x_pos_ok <- x_is_num && all(df_work[[x_var]] > 0)
      if (isTRUE(log_y) && !y_pos_ok) {
        notes <- c(notes, "Log Y scale omitted because non-positive values are present.")
      }
      if (isTRUE(log_x) && nzchar(x_var) && !x_pos_ok) {
        notes <- c(notes, "Log X scale omitted because non-positive values are present.")
      }
      res$chart <- .vm_apply_axis_transforms(
        res$chart,
        log_x     = isTRUE(log_x),
        log_y     = isTRUE(log_y),
        reverse_x = isTRUE(reverse_x),
        reverse_y = isTRUE(reverse_y),
        x_pos_ok  = x_pos_ok,
        y_pos_ok  = y_pos_ok
      )
      res$notes <- notes
      res
    })
  }

#' Flexplot visual data exploration analysis (`jaspVisualModelingNg`).
#' @export
flexplot <- jaspNg::jasp_analysis(
  "flexplot",
  options    = FlexplotOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  dep <- opts$dependent
  if (is.null(dep) || !nzchar(dep)) {
    report$callout(
      id      = "flexplot_empty",
      content = "Assign a Dependent Variable to generate a Flexplot.",
      level   = "info",
      title   = "Flexplot"
    )
    return(report)
  }

  variables <- if (length(opts$variables) > 2L) opts$variables[1:2] else opts$variables
  paneled   <- if (length(opts$paneled_vars) > 2L) opts$paneled_vars[1:2] else opts$paneled_vars
  proj_cols <- unique(c(dep, variables, paneled))
  sub <- data$select(proj_cols)

  dep_type_decl    <- jaspNg::jasp_qml_type(opts, "dependent", default = "") %||% ""
  var_types_all    <- jaspNg::jasp_qml_types(opts, "variables")
  var_types_decl   <- if (length(variables) > 0L && length(var_types_all) > 0L) {
    var_types_all[seq_len(min(length(variables), length(var_types_all)))]
  } else {
    character(0)
  }
  panel_types_all  <- jaspNg::jasp_qml_types(opts, "paneled_vars")
  panel_types_decl <- if (length(paneled) > 0L && length(panel_types_all) > 0L) {
    panel_types_all[seq_len(min(length(paneled), length(panel_types_all)))]
  } else {
    character(0)
  }

  out <- .build_flexplot_step(
    sub              = sub,
    dependent        = dep,
    dep_type_decl    = dep_type_decl,
    variables        = variables,
    var_types_decl   = var_types_decl,
    paneled_vars     = paneled,
    panel_types_decl = panel_types_decl,
    alpha            = opts$alpha,
    jitx             = opts$jitx,
    jity             = opts$jity,
    confidence       = opts$confidence,
    fit_type         = opts$type,
    intervals        = opts$intervals,
    palette          = opts$palette,
    bw               = opts$bw,
    ghost            = if (length(paneled) > 0L) isTRUE(opts$ghost) else FALSE,
    n_bins           = opts$n_bins,
    log_x            = opts$log_x,
    log_y            = opts$log_y,
    reverse_x        = opts$reverse_x,
    reverse_y        = opts$reverse_y,
    name_x           = opts$name_x,
    name_y           = opts$name_y,
    name_legend      = opts$name_legend,
    name_cols        = opts$name_cols,
    name_rows        = opts$name_rows,
    width            = opts$plot_width,
    height           = opts$plot_height
  )

  if (!is.null(out$error)) {
    report$callout(
      id      = "flexplot_err",
      content = as.character(out$error),
      level   = "warning",
      title   = "Flexplot"
    )
  } else {
    cap <- "Fife, D. A. (2022). Flexplot: Graphically-based data analysis. Psychological Methods, 27(4):477-496."
    if (length(out$notes) > 0L) {
      cap <- paste(c(cap, out$notes), collapse = " ")
    }
    report$plot(
      id            = "flexplot_main",
      title         = "Flexplot",
      spec_or_chart = out$chart,
      caption       = cap,
      width         = out$width,
      height        = out$height
    )
  }

  report
}
