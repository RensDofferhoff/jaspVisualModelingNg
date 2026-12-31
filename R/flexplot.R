# NEO JASP Flexplot analysis (`flexplot`) — R NG port of Classic `jaspVisualModeling::flexplot`.
# Delegates standard univariate/bivariate/multivariate/ghost/panel rendering to
# `jaspGraphsNg::jg_render_flexplot()`, extending with Robust/Logistic/Poisson/Gamma/GAM
# smoothers, grouped/paneled Boxplot intervals, and log/reverse axis transforms.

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

.build_flexplot_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(sub, dependent, variables, paneled_vars, decl_map,
           alpha, jitx, jity, confidence, fit_type, intervals, palette, bw, ghost,
           n_bins, log_x, log_y, reverse_x, reverse_y,
           name_x, name_y, name_legend, name_cols, name_rows,
           width = 600L, height = 450L) {
    jaspNg::jasp_with_sandbox_guards({
      used_cols <- unique(c(dependent, variables, paneled_vars))
      ext <- .vm_extract_complete_df(sub, used_cols, decl_types = decl_map)
      if (nrow(ext$df) == 0L) {
        return(list(error = "No complete observations available for the selected variables."))
      }

      dep_is_num <- isTRUE(ext$numeric_cols[[dependent]])
      x_var <- if (length(variables) >= 1L) variables[1L] else ""
      x_is_num <- nzchar(x_var) && isTRUE(ext$numeric_cols[[x_var]])

      if (identical(intervals, "Boxplot") && dep_is_num && nzchar(x_var) && !x_is_num) {
        res <- .vm_build_boxplot_flexplot(
          df            = ext$df,
          dependent     = dependent,
          x_var         = x_var,
          grp_var       = if (length(variables) >= 2L) variables[2L] else "",
          paneled_vars  = paneled_vars,
          display_names = ext$display_names,
          numeric_cols  = ext$numeric_cols,
          level_orders  = ext$level_orders,
          row_ids       = ext$row_ids,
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
        ft_key <- tolower(trimws(as.character(fit_type)[1L]))
        use_ext <- ft_key %in% c("robust", "rlm", "logistic", "poisson", "gamma", "gam")
        smoother_cb <- if (use_ext) {
          function(x, y, method = ft_key, ci_level = 0.95) {
            .vm_fit_extended_smoother(x, y, method = ft_key, ci_level = ci_level)
          }
        } else {
          NULL
        }
        jg_intervals <- if (intervals %in% c("Quartiles", "Standard errors", "Standard deviations")) intervals else "Quartiles"

        res <- jaspGraphsNg::jg_render_flexplot(
          df            = ext$df,
          dependent     = dependent,
          variables     = variables,
          paneled_vars  = paneled_vars,
          display_names = ext$display_names,
          numeric_cols  = ext$numeric_cols,
          level_orders  = ext$level_orders,
          row_ids       = ext$row_ids,
          selectable    = TRUE,
          alpha         = as.numeric(alpha),
          jitx          = as.numeric(jitx),
          jity          = as.numeric(jity),
          confidence    = isTRUE(confidence),
          fit_type      = if (use_ext) "Loess" else as.character(fit_type),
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

      y_pos_ok <- dep_is_num && all(ext$df[[dependent]] > 0)
      x_pos_ok <- x_is_num && all(ext$df[[x_var]] > 0)
      notes <- c(
        if (isTRUE(log_y) && !y_pos_ok) "Log Y scale omitted because non-positive values are present.",
        if (isTRUE(log_x) && nzchar(x_var) && !x_pos_ok) "Log X scale omitted because non-positive values are present."
      )
      res$chart <- .vm_apply_axis_transforms(
        res$chart,
        log_x = isTRUE(log_x), log_y = isTRUE(log_y),
        reverse_x = isTRUE(reverse_x), reverse_y = isTRUE(reverse_y),
        x_pos_ok = x_pos_ok, y_pos_ok = y_pos_ok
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
  decl_map <- .vm_build_decl_map(opts, proj_cols, fields = c("dependent", "variables", "paneled_vars"))

  out <- .build_flexplot_step(
    sub = sub, dependent = dep, variables = variables, paneled_vars = paneled, decl_map = decl_map,
    alpha = opts$alpha, jitx = opts$jitx, jity = opts$jity, confidence = opts$confidence,
    fit_type = opts$type, intervals = opts$intervals, palette = opts$palette, bw = opts$bw,
    ghost = length(paneled) > 0L && isTRUE(opts$ghost), n_bins = opts$n_bins,
    log_x = opts$log_x, log_y = opts$log_y, reverse_x = opts$reverse_x, reverse_y = opts$reverse_y,
    name_x = opts$name_x, name_y = opts$name_y, name_legend = opts$name_legend,
    name_cols = opts$name_cols, name_rows = opts$name_rows,
    width = opts$plot_width, height = opts$plot_height
  )

  if (!is.null(out$error)) {
    report$callout(id = "flexplot_err", content = as.character(out$error), level = "warning", title = "Flexplot")
  } else {
    cap <- paste(c(
      "Fife, D. A. (2022). Flexplot: Graphically-based data analysis. Psychological Methods, 27(4):477-496.",
      out$notes
    ), collapse = " ")
    report$plot(
      id = "flexplot_main", title = "Flexplot",
      spec_or_chart = out$chart, caption = cap,
      width = out$width, height = out$height
    )
  }
  report
}
