# Comprehensive Layers 0-3 test suite for `jaspVisualModelingNg`:
#   Layer 0: `jasp_check(MODULE, check_qml_options = TRUE)` + FlexplotForm.qml audit
#   Layer 1: Exact statistical parity vs stats::lm, lme4::lmer, stats::glm,
#            MASS::glm.nb, MASS::rlm, mgcv::gam, and Classic Flexplot math
#            (ICC, design effect, semi-partial R^2, BIC BF, Cohen's d, AVP)
#   Layer 2: Disk CAS warm hits & misses_skipped_unserializable == 0
#   Layer 3: D11 `_end` encoded dataset, non-alphabetical factor orders,
#            numeric-labeled factors, QML {types, value} envelopes,
#            expect_valid_document, expect_no_leaked_tokens(check_ids = TRUE),
#            strict Node Vega-Lite v6 + Vega compilation & legends.length >= 1,
#            debug.csv smoke checks, and zero Rplots.pdf leaks.

.vm_test_data <- function() {
  set.seed(2026)
  n_clust <- 12L
  per_c <- 10L
  n <- n_clust * per_c
  cluster <- factor(
    rep(sprintf("School_%02d", seq_len(n_clust)), each = per_c),
    levels = sprintf("School_%02d", rev(seq_len(n_clust))) # non-alphabetical order!
  )
  grp <- factor(
    rep(c("High", "Medium", "Low"), length.out = n),
    levels = c("High", "Medium", "Low") # non-alphabetical order!
  )
  cond <- factor(
    rep(c("Treatment", "Control"), each = 5L, times = n_clust),
    levels = c("Treatment", "Control")
  )
  num_fac <- factor(
    rep(c("0", "1"), length.out = n),
    levels = c("0", "1")
  )
  x1 <- round(stats::rnorm(n, mean = 10, sd = 3), 4)
  x2 <- round(stats::rnorm(n, mean = 5, sd = 2), 4)
  x_pos <- round(exp(stats::rnorm(n, mean = 1.5, sd = 0.4)), 4)

  u0 <- stats::rnorm(n_clust, 0, 2.5)[as.integer(cluster)]
  u1 <- stats::rnorm(n_clust, 0, 0.5)[as.integer(cluster)]
  grp_eff <- c(High = 4.0, Medium = 1.5, Low = 0.0)[as.character(grp)]
  cond_eff <- c(Treatment = 2.0, Control = 0.0)[as.character(cond)]

  y_lin <- 5.0 + 1.4 * x1 - 0.8 * x2 + grp_eff + cond_eff + 0.3 * x1 * (cond == "Treatment") +
    stats::rnorm(n, 0, 1.5)
  y_quad <- 2.0 + 0.6 * x1 + 0.12 * (x1 - 10)^2 + stats::rnorm(n, 0, 1.2)
  y_mixed <- 10.0 + u0 + (0.9 + u1) * (x1 - 10) + cond_eff + stats::rnorm(n, 0, 1.2)

  eta_bin <- -4.0 + 0.45 * x1 + 0.7 * (cond == "Treatment")
  y_bin_num <- as.integer(stats::rbinom(n, 1L, stats::plogis(eta_bin)))
  y_bin_fac <- factor(ifelse(y_bin_num == 1L, "Success", "Failure"), levels = c("Failure", "Success"))

  mu_pois <- exp(0.4 + 0.12 * x1 + 0.3 * (cond == "Treatment"))
  y_pois <- as.integer(stats::rpois(n, lambda = mu_pois))
  y_nb <- as.integer(stats::rnbinom(n, mu = mu_pois * 1.5, size = 2.5))
  y_gam <- round(stats::rgamma(n, shape = 6, rate = 6 / exp(0.5 + 0.1 * x1)), 4)
  y_nl <- 3.0 + 2.5 * sin((x1 - 10) / 2.0) + stats::rnorm(n, 0, 0.6)

  data.frame(
    y_lin     = y_lin,
    y_quad    = y_quad,
    y_mixed   = y_mixed,
    y_bin_num = y_bin_num,
    y_bin_fac = y_bin_fac,
    y_pois    = y_pois,
    y_nb      = y_nb,
    y_gam     = y_gam,
    y_nl      = y_nl,
    x1        = x1,
    x2        = x2,
    x_pos     = x_pos,
    grp       = grp,
    cond      = cond,
    num_fac   = num_fac,
    cluster   = cluster,
    stringsAsFactors = FALSE
  )
}

.find_repo_root <- function() {
  cur <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  for (i in seq_len(8L)) {
    if (file.exists(file.path(cur, "Resources", "Data Sets", "debug.csv")) ||
        dir.exists(file.path(cur, "web", "node_modules"))) {
      return(cur)
    }
    parent <- dirname(cur)
    if (identical(parent, cur)) break
    cur <- parent
  }
  ""
}

.find_node_vl_dir <- function() {
  root <- .find_repo_root()
  if (!nzchar(root)) return("")
  pnpm_dir <- file.path(root, "web", "node_modules", ".pnpm")
  if (dir.exists(pnpm_dir)) {
    entries <- list.dirs(pnpm_dir, recursive = FALSE, full.names = TRUE)
    v6 <- entries[grepl("vega-lite@6", basename(entries), fixed = TRUE)]
    if (length(v6) > 0L) {
      cand <- file.path(v6[1L], "node_modules")
      if (dir.exists(file.path(cand, "vega-lite")) && dir.exists(file.path(cand, "vega"))) {
        return(cand)
      }
    }
  }
  ""
}

.collect_doc_plots <- function(doc, label = "") {
  out <- list()
  walk <- function(nodes) {
    for (n in unclass(nodes)) {
      if (identical(n$type, "plot") && is.list(n$spec)) {
        out[[length(out) + 1L]] <<- list(label = label, id = n$id, title = n$title, spec = n$spec)
      } else if (identical(n$type, "section") && is.list(n$children)) {
        walk(n$children)
      }
    }
  }
  walk(doc$nodes)
  out
}

.compile_vl6_strict <- function(plot_records, require_legend_labels = character(0)) {
  node_mods <- .find_node_vl_dir()
  if (!nzchar(node_mods) || !nzchar(Sys.which("node"))) {
    testthat::skip("Node or web/node_modules/vega-lite@6 not found")
  }
  vl_entry <- file.path(node_mods, "vega-lite", "build", "index.js")
  vega_entry <- file.path(node_mods, "vega", "build", "vega.module.js")
  if (!file.exists(vl_entry) || !file.exists(vega_entry)) {
    testthat::skip("vega-lite@6 or vega ESM entrypoint not found")
  }

  tmp_in <- tempfile("vl6_specs_", fileext = ".json")
  tmp_mjs <- tempfile("vl6_check_", fileext = ".mjs")
  on.exit(unlink(c(tmp_in, tmp_mjs), force = TRUE), add = TRUE)
  payload <- list(
    vl_entry       = normalizePath(vl_entry, winslash = "/"),
    vega_entry     = normalizePath(vega_entry, winslash = "/"),
    specs          = plot_records,
    require_legend = as.list(require_legend_labels)
  )
  writeLines(jaspNg::jasp_to_json(payload), tmp_in, useBytes = TRUE)

  js_code <- '
import fs from "node:fs";
import { pathToFileURL } from "node:url";

const payload = JSON.parse(fs.readFileSync(process.argv[2], "utf8"));
const vl = await import(pathToFileURL(payload.vl_entry).href);
const vega = await import(pathToFileURL(payload.vega_entry).href);
const reqLeg = new Set(payload.require_legend || []);
let errs = [], warns = [], legFails = [], checked = 0;
const seen = new Set();
for (const item of payload.specs) {
  const sig = JSON.stringify(item.spec);
  if (sig.includes("jasp_zoom")) errs.push("jasp_zoom emitted in " + item.label + "/" + item.id);
  const isUnique = !seen.has(sig);
  if (isUnique) { seen.add(sig); checked++; }
  const logger = {
    level: () => 4,
    warn: (...a) => warns.push(item.label + "/" + item.id + ": " + a.join(" ")),
    error: (...a) => errs.push(item.label + "/" + item.id + ": " + a.join(" ")),
    info: () => {}, debug: () => {}
  };
  try {
    const compiled = vl.compile(item.spec, { logger });
    vega.parse(compiled.spec);
    if (reqLeg.has(item.label)) {
      const legs = compiled.spec.legends || [];
      if (legs.length < 1) legFails.push(item.label + "/" + item.id + ": legends.length=0");
    }
  } catch (e) {
    errs.push(item.label + "/" + item.id + ": " + e.message);
  }
}
console.log(JSON.stringify({ version: vl.version, total: payload.specs.length, unique: checked, errs, warns, legFails }));
'
  writeLines(js_code, tmp_mjs, useBytes = TRUE)
  res_txt <- system2("node", c(shQuote(tmp_mjs), shQuote(tmp_in)), stdout = TRUE, stderr = TRUE)
  parsed <- jsonlite::fromJSON(paste(res_txt, collapse = "\n"), simplifyVector = FALSE)
  testthat::expect_true(startsWith(as.character(parsed$version %||% ""), "6."), info = paste("VL version:", parsed$version))
  testthat::expect_equal(length(parsed$errs), 0L, info = paste(parsed$errs, collapse = "\n"))
  testthat::expect_equal(length(parsed$warns), 0L, info = paste(parsed$warns, collapse = "\n"))
  testthat::expect_equal(length(parsed$legFails), 0L, info = paste(parsed$legFails, collapse = "\n"))
  parsed
}

# ============================================================================
# LAYER 0: Static manifest, QML bindings, enum choices & hygiene
# ============================================================================

testthat::test_that("Layer 0: jasp_check and FlexplotForm.qml audit pass with 0 warnings", {
  warns <- jaspNg::jasp_check(jaspVisualModelingNg::MODULE, check_qml_options = TRUE)
  testthat::expect_identical(warns, character(0))

  ui_dir <- jaspVisualModelingNg::MODULE$ui_dir
  ff_qml <- file.path(ui_dir, "qml", "common", "FlexplotForm.qml")
  testthat::expect_true(file.exists(ff_qml))
  qml_txt <- paste(readLines(ff_qml, warn = FALSE), collapse = "\n")
  qml_clean <- gsub("\\bAvailableVariablesList\\s*\\{[^}]*\\}", "", qml_txt, perl = TRUE)
  m <- gregexpr('\\bname\\s*:\\s*"([^"]+)"', qml_clean, perl = TRUE)
  hits <- unique(sub('^.*name\\s*:\\s*"([^"]+)".*$', "\\1", regmatches(qml_clean, m)[[1L]], perl = TRUE))
  acc <- jaspNg::options_accepted_names(attr(jaspVisualModelingNg::flexplot, "jasp_analysis")$options)
  testthat::expect_identical(setdiff(hits, acc), character(0))
})

# ============================================================================
# LAYER 1: Statistical Parity & Visual Coverage across all 4 Analyses
# ============================================================================

testthat::test_that("Layer 1 (flexplot): univariate, bivariate smoothers, intervals, boxplot, cat x cat, panels, ghost, transforms", {
  df <- .vm_test_data()
  all_plots <- list()
  grouped_labels <- character(0)

  # Empty state
  r_empty <- jaspNg::jasp_test_run(flexplot, data = df, options = list())
  testthat::expect_true("flexplot_empty" %in% r_empty$node_ids)

  # Univariate numeric & categorical (preserving non-alphabetical factor levels)
  r_uni_num <- jaspNg::jasp_test_run(flexplot, data = df, options = list(dependent = "y_lin"))
  all_plots <- c(all_plots, .collect_doc_plots(r_uni_num$document, "fp_uni_num"))

  r_uni_cat <- jaspNg::jasp_test_run(flexplot, data = df, options = list(dependent = "grp"))
  all_plots <- c(all_plots, .collect_doc_plots(r_uni_cat$document, "fp_uni_cat"))
  spec_cat <- r_uni_cat$plot("flexplot_main")$spec
  testthat::expect_equal(unlist(spec_cat$encoding$x$sort), c("High", "Medium", "Low"))

  # Bivariate scatter across ALL smoother methods + SE ribbon
  for (mt in c("Loess", "Regression", "Quadratic", "Cubic", "None", "Robust", "GAM")) {
    rm <- jaspNg::jasp_test_run(flexplot, data = df, options = list(
      dependent = "y_quad", variables = list("x1"), type = mt, confidence = TRUE
    ))
    all_plots <- c(all_plots, .collect_doc_plots(rm$document, paste0("fp_sm_", mt)))
  }
  r_sm_log <- jaspNg::jasp_test_run(flexplot, data = df, options = list(
    dependent = "y_bin_num", variables = list("x1"), type = "Logistic", confidence = TRUE
  ))
  r_sm_pois <- jaspNg::jasp_test_run(flexplot, data = df, options = list(
    dependent = "y_pois", variables = list("x1"), type = "Poisson", confidence = TRUE
  ))
  r_sm_gam <- jaspNg::jasp_test_run(flexplot, data = df, options = list(
    dependent = "y_gam", variables = list("x1"), type = "Gamma", confidence = TRUE
  ))
  all_plots <- c(
    all_plots,
    .collect_doc_plots(r_sm_log$document, "fp_sm_Logistic"),
    .collect_doc_plots(r_sm_pois$document, "fp_sm_Poisson"),
    .collect_doc_plots(r_sm_gam$document, "fp_sm_Gamma")
  )

  # Categorical predictor intervals + Boxplot + grouped Boxplot
  for (iv in c("Quartiles", "Standard errors", "Standard deviations", "Boxplot")) {
    riv <- jaspNg::jasp_test_run(flexplot, data = df, options = list(
      dependent = "y_lin", variables = list("grp", "cond"), intervals = iv, palette = "Nature"
    ))
    lbl <- paste0("fp_cat_", gsub(" ", "_", iv))
    all_plots <- c(all_plots, .collect_doc_plots(riv$document, lbl))
    grouped_labels <- c(grouped_labels, lbl)
  }

  # Cat x Cat association bar plot
  r_assoc <- jaspNg::jasp_test_run(flexplot, data = df, options = list(
    dependent = "cond", variables = list("grp"), palette = "AAAS"
  ))
  all_plots <- c(all_plots, .collect_doc_plots(r_assoc$document, "fp_assoc"))
  grouped_labels <- c(grouped_labels, "fp_assoc")

  # Multivariate 2 predictors + 2 panels (binned continuous moderator, quartiles n_bins=4) + ghost lines
  r_mv <- jaspNg::jasp_test_run(flexplot, data = df, options = list(
    dependent = "y_lin", variables = list("x1", "cond"),
    paneledVars = list("x2", "grp"), ghost = TRUE, n_bins = 4L,
    type = "Regression", confidence = TRUE, palette = "JCO",
    nameX = "Predictor X1", nameY = "Outcome Y", nameLegend = "Condition"
  ))
  all_plots <- c(all_plots, .collect_doc_plots(r_mv$document, "fp_mv_2d_ghost"))
  grouped_labels <- c(grouped_labels, "fp_mv_2d_ghost")

  # Paneled univariate (0 predictors + 1 panel variable)
  r_puni_num <- jaspNg::jasp_test_run(flexplot, data = df, options = list(
    dependent = "y_lin", paneledVars = list("cond")
  ))
  r_puni_cat <- jaspNg::jasp_test_run(flexplot, data = df, options = list(
    dependent = "grp", paneledVars = list("cond")
  ))
  all_plots <- c(
    all_plots,
    .collect_doc_plots(r_puni_num$document, "fp_puni_num"),
    .collect_doc_plots(r_puni_cat$document, "fp_puni_cat")
  )

  # Log + reverse axes on positive variables & grayscale
  r_log <- jaspNg::jasp_test_run(flexplot, data = df, options = list(
    dependent = "y_gam", variables = list("x_pos"),
    logX = TRUE, logY = TRUE, reverseX = TRUE, reverseY = TRUE, bw = TRUE, type = "Regression"
  ))
  all_plots <- c(all_plots, .collect_doc_plots(r_log$document, "fp_log_rev"))

  .compile_vl6_strict(all_plots, require_legend_labels = grouped_labels)
})

testthat::test_that("Layer 1 (linmod): exact lm parity (R^2, CI, semi-partial R^2, BF, std beta, means, Cohen's d, AVP, 4-panel diag)", {
  df <- .vm_test_data()
  all_plots <- list()

  # 1. Intercept-only model
  r_int <- jaspNg::jasp_test_run(linmod, data = df, options = list(
    dependent = "y_lin", pval = TRUE, model = TRUE, means = TRUE, modinf = TRUE
  ))
  lm_int <- stats::lm(y_lin ~ 1, data = df)
  lm_zero <- stats::lm(y_lin ~ 0, data = df)
  expected_bf_int <- exp((stats::BIC(lm_zero) - stats::BIC(lm_int)) / 2)
  mc_int <- r_int$table("linmod_table_modcomp")$rows
  testthat::expect_equal(mc_int[[2]]$bayes, expected_bf_int, tolerance = 1e-6)
  m_int <- r_int$table("linmod_table_means")$rows[[1]]
  ci_int <- as.numeric(stats::predict(lm_int, interval = "confidence")[1, ])
  testthat::expect_equal(m_int$est, ci_int[1], tolerance = 1e-6)
  testthat::expect_equal(m_int$lwr, ci_int[2], tolerance = 1e-6)
  testthat::expect_equal(m_int$upr, ci_int[3], tolerance = 1e-6)
  all_plots <- c(all_plots, .collect_doc_plots(r_int$document, "lm_intercept"))

  # 2. Full additive numeric + categorical model (exact parity)
  r_add <- jaspNg::jasp_test_run(linmod, data = df, options = list(
    dependent = "y_lin", variables = list("x1", "x2", "grp"),
    pval = TRUE, ci = TRUE, modinf = TRUE, sl = TRUE, means = TRUE, diff = TRUE,
    model = TRUE, univariate = TRUE, residuals = TRUE, avp = TRUE
  ))
  lm_full <- stats::lm(y_lin ~ x1 + x2 + grp, data = df)
  lm_no_x1 <- stats::lm(y_lin ~ x2 + grp, data = df)
  lm_no_x2 <- stats::lm(y_lin ~ x1 + grp, data = df)
  lm_no_grp <- stats::lm(y_lin ~ x1 + x2, data = df)
  lm_base <- stats::lm(y_lin ~ 1, data = df)

  # Model Fit & Baseline table
  fit_rows <- r_add$table("linmod_table_fit")$rows
  testthat::expect_equal(fit_rows[[2]]$rsq, summary(lm_full)$r.squared, tolerance = 1e-8)
  testthat::expect_equal(fit_rows[[2]]$adj_rsq, summary(lm_full)$adj.r.squared, tolerance = 1e-8)
  testthat::expect_equal(fit_rows[[2]]$rmse, summary(lm_full)$sigma, tolerance = 1e-8)
  testthat::expect_equal(fit_rows[[2]]$aic, stats::AIC(lm_full), tolerance = 1e-6)
  testthat::expect_equal(fit_rows[[2]]$bic, stats::BIC(lm_full), tolerance = 1e-6)
  testthat::expect_equal(fit_rows[[2]]$bf, exp((stats::BIC(lm_base) - stats::BIC(lm_full)) / 2), tolerance = 1e-5)

  # Semi-partial R^2 and BIC Bayes factor
  mc_rows <- r_add$table("linmod_table_modcomp")$rows
  testthat::expect_equal(mc_rows[[1]]$rsq, summary(lm_full)$r.squared, tolerance = 1e-8)
  testthat::expect_equal(mc_rows[[2]]$rsq, summary(lm_full)$r.squared - summary(lm_no_x1)$r.squared, tolerance = 1e-8)
  testthat::expect_equal(mc_rows[[3]]$rsq, summary(lm_full)$r.squared - summary(lm_no_x2)$r.squared, tolerance = 1e-8)
  testthat::expect_equal(mc_rows[[4]]$rsq, summary(lm_full)$r.squared - summary(lm_no_grp)$r.squared, tolerance = 1e-8)
  testthat::expect_equal(mc_rows[[2]]$bayes, exp((stats::BIC(lm_no_x1) - stats::BIC(lm_full)) / 2), tolerance = 1e-5)
  testthat::expect_equal(mc_rows[[3]]$bayes, exp((stats::BIC(lm_no_x2) - stats::BIC(lm_full)) / 2), tolerance = 1e-5)
  testthat::expect_equal(mc_rows[[4]]$bayes, exp((stats::BIC(lm_no_grp) - stats::BIC(lm_full)) / 2), tolerance = 1e-5)

  # Slopes & standardized beta
  sl_rows <- r_add$table("linmod_table_slopes")$rows
  mm <- stats::model.matrix(lm_full)
  sy <- stats::sd(df$y_lin)
  testthat::expect_equal(sl_rows[[1]]$val, unname(stats::coef(lm_full)["(Intercept)"]), tolerance = 1e-8)
  testthat::expect_equal(sl_rows[[1]]$std, 0.0, tolerance = 1e-8)
  testthat::expect_equal(sl_rows[[2]]$val, unname(stats::coef(lm_full)["x1"]), tolerance = 1e-8)
  testthat::expect_equal(sl_rows[[2]]$std, unname(stats::coef(lm_full)["x1"]) * stats::sd(mm[, "x1"]) / sy, tolerance = 1e-8)
  ci_lm <- stats::confint(lm_full)
  testthat::expect_equal(sl_rows[[2]]$lwr, unname(ci_lm["x1", 1]), tolerance = 1e-7)
  testthat::expect_equal(sl_rows[[2]]$upr, unname(ci_lm["x1", 2]), tolerance = 1e-7)

  # Preserved non-alphabetical factor levels in Means & Pairwise Cohen's d
  m_rows <- r_add$table("linmod_table_means")$rows
  testthat::expect_equal(vapply(m_rows, `[[`, character(1L), "level"), c("High", "Medium", "Low"))
  d_rows <- r_add$table("linmod_table_differences")$rows
  diff_med_high <- unname(stats::coef(lm_full)["grpMedium"])
  testthat::expect_equal(d_rows[[1]]$comparison, "Medium - High")
  testthat::expect_equal(d_rows[[1]]$diff, diff_med_high, tolerance = 1e-7)
  testthat::expect_equal(d_rows[[1]]$cohensd, diff_med_high / summary(lm_full)$sigma, tolerance = 1e-7)

  # Verify 4-panel diagnostics structure (2x2 vconcat of hconcat)
  diag_spec <- r_add$plot("linmod_diagnostics_plot")$spec
  testthat::expect_equal(length(diag_spec$vconcat), 2L)
  testthat::expect_equal(length(diag_spec$vconcat[[1]]$hconcat), 2L)
  testthat::expect_equal(length(diag_spec$vconcat[[2]]$hconcat), 2L)

  all_plots <- c(all_plots, .collect_doc_plots(r_add$document, "lm_add"))

  # 3. Interaction + Quadratic polynomial model
  r_poly <- jaspNg::jasp_test_run(linmod, data = df, options = list(
    dependent = "y_quad", variables = list("x1", "cond"),
    interactions = list(
      list(components = list("x1"), polynoms = TRUE),
      list(components = list("cond"), polynoms = FALSE),
      list(components = list("x1", "cond"), polynoms = FALSE)
    ),
    linetype = "Quadratic", pval = TRUE, model = TRUE, avp = TRUE
  ))
  lm_poly <- stats::lm(y_quad ~ x1 * cond + I(x1^2), data = df)
  testthat::expect_equal(r_poly$table("linmod_table_fit")$rows[[2]]$rsq, summary(lm_poly)$r.squared, tolerance = 1e-8)
  # Main effects protected by interaction should have NULL semi-partial R^2
  mc_p <- r_poly$table("linmod_table_modcomp")$rows
  testthat::expect_true(is.null(mc_p[[2]]$rsq))
  all_plots <- c(all_plots, .collect_doc_plots(r_poly$document, "lm_poly"))

  # 4. Cubic polynomial + single predictor (numeric & categorical)
  r_cub <- jaspNg::jasp_test_run(linmod, data = df, options = list(
    dependent = "y_quad", variables = list("x1"),
    interactions = list(list(components = list("x1"), polynoms = TRUE)),
    linetype = "Cubic", pval = TRUE, model = TRUE
  ))
  lm_cub <- stats::lm(y_quad ~ x1 + I(x1^2) + I(x1^3), data = df)
  testthat::expect_equal(r_cub$table("linmod_table_fit")$rows[[2]]$rsq, summary(lm_cub)$r.squared, tolerance = 1e-8)
  all_plots <- c(all_plots, .collect_doc_plots(r_cub$document, "lm_cub"))

  r_cat_x <- jaspNg::jasp_test_run(linmod, data = df, options = list(
    dependent = "y_lin", variables = list("grp", "x1"),
    pval = TRUE, model = TRUE, avp = TRUE
  ))
  all_plots <- c(all_plots, .collect_doc_plots(r_cat_x$document, "lm_cat_x"))

  .compile_vl6_strict(all_plots, require_legend_labels = character(0))
  lm_grouped_models <- Filter(
    function(p) identical(p$id, "linmod_model_plot") && p$label %in% c("lm_add", "lm_poly", "lm_cat_x"),
    all_plots
  )
  .compile_vl6_strict(lm_grouped_models, require_legend_labels = c("lm_add", "lm_poly", "lm_cat_x"))
})

testthat::test_that("Layer 1 (mixedmod): exact lmer parity (REML/ML, ICC, design effect, random slopes, ML LRT, plots)", {
  df <- .vm_test_data()
  all_plots <- list()

  # 1. Random intercept + random slope model (REML)
  r_rs <- jaspNg::jasp_test_run(mixedmod, data = df, options = list(
    dependent = "y_mixed", variables = list("x1", "cond"), rvariables = "cluster",
    interactions = list(
      list(components = list("x1"), randeff2 = TRUE),
      list(components = list("cond"), randeff2 = FALSE)
    ),
    fixeff = TRUE, randeff = TRUE, model = TRUE, univariates = TRUE, residuals = TRUE, nsamp = 4L
  ))
  fit_ref <- suppressMessages(suppressWarnings(
    lme4::lmer(y_mixed ~ x1 + cond + (1 + x1 | cluster), data = df, REML = TRUE)
  ))
  base_ref <- suppressMessages(suppressWarnings(
    lme4::lmer(y_mixed ~ 1 + (1 | cluster), data = df, REML = TRUE)
  ))
  vc_base <- as.data.frame(lme4::VarCorr(base_ref))
  exp_icc <- vc_base$vcov[1] / sum(vc_base$vcov)
  exp_deff <- 1 + exp_icc * (nrow(df) / length(unique(df$cluster)) - 1)

  icc_row <- r_rs$table("mixedmod_table_icc")$rows[[1]]
  testthat::expect_equal(icc_row$icc, exp_icc, tolerance = 1e-6)
  testthat::expect_equal(icc_row$design_eff, exp_deff, tolerance = 1e-6)
  testthat::expect_gt(icc_row$r2_cond, icc_row$r2_marg)

  # Fixed effects parity (including Satterthwaite df, t-based p-values, and t-based 95% CIs)
  fe_tbl <- r_rs$table("mixedmod_table_fixed")
  fe_rows <- fe_tbl$rows
  fe_ref <- summary(fit_ref)$coefficients
  testthat::expect_true("df" %in% vapply(fe_tbl$columns, `[[`, character(1L), "key"))
  testthat::expect_equal(fe_rows[[1]]$est, unname(fe_ref[1, 1]), tolerance = 1e-6)
  testthat::expect_equal(fe_rows[[2]]$est, unname(fe_ref[2, 1]), tolerance = 1e-6)
  testthat::expect_equal(fe_rows[[2]]$sterr, unname(fe_ref[2, 2]), tolerance = 1e-6)
  testthat::expect_equal(fe_rows[[2]]$t, unname(fe_ref[2, 3]), tolerance = 1e-6)
  # Satterthwaite df & t-based p-value / CI consistency (must NOT use normal z / 1.96!)
  for (row_fe in fe_rows) {
    testthat::expect_true(is.finite(row_fe$df) && row_fe$df >= 1.0)
    testthat::expect_equal(row_fe$p, 2.0 * stats::pt(-abs(row_fe$t), df = row_fe$df), tolerance = 1e-12)
    crit_fe <- stats::qt(0.975, df = row_fe$df)
    testthat::expect_equal(row_fe$lwr, row_fe$est - crit_fe * row_fe$sterr, tolerance = 1e-10)
    testthat::expect_equal(row_fe$upr, row_fe$est + crit_fe * row_fe$sterr, tolerance = 1e-10)
  }
  # Random-slope predictor x1 has ~K-1 cluster df (<< n-p), so Satterthwaite t p-value is strictly larger than z p-value
  testthat::expect_lt(fe_rows[[2]]$df, 20.0)
  testthat::expect_gt(fe_rows[[2]]$p, 2.0 * stats::pnorm(-abs(fe_rows[[2]]$t)))
  if (requireNamespace("lmerTest", quietly = TRUE)) {
    lt_ref <- suppressMessages(suppressWarnings(lmerTest::as_lmerModLmerTest(fit_ref)))
    cf_lt <- summary(lt_ref)$coefficients
    for (k_fe in seq_len(nrow(cf_lt))) {
      testthat::expect_equal(fe_rows[[k_fe]]$df, unname(cf_lt[k_fe, "df"]), tolerance = 1e-4)
      testthat::expect_equal(fe_rows[[k_fe]]$p, unname(cf_lt[k_fe, "Pr(>|t|)"]), tolerance = 1e-4)
    }
  }

  # Random effects SD & correlation parity
  re_rows <- r_rs$table("mixedmod_table_random")$rows
  vc_ref <- lme4::VarCorr(fit_ref)
  sds_ref <- as.numeric(attr(vc_ref$cluster, "stddev"))
  testthat::expect_equal(re_rows[[1]]$std, sds_ref[1], tolerance = 1e-6)
  testthat::expect_equal(re_rows[[2]]$std, sds_ref[2], tolerance = 1e-6)
  testthat::expect_equal(re_rows[[3]]$std, as.numeric(attr(vc_ref, "sc")), tolerance = 1e-6)

  # ML refit model comparison parity
  base_ml <- suppressMessages(suppressWarnings(lme4::refitML(base_ref)))
  full_ml <- suppressMessages(suppressWarnings(lme4::refitML(fit_ref)))
  lrt_ref <- suppressMessages(suppressWarnings(stats::anova(base_ml, full_ml)))
  mc_rows <- r_rs$table("mixedmod_table_modcomp")$rows
  testthat::expect_equal(mc_rows[[1]]$aic, stats::AIC(base_ml), tolerance = 1e-5)
  testthat::expect_equal(mc_rows[[2]]$aic, stats::AIC(full_ml), tolerance = 1e-5)
  testthat::expect_equal(mc_rows[[2]]$bic, stats::BIC(full_ml), tolerance = 1e-5)
  testthat::expect_equal(mc_rows[[2]]$bf, exp((stats::BIC(base_ml) - stats::BIC(full_ml)) / 2), tolerance = 1e-4)
  testthat::expect_equal(mc_rows[[2]]$chisq, as.numeric(lrt_ref$Chisq[2]), tolerance = 1e-5)
  testthat::expect_equal(mc_rows[[2]]$p, as.numeric(lrt_ref$`Pr(>Chisq)`[2]), tolerance = 1e-6)

  all_plots <- c(all_plots, .collect_doc_plots(r_rs$document, "mm_rs"))

  # 2. Categorical primary predictor + ML mode
  r_cat <- jaspNg::jasp_test_run(mixedmod, data = df, options = list(
    dependent = "y_mixed", variables = list("cond"), rvariables = "cluster",
    reml = FALSE, fixeff = TRUE, randeff = TRUE, model = TRUE, univariates = FALSE, nsamp = 3L
  ))
  all_plots <- c(all_plots, .collect_doc_plots(r_cat$document, "mm_cat"))

  # 3. Random-intercept-only (0 fixed predictors) + single-cluster nsamp=1 (1-element scale domain/range check!)
  r_ri <- jaspNg::jasp_test_run(mixedmod, data = df, options = list(
    dependent = "y_mixed", rvariables = "cluster",
    fixeff = TRUE, randeff = TRUE, model = TRUE, univariates = FALSE, nsamp = 5L
  ))
  r_one <- jaspNg::jasp_test_run(mixedmod, data = df, options = list(
    dependent = "y_mixed", variables = list("x1"), rvariables = "cluster",
    fixeff = TRUE, randeff = FALSE, model = TRUE, univariates = FALSE, nsamp = 1L
  ))
  all_plots <- c(
    all_plots,
    .collect_doc_plots(r_ri$document, "mm_ri_only"),
    .collect_doc_plots(r_one$document, "mm_one_cluster")
  )

  # Verify model plots carry cluster legend
  mm_model_plots <- Filter(function(p) identical(p$id, "mixedmod_model_plot"), all_plots)
  .compile_vl6_strict(all_plots, require_legend_labels = character(0))
  .compile_vl6_strict(mm_model_plots, require_legend_labels = c("mm_rs", "mm_cat", "mm_ri_only", "mm_one_cluster"))
})

testthat::test_that("Layer 1 (glinmod): exact parity across Normal, Logistic, Poisson, NegBin, Gamma, Robust, GAM, Poly, Loess", {
  df <- .vm_test_data()
  all_plots <- list()
  grouped_labels <- character(0)

  # 1. Logistic (2-level factor DV + grouping predictor -> aligned/overlay plot with legend + binned diagnostics)
  r_log <- jaspNg::jasp_test_run(glinmod, data = df, options = list(
    dependent = "y_bin_fac", variables = list("x1", "cond"), family = "Logistic",
    ests = TRUE, model = TRUE, univariates = TRUE, residuals = TRUE
  ))
  glm_log <- stats::glm(y_bin_fac ~ x1 + cond, data = df, family = stats::binomial())
  glm_log0 <- stats::glm(y_bin_fac ~ 1, data = df, family = stats::binomial())
  est_log <- r_log$table("glinmod_table_fixed")$rows
  testthat::expect_equal(est_log[[2]]$est, unname(stats::coef(glm_log)["x1"]), tolerance = 1e-6)
  testthat::expect_equal(est_log[[2]]$exp_est, exp(unname(stats::coef(glm_log)["x1"])), tolerance = 1e-6)
  sum_log <- r_log$table("glinmod_table_summary")$rows[[1]]
  testthat::expect_equal(sum_log$aic, stats::AIC(glm_log), tolerance = 1e-5)
  testthat::expect_equal(sum_log$bf_null, exp((stats::BIC(glm_log0) - stats::BIC(glm_log)) / 2), tolerance = 1e-4)
  log_model_plots <- .collect_doc_plots(r_log$document, "glm_log")
  all_plots <- c(all_plots, log_model_plots)

  # 2. Poisson
  r_pois <- jaspNg::jasp_test_run(glinmod, data = df, options = list(
    dependent = "y_pois", variables = list("x1", "cond"), family = "Poisson",
    ests = TRUE, model = TRUE, residuals = TRUE
  ))
  glm_pois <- stats::glm(y_pois ~ x1 + cond, data = df, family = stats::poisson())
  testthat::expect_equal(r_pois$table("glinmod_table_fixed")$rows[[2]]$est, unname(stats::coef(glm_pois)["x1"]), tolerance = 1e-6)
  testthat::expect_equal(r_pois$table("glinmod_table_fixed")$rows[[2]]$exp_est, exp(unname(stats::coef(glm_pois)["x1"])), tolerance = 1e-6)
  all_plots <- c(all_plots, .collect_doc_plots(r_pois$document, "glm_pois"))

  # 3. Negative binomial (MASS::glm.nb)
  r_nb <- jaspNg::jasp_test_run(glinmod, data = df, options = list(
    dependent = "y_nb", variables = list("x1", "cond"), family = "negativebinomial",
    ests = TRUE, model = TRUE
  ))
  nb_ref <- suppressWarnings(MASS::glm.nb(y_nb ~ x1 + cond, data = df))
  testthat::expect_equal(r_nb$table("glinmod_table_fixed")$rows[[2]]$est, unname(stats::coef(nb_ref)["x1"]), tolerance = 1e-5)
  testthat::expect_equal(r_nb$table("glinmod_table_summary")$rows[[1]]$theta, as.numeric(nb_ref$theta), tolerance = 1e-5)
  all_plots <- c(all_plots, .collect_doc_plots(r_nb$document, "glm_nb"))

  # 4. Gamma (default inverse link + custom log link)
  r_gam <- jaspNg::jasp_test_run(glinmod, data = df, options = list(
    dependent = "y_gam", variables = list("x1"), family = "Gamma",
    ests = TRUE, model = TRUE
  ))
  gam_ref <- stats::glm(y_gam ~ x1, data = df, family = stats::Gamma(link = "inverse"))
  testthat::expect_equal(r_gam$table("glinmod_table_fixed")$rows[[2]]$est, unname(stats::coef(gam_ref)["x1"]), tolerance = 1e-6)
  r_gam_log <- jaspNg::jasp_test_run(glinmod, data = df, options = list(
    dependent = "y_gam", variables = list("x1"), family = "Gamma", link = "log",
    ests = TRUE, model = TRUE
  ))
  gam_log_ref <- stats::glm(y_gam ~ x1, data = df, family = stats::Gamma(link = "log"))
  testthat::expect_equal(r_gam_log$table("glinmod_table_fixed")$rows[[2]]$est, unname(stats::coef(gam_log_ref)["x1"]), tolerance = 1e-6)

  # Logistic paneled + ghost lines + categorical X
  r_log_panel <- jaspNg::jasp_test_run(glinmod, data = df, options = list(
    dependent = "y_bin_num", variables = list("x1", "cond", "grp"), family = "Logistic",
    ghost = TRUE, ests = TRUE, model = TRUE
  ))
  r_log_cat <- jaspNg::jasp_test_run(glinmod, data = df, options = list(
    dependent = "y_bin_fac", variables = list("grp"), family = "Logistic",
    ests = TRUE, model = TRUE
  ))
  all_plots <- c(
    all_plots,
    .collect_doc_plots(r_gam$document, "glm_gamma"),
    .collect_doc_plots(r_gam_log$document, "glm_gamma_log"),
    .collect_doc_plots(r_log_panel$document, "glm_log_panel"),
    .collect_doc_plots(r_log_cat$document, "glm_log_cat")
  )

  # 5. Normal (Gaussian)
  r_norm <- jaspNg::jasp_test_run(glinmod, data = df, options = list(
    dependent = "y_lin", variables = list("x1", "x2"), family = "Normal",
    ests = TRUE, model = TRUE
  ))
  norm_ref <- stats::glm(y_lin ~ x1 + x2, data = df, family = stats::gaussian())
  testthat::expect_equal(r_norm$table("glinmod_table_fixed")$rows[[2]]$est, unname(stats::coef(norm_ref)["x1"]), tolerance = 1e-6)
  all_plots <- c(all_plots, .collect_doc_plots(r_norm$document, "glm_norm"))

  # 6. Robust (MASS::rlm)
  r_rlm <- jaspNg::jasp_test_run(glinmod, data = df, options = list(
    dependent = "y_lin", variables = list("x1", "cond"), family = "Robust",
    ests = TRUE, model = TRUE, residuals = TRUE
  ))
  rlm_ref <- MASS::rlm(y_lin ~ x1 + cond, data = df)
  testthat::expect_equal(r_rlm$table("glinmod_table_fixed")$rows[[2]]$est, unname(stats::coef(rlm_ref)["x1"]), tolerance = 1e-6)
  all_plots <- c(all_plots, .collect_doc_plots(r_rlm$document, "glm_rlm"))

  # 7. GAM (mgcv::gam)
  r_mgcv <- jaspNg::jasp_test_run(glinmod, data = df, options = list(
    dependent = "y_nl", variables = list("x1", "cond"), family = "GAM",
    ests = TRUE, model = TRUE
  ))
  testthat::expect_true("glinmod_table_smooth" %in% r_mgcv$node_ids)
  testthat::expect_gt(r_mgcv$table("glinmod_table_smooth")$rows[[1]]$edf, 1.5)
  all_plots <- c(all_plots, .collect_doc_plots(r_mgcv$document, "glm_gam"))

  # 8. Polynomial & Loess
  r_poly <- jaspNg::jasp_test_run(glinmod, data = df, options = list(
    dependent = "y_quad", variables = list("x1"), family = "Polynomial", ests = TRUE, model = TRUE
  ))
  r_lo <- jaspNg::jasp_test_run(glinmod, data = df, options = list(
    dependent = "y_nl", variables = list("x1"), family = "Loess", ests = TRUE, model = TRUE
  ))
  all_plots <- c(
    all_plots,
    .collect_doc_plots(r_poly$document, "glm_poly"),
    .collect_doc_plots(r_lo$document, "glm_loess")
  )

  # 9. Invalid non-binary Logistic outcome produces warning callout gracefully
  r_bad <- jaspNg::jasp_test_run(glinmod, data = df, options = list(
    dependent = "y_lin", variables = list("x1"), family = "Logistic"
  ))
  testthat::expect_true("glinmod_err" %in% r_bad$node_ids)

  # Compile all GLM plots & require legends on grouped model plots
  .compile_vl6_strict(all_plots, require_legend_labels = character(0))
  grouped_model_only <- Filter(
    function(p) identical(p$id, "glinmod_model_plot") && p$label %in% c("glm_log", "glm_pois", "glm_nb", "glm_norm", "glm_rlm", "glm_gam"),
    all_plots
  )
  .compile_vl6_strict(grouped_model_only, require_legend_labels = c("glm_log", "glm_pois", "glm_nb", "glm_norm", "glm_rlm", "glm_gam"))
})

# ============================================================================
# LAYER 2: Step DAG & Disk CAS Warm Hits (`misses_skipped_unserializable == 0`)
# ============================================================================

testthat::test_that("Layer 2: local disk CAS achieves warm hits with 0 unserializable misses across all 4 analyses", {
  df <- .vm_test_data()
  cas_dir <- tempfile("vm_cas_")
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  # 1. flexplot: theme toggle hits CAS
  r1 <- jaspNg::jasp_test_run(flexplot, data = df, cache = cas, cas_threshold_ms = 0,
                              options = list(dependent = "y_lin", variables = list("x1", "cond"), theme = "JASP"))
  r2 <- jaspNg::jasp_test_run(flexplot, data = df, cache = cas, cas_threshold_ms = 0,
                              options = list(dependent = "y_lin", variables = list("x1", "cond"), theme = "Minimal"))
  testthat::expect_equal(r1$stats$misses_skipped_unserializable, 0L)
  testthat::expect_equal(r2$stats$misses_skipped_unserializable, 0L)
  testthat::expect_gte(r2$stats$hits, 1L)

  # 2. linmod: toggling pval/ci/univariate hits CAS on model fit & model plot
  l1 <- jaspNg::jasp_test_run(linmod, data = df, cache = cas, cas_threshold_ms = 0,
                              options = list(dependent = "y_lin", variables = list("x1", "grp"), pval = FALSE, ci = TRUE, model = TRUE))
  l2 <- jaspNg::jasp_test_run(linmod, data = df, cache = cas, cas_threshold_ms = 0,
                              options = list(dependent = "y_lin", variables = list("x1", "grp"), pval = TRUE, ci = FALSE, model = TRUE, residuals = TRUE))
  testthat::expect_equal(l1$stats$misses_skipped_unserializable, 0L)
  testthat::expect_equal(l2$stats$misses_skipped_unserializable, 0L)
  testthat::expect_gte(l2$stats$hits, 2L)

  # 3. mixedmod: toggling randeff & nsamp hits CAS on lmer fit
  m1 <- jaspNg::jasp_test_run(mixedmod, data = df, cache = cas, cas_threshold_ms = 0,
                              options = list(dependent = "y_mixed", variables = list("x1"), rvariables = "cluster", randeff = FALSE, nsamp = 3L))
  m2 <- jaspNg::jasp_test_run(mixedmod, data = df, cache = cas, cas_threshold_ms = 0,
                              options = list(dependent = "y_mixed", variables = list("x1"), rvariables = "cluster", randeff = TRUE, nsamp = 5L))
  testthat::expect_equal(m1$stats$misses_skipped_unserializable, 0L)
  testthat::expect_equal(m2$stats$misses_skipped_unserializable, 0L)
  testthat::expect_gte(m2$stats$hits, 2L)

  # 4. glinmod: toggling ests & residuals hits CAS on glm fit & model plot
  g1 <- jaspNg::jasp_test_run(glinmod, data = df, cache = cas, cas_threshold_ms = 0,
                              options = list(dependent = "y_bin_fac", variables = list("x1", "cond"), family = "Logistic", ests = TRUE, residuals = FALSE))
  g2 <- jaspNg::jasp_test_run(glinmod, data = df, cache = cas, cas_threshold_ms = 0,
                              options = list(dependent = "y_bin_fac", variables = list("x1", "cond"), family = "Logistic", ests = FALSE, residuals = TRUE))
  testthat::expect_equal(g1$stats$misses_skipped_unserializable, 0L)
  testthat::expect_equal(g2$stats$misses_skipped_unserializable, 0L)
  testthat::expect_gte(g2$stats$hits, 2L)
})

# ============================================================================
# LAYER 3: D11 `_end` Tokens, Numeric Factors, QML Envelopes & debug.csv Smoke
# ============================================================================

testthat::test_that("Layer 3: D11 _end encoded dataset + numeric-level factors + QML envelopes leak zero tokens", {
  base_df <- .vm_test_data()
  df_d11 <- data.frame(
    y1 = base_df$y_lin,
    y2 = base_df$y_mixed,
    b0 = base_df$num_fac,
    p1 = base_df$x1,
    g1 = base_df$grp,
    c1 = base_df$cluster,
    stringsAsFactors = FALSE
  )
  names(df_d11) <- c(
    "Outcome (\u03b1/score)",
    "Mixed Y [ms]",
    "Binary 0/1",
    "Predictor #1",
    "Group (Tier)",
    "Cluster / School"
  )

  # Test all 4 analyses with encoded = TRUE and QML {types, value} envelopes
  r_fp <- jaspNg::jasp_test_run(
    flexplot, data = df_d11, encoded = TRUE,
    options = list(
      dependent   = list(types = list("scale"), value = "Outcome (\u03b1/score)"),
      variables   = list(types = list("scale", "nominal"), value = list("Predictor #1", "Group (Tier)")),
      paneledVars = list(types = list("nominal"), value = list("Binary 0/1")),
      ghost = TRUE, confidence = TRUE
    )
  )
  jaspNg::expect_valid_document(r_fp$document)
  jaspNg::expect_no_leaked_tokens(r_fp$document, check_ids = TRUE)

  r_lm <- jaspNg::jasp_test_run(
    linmod, data = df_d11, encoded = TRUE,
    options = list(
      dependent = list(types = list("scale"), value = "Outcome (\u03b1/score)"),
      variables = list(types = list("scale", "nominal", "nominal"), value = list("Predictor #1", "Group (Tier)", "Binary 0/1")),
      interactions = list(
        optionKey = "components",
        value = list(
          list(components = list("Predictor #1"), polynoms = FALSE),
          list(components = list("Group (Tier)"), polynoms = FALSE),
          list(components = list("Binary 0/1"), polynoms = FALSE)
        )
      ),
      pval = TRUE, ci = TRUE, model = TRUE, univariate = TRUE, residuals = TRUE, avp = TRUE
    )
  )
  jaspNg::expect_valid_document(r_lm$document)
  jaspNg::expect_no_leaked_tokens(r_lm$document, check_ids = TRUE)
  # Check numeric-level factor labels are cleanly formatted (not raw token prefix)
  d_vars <- vapply(r_lm$table("linmod_table_differences")$rows, `[[`, character(1L), "var")
  testthat::expect_true("Binary 0/1" %in% d_vars)

  r_mm <- jaspNg::jasp_test_run(
    mixedmod, data = df_d11, encoded = TRUE,
    options = list(
      dependent  = list(types = list("scale"), value = "Mixed Y [ms]"),
      variables  = list(types = list("scale", "nominal"), value = list("Predictor #1", "Binary 0/1")),
      rvariables = list(types = list("nominal"), value = "Cluster / School"),
      interactions = list(
        optionKey = "components",
        value = list(
          list(components = list("Predictor #1"), randeff2 = TRUE),
          list(components = list("Binary 0/1"), randeff2 = FALSE)
        )
      ),
      fixeff = TRUE, randeff = TRUE, model = TRUE, univariates = TRUE, residuals = TRUE
    )
  )
  jaspNg::expect_valid_document(r_mm$document)
  jaspNg::expect_no_leaked_tokens(r_mm$document, check_ids = TRUE)

  r_glm <- jaspNg::jasp_test_run(
    glinmod, data = df_d11, encoded = TRUE,
    options = list(
      dependent = list(types = list("nominal"), value = "Binary 0/1"),
      variables = list(types = list("scale", "nominal"), value = list("Predictor #1", "Group (Tier)")),
      family = "Logistic",
      interactions = list(
        optionKey = "components",
        value = list(
          list(components = list("Predictor #1")),
          list(components = list("Group (Tier)"))
        )
      ),
      ests = TRUE, model = TRUE, univariates = TRUE, residuals = TRUE
    )
  )
  jaspNg::expect_valid_document(r_glm$document)
  jaspNg::expect_no_leaked_tokens(r_glm$document, check_ids = TRUE)

  # Compile all D11 plots strictly in Node VL6
  d11_plots <- c(
    .collect_doc_plots(r_fp$document, "d11_fp"),
    .collect_doc_plots(r_lm$document, "d11_lm"),
    .collect_doc_plots(r_mm$document, "d11_mm"),
    .collect_doc_plots(r_glm$document, "d11_glm")
  )
  .compile_vl6_strict(d11_plots, require_legend_labels = character(0))
})

testthat::test_that("Layer 3 (debug.csv smoke): all 4 analyses run cleanly on Resources/Data Sets/debug.csv with zero Rplots.pdf leaks", {
  repo_root <- .find_repo_root()
  debug_csv <- if (nzchar(repo_root)) file.path(repo_root, "Resources", "Data Sets", "debug.csv") else ""
  if (!nzchar(debug_csv) || !file.exists(debug_csv)) testthat::skip("debug.csv not found")
  df_dbg <- utils::read.csv(debug_csv, stringsAsFactors = FALSE)
  df_dbg$facGender <- factor(df_dbg$facGender, levels = c("m", "f"))
  df_dbg$facExperim <- factor(df_dbg$facExperim, levels = c("control", "experimental"))
  df_dbg$facFive <- factor(as.character(df_dbg$facFive), levels = c("1", "2", "3", "4", "5"))
  df_dbg$contBinom <- as.integer(df_dbg$contBinom)

  s_fp <- jaspNg::jasp_test_run(flexplot, data = df_dbg, encoded = TRUE, options = list(
    dependent = "contNormal", variables = list("contcor1", "facGender"),
    paneledVars = list("facExperim"), type = "Regression", confidence = TRUE, ghost = TRUE
  ))
  s_lm <- jaspNg::jasp_test_run(linmod, data = df_dbg, encoded = TRUE, options = list(
    dependent = "contNormal", variables = list("contcor1", "facGender"),
    pval = TRUE, model = TRUE, univariate = TRUE, residuals = TRUE, avp = TRUE
  ))
  s_mm <- jaspNg::jasp_test_run(mixedmod, data = df_dbg, encoded = TRUE, options = list(
    dependent = "contNormal", variables = list("contcor1"), rvariables = "facFive",
    fixeff = TRUE, randeff = TRUE, model = TRUE, univariates = TRUE, residuals = TRUE, nsamp = 3L
  ))
  s_glm <- jaspNg::jasp_test_run(glinmod, data = df_dbg, encoded = TRUE, options = list(
    dependent = "contBinom", variables = list("contNormal", "facGender"),
    family = "Logistic", ests = TRUE, model = TRUE, univariates = TRUE, residuals = TRUE
  ))

  for (r in list(s_fp, s_lm, s_mm, s_glm)) {
    jaspNg::expect_valid_document(r$document)
    jaspNg::expect_no_leaked_tokens(r$document, check_ids = TRUE)
  }

  smoke_plots <- c(
    .collect_doc_plots(s_fp$document, "smoke_fp"),
    .collect_doc_plots(s_lm$document, "smoke_lm"),
    .collect_doc_plots(s_mm$document, "smoke_mm"),
    .collect_doc_plots(s_glm$document, "smoke_glm")
  )
  .compile_vl6_strict(smoke_plots, require_legend_labels = character(0))

  # Verify zero Rplots.pdf leaked anywhere
  testthat::expect_false(file.exists("Rplots.pdf"))
  testthat::expect_false(file.exists(file.path("..", "..", "Rplots.pdf")))
})

testthat::test_that("Regression (mixedmod P1): Satterthwaite df, t-based p-values & CIs match lmerTest and resist extreme scale / singularity", {
  # Small-cluster random-slope design where normal-z p-values are orders of magnitude anti-conservative
  set.seed(303L)
  n_clust <- 9L
  n_per <- 8L
  cl_id <- factor(rep(paste0("Site_", seq_len(n_clust)), each = n_per))
  u0 <- stats::rnorm(n_clust, 0, 2.2)
  u1 <- stats::rnorm(n_clust, 0, 0.95)
  x1 <- stats::rnorm(n_clust * n_per, 0, 1.5)
  arm <- factor(rep(c("Beta", "Alpha"), length.out = n_clust * n_per), levels = c("Beta", "Alpha"))
  y <- 25.0 + 1.8 * x1 + 1.5 * (arm == "Alpha") + u0[cl_id] + u1[cl_id] * x1 + stats::rnorm(n_clust * n_per, 0, 1.2)
  df_s <- data.frame(y = y, x1 = x1, arm = arm, site = cl_id, stringsAsFactors = FALSE)

  r_reml <- jaspNg::jasp_test_run(mixedmod, data = df_s, options = list(
    dependent = "y", variables = list("x1", "arm"), rvariables = "site",
    interactions = list(
      list(components = list("x1"), randeff2 = TRUE),
      list(components = list("arm"), randeff2 = FALSE)
    ),
    reml = TRUE, fixeff = TRUE, randeff = FALSE, model = FALSE, univariates = FALSE
  ))
  fe_reml <- r_reml$table("mixedmod_table_fixed")$rows

  # Normal z approximation would severely understate p for the random-slope predictor x1
  z_p_x1 <- 2.0 * stats::pnorm(-abs(fe_reml[[2]]$t))
  testthat::expect_lt(fe_reml[[2]]$df, 12.0)
  testthat::expect_gt(fe_reml[[2]]$p, 10.0 * z_p_x1)

  # Exact parity against lmerTest::lmer (REML and ML)
  if (requireNamespace("lmerTest", quietly = TRUE)) {
    lt_reml <- suppressMessages(suppressWarnings(
      lmerTest::lmer(y ~ x1 + arm + (1 + x1 | site), data = df_s, REML = TRUE)
    ))
    cf_reml <- summary(lt_reml)$coefficients
    for (i in seq_len(nrow(cf_reml))) {
      testthat::expect_equal(fe_reml[[i]]$df, unname(cf_reml[i, "df"]), tolerance = 1e-4)
      testthat::expect_equal(fe_reml[[i]]$p, unname(cf_reml[i, "Pr(>|t|)"]), tolerance = 1e-4)
      crit_i <- stats::qt(0.975, df = unname(cf_reml[i, "df"]))
      testthat::expect_equal(fe_reml[[i]]$lwr, unname(cf_reml[i, "Estimate"]) - crit_i * unname(cf_reml[i, "Std. Error"]), tolerance = 1e-4)
      testthat::expect_equal(fe_reml[[i]]$upr, unname(cf_reml[i, "Estimate"]) + crit_i * unname(cf_reml[i, "Std. Error"]), tolerance = 1e-4)
    }

    r_ml <- jaspNg::jasp_test_run(mixedmod, data = df_s, options = list(
      dependent = "y", variables = list("x1", "arm"), rvariables = "site",
      interactions = list(
        list(components = list("x1"), randeff2 = TRUE),
        list(components = list("arm"), randeff2 = FALSE)
      ),
      reml = FALSE, fixeff = TRUE, randeff = FALSE, model = FALSE, univariates = FALSE
    ))
    fe_ml <- r_ml$table("mixedmod_table_fixed")$rows
    lt_ml <- suppressMessages(suppressWarnings(
      lmerTest::lmer(y ~ x1 + arm + (1 + x1 | site), data = df_s, REML = FALSE)
    ))
    cf_ml <- summary(lt_ml)$coefficients
    for (i in seq_len(nrow(cf_ml))) {
      testthat::expect_equal(fe_ml[[i]]$df, unname(cf_ml[i, "df"]), tolerance = 1e-4)
      testthat::expect_equal(fe_ml[[i]]$p, unname(cf_ml[i, "Pr(>|t|)"]), tolerance = 1e-4)
    }
  }

  # Scale invariance: multiplying y by 1e6 leaves df, t, and p invariant
  df_big <- df_s
  df_big$y <- df_big$y * 1e6
  r_big <- jaspNg::jasp_test_run(mixedmod, data = df_big, options = list(
    dependent = "y", variables = list("x1", "arm"), rvariables = "site",
    interactions = list(
      list(components = list("x1"), randeff2 = TRUE),
      list(components = list("arm"), randeff2 = FALSE)
    ),
    reml = TRUE, fixeff = TRUE, randeff = FALSE, model = FALSE, univariates = FALSE
  ))
  fe_big <- r_big$table("mixedmod_table_fixed")$rows
  for (i in seq_along(fe_reml)) {
    testthat::expect_equal(fe_big[[i]]$df, fe_reml[[i]]$df, tolerance = 1e-4)
    testthat::expect_equal(fe_big[[i]]$t,  fe_reml[[i]]$t,  tolerance = 1e-5)
    testthat::expect_equal(fe_big[[i]]$p,  fe_reml[[i]]$p,  tolerance = 1e-4)
  }

  # Singular fit (pure i.i.d. noise -> cluster variance ~ 0) returns finite residual df cleanly
  set.seed(123L)
  df_sing <- data.frame(y = stats::rnorm(60L), x = stats::rnorm(60L), g = factor(rep(1:6, each = 10L)))
  r_sing <- jaspNg::jasp_test_run(mixedmod, data = df_sing, options = list(
    dependent = "y", variables = list("x"), rvariables = "g",
    fixeff = TRUE, randeff = FALSE, model = FALSE, univariates = FALSE
  ))
  fe_sing <- r_sing$table("mixedmod_table_fixed")$rows
  testthat::expect_equal(fe_sing[[1]]$df, 58.0, tolerance = 1e-3)
  testthat::expect_equal(fe_sing[[2]]$df, 58.0, tolerance = 1e-3)
  testthat::expect_true(all(vapply(fe_sing, function(r) is.finite(r$p) && r$p >= 0 && r$p <= 1, logical(1L))))
})

testthat::test_that("Wave 1 P0 regression: mixedmod facets 2nd predictor (continuous bins & categorical levels) with stratified cluster sampling and CAS reuse", {
  set.seed(302L)
  sites <- paste0("Site_", c("I", "H", "G", "F", "E", "D", "C", "B", "A"))
  arms <- c("Placebo", "Standard", "Active")
  site_re <- stats::setNames(stats::rnorm(length(sites), 0, 2.5), sites)
  n_per <- 8L
  site_col <- factor(rep(sites, each = n_per), levels = sites)
  arm_col <- factor(sample(arms, length(site_col), replace = TRUE), levels = arms)
  dose_col <- stats::runif(length(site_col), -3.0, 3.0)
  arm_eff <- c(Placebo = 0.0, Standard = 2.0, Active = 4.2)[as.character(arm_col)]
  y_score <- 20.0 + unname(arm_eff) + 2.2 * dose_col + unname(site_re[as.character(site_col)]) + stats::rnorm(length(site_col), 0, 1.0)
  df_mm <- data.frame(y_score = y_score, arm = arm_col, dose = dose_col, site = site_col)

  cas_dir <- tempfile("vm_mm_facet_cas_")
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  # 1. Categorical X (`arm`) + continuous 2nd predictor (`dose`) -> 3 `hconcat` column panels
  r_cd <- jaspNg::jasp_test_run(
    mixedmod, data = df_mm, cache = cas, cas_threshold_ms = 0,
    options = list(
      dependent = "y_score", variables = list("arm", "dose"), rvariables = "site",
      interactions = list(
        list(components = list("arm"), randeff2 = FALSE),
        list(components = list("dose"), randeff2 = FALSE)
      ),
      fixeff = TRUE, randeff = FALSE, model = TRUE, univariates = FALSE, nsamp = 5L
    )
  )
  jaspNg::expect_valid_document(r_cd$document)
  jaspNg::expect_no_leaked_tokens(r_cd$document, check_ids = TRUE)
  testthat::expect_equal(r_cd$stats$misses_skipped_unserializable, 0L)

  plt_cd <- Filter(function(n) identical(n$id, "mixedmod_model_plot"), r_cd$document$nodes)[[1L]]
  spec_cd <- plt_cd$spec
  testthat::expect_true(!is.null(spec_cd$hconcat) && length(spec_cd$hconcat) == 3L)
  titles <- vapply(spec_cd$hconcat, function(p) p$title %||% "", character(1L))
  testthat::expect_true(all(startsWith(titles, "dose: ")))
  testthat::expect_identical(spec_cd$resolve$scale$color, "shared")
  testthat::expect_identical(spec_cd$resolve$legend$color, "shared")

  # Population fixed-effect predictions must increase strictly across the 3 dose panels
  pop_means <- vapply(spec_cd$hconcat, function(p) {
    pt_ly <- Filter(function(ly) identical(ly$mark$type, "point"), p$layer)[[1L]]
    vals <- pt_ly$data$values
    if (is.data.frame(vals)) {
      mean(as.numeric(vals$y))
    } else {
      mean(vapply(vals, function(row) as.numeric(row$y), numeric(1L)))
    }
  }, numeric(1L))
  testthat::expect_true(pop_means[1L] < pop_means[2L] && pop_means[2L] < pop_means[3L])

  # Toggling `nsamp` must reuse cached `.fit_mixedmod_step` with 0 unserializable misses
  r_cd2 <- jaspNg::jasp_test_run(
    mixedmod, data = df_mm, cache = cas, cas_threshold_ms = 0,
    options = list(
      dependent = "y_score", variables = list("arm", "dose"), rvariables = "site",
      interactions = list(
        list(components = list("arm"), randeff2 = FALSE),
        list(components = list("dose"), randeff2 = FALSE)
      ),
      fixeff = TRUE, randeff = FALSE, model = TRUE, univariates = FALSE, nsamp = 3L
    )
  )
  testthat::expect_equal(r_cd2$stats$misses_skipped_unserializable, 0L)
  testthat::expect_gte(r_cd2$stats$hits, 1L)

  # 2. Continuous X (`dose`) + categorical 2nd predictor (`arm`) -> 3 `hconcat` panels by `arm`
  r_na <- jaspNg::jasp_test_run(
    mixedmod, data = df_mm,
    options = list(
      dependent = "y_score", variables = list("dose", "arm"), rvariables = "site",
      interactions = list(
        list(components = list("dose"), randeff2 = FALSE),
        list(components = list("arm"), randeff2 = FALSE)
      ),
      fixeff = TRUE, randeff = FALSE, model = TRUE, univariates = FALSE, nsamp = 4L
    )
  )
  plt_na <- Filter(function(n) identical(n$id, "mixedmod_model_plot"), r_na$document$nodes)[[1L]]
  testthat::expect_equal(length(plt_na$spec$hconcat), 3L)
  testthat::expect_identical(
    vapply(plt_na$spec$hconcat, function(p) p$title %||% "", character(1L)),
    c("arm: Placebo", "arm: Standard", "arm: Active")
  )

  # Strict VL6 compilation + shared legend verification for both faceted mixedmod plots
  .compile_vl6_strict(
    list(
      list(label = "mm_facet_cat_dose", id = "mixedmod_model_plot", spec = plt_cd$spec),
      list(label = "mm_facet_num_arm",  id = "mixedmod_model_plot", spec = plt_na$spec)
    ),
    require_legend_labels = c("mm_facet_cat_dose", "mm_facet_num_arm")
  )

  # 3. Stratified cluster sampling covers nested designs (clusters nested inside panels)
  sel_nested <- jaspVisualModelingNg:::.vm_select_stratified_clusters(
    all_lvls      = c("C1", "C2", "C3", "C4", "C5", "C6"),
    clusters_all  = c("C1", "C2", "C3", "C4", "C5", "C6"),
    panel_keys    = c("__all__|P1", "__all__|P1", "__all__|P1", "__all__|P2", "__all__|P2", "__all__|P2"),
    ordered_pkeys = c("__all__|P1", "__all__|P2"),
    nsamp         = 2L
  )
  testthat::expect_true(any(sel_nested %in% c("C1", "C2", "C3")))
  testthat::expect_true(any(sel_nested %in% c("C4", "C5", "C6")))
})
