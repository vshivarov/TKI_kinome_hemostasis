#!/usr/bin/env Rscript

# Blood Vessels, Thrombosis & Hemostasis 2026; article 100241
# Drug-centered pharmacovigilance of hemostatic and vascular events across
# kinase inhibitors with exploratory kinome annotation
# DOI: 10.1016/j.bvth.2026.100241
#
# Single-file analysis and deposition workflow.
#
# MODES
#   export     Create redistributable grouped/model-ready inputs from the
#              retained local report-level cohort.
#   reproduce  Reproduce the drug-endpoint ROR landscape, exact intervals,
#              CR2/Satterthwaite models, influence analyses, collinearity
#              diagnostics, PAEC multiplicity table, and main Figures 1-5.
#   all        Run export followed by reproduce.
#
# From the repository root:
#   Sys.setenv(BLOODVTH_MODE = "reproduce")
#   source("R/BloodVTH_end_to_end.R")
#
# To prepare public inputs from the private/local project:
#   Sys.setenv(
#     BLOODVTH_MODE = "export",
#     BLOODVTH_COHORT_FILE = "D:/.../ps_ss_single_tki_hemostasis_cohort.csv",
#     BLOODVTH_SCORE_FILE = "D:/.../hemostasis_drug_scores_three_parallel_models.csv",
#     BLOODVTH_PAIR_FILE = "D:/.../matched_endpoint_score_pairs_used.csv",
#     BLOODVTH_PROMISCUITY_FILE = "D:/.../drug_level_general_kinome_promiscuity_metrics.csv",
#     BLOODVTH_PAEC_ENRICHMENT_FILE = "D:/.../PAEC_GRN_enrichment_for_main_figure.csv",
#     BLOODVTH_PAEC_SCORE_FILE = "D:/.../PAEC_GRN_network_weighted_drug_score_validation.csv"
#   )
#   source("R/BloodVTH_end_to_end.R")
#
# The script never downloads FAERS or licensed data. Raw FAERS quarterly files,
# MedDRA, and source assay matrices must be obtained from their custodians under
# their respective terms. The public deposition contains only aggregate/model-
# ready derived data that do not contain individual case narratives.

options(stringsAsFactors = FALSE)

required_packages <- c("data.table", "ggplot2", "scales", "clubSandwich", "patchwork")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Install required packages first: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
  library(clubSandwich)
  library(patchwork)
})

# ---- Paths and constants ----------------------------------------------------------

root <- Sys.getenv("BLOODVTH_PROJECT_ROOT", unset = getwd())
root <- normalizePath(root, winslash = "/", mustWork = FALSE)
if (basename(root) == "R") root <- dirname(root)
pf <- function(...) file.path(root, ...)

mode <- tolower(Sys.getenv("BLOODVTH_MODE", unset = "reproduce"))
if (!mode %in% c("export", "reproduce", "all")) {
  stop("BLOODVTH_MODE must be export, reproduce, or all.", call. = FALSE)
}

data_dir <- pf("data", "derived")
results_dir <- pf("results")
fig_dir <- file.path(results_dir, "figures")
table_dir <- file.path(results_dir, "tables")
qc_dir <- file.path(results_dir, "qc")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

endpoint_cols <- c(
  "bleeding_any", "mucocutaneous_bleeding", "gi_hemorrhage",
  "major_hemorrhage", "intracranial_hemorrhage",
  "thrombocytopenia_platelet_decreased", "arterial_thrombosis",
  "ischemic_stroke_mi", "thrombosis_any", "venous_thromboembolism",
  "pulmonary_embolism", "coagulopathy_test_abnormal"
)

endpoint_labels <- c(
  bleeding_any = "Bleeding",
  mucocutaneous_bleeding = "Mucocutaneous\nbleeding",
  gi_hemorrhage = "GI hemorrhage",
  major_hemorrhage = "Major hemorrhage",
  intracranial_hemorrhage = "Intracranial\nhemorrhage",
  thrombocytopenia_platelet_decreased = "Thrombocytopenia /\nplatelet decreased",
  arterial_thrombosis = "Arterial thrombosis",
  ischemic_stroke_mi = "Ischemic stroke / MI",
  thrombosis_any = "Thrombosis",
  venous_thromboembolism = "Venous\nthromboembolism",
  pulmonary_embolism = "Pulmonary embolism",
  coagulopathy_test_abnormal = "Coagulopathy /\ntest abnormality"
)

score_cols <- c(
  "hemo_expronly_platelet", "hemo_expronly_angiogenesis",
  "hemo_expronly_endothelial", "hemo_expronly_integrated_hemostasis",
  "hemo_expronly_myeloid_thromboinflammation"
)

score_labels <- c(
  hemo_expronly_platelet = "Platelet",
  hemo_expronly_angiogenesis = "Angiogenesis",
  hemo_expronly_endothelial = "Endothelial / vascular",
  hemo_expronly_integrated_hemostasis = "Integrated hemostasis",
  hemo_expronly_myeloid_thromboinflammation = "Myeloid /\nthromboinflammatory"
)

selected_endpoints <- c(
  "bleeding_any", "mucocutaneous_bleeding", "gi_hemorrhage",
  "major_hemorrhage", "thrombocytopenia_platelet_decreased",
  "arterial_thrombosis", "ischemic_stroke_mi", "thrombosis_any"
)

selected_heatmap_drugs <- toupper(c(
  "dasatinib", "bosutinib", "zanubrutinib", "nilotinib", "axitinib",
  "sorafenib", "sunitinib", "ruxolitinib", "nintedanib", "ibrutinib",
  "ponatinib", "lenvatinib"
))

nejm <- c(
  red = "#BC3C29FF", blue = "#0072B5FF", green = "#20854EFF",
  purple = "#7876B1FF", steel = "#6F99ADFF", orange = "#E18727FF"
)

# ---- General helpers --------------------------------------------------------------

read_any <- function(path) {
  if (!file.exists(path)) stop("Missing file: ", path, call. = FALSE)
  ext <- tolower(tools::file_ext(path))
  if (ext == "rds") return(as.data.table(readRDS(path)))
  fread(path, showProgress = FALSE)
}

env_path <- function(name, fallback = NA_character_, required = FALSE) {
  ans <- Sys.getenv(name, unset = "")
  if (!nzchar(ans)) ans <- fallback
  if (required && (is.na(ans) || !file.exists(ans))) {
    stop("Set ", name, " to an existing file.", call. = FALSE)
  }
  ans
}

pick_col <- function(candidates, nms, required = TRUE, role = "column") {
  idx <- match(tolower(candidates), tolower(nms), nomatch = 0L)
  idx <- idx[idx > 0L]
  if (length(idx)) return(nms[idx[1]])
  if (required) stop("Could not detect ", role, ". Available: ", paste(nms, collapse = ", "), call. = FALSE)
  NA_character_
}

norm_drug <- function(x) toupper(trimws(gsub("[^A-Za-z0-9]+", " ", as.character(x))))

truth01 <- function(x) {
  if (is.logical(x)) return(as.integer(replace(x, is.na(x), FALSE)))
  if (is.numeric(x) || is.integer(x)) return(as.integer(!is.na(x) & x != 0))
  z <- tolower(trimws(as.character(x)))
  as.integer(!is.na(z) & z %in% c("1", "true", "t", "yes", "y", "case", "event"))
}

clean_factor <- function(x) {
  z <- as.character(x)
  z[is.na(z) | !nzchar(trimws(z))] <- "Unknown"
  factor(z)
}

save_plot <- function(plot, stem, width, height, dpi = 600) {
  ggsave(file.path(fig_dir, paste0(stem, ".png")), plot, width = width, height = height,
         units = "in", dpi = dpi, bg = "white", limitsize = FALSE)
  ggsave(file.path(fig_dir, paste0(stem, ".tiff")), plot, width = width, height = height,
         units = "in", dpi = dpi, compression = "lzw", bg = "white", limitsize = FALSE)
  ggsave(file.path(fig_dir, paste0(stem, ".pdf")), plot, width = width, height = height,
         units = "in", device = grDevices::cairo_pdf, bg = "white", limitsize = FALSE)
}

theme_pub <- function(base_size = 16) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(
      plot.title = element_blank(), plot.subtitle = element_blank(),
      axis.title = element_text(size = base_size + 1, face = "bold", colour = "black"),
      axis.text = element_text(size = base_size, colour = "black"),
      legend.title = element_text(size = base_size, face = "bold", colour = "black"),
      legend.text = element_text(size = base_size, colour = "black"),
      panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
      plot.margin = margin(12, 18, 12, 12)
    )
}

# ---- Export public, grouped inputs ------------------------------------------------

export_inputs <- function() {
  cohort_file <- env_path("BLOODVTH_COHORT_FILE", required = TRUE)
  score_file <- env_path("BLOODVTH_SCORE_FILE", required = TRUE)
  pair_file <- env_path("BLOODVTH_PAIR_FILE", required = TRUE)
  prom_file <- env_path("BLOODVTH_PROMISCUITY_FILE")
  paec_e_file <- env_path("BLOODVTH_PAEC_ENRICHMENT_FILE")
  paec_s_file <- env_path("BLOODVTH_PAEC_SCORE_FILE")

  cohort <- read_any(cohort_file)
  drug_col <- pick_col(c("drug_key", "drug_name", "assigned_tki", "tki", "canonical_drug"), names(cohort), TRUE, "drug")
  class_col <- pick_col(c("drug_class", "drug_class_from_score", "drug_class_source", "class", "tki_class"), names(cohort), TRUE, "drug class")
  ind_col <- pick_col(c("broad_indication", "broad_indication_source", "indication_group"), names(cohort), TRUE, "indication")
  age_col <- pick_col(c("age_group", "age_group_source", "age_cat"), names(cohort), TRUE, "age group")
  sex_col <- pick_col(c("sex", "sex_source", "sex_group"), names(cohort), TRUE, "sex")
  cal_col <- pick_col(c("calendar_period"), names(cohort), TRUE, "calendar period")
  rep_col <- pick_col(c("reporter_type_model", "reporter_type"), names(cohort), TRUE, "reporter type")
  cty_col <- pick_col(c("report_country_model", "report_country"), names(cohort), TRUE, "country group")

  cohort[, drug_key_export := norm_drug(get(drug_col))]
  cohort[, drug_name_export := tolower(gsub(" +", "_", drug_key_export))]
  for (ep in endpoint_cols) {
    src <- if (ep %in% names(cohort)) ep else paste0("AE_", ep)
    if (!src %in% names(cohort)) stop("Missing endpoint column: ", ep, call. = FALSE)
    cohort[, (ep) := truth01(get(src))]
  }

  group_cols <- c("drug_key_export", "drug_name_export", class_col, ind_col, age_col,
                  sex_col, cal_col, rep_col, cty_col)
  grouped <- cohort[, c(list(n_reports = .N), lapply(.SD, sum, na.rm = TRUE)),
                    by = group_cols, .SDcols = endpoint_cols]
  setnames(grouped, group_cols,
           c("drug_key", "drug_name", "drug_class", "broad_indication", "age_group",
             "sex", "calendar_period", "reporter_type", "report_country"))
  fwrite(grouped, file.path(data_dir, "model_cells.csv.gz"), compress = "gzip")

  scores <- read_any(score_file)
  sdcol <- pick_col(c("drug_key", "drug_name", "assigned_tki", "tki", "canonical_drug"), names(scores), TRUE, "score drug")
  scores[, drug_key := norm_drug(get(sdcol))]
  if (all(c("score_column", "score_value") %in% names(scores))) {
    scores <- dcast(scores, drug_key ~ score_column, value.var = "score_value")
  }
  absent <- setdiff(score_cols, names(scores))
  if (length(absent)) stop("Score file lacks: ", paste(absent, collapse = ", "), call. = FALSE)
  scores <- unique(scores[, c("drug_key", score_cols), with = FALSE], by = "drug_key")
  fwrite(scores, file.path(data_dir, "drug_annotations.csv"))

  pairs <- read_any(pair_file)
  if (!all(c("endpoint", "score_column") %in% names(pairs))) stop("Pair file requires endpoint and score_column.")
  pairs <- unique(pairs[, .(endpoint, score_column)])
  if (nrow(pairs) != 18L) warning("Expected 18 prespecified pairs; exported ", nrow(pairs), ".")
  fwrite(pairs, file.path(data_dir, "prespecified_endpoint_annotation_pairs.csv"))

  optional_copy <- function(src, dest) {
    if (!is.na(src) && file.exists(src)) file.copy(src, file.path(data_dir, dest), overwrite = TRUE)
  }
  optional_copy(prom_file, "drug_kinome_promiscuity.csv")
  optional_copy(paec_e_file, "paec_enrichment.csv")
  optional_copy(paec_s_file, "paec_drug_score_models.csv")

  qc <- data.table(
    item = c("report_rows_before_grouping", "grouped_cells", "drugs", "drug_classes", "endpoints", "prespecified_pairs"),
    value = c(nrow(cohort), nrow(grouped), uniqueN(grouped$drug_key), uniqueN(grouped$drug_class),
              length(endpoint_cols), nrow(pairs))
  )
  fwrite(qc, file.path(qc_dir, "export_QC.csv"))
  message("Public grouped inputs written to: ", data_dir)
}

# ---- Reproduce analyses -----------------------------------------------------------

extract_cr2 <- function(fit, cluster, term = "score_z") {
  V <- clubSandwich::vcovCR(fit, cluster = cluster, type = "CR2")
  ct <- as.data.table(clubSandwich::coef_test(fit, vcov = V, test = "Satterthwaite"), keep.rownames = "term")
  row <- ct[get("term") == term]
  if (!nrow(row)) stop("Coefficient not found: ", term)
  val <- function(opts) {
    nm <- opts[opts %in% names(row)][1]
    if (is.na(nm)) NA_real_ else as.numeric(row[[nm]][1])
  }
  beta <- val(c("beta", "Coef", "Estimate"))
  se <- val(c("SE", "Std. Error", "std_error"))
  df <- val(c("df_Satt", "df", "d.f."))
  p <- val(c("p_Satt", "p-val (Satt)", "p_value", "p-val"))
  crit <- if (is.finite(df)) qt(.975, df) else qnorm(.975)
  list(beta = beta, se = se, df = df, p = p,
       OR = exp(beta), lo = exp(beta - crit * se), hi = exp(beta + crit * se))
}

fit_cr2 <- function(cells, endpoint, score, covars, label,
                    left_out_class = NA_character_, left_out_drug = NA_character_,
                    restricted_class = NA_character_, score_variable = score,
                    min_drugs = 5L, min_events = 10L) {
  x <- copy(cells)
  if (!all(c(endpoint, score_variable, "drug_key", "n_reports", covars) %in% names(x))) return(NULL)
  x[, n_events := as.numeric(get(endpoint))]
  x[, score_raw := as.numeric(get(score_variable))]
  x <- x[is.finite(score_raw)]
  if (sum(x$n_events) < min_events || uniqueN(x$drug_key) < min_drugs || uniqueN(x$score_raw) < 3L) return(NULL)

  # Report-weighted standardization exactly matches standardizing the drug-level
  # value after assigning it to all retained report rows.
  sw <- unique(x[, .(drug_key, score_raw)])
  dw <- x[, .(report_weight = sum(n_reports)), by = drug_key]
  sw <- merge(sw, dw, by = "drug_key")
  mu <- weighted.mean(sw$score_raw, sw$report_weight)
  n <- sum(sw$report_weight)
  sdev <- sqrt(sum(sw$report_weight * (sw$score_raw - mu)^2) / (n - 1))
  x[, score_z := (score_raw - mu) / sdev]
  x[, n_nonevents := n_reports - n_events]
  for (v in covars) x[, (v) := clean_factor(get(v))]
  usable <- covars[vapply(covars, function(v) uniqueN(x[[v]]) >= 2L, logical(1))]
  group_vars <- unique(c("drug_key", "score_z", usable))
  g <- x[, .(n_events = sum(n_events), n_nonevents = sum(n_nonevents), n_reports = sum(n_reports)), by = group_vars]
  form <- as.formula(paste("cbind(n_events, n_nonevents) ~", paste(c("score_z", usable), collapse = " + ")))
  warns <- character()
  fit <- withCallingHandlers(tryCatch(glm(form, binomial(), data = g), error = identity),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  if (inherits(fit, "error")) return(data.table(endpoint = endpoint, score_column = score,
    model_label = label, model_error = fit$message))
  ans <- tryCatch(extract_cr2(fit, g$drug_key), error = identity)
  if (inherits(ans, "error")) return(data.table(endpoint = endpoint, score_column = score,
    model_label = label, model_error = ans$message))
  data.table(
    endpoint = endpoint, score_column = score, score_variable = score_variable,
    model_label = label, left_out_class = left_out_class, left_out_drug = left_out_drug,
    restricted_class = restricted_class, estimate = ans$beta, std_error_CR2 = ans$se,
    df_Satterthwaite = ans$df, p_value_CR2 = ans$p, OR = ans$OR,
    OR025 = ans$lo, OR975 = ans$hi, n_cells = nrow(g),
    n_reports = sum(g$n_reports), n_events = sum(g$n_events),
    n_drugs = uniqueN(g$drug_key), n_clusters = uniqueN(g$drug_key),
    report_weighted_SD = sdev, formula = paste(deparse(form), collapse = " "),
    inference = "CR2 bias-reduced linearization; Satterthwaite df",
    model_warning = if (length(warns)) paste(unique(warns), collapse = " | ") else NA_character_,
    model_error = NA_character_
  )
}

run_pairs <- function(cells, pairs, covars, label, ...) {
  rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
    fit_cr2(cells, pairs$endpoint[i], pairs$score_column[i], covars, label, ...)
  }), fill = TRUE)
}

compute_ror <- function(cells) {
  drug_counts <- cells[, c(list(n_reports = sum(n_reports)), lapply(.SD, sum)),
                       by = .(drug_key, drug_name, drug_class), .SDcols = endpoint_cols]
  totals <- drug_counts[, c(list(n_reports_total = sum(n_reports)), lapply(.SD, sum)), .SDcols = endpoint_cols]
  rows <- vector("list", nrow(drug_counts) * length(endpoint_cols)); k <- 0L
  for (i in seq_len(nrow(drug_counts))) for (ep in endpoint_cols) {
    k <- k + 1L
    a <- as.numeric(drug_counts[[ep]][i]); b <- drug_counts$n_reports[i] - a
    c_ <- as.numeric(totals[[ep]]) - a; d <- totals$n_reports_total - drug_counts$n_reports[i] - c_
    corrected <- any(c(a, b, c_, d) == 0)
    aa <- a + if (corrected) .5 else 0; bb <- b + if (corrected) .5 else 0
    cc <- c_ + if (corrected) .5 else 0; dd <- d + if (corrected) .5 else 0
    ror <- (aa * dd) / (bb * cc); se <- sqrt(1/aa + 1/bb + 1/cc + 1/dd)
    exact <- tryCatch(fisher.test(matrix(c(a,b,c_,d), 2, byrow = TRUE), conf.int = TRUE), error = identity)
    rows[[k]] <- data.table(
      drug_key = drug_counts$drug_key[i], drug_name = drug_counts$drug_name[i],
      drug_class = drug_counts$drug_class[i], endpoint = ep, reports = a,
      total_drug_reports = drug_counts$n_reports[i], a = a, b = b, c = c_, d = d,
      ROR = ror, ROR025 = exp(log(ror) - 1.96*se), ROR975 = exp(log(ror) + 1.96*se),
      continuity_correction = corrected,
      exact_OR = if (inherits(exact, "error")) NA_real_ else unname(exact$estimate),
      exact_OR025 = if (inherits(exact, "error")) NA_real_ else exact$conf.int[1],
      exact_OR975 = if (inherits(exact, "error")) NA_real_ else exact$conf.int[2],
      exact_p = if (inherits(exact, "error")) NA_real_ else exact$p.value
    )
  }
  out <- rbindlist(rows)
  out[, strict_high_signal := reports >= 3 & ROR025 > 1]
  out
}

make_main_figures <- function(ror, models, paec_e = NULL, paec_s = NULL) {
  # Figure 1
  burden <- ror[, .(reports = sum(reports), strict_drugs = sum(strict_high_signal)), by = endpoint]
  burden <- burden[endpoint %chin% selected_endpoints]
  burden[, endpoint_label := factor(endpoint_labels[endpoint], levels = rev(endpoint_labels[selected_endpoints]))]
  p1a <- ggplot(burden, aes(reports, endpoint_label)) + geom_col(fill = nejm["red"], width = .72) +
    labs(x = "Reports", y = NULL) + scale_x_continuous(labels = comma) + theme_pub(16)
  p1b <- ggplot(burden, aes(strict_drugs, endpoint_label)) + geom_col(fill = nejm["blue"], width = .72) +
    labs(x = "Strict high-signal drugs", y = NULL) + scale_x_continuous(breaks = pretty_breaks()) + theme_pub(16)
  p1 <- (p1a + labs(tag = "A")) | (p1b + labs(tag = "B"))
  p1 <- p1 & theme(plot.tag = element_text(size = 28, face = "bold", colour = "black"))
  save_plot(p1, "Figure1_endpoint_burden_and_strict_signals", 15, 7.5)

  # Figure 2
  hm <- ror[endpoint %chin% selected_endpoints & drug_key %chin% selected_heatmap_drugs]
  hm[, endpoint_label := factor(endpoint_labels[endpoint], levels = rev(endpoint_labels[selected_endpoints]))]
  hm[, drug_label := factor(tools::toTitleCase(tolower(drug_key)),
                            levels = tools::toTitleCase(tolower(selected_heatmap_drugs)))]
  hm[, log2_ROR := pmax(-2, pmin(2, log2(ROR)))]
  p2 <- ggplot(hm, aes(drug_label, endpoint_label, fill = log2_ROR)) +
    geom_tile(colour = "white", linewidth = .45) +
    geom_point(data = hm[strict_high_signal == TRUE], shape = 16, size = 1.8, colour = "black") +
    scale_fill_gradient2(low = nejm["blue"], mid = "white", high = nejm["red"], midpoint = 0,
                         limits = c(-2,2), name = expression(log[2](ROR))) +
    labs(x = NULL, y = NULL) + theme_pub(15) +
    theme(axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1), panel.grid = element_blank())
  save_plot(p2, "Figure2_drug_centered_signal_heatmap", 13.5, 8.5)

  # Figure 3
  sentinel <- c("bleeding_any", "major_hemorrhage", "arterial_thrombosis", "ischemic_stroke_mi")
  f3 <- ror[endpoint %chin% sentinel & strict_high_signal == TRUE]
  setorder(f3, endpoint, -ROR)
  f3 <- f3[, head(.SD, 6L), by = endpoint]
  f3[, drug_label := tools::toTitleCase(tolower(drug_key))]
  f3[, endpoint_label := factor(endpoint_labels[endpoint], levels = endpoint_labels[sentinel])]
  p3 <- ggplot(f3, aes(ROR, reorder(drug_label, ROR), colour = drug_class)) +
    geom_segment(aes(x = 1, xend = ROR, yend = reorder(drug_label, ROR)), linewidth = 1.0) +
    geom_point(size = 3.8) + facet_wrap(~endpoint_label, scales = "free_y", ncol = 2) +
    geom_vline(xintercept = 1, linetype = "dashed") + labs(x = "Reporting odds ratio", y = NULL, colour = "Drug class") +
    theme_pub(15) + theme(strip.text = element_text(size = 16, face = "bold", colour = "black"), legend.position = "bottom")
  save_plot(p3, "Figure3_sentinel_high_signal_drugs", 14, 11)

  # Figure 4
  f4 <- models[model_label %chin% c("primary_no_class_CR2", "primary_class_adjusted_CR2") &
                 is.finite(OR) & is.finite(OR025) & is.finite(OR975)]
  f4[, endpoint_display := endpoint_labels[endpoint]]
  f4[, score_display := score_labels[score_column]]
  f4[, pair_display := paste0(endpoint_display, "  |  ", score_display)]
  f4[, model_display := factor(model_label,
    levels = c("primary_no_class_CR2", "primary_class_adjusted_CR2"),
    labels = c("Without class adjustment", "Drug-class adjusted"))]
  bleed <- c("bleeding_any", "mucocutaneous_bleeding", "gi_hemorrhage", "major_hemorrhage",
             "intracranial_hemorrhage", "thrombocytopenia_platelet_decreased", "coagulopathy_test_abnormal")
  f4[, pane := ifelse(endpoint %chin% bleed, "A", "B")]
  make4 <- function(d, tag) {
    lev <- unique(d[model_label == "primary_class_adjusted_CR2", pair_display])
    d[, pair_display := factor(pair_display, levels = rev(lev))]
    ggplot(d, aes(OR, pair_display, colour = model_display)) +
      geom_vline(xintercept = 1, linetype = "dashed", colour = "black") +
      geom_errorbar(aes(xmin = OR025, xmax = OR975), orientation = "y",
                    position = position_dodge(.58), width = .18, linewidth = 1) +
      geom_point(position = position_dodge(.58), size = 3.8) +
      scale_colour_manual(values = c(nejm["steel"], nejm["red"])) +
      labs(x = "Odds ratio per 1 report-weighted SD increase\n(drug-clustered 95% CI)",
           y = NULL, colour = NULL, tag = tag) + theme_pub(16) +
      theme(axis.text.y = element_text(size = 16), legend.position = "bottom",
            plot.tag = element_text(size = 28, face = "bold", colour = "black"))
  }
  p4 <- make4(f4[pane == "A"], "A") / make4(f4[pane == "B"], "B")
  save_plot(p4, "Figure4_clustered_expression_score_models", 13.5, 15)

  # Figure 5, when the two compact source tables are deposited.
  if (!is.null(paec_e) && !is.null(paec_s)) {
    bhcol <- c("fisher_p_BH_recomputed_endpoint_by_threshold_family", "fisher_p_BH_all", "fisher_p_BH")
    bhcol <- bhcol[bhcol %in% names(paec_e)][1]
    if (is.na(bhcol)) paec_e[, fisher_p_BH_display := p.adjust(fisher_p, "BH")]
    else paec_e[, fisher_p_BH_display := as.numeric(get(bhcol))]
    eps <- c("major_hemorrhage", "thrombosis_any", "ischemic_stroke_mi", "arterial_thrombosis")
    a <- paec_e[endpoint %chin% eps & top_n == 50]
    b <- paec_s[endpoint %chin% eps]
    a[, endpoint_display := factor(endpoint_labels[endpoint], levels = endpoint_labels[eps])]
    b[, endpoint_display := factor(endpoint_labels[endpoint], levels = endpoint_labels[eps])]
    a[, p_label := paste0("Nominal P=", format.pval(fisher_p, digits=2, eps=.001),
                          "\nBH P=", format.pval(fisher_p_BH_display, digits=2, eps=.001))]
    p5a <- ggplot(a, aes(fisher_OR, endpoint_display)) + geom_vline(xintercept=1, linetype="dashed") +
      geom_point(size=4, colour=nejm["green"]) + geom_text(aes(label=p_label), hjust=0, nudge_y=-.22, size=4.2) +
      scale_x_continuous(expand=expansion(mult=c(.05,.35))) +
      labs(x="PAEC-network enrichment OR\n(top 50 contributors)", y=NULL, tag="A") + theme_pub(16)
    p5b <- ggplot(b, aes(OR, endpoint_display)) + geom_vline(xintercept=1, linetype="dashed") +
      geom_errorbar(aes(xmin=OR025, xmax=OR975), orientation="y", width=.18, colour=nejm["purple"]) +
      geom_point(size=4, colour=nejm["purple"]) +
      labs(x="Odds ratio for strict high-signal status\n(exploratory PAEC-network score)", y=NULL, tag="B") + theme_pub(16)
    p5 <- p5a | p5b
    p5 <- p5 & theme(plot.tag=element_text(size=28, face="bold", colour="black"))
    save_plot(p5, "Figure5_PAEC_exploratory_annotation", 17.5, 7)
  }
}

reproduce <- function() {
  cells <- fread(file.path(data_dir, "model_cells.csv.gz"), showProgress = FALSE)
  scores <- fread(file.path(data_dir, "drug_annotations.csv"), showProgress = FALSE)
  pairs <- fread(file.path(data_dir, "prespecified_endpoint_annotation_pairs.csv"), showProgress = FALSE)
  required_cells <- c("drug_key", "drug_name", "drug_class", "broad_indication", "age_group", "sex",
                      "calendar_period", "reporter_type", "report_country", "n_reports", endpoint_cols)
  missing <- setdiff(required_cells, names(cells))
  if (length(missing)) stop("model_cells.csv.gz lacks: ", paste(missing, collapse=", "), call.=FALSE)
  if (nrow(pairs) != 18L) warning("Expected 18 endpoint-annotation pairs; found ", nrow(pairs), ".")
  if (!all(score_cols %in% names(scores))) stop("drug_annotations.csv lacks required annotations.")
  cells <- merge(cells, scores, by="drug_key", all.x=TRUE, sort=FALSE)

  ror <- compute_ror(cells)
  fwrite(ror, file.path(table_dir, "drug_endpoint_ROR_and_exact_sensitivity.csv"))
  fwrite(ror[, .(endpoint, reports=sum(reports), strict_high_signal_drugs=sum(strict_high_signal)), by=endpoint],
         file.path(table_dir, "endpoint_counts_and_strict_signals.csv"))

  base_cov <- c("broad_indication", "age_group", "sex")
  class_cov <- c("drug_class", base_cov)
  specs <- list(
    primary_no_class_CR2 = base_cov,
    primary_class_adjusted_CR2 = class_cov,
    class_calendar_adjusted_CR2 = c(class_cov, "calendar_period"),
    class_calendar_reporter_adjusted_CR2 = c(class_cov, "calendar_period", "reporter_type"),
    class_calendar_country_adjusted_CR2 = c(class_cov, "calendar_period", "report_country"),
    class_calendar_reporter_country_adjusted_CR2 = c(class_cov, "calendar_period", "reporter_type", "report_country")
  )
  model_list <- lapply(names(specs), function(nm) run_pairs(cells, pairs, specs[[nm]], nm))
  models <- rbindlist(model_list, fill=TRUE)
  models[, p_BH_18_clustered_tests := p.adjust(p_value_CR2, "BH"), by=model_label]
  models[, multiplicity_family_n := .N, by=model_label]
  fwrite(models, file.path(table_dir, "CR2_clustered_models_all_adjustments.csv"))

  # Leave-one-class-out and homogeneous-class analyses.
  classes <- sort(unique(cells$drug_class))
  loco <- rbindlist(lapply(classes, function(cl) {
    ans <- run_pairs(cells[drug_class != cl], pairs, class_cov, paste0("LOCO_CR2: ", cl), left_out_class=cl)
    if (nrow(ans)) ans[, p_BH_18_clustered_tests := p.adjust(p_value_CR2, "BH")]
    ans
  }), fill=TRUE)
  fwrite(loco, file.path(table_dir, "leave_one_class_out_CR2.csv"))

  eligible <- cells[, .(n_drugs=uniqueN(drug_key), n_reports=sum(n_reports)), by=drug_class][n_drugs>=3 & n_reports>=500]
  homogeneous <- rbindlist(lapply(eligible$drug_class, function(cl) {
    ans <- run_pairs(cells[drug_class == cl], pairs, base_cov, paste0("homogeneous_class_CR2: ", cl),
                     restricted_class=cl, min_drugs=3L)
    if (nrow(ans)) ans[, p_BH_18_clustered_tests := p.adjust(p_value_CR2, "BH")]
    ans
  }), fill=TRUE)
  fwrite(eligible, file.path(table_dir, "homogeneous_class_eligibility.csv"))
  fwrite(homogeneous, file.path(table_dir, "homogeneous_class_CR2.csv"))

  named <- c("IBRUTINIB", "PONATINIB", "NILOTINIB")
  lodo <- rbindlist(lapply(named, function(dr) {
    ans <- run_pairs(cells[drug_key != dr], pairs, class_cov, paste0("named_LODO_CR2: ", dr), left_out_drug=dr)
    if (nrow(ans)) ans[, p_BH_18_clustered_tests := p.adjust(p_value_CR2, "BH")]
    ans
  }), fill=TRUE)
  fwrite(lodo, file.path(table_dir, "named_leave_one_drug_out_CR2.csv"))

  # Collinearity, PCA, and residualized scores.
  ds <- unique(scores[, c("drug_key", score_cols), with=FALSE])
  cor_mat <- cor(ds[, ..score_cols], use="pairwise.complete.obs")
  fwrite(as.data.table(cor_mat, keep.rownames="score_column"), file.path(table_dir, "score_correlation_matrix.csv"))
  complete <- complete.cases(ds[, ..score_cols])
  if (sum(complete)>=3) {
    pca <- prcomp(ds[complete, ..score_cols], center=TRUE, scale.=TRUE)
    pv <- pca$sdev^2/sum(pca$sdev^2)
    fwrite(data.table(component=paste0("PC",seq_along(pv)), variance_explained=pv,
                      cumulative_variance=cumsum(pv)), file.path(table_dir,"score_PCA_variance.csv"))
  }

  prom_path <- file.path(data_dir, "drug_kinome_promiscuity.csv")
  if (file.exists(prom_path)) {
    prom <- fread(prom_path, showProgress=FALSE)
    pd <- pick_col(c("drug_key","drug_name","assigned_tki","tki"), names(prom), TRUE, "promiscuity drug")
    pm <- pick_col(c("mean_inhibition","mean_kinome_inhibition","kinome_mean_inhibition"), names(prom), TRUE, "mean inhibition")
    prom[, drug_key := norm_drug(get(pd))]
    prom <- unique(prom[, .(drug_key, mean_inhibition=as.numeric(get(pm)))])
    ds2 <- merge(ds, prom, by="drug_key", all.x=TRUE)
    diag <- list(); resmap <- data.table(drug_key=ds2$drug_key)
    for (sc in score_cols) {
      d <- ds2[is.finite(get(sc)) & is.finite(mean_inhibition)]
      rr <- cor(d[[sc]], d$mean_inhibition)
      fit <- lm(d[[sc]] ~ d$mean_inhibition)
      nm <- paste0(sc,"__resid_mean_inhibition")
      temp <- data.table(drug_key=d$drug_key, value=residuals(fit)); setnames(temp,"value",nm)
      resmap <- merge(resmap,temp,by="drug_key",all.x=TRUE)
      diag[[sc]] <- data.table(score_column=sc,n_drugs=nrow(d),correlation_with_mean_inhibition=rr,
                               VIF_score_and_mean_inhibition=1/(1-rr^2))
    }
    fwrite(rbindlist(diag), file.path(table_dir,"collinearity_diagnostics.csv"))
    cells_r <- merge(cells,resmap,by="drug_key",all.x=TRUE)
    resid <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) fit_cr2(
      cells_r,pairs$endpoint[i],pairs$score_column[i],class_cov,
      "post_hoc_residualized_on_mean_inhibition_CR2",
      score_variable=paste0(pairs$score_column[i],"__resid_mean_inhibition"))),fill=TRUE)
    resid[, p_BH_18_clustered_tests := p.adjust(p_value_CR2,"BH")]
    fwrite(resid,file.path(table_dir,"residualized_score_CR2.csv"))
  }

  paec_e <- paec_s <- NULL
  pe <- file.path(data_dir,"paec_enrichment.csv"); ps <- file.path(data_dir,"paec_drug_score_models.csv")
  if (file.exists(pe)) {
    paec_e <- fread(pe,showProgress=FALSE)
    if ("fisher_p" %in% names(paec_e)) {
      paec_e[, fisher_p_BH_recomputed_endpoint_by_threshold_family := p.adjust(fisher_p,"BH")]
      paec_e[, multiplicity_family_n := .N]
      fwrite(paec_e,file.path(table_dir,"PAEC_enrichment_multiplicity_adjusted.csv"))
    }
  }
  if (file.exists(ps)) paec_s <- fread(ps,showProgress=FALSE)

  make_main_figures(ror,models,paec_e,paec_s)
  capture.output(sessionInfo(), file=file.path(qc_dir,"sessionInfo.txt"))
  fwrite(data.table(item=c("grouped_cells","reports","drugs","classes","pairs"),
                    value=c(nrow(cells),sum(cells$n_reports),uniqueN(cells$drug_key),
                            uniqueN(cells$drug_class),nrow(pairs))),
         file.path(qc_dir,"reproduction_QC.csv"))
  message("Reproduction complete. Results: ", results_dir)
}

if (mode %in% c("export","all")) export_inputs()
if (mode %in% c("reproduce","all")) reproduce()

