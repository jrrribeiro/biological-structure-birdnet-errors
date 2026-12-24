# Reproduce the Caatinga BirdNET manuscript from the packaged observations.
# Usage: Rscript --vanilla complete_analysis.R [--check-inputs] [--rebuild-trees]
# Execute from the project directory. No prompts, downloads, or installations
# occur during analysis. Outputs are regenerated; data/ is never modified.
#
# Reading order follows Results 3.1–3.5. Supplementary analyses accompany the
# corresponding main analysis. All statistical formulas, seeds, bootstrap
# counts, and permutation counts retain the consolidated analysis settings.
# Manual labels and Raven selections are observations, not inferred outcomes.

CheckDependencies <- function() {
  # Fail before any calculation if a required analysis package is unavailable.
  packages <- c("data.table", "ggplot2", "patchwork", "cowplot", "scales",
                "ape", "betareg", "brglm2", "glmnet", "magick", "png",
                "survival")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Missing packages: ", paste(missing, collapse = ", "),
         ". Restore renv.lock before running the analysis.")
  }
  return(invisible(packages))
}

CheckInputs <- function() {
  # Verify every distributed input, including reference audio and raw trees.
  # The inventory excludes itself to avoid a self-referential checksum.
  manifest <- data.table::fread("data/INPUT_MANIFEST.csv")
  if (anyDuplicated(manifest$path) || any(!file.exists(manifest$path))) {
    stop("Input inventory contains duplicate or missing paths.")
  }
  observed <- unname(tools::md5sum(manifest$path))
  bad <- which(is.na(observed) | observed != manifest$md5)
  if (length(bad)) stop("Input checksum mismatch: ", paste(manifest$path[bad], collapse = ", "))
  return(invisible(nrow(manifest)))
}

CompareInput <- function(current, filename, key, tolerance = 1e-10) {
  # Compare derived values with the archived analytical snapshot, aligned by key.
  archived <- data.table::fread(filename)
  if (anyDuplicated(current[[key]]) || anyDuplicated(archived[[key]]) ||
      !setequal(current[[key]], archived[[key]])) {
    stop("Identifier mismatch in reconstructed input: ", filename)
  }
  archived <- archived[match(current[[key]], archived[[key]])]
  columns <- intersect(names(current), names(archived))
  numeric_columns <- columns[vapply(current[, ..columns], is.numeric, logical(1))]
  differences <- vapply(numeric_columns, function(column) {
    x <- current[[column]]
    y <- archived[[column]]
    if (!identical(is.na(x), is.na(y))) stop("Missing-value mismatch: ", column)
    return(if (all(is.na(x))) 0 else max(abs(x - y), na.rm = TRUE))
  }, numeric(1))
  if (any(!is.finite(differences)) || any(differences > tolerance)) {
    stop("Reconstructed values differ from the analytical snapshot: ", filename)
  }
  return(data.table::data.table(input = basename(filename), rows = nrow(current),
                               maximum_absolute_difference = max(c(0, differences))))
}

PrepareInputs <- function() {
  # Rebuild compact detection metadata and Raven species profiles from primary
  # measurements. Archived derived tables serve only as independent checks.
  dir.create("outputs/derived_inputs", recursive = TRUE, showWarnings = FALSE)
  input_audits <- list()
  full <- data.table::fread("data/01_validation/birdnet_detections_original.csv",
    select = c("detection_key", "detection_scientific_name", "detection_confidence",
               "source_locality", "source_point", "source_date_folder", "source_source_file"))
  data.table::setnames(full, "detection_scientific_name", "predicted_species")
  stopifnot(nrow(full) == 146561L, !anyDuplicated(full$detection_key))
  input_audits[[1]] <- CompareInput(full, "data/01_validation/birdnet_full_output_clean.csv", "detection_key")
  data.table::fwrite(full, "outputs/derived_inputs/birdnet_full_output_clean.csv")

  validation <- data.table::fread("data/01_validation/birdnet_validation_clean.csv")
  stopifnot(nrow(validation) == 8351L, !anyDuplicated(validation$detection_key),
            all(validation$detection_key %in% full$detection_key),
            all(validation$error_class %in% c("TP", "FP_TC", "FP_EN", "UNCERTAIN")))
  matched <- full[match(validation$detection_key, full$detection_key)]
  stopifnot(identical(validation$predicted_species, matched$predicted_species),
            max(abs(validation$detection_confidence - matched$detection_confidence)) <= 5.1e-10)
  expected_error <- ifelse(validation$validation_status == "positive", "TP",
    ifelse(validation$validation_status == "uncertain", "UNCERTAIN",
      ifelse(!is.na(validation$corrected_species) & nzchar(validation$corrected_species) & tolower(trimws(validation$corrected_species)) != "noise", "FP_TC", "FP_EN")))
  if (!identical(expected_error, validation$error_class)) {
    stop("Expert labels and standardized error classes disagree.")
  }

  column_map <- c(
  "Selection" = "selection_id", "View" = "view", "Channel" = "channel",
  "Begin Time (s)" = "begin_time_s", "End Time (s)" = "end_time_s",
  "Delta Time (s)" = "duration_s", "Center Time (s)" = "center_time_s",
  "Peak Time (s)" = "peak_time_s", "Dur 50% (s)" = "duration_50_percent_s",
  "Dur 90% (s)" = "duration_90_percent_s", "Time 5% (s)" = "time_5_percent_s",
  "Time 25% (s)" = "time_25_percent_s", "Time 75% (s)" = "time_75_percent_s",
  "Time 95% (s)" = "time_95_percent_s", "Low Freq (Hz)" = "f_min_hz",
  "High Freq (Hz)" = "f_max_hz", "Delta Freq (Hz)" = "bandwidth_hz",
  "Center Freq (Hz)" = "center_frequency_hz", "Peak Freq (Hz)" = "peak_frequency_hz",
  "BW 50% (Hz)" = "bandwidth_50_percent_hz", "BW 90% (Hz)" = "bandwidth_90_percent_hz",
  "Freq 5% (Hz)" = "frequency_5_percent_hz", "Freq 25% (Hz)" = "frequency_25_percent_hz",
  "Freq 75% (Hz)" = "frequency_75_percent_hz", "Freq 95% (Hz)" = "frequency_95_percent_hz",
  "Min Entropy (bits)" = "min_entropy_bits", "Avg Entropy (bits)" = "average_entropy_bits",
  "Max Entropy (bits)" = "max_entropy_bits", "Agg Entropy (bits)" = "aggregate_entropy_bits",
  "SNR NIST Quick (dB)" = "snr_nist_quick_db", "Energy (dB FS)" = "energy_db_fs",
  "Inband Power (dB FS)" = "inband_power_db_fs",
  "Avg Power Density (dB FS/Hz)" = "average_power_density_db_fs_hz",
  "Peak Power Density (dB FS/Hz)" = "peak_power_density_db_fs_hz", "Notes" = "n_notes"
)
  files <- list.files("data/02_acoustic/reference_recordings",
                      pattern = "\\.Table\\.1\\.selections\\.txt$", full.names = TRUE)
  box <- data.table::rbindlist(lapply(files, function(path) {
    x <- data.table::fread(path, sep = "\t", encoding = "UTF-8")
    if (nrow(x) != 1L || !all(names(column_map) %in% names(x))) stop("Invalid Raven table: ", path)
    data.table::setnames(x, names(column_map), unname(column_map))
    id <- sub("\\.Table\\.1\\.selections\\.txt$", "", basename(path))
    source_taxon <- sub("__.*$", "", id)
    slug <- paste(strsplit(source_taxon, "-", fixed = TRUE)[[1]][1:2], collapse = "-")
    x[, `:=`(recording_id = id, source_taxon_slug = source_taxon,
             species_slug = slug, scientific_name = gsub("-", " ", slug, fixed = TRUE),
             raven_table_file = path, note_rate_hz = n_notes / duration_s)]
    return(x)
  }))
  data.table::setorder(box, species_slug, recording_id)
  stopifnot(nrow(box) == 483L, all(box$duration_s > 0), all(box$n_notes >= 1))
  input_audits[[2]] <- CompareInput(box,
    "data/02_acoustic/consolidated_raven_tables/raven_measurements_box_level.csv", "recording_id")
  data.table::fwrite(box, "outputs/derived_inputs/raven_measurements_box_level.csv")
  non_traits <- c("selection_id", "channel", "begin_time_s", "end_time_s",
                  "center_time_s", "peak_time_s", "time_5_percent_s", "time_25_percent_s",
                  "time_75_percent_s", "time_95_percent_s")
  traits <- setdiff(names(box)[vapply(box, is.numeric, logical(1))], non_traits)
  means <- box[, c(list(n_recordings = .N), lapply(.SD, mean, na.rm = TRUE)),
               by = c("species_slug", "scientific_name"), .SDcols = traits]
  data.table::setnames(means, traits, paste0("mean_", traits))
  input_audits[[3]] <- CompareInput(means,
    "data/02_acoustic/consolidated_raven_tables/raven_traits_species_means.csv", "species_slug")
  data.table::fwrite(means, "outputs/derived_inputs/raven_traits_species_means.csv")
  direct <- unique(validation[error_class == "TP", predicted_species_slug])
  confirmed <- sort(unique(c(direct, validation[error_class == "FP_TC", actual_species_slug])))
  identity <- data.table::data.table(confirmed_species_slug = confirmed,
    confirmation_route = ifelse(confirmed %in% direct,
      ifelse(confirmed %in% validation[error_class == "FP_TC", actual_species_slug],
        "direct_true_positive; taxonomic_correction", "direct_true_positive"), "taxonomic_correction"))
  means[, `:=`(source_trait_species_slug = species_slug, source_trait_scientific_name = scientific_name)]
  means[species_slug == "stigmatura-bahiae", `:=`(species_slug = "stigmatura-napensis", scientific_name = "stigmatura napensis")]
  linked <- merge(identity, means, by.x = "confirmed_species_slug", by.y = "species_slug", all.x = TRUE)
  linked[, trait_profile_available := !is.na(n_recordings)]
  stopifnot(nrow(linked) == 167L, all(linked$trait_profile_available))
  input_audits[[4]] <- CompareInput(linked,
    "data/02_acoustic/consolidated_raven_tables/vocal_traits_species_means_confirmed_validation.csv", "confirmed_species_slug")
  data.table::fwrite(linked, "outputs/derived_inputs/vocal_traits_species_means_confirmed_validation.csv")

  # Reconstruct and check both sets of unit-length Perch centroids. The Python
  # program separately documents how clip embeddings are inferred from audio.
  features <- sprintf("perch_%04d", seq_len(1280L))
  for (dataset in c("primary", "extra")) {
    prefix <- if (dataset == "primary") "data/02_acoustic/perch_embeddings/" else "data/02_acoustic/no_tp_external_sensitivity/"
    names <- if (dataset == "primary") c("perch_clip_manifest.csv", "perch_clip_embeddings.csv", "perch_species_embedding_profiles.csv") else c("no_tp_external_recording_manifest.csv", "no_tp_external_perch_clip_embeddings.csv", "no_tp_external_perch_species_profiles.csv")
    manifest <- data.table::fread(paste0(prefix, names[1]))
    clips <- data.table::fread(paste0(prefix, names[2]))
    stopifnot(identical(names(clips), c("clip_name", features)),
              !anyDuplicated(clips$clip_name), setequal(clips$clip_name, manifest$clip_name))
    values <- as.matrix(clips[, ..features])
    stopifnot(all(is.finite(values)), all(abs(sqrt(rowSums(values^2)) - 1) < 1e-5))
    joined <- merge(manifest[, .(clip_name, species_slug)], clips, by = "clip_name")
    profiles <- joined[, lapply(.SD, mean), by = species_slug, .SDcols = features]
    m <- as.matrix(profiles[, ..features])
    profiles[, (features) := data.table::as.data.table(m / sqrt(rowSums(m^2)))]
    input_audits[[length(input_audits) + 1L]] <- CompareInput(profiles, paste0(prefix, names[3]), "species_slug")
    data.table::fwrite(profiles, paste0("outputs/derived_inputs/perch_", dataset, "_species_profiles.csv"))
  }
  data.table::fwrite(data.table::rbindlist(input_audits), "outputs/verification/input_reconstruction.csv")
  return(invisible(NULL))
}

RunAnalysis <- function() {
  # Each run uses an empty working directory. Input hashes and statistical
  # checkpoints are verified before a successful run is recorded.
  CheckDependencies()
  CheckInputs()
  dir.create("outputs/verification", recursive = TRUE, showWarnings = FALSE)
  PrepareInputs()

# Complete consolidated analysis workflow
# This single file contains the full executable code for every approved analysis section.


# 3.1 — Validation and confidence calibration ----
message("3.1 — Validation and confidence calibration")
# Approved supplementary analysis: finalized validation, CT90, and diagnostic analyses.
req <- c("data.table", "ggplot2", "patchwork", "cowplot", "scales")
miss <- req[!vapply(req, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) stop("Install: ", paste(miss, collapse = ", "))
library(data.table)
library(ggplot2)
library(patchwork)
library(cowplot)
library(scales)

root <- file.path("outputs/work/analysis", "_technical_workspace", "analysis_data")
dir.create(root, recursive = TRUE, showWarnings = FALSE)
input <- file.path("data", "01_validation", "birdnet_validation_clean.csv")
res <- file.path(root, "approved", "results")
figure_root <- file.path(root, "approved", "figures")
unlink(res, recursive = TRUE, force = TRUE)
unlink(figure_root, recursive = TRUE, force = TRUE)
dir.create(res, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_root, recursive = TRUE, showWarnings = FALSE)
v <- data.table::fread(input)
d <- v[
  error_class %chin% c("TP", "FP_EN", "FP_TC") & is.finite(detection_confidence) & detection_confidence >= .25 & detection_confidence <= 1,
  .(detection_key, predicted_species, detection_confidence, confidence_bin, y = as.integer(error_class == "TP"))
]

FitOne <- function(sp) {
  x <- d[predicted_species == sp]
  o <- data.table::data.table(predicted_species = sp, n_binary = nrow(x), n_tp = sum(x$y), n_fp = sum(!x$y), intercept = NA_real_, slope_confidence = NA_real_, ct90_raw = NA_real_, ct90 = NA_real_, ct90_status = NA_character_)
  if (!o$n_tp || !o$n_fp) {
    o[, ct90_status := "not_estimable_one_outcome"]
    return(o)
  }
  w <- character()
  m <- withCallingHandlers(tryCatch(stats::glm(y ~ detection_confidence, x, family = stats::binomial()), error = identity), warning = function(z) {
    w <<- c(w, conditionMessage(z))
    invokeRestart("muffleWarning")
  })
  if (inherits(m, "error")) {
    o[, ct90_status := paste0("fit_error: ", conditionMessage(m))]
    return(o)
  }
  b <- stats::coef(m)
  o[, `:=`(intercept = b[1], slope_confidence = b[2])]
  if (!is.finite(o$slope_confidence) || o$slope_confidence <= 0) {
    o[, ct90_status := "not_interpretable_nonpositive_slope"]
    return(o)
  }
  o[, ct90_raw := (stats::qlogis(.9) - intercept) / slope_confidence]
  if (!is.finite(o$ct90_raw)) {
    o[, ct90_status := "not_interpretable_nonfinite_ct90"]
  } else if (o$ct90_raw < .25) {
    o[, ct90_status := "ct90_below_sampled_range"]
  } else if (o$ct90_raw > 1) {
    o[, ct90_status := "ct90_above_1"]
  } else {
    o[, `:=`(ct90 = ct90_raw, ct90_status = if (length(w)) "estimable_with_glm_warning" else "estimable")]
  }
  o
}
ct <- data.table::rbindlist(lapply(sort(unique(d[y == 1, predicted_species])), FitOne))
ct[, category := data.table::fcase(ct90_status == "not_estimable_one_outcome", "TP only", ct90_status == "ct90_below_sampled_range", "CT90 < 0.25", ct90_status %chin% c("estimable", "estimable_with_glm_warning"), "CT90 estimable", ct90_status == "ct90_above_1", "CT90 > 1.00", default = "Non-positive slope")]
data.table::setorder(ct, category, predicted_species)

# Calibration figures are rendered as 14-panel composites by the editorial builder.
curve_category_order <- c("CT90 < 0.25", "CT90 estimable", "CT90 > 1.00", "Non-positive slope")
curve_index <- data.table::copy(ct[n_tp > 0 & n_fp > 0 & category %chin% curve_category_order])
curve_index[, category_rank := match(category, curve_category_order)]
# The in-range CT90 curves are presented from lowest to highest threshold;
# outside-range categories retain increasing numerical thresholds. Taxa with a
# non-positive slope are ordered alphabetically because CT90 is undefined.
curve_index[, ct90_sort := data.table::fifelse(
  category == "CT90 estimable", ct90_raw,
  data.table::fifelse(category %chin% c("CT90 < 0.25", "CT90 > 1.00"), ct90_raw, Inf)
)]
data.table::setorder(curve_index, category_rank, ct90_sort, predicted_species)
curve_index[, editorial_order := .I]
sp <- curve_index$predicted_species
man <- data.table::rbindlist(lapply(sp, function(s) {
  f <- paste0(gsub("[^a-z0-9]+", "_", tolower(s)), "_logistic_curve.png")
  ct[predicted_species == s, c("predicted_species", "n_binary", "n_tp", "n_fp", "slope_confidence", "ct90_raw", "ct90", "ct90_status", "category")][, file_name := f]
}))
man <- merge(curve_index[, .(predicted_species, editorial_order)], man, by = "predicted_species", all.y = TRUE, sort = FALSE)
data.table::setorder(man, editorial_order)
direct <- unique(v[error_class == "TP", predicted_species_slug])
only <- v[error_class == "FP_TC" & !(actual_species_slug %chin% direct), .(corrected_species = actual_species, corrected_species_slug = actual_species_slug, predicted_species, source_locality)][, .(n_taxonomic_correction_records = .N, predicted_as = paste(sort(unique(predicted_species)), collapse = "; "), confirmed_localities = paste(sort(unique(source_locality)), collapse = "; ")), by = .(corrected_species_slug, corrected_species)]
data.table::fwrite(ct, file.path(res, "ct90_by_species.csv"))
data.table::fwrite(man, file.path(res, "ct90_curve_manifest.csv"))
data.table::fwrite(ct[n_tp == 0 | n_fp == 0], file.path(res, "ct90_species_without_logistic_curve.csv"))
data.table::fwrite(only, file.path(res, "species_confirmed_only_by_taxonomic_correction.csv"))
data.table::fwrite(data.table::data.table(target_precision = .9, minimum_confidence = .25, target_species = nrow(ct), binary_records = nrow(d), ct90_estimable = sum(ct$category == "CT90 estimable"), ct90_below_sampled_range = sum(ct$category == "CT90 < 0.25"), ct90_above_one = sum(ct$category == "CT90 > 1.00"), nonpositive_slope = sum(ct$category == "Non-positive slope"), true_positive_only = sum(ct$category == "TP only"), plotted_logistic_regressions = nrow(man), correction_only_confirmed_species = nrow(only)), file.path(res, "ct90_summary.csv"))

# Main-text overview of species-specific calibration outcomes. Bootstrap
# uncertainty is retained as a supplementary figure; this panel establishes
# the primary result before its robustness checks are introduced.
ct_category_levels <- c("TP only", "CT90 < 0.25", "CT90 estimable", "CT90 > 1.00", "Non-positive slope")
ct_category_labels <- c(
  "TP only" = "TP only",
  "CT90 < 0.25" = "CT90 < 0.25",
  "CT90 estimable" = "CT90 estimable\n(0.25–1.00)",
  "CT90 > 1.00" = "CT90 > 1.00",
  "Non-positive slope" = "Non-positive\nslope"
)
ct_category_colours <- c(
  "TP only" = "#55C7EC", "CT90 < 0.25" = "#6BAF1E",
  "CT90 estimable" = "#0072B2", "CT90 > 1.00" = "#E69F00",
  "Non-positive slope" = "#CC79A7"
)
ct_category_counts <- ct[, .(n_species = .N), by = category]
ct_category_counts[, category := factor(category, levels = ct_category_levels)]
ct_category_plot <- ggplot2::ggplot(ct_category_counts, ggplot2::aes(category, n_species, fill = category)) +
  ggplot2::geom_col(width = .7, show.legend = FALSE) +
  ggplot2::geom_text(ggplot2::aes(label = n_species), vjust = -0.4, size = 4) +
  ggplot2::scale_fill_manual(values = ct_category_colours, drop = FALSE) +
  ggplot2::scale_x_discrete(labels = ct_category_labels) +
  ggplot2::expand_limits(y = max(ct_category_counts$n_species) + 8) +
  ggplot2::labs(
    title = "Species-specific calibration outcomes for BirdNET confidence",
    subtitle = "Predicted taxa with at least one manually confirmed true positive (n = 150)",
    x = NULL, y = "Number of predicted taxa",
    caption = "CT90 is the confidence required to achieve 90% predicted precision; categories outside 0.25–1.00 are not operational thresholds within the sampled range."
  ) +
  ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(face = "bold"), plot.caption = ggplot2::element_text(hjust = 0))
ggplot2::ggsave(file.path(figure_root, "ct90_calibration_categories.png"), ct_category_plot,
  width = 8.6, height = 5.4, units = "in", dpi = 300
)

# Compact manuscript overview of all operational calibration curves. This
# complements (but does not replace) the full individual curves supplied as
# supplementary material. The two thresholds below 0.25 are shown first,
# followed by the 68 thresholds estimable within the sampled range.
ct_grid_target <- ct[
  category %chin% c("CT90 estimable", "CT90 < 0.25"),
  .(predicted_species, ct90 = ct90_raw, category)
]
data.table::setorder(ct_grid_target, ct90, predicted_species)
ct_grid_target[, panel_id := sprintf("%02d", .I)]
ct_grid_target[, display_category := data.table::fifelse(category == "CT90 estimable", "CT90 estimable", "CT90 below 0.25")]
ct_grid_target[, abbreviated_species := sub("^([[:alpha:]])[[:alpha:]]*\\s+(.+)$", "\\1. \\2", predicted_species)]
ct_grid_target[, italic_label := paste0("italic('", abbreviated_species, "')")]
ct_grid_target[, key_y := .N:1]
if (nrow(ct_grid_target) != 70L) stop("Expected 70 CT90 curve panels; found ", nrow(ct_grid_target), ".")

ct_grid_curves <- data.table::rbindlist(lapply(seq_len(nrow(ct_grid_target)), function(i) {
  species <- ct_grid_target$predicted_species[i]
  species_data <- d[predicted_species == species]
  fit <- suppressWarnings(stats::glm(y ~ detection_confidence, data = species_data, family = stats::binomial()))
  confidence <- seq(.10, 1, length.out = 300)
  data.table::data.table(
    panel_id = ct_grid_target$panel_id[i],
    display_category = ct_grid_target$display_category[i],
    confidence = confidence,
    predicted_precision = plogis(predict(fit, newdata = data.frame(detection_confidence = confidence)))
  )
}))
ct_grid_meta <- ct_grid_target[, .(panel_id, display_category, ct90)]
ct_grid_colours <- c("CT90 estimable" = "#0072B2", "CT90 below 0.25" = "#E69F00")
ct_grid_plot <- ggplot2::ggplot(ct_grid_curves, ggplot2::aes(confidence, predicted_precision, colour = display_category)) +
  ggplot2::annotate("rect", xmin = .10, xmax = .25, ymin = 0, ymax = 1, fill = "grey92", colour = NA) +
  ggplot2::geom_hline(yintercept = .90, linewidth = .42, colour = "black") +
  ggplot2::geom_line(linewidth = .85, show.legend = FALSE) +
  ggplot2::geom_point(
    data = ct_grid_meta, ggplot2::aes(x = ct90, y = .90), inherit.aes = FALSE,
    shape = 21, fill = "black", colour = "white", stroke = .35, size = 2.45
  ) +
  ggplot2::geom_text(
    data = ct_grid_meta, ggplot2::aes(x = .55, y = .83, label = sprintf("CT90 = %.3f", ct90)),
    inherit.aes = FALSE, colour = "black", hjust = .5, vjust = 1, size = 4.2, show.legend = FALSE
  ) +
  ggplot2::geom_text(
    data = ct_grid_meta, ggplot2::aes(x = .965, y = .055, label = panel_id, colour = display_category),
    inherit.aes = FALSE, hjust = 1, vjust = 0, size = 4.2, fontface = "bold", show.legend = FALSE
  ) +
  ggplot2::facet_wrap(~panel_id, ncol = 7) +
  ggplot2::scale_colour_manual(values = ct_grid_colours, name = "CT90 category") +
  ggplot2::scale_x_continuous(limits = c(.10, 1), breaks = c(.25, .50, .75, 1), labels = scales::number_format(accuracy = .01)) +
  ggplot2::scale_y_continuous(limits = c(0, 1), breaks = c(0, .5, .9, 1), labels = scales::percent_format(accuracy = 1)) +
  ggplot2::labs(title = "Species-specific confidence-precision curves", x = "BirdNET confidence", y = "Predicted precision") +
  ggplot2::theme_minimal(base_size = 10) +
  ggplot2::theme(
    strip.text = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major = ggplot2::element_line(linewidth = .2, colour = "grey88"),
    panel.spacing = grid::unit(5, "pt"), legend.position = "none",
    plot.title = ggplot2::element_text(face = "bold", size = 18),
    axis.title = ggplot2::element_text(face = "bold", size = 12), axis.text = ggplot2::element_text(size = 12)
  )
ct_grid_key <- ggplot2::ggplot(ct_grid_target, ggplot2::aes(y = key_y)) +
  ggplot2::geom_text(ggplot2::aes(x = .02, label = panel_id, colour = display_category), hjust = 0, size = 4.2, fontface = "bold", show.legend = FALSE) +
  ggplot2::geom_text(ggplot2::aes(x = .14, label = italic_label), hjust = 0, size = 4.2, colour = "black", parse = TRUE) +
  ggplot2::scale_colour_manual(values = ct_grid_colours) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0)) +
  ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(1, 70), clip = "off") +
  ggplot2::theme_void(base_size = 10) +
  ggplot2::theme(plot.margin = ggplot2::margin(t = 0, r = 4, b = 0, l = 2, unit = "pt"))
ct_grid_final <- ct_grid_plot + ct_grid_key + patchwork::plot_layout(widths = c(6.8, 1.55))
ggplot2::ggsave(file.path(figure_root, "ct90_curve_grid_overview.png"), ct_grid_final,
  width = 18, height = 20, units = "in", dpi = 300, bg = "white"
)
data.table::fwrite(ct_grid_target, file.path(res, "ct90_curve_grid_panel_key.csv"))

# Section 2: conditional error architecture in the stratified validation data.
# These descriptive results are conditional on the reviewed records and must
# not be interpreted as error prevalence in the full BirdNET database.
error_figure_dir <- file.path(figure_root, "error_structure")
dir.create(error_figure_dir, recursive = TRUE, showWarnings = FALSE)
confidence_levels <- c("0.250-0.399", "0.400-0.699", "0.700-0.899", "0.900-1.000")
error_colours <- c(TP = "#55C7EC", FP_EN = "#D73027", FP_TC = "#FDBF11")
error_binary <- v[error_class %chin% c("TP", "FP_EN", "FP_TC")]
error_binary[, error_class := factor(error_class, levels = c("TP", "FP_EN", "FP_TC"))]

species_error <- error_binary[, .(
  n_binary = .N,
  n_tp = sum(error_class == "TP"),
  n_fp_en = sum(error_class == "FP_EN"),
  n_fp_tc = sum(error_class == "FP_TC"),
  precision = mean(error_class == "TP")
), by = predicted_species]
species_error <- merge(species_error,
  v[, .(n_uncertain = sum(error_class == "UNCERTAIN")), by = predicted_species],
  by = "predicted_species", all.x = TRUE
)
species_error[is.na(n_uncertain), n_uncertain := 0L]
species_error[, has_true_positive := n_tp > 0]
species_error_long <- data.table::melt(species_error,
  id.vars = c("predicted_species", "n_binary", "n_uncertain", "has_true_positive"),
  measure.vars = c("n_tp", "n_fp_en", "n_fp_tc"),
  variable.name = "error_class", value.name = "n_records"
)
species_error_long[, error_class := factor(sub("^n_", "", error_class),
  levels = c("tp", "fp_en", "fp_tc"), labels = c("TP", "FP_EN", "FP_TC")
)]
species_error_long[, proportion := n_records / n_binary]

confidence_error <- error_binary[, .(
  n_binary = .N,
  n_tp = sum(error_class == "TP"),
  n_fp_en = sum(error_class == "FP_EN"),
  n_fp_tc = sum(error_class == "FP_TC"),
  precision = mean(error_class == "TP")
), by = confidence_bin]
confidence_error[, confidence_bin := factor(confidence_bin, levels = confidence_levels)]
confidence_intervals <- mapply(
  function(successes, total) binom.test(successes, total)$conf.int,
  confidence_error$n_tp, confidence_error$n_binary
)
confidence_error[, `:=`(precision_lower = confidence_intervals[1, ], precision_upper = confidence_intervals[2, ])]
confidence_error_long <- data.table::melt(confidence_error,
  id.vars = c("confidence_bin", "n_binary", "precision", "precision_lower", "precision_upper"),
  measure.vars = c("n_tp", "n_fp_en", "n_fp_tc"),
  variable.name = "error_class", value.name = "n_records"
)
confidence_error_long[, error_class := factor(sub("^n_", "", error_class),
  levels = c("tp", "fp_en", "fp_tc"), labels = c("TP", "FP_EN", "FP_TC")
)]
confidence_error_long[, proportion := n_records / n_binary]
confidence_error_long[, stack_rank := match(error_class, c("FP_TC", "FP_EN", "TP"))]
data.table::setorder(confidence_error_long, confidence_bin, stack_rank)
confidence_error_long[, label_y := cumsum(proportion) - proportion / 2, by = confidence_bin]
# Tiny stacked segments are labelled at separated, fixed offsets so their
# counts remain legible rather than overlapping at the base of the bar.
confidence_error_long[proportion < .025 & error_class == "FP_TC", label_y := .012]
confidence_error_long[proportion < .025 & error_class == "FP_EN", label_y := .040]

MakeErrorCompositionPlot <- function(data, title) {
  ordering <- data[error_class == "TP", .(predicted_species, tp_proportion = proportion)]
  data <- merge(data, ordering, by = "predicted_species")
  data[, predicted_species := factor(predicted_species, levels = ordering[order(tp_proportion), predicted_species])]
  height <- max(10, 0.16 * data.table::uniqueN(data$predicted_species) + 2)
  plot <- ggplot2::ggplot(data, ggplot2::aes(x = proportion, y = predicted_species, fill = error_class)) +
    ggplot2::geom_col(width = .82) +
    ggplot2::geom_text(ggplot2::aes(label = ifelse(n_records > 0, n_records, "")),
      position = ggplot2::position_stack(vjust = .5), size = 2.1, colour = "black"
    ) +
    ggplot2::scale_fill_manual(values = error_colours, name = "Validation outcome") +
    ggplot2::scale_x_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
    ggplot2::labs(
      title = title, x = "Proportion within validated detections", y = NULL,
      caption = "Binary outcomes only; uncertain records are excluded from proportions."
    ) +
    ggplot2::theme_classic(base_size = 9) +
    ggplot2::theme(legend.position = "top", axis.text.y = ggplot2::element_text(face = "italic", size = 7))
  list(plot = plot, height = height)
}

all_error_plot <- MakeErrorCompositionPlot(
  species_error_long,
  "Species-level architecture of BirdNET validation outcomes"
)
target_error_plot <- MakeErrorCompositionPlot(
  species_error_long[has_true_positive == TRUE],
  "Species-level outcomes for taxa with at least one true positive"
)
no_tp_error_plot <- MakeErrorCompositionPlot(
  species_error_long[has_true_positive == FALSE],
  "Species-level false-positive composition for taxa without true positives"
)
ggplot2::ggsave(file.path(error_figure_dir, "species_error_composition_all_validated_taxa.png"), all_error_plot$plot,
  width = 10, height = all_error_plot$height, units = "in", dpi = 300, limitsize = FALSE
)
ggplot2::ggsave(file.path(error_figure_dir, "species_error_composition_target_taxa.png"), target_error_plot$plot,
  width = 10, height = target_error_plot$height, units = "in", dpi = 300, limitsize = FALSE
)
ggplot2::ggsave(file.path(error_figure_dir, "species_error_composition_taxa_without_true_positives.png"), no_tp_error_plot$plot,
  width = 10, height = no_tp_error_plot$height, units = "in", dpi = 300, limitsize = FALSE
)

error_confidence_plot <- ggplot2::ggplot(confidence_error_long, ggplot2::aes(x = confidence_bin, y = proportion, fill = error_class)) +
  ggplot2::geom_col(width = .72) +
  ggplot2::geom_text(ggplot2::aes(y = label_y, label = ifelse(n_records > 0, n_records, "")), size = 3) +
  ggplot2::scale_fill_manual(values = error_colours, name = "Validation outcome") +
  ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
  ggplot2::labs(
    title = "Validation outcome composition across BirdNET confidence classes",
    x = "BirdNET confidence class", y = "Proportion within validation class",
    caption = "Stratified validation sample; values describe conditional outcome composition."
  ) +
  ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(file.path(error_figure_dir, "error_composition_by_confidence_class.png"), error_confidence_plot,
  width = 8.4, height = 5.4, units = "in", dpi = 300
)

precision_confidence_plot <- ggplot2::ggplot(confidence_error, ggplot2::aes(x = confidence_bin, y = precision)) +
  ggplot2::geom_errorbar(ggplot2::aes(ymin = precision_lower, ymax = precision_upper), width = .12, colour = "grey30") +
  ggplot2::geom_point(size = 3.4, colour = "#1B9ECA") +
  ggplot2::geom_text(ggplot2::aes(label = paste0("n = ", n_binary)), vjust = -1.1, size = 3.2) +
  ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
  ggplot2::labs(
    title = "Conditional precision increases across BirdNET confidence classes",
    x = "BirdNET confidence class", y = "True-positive proportion (95% exact CI)",
    caption = "Binary validation outcomes only; confidence classes were sampled by design."
  ) +
  ggplot2::theme_classic(base_size = 11)
ggplot2::ggsave(file.path(error_figure_dir, "precision_by_confidence_class.png"), precision_confidence_plot,
  width = 8.4, height = 5.2, units = "in", dpi = 300
)

error_summary <- data.table::data.table(
  binary_validation_records = nrow(error_binary),
  true_positives = sum(error_binary$error_class == "TP"),
  false_positives_environmental_noise = sum(error_binary$error_class == "FP_EN"),
  false_positives_taxonomic_confusion = sum(error_binary$error_class == "FP_TC"),
  false_positive_taxonomic_confusion_proportion = sum(error_binary$error_class == "FP_TC") /
    sum(error_binary$error_class %chin% c("FP_EN", "FP_TC")),
  uncertain_records = sum(v$error_class == "UNCERTAIN"),
  validated_taxa = data.table::uniqueN(error_binary$predicted_species),
  taxa_with_true_positive = data.table::uniqueN(error_binary[error_class == "TP", predicted_species])
)
data.table::fwrite(species_error, file.path(res, "species_error_structure_summary.csv"))
data.table::fwrite(species_error_long, file.path(res, "species_error_structure_long.csv"))
data.table::fwrite(confidence_error, file.path(res, "error_structure_by_confidence_class.csv"))
data.table::fwrite(confidence_error_long, file.path(res, "error_structure_by_confidence_class_long.csv"))
data.table::fwrite(error_summary, file.path(res, "error_structure_summary.csv"))

# Section 3: nonparametric bootstrap uncertainty of estimable CT90 values.
# Detection-level resampling is stratified within each predicted species and
# original confidence class, preserving the calibration sampling design.
# Bootstrap outcomes diagnose calibration stability and are not automatic
# criteria for excluding species from downstream analyses.
bootstrap_figure_dir <- file.path(figure_root, "ct90_bootstrap")
dir.create(bootstrap_figure_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(20260827)
n_bootstrap <- 1000L
ct_estimable <- ct[category == "CT90 estimable"]

BootstrapOne <- function(species_name) {
  x <- d[predicted_species == species_name]
  draws <- vector("list", n_bootstrap)
  for (i in seq_len(n_bootstrap)) {
    b <- x[, .SD[sample.int(.N, .N, replace = TRUE)], by = confidence_bin]
    if (length(unique(b$y)) < 2L) {
      draws[[i]] <- data.table::data.table(replicate = i, bootstrap_status = "one_outcome", ct90_raw = NA_real_)
      next
    }
    model <- suppressWarnings(tryCatch(stats::glm(y ~ detection_confidence, b, family = stats::binomial()), error = identity))
    if (inherits(model, "error")) {
      draws[[i]] <- data.table::data.table(replicate = i, bootstrap_status = "fit_error", ct90_raw = NA_real_)
      next
    }
    slope <- unname(stats::coef(model)["detection_confidence"])
    if (!is.finite(slope) || slope <= 0) {
      draws[[i]] <- data.table::data.table(replicate = i, bootstrap_status = "nonpositive_slope", ct90_raw = NA_real_)
      next
    }
    value <- (stats::qlogis(.90) - unname(stats::coef(model)["(Intercept)"])) / slope
    status <- if (!is.finite(value)) "nonfinite_ct90" else if (value < .25) "below_0_25" else if (value > 1) "above_1" else "within_0_25_1"
    draws[[i]] <- data.table::data.table(replicate = i, bootstrap_status = status, ct90_raw = value)
  }
  out <- data.table::rbindlist(draws)
  out[, predicted_species := species_name]
  out
}

bootstrap_draws <- data.table::rbindlist(lapply(ct_estimable$predicted_species, BootstrapOne))
BootstrapSummary <- bootstrap_draws[, .(
  bootstrap_replicates = .N,
  valid_positive_slope_replicates = sum(is.finite(ct90_raw)),
  ct90_bootstrap_median = if (all(is.na(ct90_raw))) NA_real_ else median(ct90_raw, na.rm = TRUE),
  ct90_ci_lower = if (all(is.na(ct90_raw))) NA_real_ else quantile(ct90_raw, .025, na.rm = TRUE),
  ct90_ci_upper = if (all(is.na(ct90_raw))) NA_real_ else quantile(ct90_raw, .975, na.rm = TRUE),
  probability_within_sampled_range = mean(bootstrap_status == "within_0_25_1"),
  probability_below_0_25 = mean(bootstrap_status == "below_0_25"),
  probability_above_1 = mean(bootstrap_status == "above_1"),
  probability_nonpositive_slope = mean(bootstrap_status == "nonpositive_slope"),
  probability_other_failure = mean(bootstrap_status %chin% c("one_outcome", "fit_error", "nonfinite_ct90"))
), by = predicted_species]
BootstrapSummary <- merge(ct_estimable[, .(predicted_species, n_binary, n_tp, n_fp, ct90)],
  BootstrapSummary,
  by = "predicted_species"
)
BootstrapSummary[, ci_extends_beyond_sampled_range := ct90_ci_lower < .25 | ct90_ci_upper > 1]
BootstrapSummary[, ci_range_category := data.table::fifelse(
  ct90_ci_lower < .25 & ct90_ci_upper > 1, "Both limits exceeded",
  data.table::fifelse(ct90_ci_lower < .25, "Below 0.25", data.table::fifelse(ct90_ci_upper > 1, "Above 1.00", "Within sampled range"))
)]
BootstrapSummary[, ci_range_category := factor(ci_range_category,
  levels = c("Within sampled range", "Below 0.25", "Above 1.00", "Both limits exceeded")
)]
data.table::setorder(BootstrapSummary, ct90)

bootstrap_status_probability <- bootstrap_draws[, .N, by = .(predicted_species, bootstrap_status)]
bootstrap_status_probability <- merge(
  data.table::CJ(
    predicted_species = ct_estimable$predicted_species,
    bootstrap_status = c("within_0_25_1", "below_0_25", "above_1", "nonpositive_slope", "one_outcome", "fit_error", "nonfinite_ct90")
  ),
  bootstrap_status_probability,
  by = c("predicted_species", "bootstrap_status"), all.x = TRUE
)
bootstrap_status_probability[is.na(N), N := 0L]
bootstrap_status_probability[, probability := N / n_bootstrap]
bootstrap_status_probability[, bootstrap_status := factor(bootstrap_status,
  levels = c("within_0_25_1", "below_0_25", "above_1", "nonpositive_slope", "one_outcome", "fit_error", "nonfinite_ct90"),
  labels = c("CT90 within range", "CT90 < 0.25", "CT90 > 1.00", "Non-positive slope", "One outcome", "Fit error", "Non-finite CT90")
)]

bootstrap_plot_data <- data.table::copy(BootstrapSummary)
bootstrap_plot_data[, `:=`(ci_lower_display = pmax(ct90_ci_lower, .25), ci_upper_display = pmin(ct90_ci_upper, 1))]
bootstrap_plot_data[, predicted_species := factor(predicted_species, levels = predicted_species[order(ct90)])]
bootstrap_uncertainty_plot <- ggplot2::ggplot(bootstrap_plot_data, ggplot2::aes(x = ct90, y = predicted_species, colour = ci_range_category)) +
  ggplot2::geom_segment(ggplot2::aes(x = ci_lower_display, xend = ci_upper_display, yend = predicted_species), linewidth = .65) +
  ggplot2::geom_point(size = 2.1) +
  ggplot2::geom_vline(xintercept = c(.25, 1), linetype = "dashed", colour = "grey45") +
  ggplot2::scale_colour_manual(values = c(
    "Within sampled range" = "#1B9ECA", "Below 0.25" = "#66A61E",
    "Above 1.00" = "#E6AB02", "Both limits exceeded" = "#D95F02"
  ), name = "95% bootstrap interval") +
  ggplot2::scale_x_continuous(limits = c(.25, 1), breaks = c(.25, .5, .75, 1)) +
  ggplot2::labs(
    title = "Bootstrap uncertainty of species-specific CT90 estimates",
    x = "CT90 (95% bootstrap interval clipped to sampled range)", y = NULL,
    caption = "Colours identify whether the 95% bootstrap interval remains within, exceeds the lower limit, exceeds the upper limit, or exceeds both limits."
  ) +
  ggplot2::theme_classic(base_size = 9) +
  ggplot2::theme(axis.text.y = ggplot2::element_text(face = "italic", size = 7), legend.position = "top")
ggplot2::ggsave(file.path(bootstrap_figure_dir, "ct90_bootstrap_uncertainty.png"), bootstrap_uncertainty_plot,
  width = 10, height = 14, units = "in", dpi = 300
)

bootstrap_species_order <- BootstrapSummary[order(ct90), predicted_species]
bootstrap_status_probability[, predicted_species := factor(predicted_species, levels = bootstrap_species_order)]
bootstrap_stability_plot <- ggplot2::ggplot(
  bootstrap_status_probability,
  ggplot2::aes(x = probability, y = predicted_species, fill = bootstrap_status)
) +
  ggplot2::geom_col(width = .8) +
  ggplot2::scale_x_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
  ggplot2::scale_fill_manual(values = c(
    "CT90 within range" = "#1B9ECA", "CT90 < 0.25" = "#66A61E",
    "CT90 > 1.00" = "#E6AB02", "Non-positive slope" = "#D95F02", "One outcome" = "grey55",
    "Fit error" = "grey25", "Non-finite CT90" = "#7570B3"
  ), name = "Bootstrap result") +
  ggplot2::labs(title = "Bootstrap stability of CT90 classification", x = "Proportion of bootstrap replicates", y = NULL) +
  ggplot2::theme_classic(base_size = 9) +
  ggplot2::theme(axis.text.y = ggplot2::element_text(face = "italic", size = 7), legend.position = "top")
ggplot2::ggsave(file.path(bootstrap_figure_dir, "ct90_bootstrap_classification_stability.png"), bootstrap_stability_plot,
  width = 10, height = 14, units = "in", dpi = 300
)

bootstrap_overall <- BootstrapSummary[, .(
  estimable_species = .N,
  median_bootstrap_probability_within_range = median(probability_within_sampled_range),
  species_with_ci_outside_sampled_range = sum(ci_extends_beyond_sampled_range),
  species_with_bootstrap_within_range_at_least_90_percent = sum(probability_within_sampled_range >= .90)
)]
data.table::fwrite(bootstrap_draws, file.path(res, "ct90_bootstrap_draws.csv"))
data.table::fwrite(BootstrapSummary, file.path(res, "ct90_bootstrap_summary.csv"))
data.table::fwrite(bootstrap_status_probability, file.path(res, "ct90_bootstrap_status_probabilities.csv"))
data.table::fwrite(bootstrap_overall, file.path(res, "ct90_bootstrap_overall_summary.csv"))

# Section 4: analytical coverage of the finalized CT90 validation data.
# Counts include uncertain records when quantifying review effort, whereas CT90
# fitting itself uses binary outcomes only.
coverage_figure_dir <- file.path(figure_root, "analytical_coverage")
dir.create(coverage_figure_dir, recursive = TRUE, showWarnings = FALSE)
category_levels <- c("TP only", "CT90 < 0.25", "CT90 estimable", "CT90 > 1.00", "Non-positive slope")
category_colours <- c(
  "TP only" = "#55C7EC", "CT90 < 0.25" = "#66A61E",
  "CT90 estimable" = "#1B9ECA", "CT90 > 1.00" = "#E6AB02", "Non-positive slope" = "#D95F02"
)
target_species <- ct$predicted_species
all_bin_counts <- v[predicted_species %chin% target_species,
  .(n_validated_total = .N, n_uncertain = sum(error_class == "UNCERTAIN")),
  by = .(predicted_species, confidence_bin)
]
binary_bin_counts <- error_binary[predicted_species %chin% target_species,
  .(n_binary = .N, n_tp = sum(error_class == "TP"), n_fp = sum(error_class != "TP")),
  by = .(predicted_species, confidence_bin)
]
coverage_long <- merge(data.table::CJ(predicted_species = target_species, confidence_bin = confidence_levels),
  all_bin_counts,
  by = c("predicted_species", "confidence_bin"), all.x = TRUE
)
coverage_long <- merge(coverage_long, binary_bin_counts,
  by = c("predicted_species", "confidence_bin"), all.x = TRUE
)
for (column in c("n_validated_total", "n_uncertain", "n_binary", "n_tp", "n_fp")) {
  coverage_long[is.na(get(column)), (column) := 0L]
}
coverage_long[, confidence_bin := factor(confidence_bin, levels = confidence_levels)]

species_coverage <- coverage_long[, .(
  n_validated_total = sum(n_validated_total),
  n_binary = sum(n_binary), n_tp = sum(n_tp), n_fp = sum(n_fp), n_uncertain = sum(n_uncertain),
  confidence_classes_with_validation = sum(n_validated_total > 0),
  confidence_classes_with_binary_outcomes = sum(n_binary > 0),
  confidence_classes_with_both_outcomes = sum(n_tp > 0 & n_fp > 0),
  minimum_records_in_covered_class = ifelse(any(n_validated_total > 0), min(n_validated_total[n_validated_total > 0]), NA_integer_),
  maximum_records_in_any_class = max(n_validated_total),
  all_confidence_classes_covered = all(n_validated_total > 0),
  all_classes_at_target_cap = all(n_validated_total >= 20)
), by = predicted_species]
species_coverage[, true_positive_proportion := n_tp / n_binary]
species_coverage <- merge(species_coverage,
  ct[, .(predicted_species, category, ct90, ct90_raw, slope_confidence)],
  by = "predicted_species"
)
species_coverage[, category := factor(category, levels = category_levels)]
data.table::setorder(species_coverage, category, -n_binary, predicted_species)
coverage_long <- merge(coverage_long, species_coverage[, .(predicted_species, category)], by = "predicted_species")

coverage_category_summary <- species_coverage[, .(
  species = .N,
  median_binary_records = as.numeric(median(n_binary)),
  minimum_binary_records = as.numeric(min(n_binary)),
  maximum_binary_records = as.numeric(max(n_binary)),
  median_true_positive_proportion = median(true_positive_proportion),
  species_with_all_four_confidence_classes = sum(all_confidence_classes_covered),
  species_with_binary_outcomes_in_all_four_classes = sum(confidence_classes_with_binary_outcomes == 4),
  species_with_both_outcomes_in_at_least_two_classes = sum(confidence_classes_with_both_outcomes >= 2)
), by = category]
coverage_bin_summary <- coverage_long[, .(
  species_with_validated_records = sum(n_validated_total > 0),
  species_at_20_record_cap = sum(n_validated_total >= 20),
  median_validated_records_among_covered = as.numeric(ifelse(any(n_validated_total > 0), median(n_validated_total[n_validated_total > 0]), NA_real_)),
  total_validated_records = sum(n_validated_total), total_binary_records = sum(n_binary), total_uncertain_records = sum(n_uncertain)
), by = confidence_bin]
coverage_overall <- data.table::data.table(
  target_species = nrow(species_coverage),
  species_with_all_four_confidence_classes = sum(species_coverage$all_confidence_classes_covered),
  species_with_binary_outcomes_in_all_four_classes = sum(species_coverage$confidence_classes_with_binary_outcomes == 4),
  species_with_both_outcomes_in_at_least_two_classes = sum(species_coverage$confidence_classes_with_both_outcomes >= 2),
  species_at_20_records_in_all_four_classes = sum(species_coverage$all_classes_at_target_cap),
  total_validated_records = sum(species_coverage$n_validated_total),
  total_binary_records = sum(species_coverage$n_binary), total_uncertain_records = sum(species_coverage$n_uncertain)
)

coverage_heatmap_data <- data.table::copy(coverage_long)
coverage_heatmap_order <- species_coverage[order(category, -n_binary, predicted_species), predicted_species]
coverage_heatmap_data[, predicted_species := factor(predicted_species, levels = rev(coverage_heatmap_order))]
coverage_heatmap_plot <- ggplot2::ggplot(
  coverage_heatmap_data,
  ggplot2::aes(x = confidence_bin, y = predicted_species, fill = n_validated_total)
) +
  ggplot2::geom_tile(colour = "white", linewidth = .15) +
  ggplot2::geom_text(ggplot2::aes(label = n_validated_total), size = 1.9) +
  ggplot2::scale_fill_gradient(
    low = "#F7FBFF", high = "#08519C", limits = c(0, 20),
    breaks = c(0, 5, 10, 15, 20), name = "Validated\nrecords"
  ) +
  ggplot2::labs(
    title = "Analytical coverage across confidence classes", x = "BirdNET confidence class", y = NULL,
    caption = "Counts include uncertain records because they represent reviewed effort; CT90 fitting uses binary outcomes only."
  ) +
  ggplot2::theme_classic(base_size = 9) +
  ggplot2::theme(axis.text.y = ggplot2::element_text(face = "italic", size = 5.5), axis.ticks.y = ggplot2::element_blank(), legend.position = "top") +
  ggplot2::facet_grid(category ~ ., scales = "free_y", space = "free_y")
ggplot2::ggsave(file.path(coverage_figure_dir, "coverage_heatmap_by_species_and_confidence_class.png"), coverage_heatmap_plot,
  width = 9.2, height = 23, units = "in", dpi = 300, limitsize = FALSE
)

coverage_sample_plot <- ggplot2::ggplot(
  species_coverage,
  ggplot2::aes(x = n_binary, y = true_positive_proportion, colour = category)
) +
  ggplot2::geom_hline(yintercept = .90, linetype = "dashed", colour = "grey45") +
  ggplot2::geom_point(size = 2.5, alpha = .85) +
  ggplot2::scale_colour_manual(values = category_colours, name = "CT90 category") +
  ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
  ggplot2::labs(
    title = "Information balance in species-specific validation samples", x = "Binary validation records",
    y = "True-positive proportion", caption = "Each point is a predicted species with at least one manually confirmed true positive."
  ) +
  ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(legend.position = "top")
ggplot2::ggsave(file.path(coverage_figure_dir, "sample_size_and_outcome_balance_by_ct90_category.png"), coverage_sample_plot,
  width = 8.5, height = 5.6, units = "in", dpi = 300
)

data.table::fwrite(coverage_long, file.path(res, "coverage_by_species_and_confidence_class.csv"))
data.table::fwrite(species_coverage, file.path(res, "analytical_coverage_by_species.csv"))
data.table::fwrite(coverage_category_summary, file.path(res, "analytical_coverage_by_ct90_category.csv"))
data.table::fwrite(coverage_bin_summary, file.path(res, "analytical_coverage_by_confidence_class.csv"))
data.table::fwrite(coverage_overall, file.path(res, "analytical_coverage_summary.csv"))


# 3.2 — Reference-recording traits and CT90 associations ----
message("3.2 — Reference-recording traits and CT90 associations")
# Section 5: provenance and within-species representation of vocal traits.
# Each Raven table is one source recording. Recordings were preferentially
# selected from different recordists, or different dates when recordists
# overlapped; individual identity is not inferred from repository metadata.
box_file <- file.path("outputs", "derived_inputs", "raven_measurements_box_level.csv")
confirmed_traits_file <- file.path("outputs", "derived_inputs", "vocal_traits_species_means_confirmed_validation.csv")
if (!file.exists(box_file) || !file.exists(confirmed_traits_file)) stop("Missing Raven box-level or clean vocal-trait input data.")
primary_traits <- c("duration_s", "f_min_hz", "f_max_hz", "bandwidth_hz", "peak_frequency_hz", "n_notes", "note_rate_hz")
box <- data.table::fread(box_file)
confirmed_traits <- data.table::fread(confirmed_traits_file)
if (!all(primary_traits %chin% names(box))) stop("Primary Raven traits are missing from box-level data.")
if (anyDuplicated(box$recording_id)) stop("A recording ID occurs more than once; source-recording replication is ambiguous.")
confirmed_trait_taxa <- confirmed_traits[, .(
  confirmed_species_slug,
  confirmed_scientific_name = scientific_name, confirmation_route,
  source_trait_species_slug, source_trait_scientific_name, trait_profile_available
)]
if (any(!confirmed_trait_taxa$trait_profile_available) || anyDuplicated(confirmed_trait_taxa$confirmed_species_slug)) {
  stop("Confirmed validation species have incomplete or duplicated trait profiles.")
}
recordings <- merge(confirmed_trait_taxa, box,
  by.x = "source_trait_species_slug", by.y = "species_slug", all.x = TRUE, allow.cartesian = FALSE
)
if (anyNA(recordings$recording_id)) stop("At least one confirmed validation species lacks a Raven source recording.")
recordings[, scientific_name := confirmed_scientific_name]
recordings[, repository := sub("-.*$", "", data.table::tstrsplit(recording_id, "__", fixed = TRUE)[[2]])]
recordings[, source_recording_unit := "source recording (individual identity not verified)"]
data.table::setorder(recordings, confirmed_species_slug, recording_id)

trait_species_provenance <- recordings[, .(
  scientific_name = data.table::first(scientific_name), confirmation_route = data.table::first(confirmation_route),
  source_trait_species_slug = data.table::first(source_trait_species_slug),
  source_trait_scientific_name = data.table::first(source_trait_scientific_name),
  n_source_recordings = data.table::uniqueN(recording_id), n_source_taxon_labels = data.table::uniqueN(source_taxon_slug),
  repositories = paste(sort(unique(repository)), collapse = "; "), n_repositories = data.table::uniqueN(repository),
  recording_ids = paste(recording_id, collapse = "; "), source_recording_unit = data.table::first(source_recording_unit),
  trait_profile_eligible_n_ge_3 = data.table::uniqueN(recording_id) >= 3
), by = confirmed_species_slug]
trait_long <- suppressWarnings(data.table::melt(recordings,
  id.vars = c("confirmed_species_slug", "recording_id"), measure.vars = primary_traits,
  variable.name = "trait", value.name = "value"
))
trait_variation <- trait_long[, .(
  n_source_recordings = data.table::uniqueN(recording_id), n_nonmissing = sum(is.finite(value)),
  mean = mean(value, na.rm = TRUE), sd = if (sum(is.finite(value)) > 1) sd(value, na.rm = TRUE) else NA_real_,
  min = min(value, na.rm = TRUE), max = max(value, na.rm = TRUE)
), by = .(confirmed_species_slug, trait)]
trait_variation[, cv_percent := data.table::fifelse(is.finite(mean) & mean != 0 & is.finite(sd), 100 * sd / mean, NA_real_)]
trait_variation <- merge(trait_variation,
  trait_species_provenance[, .(confirmed_species_slug, scientific_name, confirmation_route, trait_profile_eligible_n_ge_3)],
  by = "confirmed_species_slug"
)
data.table::setorder(trait_variation, trait, confirmed_species_slug)

trait_profiles <- recordings[, lapply(.SD, mean, na.rm = TRUE),
  by = .(confirmed_species_slug, scientific_name, confirmation_route), .SDcols = primary_traits
]
data.table::setnames(trait_profiles, primary_traits, paste0("mean_", primary_traits))
trait_profiles <- merge(trait_profiles,
  trait_species_provenance[, .(
    confirmed_species_slug, n_source_recordings, n_repositories,
    repositories, trait_profile_eligible_n_ge_3
  )],
  by = "confirmed_species_slug"
)
reference_trait_means <- confirmed_traits[, c("confirmed_species_slug", paste0("mean_", primary_traits)), with = FALSE]
trait_mean_comparison <- merge(trait_profiles, reference_trait_means, by = "confirmed_species_slug", suffixes = c("_recalculated", "_clean"))
for (trait in paste0("mean_", primary_traits)) {
  trait_mean_comparison[, paste0(trait, "_difference") := get(paste0(trait, "_recalculated")) - get(paste0(trait, "_clean"))]
}
trait_difference_columns <- paste0("mean_", primary_traits, "_difference")
trait_mean_comparison[, profiles_match_clean_data := apply(abs(as.matrix(.SD)) < 1e-10, 1, all), .SDcols = trait_difference_columns]
if (!all(trait_mean_comparison$profiles_match_clean_data)) stop("Recalculated primary trait means do not match clean trait data.")

ct_prediction_slugs <- unique(v[, .(predicted_species, predicted_species_slug)])
ct_trait_link <- merge(ct, ct_prediction_slugs, by = "predicted_species", all.x = TRUE)
if (anyNA(ct_trait_link$predicted_species_slug) || anyDuplicated(ct_trait_link$predicted_species)) stop("CT90 taxa cannot be linked uniquely to prediction slugs.")
ct_trait_profiles <- merge(trait_profiles,
  ct_trait_link[, .(predicted_species, predicted_species_slug, ct90, ct90_raw, category, n_binary, n_tp, n_fp)],
  by.x = "confirmed_species_slug", by.y = "predicted_species_slug", all = FALSE
)
ct_estimable_trait_profiles <- ct_trait_profiles[category == "CT90 estimable"]
trait_provenance_summary <- data.table::data.table(
  confirmed_species_with_traits = data.table::uniqueN(trait_profiles$confirmed_species_slug), source_recordings = data.table::uniqueN(recordings$recording_id),
  species_with_two_source_recordings = sum(trait_profiles$n_source_recordings == 2),
  species_with_three_source_recordings = sum(trait_profiles$n_source_recordings == 3),
  species_with_other_source_recording_count = sum(!trait_profiles$n_source_recordings %in% c(2, 3)),
  ct90_estimable_species_with_traits = nrow(ct_estimable_trait_profiles),
  ct90_estimable_species_with_three_source_recordings = sum(ct_estimable_trait_profiles$n_source_recordings >= 3)
)
trait_figure_dir <- file.path(figure_root, "vocal_trait_provenance")
dir.create(trait_figure_dir, recursive = TRUE, showWarnings = FALSE)
trait_coverage_plot_data <- trait_profiles[, .N, by = n_source_recordings]
trait_coverage_plot <- ggplot2::ggplot(trait_coverage_plot_data, ggplot2::aes(x = factor(n_source_recordings), y = N)) +
  ggplot2::geom_col(fill = "#1B9ECA", width = .65) +
  ggplot2::geom_text(ggplot2::aes(label = N), vjust = -0.45, size = 3.5) +
  ggplot2::labs(
    title = "Source-recording coverage of vocal trait profiles", x = "Independent source recordings per species",
    y = "Confirmed validation species", caption = "A source recording is a distinct Raven table; individual identity is not inferred."
  ) +
  ggplot2::theme_classic(base_size = 11)
ggplot2::ggsave(file.path(trait_figure_dir, "vocal_trait_source_recording_coverage.png"), trait_coverage_plot,
  width = 7.5, height = 5, units = "in", dpi = 300
)

data.table::fwrite(recordings[, c(
  "confirmed_species_slug", "scientific_name", "confirmation_route", "source_trait_species_slug",
  "source_trait_scientific_name", "recording_id", "source_taxon_slug", "repository", "raven_table_file",
  "source_recording_unit", primary_traits
), with = FALSE], file.path(res, "vocal_trait_recording_provenance_all_confirmed_species.csv"))
data.table::fwrite(trait_species_provenance, file.path(res, "vocal_trait_species_provenance_summary.csv"))
data.table::fwrite(trait_variation, file.path(res, "vocal_trait_within_species_variation.csv"))
data.table::fwrite(trait_profiles, file.path(res, "vocal_trait_profiles_all_confirmed_species_audited.csv"))
data.table::fwrite(trait_mean_comparison, file.path(res, "vocal_trait_profile_mean_comparison_to_clean_data.csv"))
data.table::fwrite(ct_trait_profiles, file.path(res, "vocal_trait_profiles_ct90_target_species.csv"))
data.table::fwrite(ct_estimable_trait_profiles, file.path(res, "vocal_trait_profiles_ct90_estimable_species.csv"))
data.table::fwrite(trait_provenance_summary, file.path(res, "vocal_trait_provenance_summary.csv"))

# Sections 4--7: acoustic space, acoustic proximity, phylogenetic choice
# models, and the Perch--Raven decoding write only below approved/results.
message("Core analysis workspace initialized at: ", file.path(root, "approved"))

# Direct CT90 association model using the four pre-specified, orthogonal Raven
# traits. This module reports a limited-effect result and its two planned
# sensitivity analyses; it does not fit unsupported FP-mode proportion models.

required_packages <- c("betareg", "data.table", "ggplot2")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install: ", paste(missing_packages, collapse = ", "))
library(data.table)
library(ggplot2)
library(betareg)

analysis_root <- file.path("outputs/work/analysis", "_technical_workspace", "analysis_data")
results_dir <- file.path(analysis_root, "approved", "results")
ct_file <- file.path(results_dir, "ct90_by_species.csv")
profile_file <- file.path(results_dir, "vocal_trait_profiles_ct90_estimable_species.csv")
output_dir <- file.path(results_dir, "ct90_raven_traits")
if (!all(file.exists(c(ct_file, profile_file)))) stop("Run CT90 estimation and trait provenance first.")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

predictors <- c("mean_f_min_hz", "mean_bandwidth_hz", "mean_duration_s", "mean_note_rate_hz")
z_names <- paste0("z_", sub("^mean_", "", predictors))
predictor_labels <- c(
  mean_f_min_hz = "Minimum frequency", mean_bandwidth_hz = "Bandwidth",
  mean_duration_s = "Duration", mean_note_rate_hz = "Note rate"
)
ct <- data.table::fread(ct_file)[category == "CT90 estimable"]
profiles <- data.table::fread(profile_file)
data <- merge(ct[, .(predicted_species, ct90, n_binary)],
  profiles[, c("predicted_species", "n_source_recordings", predictors), with = FALSE],
  by = "predicted_species", all.x = TRUE
)
if (nrow(data) != 68L || any(!is.finite(as.matrix(data[, ..predictors])))) stop("Expected complete four-trait profiles for all 68 CT90-estimable species.")

FitModel <- function(model_data, model_name) {
  model_data <- data.table::copy(model_data)
  model_data[, (z_names) := lapply(.SD, function(x) as.numeric(scale(x))), .SDcols = predictors]
  if (any(model_data$ct90 <= .25 | model_data$ct90 >= 1)) stop("Beta-regression CT90 values must lie strictly within (0.25, 1.00).")
  fit <- betareg::betareg(stats::reformulate(z_names, response = "ct90"),
    data = model_data,
    link = "logit", link.phi = "log", type = "ML"
  )
  tab <- data.table::as.data.table(stats::coef(base::summary(fit))$mean, keep.rownames = "term")
  data.table::setnames(tab, c("Estimate", "Std. Error", "z value", "Pr(>|z|)"), c("estimate", "standard_error", "z_value", "p_value"), skip_absent = TRUE)
  tab <- tab[term != "(Intercept)"]
  tab[, `:=`(
    lower_95 = estimate - qnorm(.975) * standard_error,
    upper_95 = estimate + qnorm(.975) * standard_error,
    p_value_fdr = stats::p.adjust(p_value, method = "BH"),
    predictor = sub("^z_", "", term), model = model_name,
    n_species = nrow(model_data), pseudo_r2 = base::summary(fit)$pseudo.r.squared
  )]
  tab[, predictor_label := predictor_labels[paste0("mean_", predictor)]]
  list(fit = fit, coefficients = tab, data = model_data)
}

main <- FitModel(data, "All CT90-estimable species")
three_recordings <- FitModel(data[n_source_recordings >= 3L], "Three-recording sensitivity")
coefficients <- data.table::rbindlist(list(main$coefficients, three_recordings$coefficients))
summary <- data.table::rbindlist(list(
  data.table::data.table(model = "All CT90-estimable species", n_species = nrow(main$data), pseudo_r2 = base::summary(main$fit)$pseudo.r.squared),
  data.table::data.table(model = "Three-recording sensitivity", n_species = nrow(three_recordings$data), pseudo_r2 = base::summary(three_recordings$fit)$pseudo.r.squared)
))

plot <- ggplot2::ggplot(coefficients, ggplot2::aes(estimate, predictor_label)) +
  ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey45") +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = lower_95, xmax = upper_95), height = .14, colour = "#1B9ECA") +
  ggplot2::geom_point(size = 2.4, colour = "#1B9ECA") +
  ggplot2::facet_wrap(~model, scales = "free_x") +
  ggplot2::labs(
    title = "Direct Raven-trait associations with CT90", subtitle = "Species-level beta regression across 68 CT90-estimable taxa", x = "Standardised beta-regression coefficient (95% Wald interval)", y = NULL,
    caption = "The second panel evaluates sensitivity to acoustic-reference coverage. Calibration uncertainty is evaluated separately using the stratified two-stage bootstrap."
  ) +
  ggplot2::theme_classic(base_size = 10)

data.table::fwrite(data, file.path(output_dir, "ct90_four_trait_model_data.csv"))
data.table::fwrite(coefficients, file.path(output_dir, "ct90_four_trait_model_coefficients.csv"))
data.table::fwrite(summary, file.path(output_dir, "ct90_four_trait_model_summary.csv"))
ggplot2::ggsave(file.path(output_dir, "ct90_four_trait_model_coefficients.png"), plot, width = 8.4, height = 6.4, units = "in", dpi = 300)
article_figure_dir <- file.path("outputs/work/figures", "article")
dir.create(article_figure_dir, recursive = TRUE, showWarnings = FALSE)
file.copy(
  file.path(output_dir, "ct90_four_trait_model_coefficients.png"),
  file.path(article_figure_dir, "Figure_03_CT90_Raven_traits.png"),
  overwrite = TRUE
)

# Stratified two-stage bootstrap: recalibrate CT90 within each species and
# confidence stratum, then refit the maximum-likelihood beta regression.
set.seed(20260907)
two_stage_replicates <- 1000L
binary_two_stage <- v[
  error_class %chin% c("TP", "FP_EN", "FP_TC") & predicted_species %chin% data$predicted_species,
  .(predicted_species, confidence_bin, detection_confidence, tp = as.integer(error_class == "TP"))
]
two_stage_traits <- data.table::copy(main$data[, c("predicted_species", z_names), with = FALSE])

DrawCt90Stratified <- function(species_name) {
  x <- binary_two_stage[predicted_species == species_name]
  b <- x[, .SD[sample.int(.N, .N, replace = TRUE)], by = confidence_bin]
  if (data.table::uniqueN(b$tp) < 2L) {
    return(NA_real_)
  }
  fit <- suppressWarnings(tryCatch(stats::glm(tp ~ detection_confidence, data = b, family = stats::binomial()), error = function(e) NULL))
  if (is.null(fit)) {
    return(NA_real_)
  }
  slope <- unname(stats::coef(fit)["detection_confidence"])
  if (!is.finite(slope) || slope <= 0) {
    return(NA_real_)
  }
  value <- (stats::qlogis(.90) - unname(stats::coef(fit)["(Intercept)"])) / slope
  if (!is.finite(value) || value <= .25 || value >= 1) {
    return(NA_real_)
  }
  as.numeric(value)
}

FitTwoStageBeta <- function(ct_draw) {
  model_data <- merge(ct_draw[is.finite(ct90)], two_stage_traits, by = "predicted_species")
  if (nrow(model_data) < 25L) {
    return(NULL)
  }
  fit <- suppressWarnings(tryCatch(
    betareg::betareg(stats::reformulate(z_names, response = "ct90"),
      data = model_data,
      link = "logit", link.phi = "log", type = "ML"
    ),
    error = function(e) NULL
  ))
  if (is.null(fit)) {
    return(NULL)
  }
  tab <- data.table::as.data.table(stats::coef(base::summary(fit))$mean, keep.rownames = "term")[term != "(Intercept)"]
  data.table::setnames(tab, c("Estimate", "Std. Error", "z value", "Pr(>|z|)"),
    c("estimate", "standard_error", "z_value", "p_value"),
    skip_absent = TRUE
  )
  tab[, `:=`(predictor = sub("^z_", "", term), p_value_fdr = stats::p.adjust(p_value, method = "BH"), n_species = nrow(model_data))]
  tab
}

two_stage_draws <- vector("list", two_stage_replicates)
two_stage_sizes <- vector("list", two_stage_replicates)
for (replicate in seq_len(two_stage_replicates)) {
  ct_draw <- data.table::data.table(
    predicted_species = main$data$predicted_species,
    ct90 = vapply(main$data$predicted_species, DrawCt90Stratified, numeric(1))
  )
  fitted <- FitTwoStageBeta(ct_draw)
  two_stage_draws[[replicate]] <- fitted
  if (!is.null(fitted)) two_stage_draws[[replicate]][, replicate := replicate]
  two_stage_sizes[[replicate]] <- data.table::data.table(
    replicate = replicate,
    n_species = sum(is.finite(ct_draw$ct90)), model_fitted = !is.null(fitted)
  )
  if (replicate %% 100L == 0L) message("Completed CT90 two-stage bootstrap ", replicate, " of ", two_stage_replicates)
}
two_stage_draws <- data.table::rbindlist(two_stage_draws, fill = TRUE)
two_stage_sizes <- data.table::rbindlist(two_stage_sizes)
if (!nrow(two_stage_draws)) stop("No CT90 two-stage bootstrap beta-regression models fitted.")
two_stage_draws[, `:=`(
  predictor_label = predictor_labels[paste0("mean_", predictor)],
  lower_95 = NA_real_, upper_95 = NA_real_
)]
two_stage_summary <- two_stage_draws[, .(
  fitted_models = data.table::uniqueN(replicate), median_estimate = median(estimate),
  ci_lower = quantile(estimate, .025), ci_upper = quantile(estimate, .975),
  probability_negative = mean(estimate < 0), probability_positive = mean(estimate > 0),
  fdr_significant_fraction = mean(p_value_fdr < .05)
), by = .(predictor, predictor_label)]
two_stage_overall <- two_stage_sizes[, .(
  total_replicates = .N, fitted_fraction = mean(model_fitted),
  median_n_species = median(n_species), min_n_species = min(n_species), max_n_species = max(n_species)
)]
two_stage_plot <- ggplot2::ggplot(two_stage_summary, ggplot2::aes(median_estimate, reorder(predictor_label, median_estimate))) +
  ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey45") +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = ci_lower, xmax = ci_upper), height = .14, colour = "#0072B2") +
  ggplot2::geom_point(size = 2.4, colour = "#0072B2") +
  ggplot2::labs(
    title = "Two-stage bootstrap: Raven traits and CT90", x = "Bootstrap coefficient distribution (2.5%--97.5%)", y = NULL,
    caption = "Records were resampled within predicted species and original confidence stratum; CT90 and the beta regression were refitted in every replicate."
  ) +
  ggplot2::theme_classic(base_size = 10)
data.table::fwrite(two_stage_draws, file.path(output_dir, "ct90_two_stage_stratified_bootstrap_coefficient_draws.csv"))
data.table::fwrite(two_stage_sizes, file.path(output_dir, "ct90_two_stage_stratified_bootstrap_replicate_summary.csv"))
data.table::fwrite(two_stage_summary, file.path(output_dir, "ct90_two_stage_stratified_bootstrap_coefficient_summary.csv"))
data.table::fwrite(two_stage_overall, file.path(output_dir, "ct90_two_stage_stratified_bootstrap_overall_summary.csv"))
ggplot2::ggsave(file.path(output_dir, "ct90_two_stage_stratified_bootstrap_coefficients.png"), two_stage_plot, width = 8.2, height = 5.2, units = "in", dpi = 300)
supplementary_figure_dir <- file.path("outputs/work/figures", "supplementary", "03_vocal_traits_and_ct90")
dir.create(supplementary_figure_dir, recursive = TRUE, showWarnings = FALSE)
file.copy(
  file.path(output_dir, "ct90_two_stage_stratified_bootstrap_coefficients.png"),
  file.path(supplementary_figure_dir, "Figure_S03_CT90_two_stage_bootstrap.png"),
  overwrite = TRUE
)
writeLines(c(
  "# Direct CT90--Raven trait model",
  "",
  "The four predictors are minimum frequency, bandwidth, duration, and note rate; they are the same pre-specified orthogonal trait set used in the standardised Perch decoder.",
  "This is a species-level maximum-likelihood beta regression for 68 CT90-estimable species, using CT90 on the original BirdNET confidence scale. It quantifies limited explanatory association, not causal feature attribution.",
  "A stratified two-stage bootstrap propagates uncertainty from species-level CT90 calibration into the trait model by resampling reviewed detections within predicted species and original confidence class, recalculating CT90, and refitting the beta regression.",
  "FP-EN and FP-TC proportion models are intentionally excluded because validation-cap structure, zero inflation, and overdispersion made them unsuitable for inference."
), file.path(output_dir, "README.md"))
message("Direct CT90--Raven trait model written to: ", output_dir)

# Supplementary audit of species-level calibration stability, validation
# inclusion probabilities, clustered dependence, and second-stage composition.
evalq({
# Supplementary CT90 robustness audit.
#
# This module evaluates model stability, stratified-sampling inclusion,
# dependence among reviewed detections, and variable second-stage composition.
# It does not replace the pre-specified maximum-likelihood CT90 analysis.

required <- c("data.table", "betareg", "brglm2")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required package(s): ", paste(missing, collapse = ", "))

# Keep this module self-contained when sourced by the unified workflow or run
# independently during an audit.
`%chin%` <- data.table::`%chin%`

if (!exists("res")) res <- file.path("outputs/work/analysis", "_technical_workspace", "analysis_data", "approved", "results")
output_dir <- file.path(res, "ct90_sensitivity")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

validation <- data.table::fread(file.path("data", "01_validation", "birdnet_validation_clean.csv"))
birdnet <- data.table::fread(file.path("outputs", "derived_inputs", "birdnet_full_output_clean.csv"))
ct <- data.table::fread(file.path(res, "ct90_by_species.csv"))
bootstrap_draws <- data.table::fread(file.path(res, "ct90_bootstrap_draws.csv"))
BootstrapSummary <- data.table::fread(file.path(res, "ct90_bootstrap_summary.csv"))
trait_data <- data.table::fread(file.path(res, "ct90_raven_traits", "ct90_four_trait_model_data.csv"))

binary <- validation[
  error_class %chin% c("TP", "FP_EN", "FP_TC") & is.finite(detection_confidence) &
    detection_confidence >= .25 & detection_confidence <= 1,
  .(detection_key, predicted_species, detection_confidence,
    confidence_bin = as.character(confidence_bin), y = as.integer(error_class == "TP"),
    source_point, source_date_folder, source_source_file
  )
]
mixed <- binary[, .(n_tp = sum(y), n_fp = sum(1L - y)), by = predicted_species][n_tp > 0 & n_fp > 0]
if (nrow(mixed) != 98L) stop("Expected 98 mixed-outcome predicted taxa; found ", nrow(mixed), ".")

CtFromFit <- function(fit) {
  if (is.null(fit) || inherits(fit, "error")) {
    return(NA_real_)
  }
  b <- stats::coef(fit)
  if (length(b) < 2L || !all(is.finite(b)) || b[2] <= 0) {
    return(NA_real_)
  }
  as.numeric((stats::qlogis(.90) - b[1]) / b[2])
}

FitGlmCaptured <- function(x, weights = NULL) {
  warnings <- character()
  fit <- withCallingHandlers(
    tryCatch(
      if (is.null(weights)) {
        stats::glm(y ~ detection_confidence, x, family = stats::binomial())
      } else {
        stats::glm(y ~ detection_confidence, x, family = stats::binomial(), weights = weights)
      },
      error = identity
    ),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = fit, warnings = paste(unique(warnings), collapse = " | "))
}

SeparationStatus <- function(x) {
  x0 <- x[y == 0, detection_confidence]
  x1 <- x[y == 1, detection_confidence]
  complete <- max(x0) < min(x1) || max(x1) < min(x0)
  quasi <- !complete && (max(x0) <= min(x1) || max(x1) <= min(x0))
  if (complete) "complete" else if (quasi) "quasi" else "none"
}

LeaveOneOutMaxShift <- function(x, full_ct) {
  if (!is.finite(full_ct) || nrow(x) <= 3L) {
    return(NA_real_)
  }
  values <- vapply(seq_len(nrow(x)), function(i) {
    z <- x[-i]
    if (data.table::uniqueN(z$y) < 2L) {
      return(NA_real_)
    }
    CtFromFit(suppressWarnings(tryCatch(stats::glm(y ~ detection_confidence, z,
      family = stats::binomial()
    ), error = function(e) NULL)))
  }, numeric(1))
  if (!any(is.finite(values))) NA_real_ else max(abs(values - full_ct), na.rm = TRUE)
}

# Species-level diagnostics and established bias-reduced logistic calibration.
diagnostics <- data.table::rbindlist(lapply(sort(mixed$predicted_species), function(species) {
  x <- binary[predicted_species == species]
  conventional <- FitGlmCaptured(x)
  fit <- conventional$fit
  if (inherits(fit, "error")) {
    b <- se <- c(NA_real_, NA_real_)
    converged <- FALSE
  } else {
    b <- stats::coef(fit)
    se <- sqrt(diag(stats::vcov(fit)))
    converged <- isTRUE(fit$converged)
  }
  br_fit <- suppressWarnings(tryCatch(stats::glm(
    y ~ detection_confidence, x,
    family = stats::binomial(),
    method = brglm2::brglmFit, type = "AS_mean",
    control = brglm2::brglm_control(maxit = 1000, epsilon = 1e-10)
  ), error = function(e) NULL))
  br_b <- if (is.null(br_fit)) c(NA_real_, NA_real_) else stats::coef(br_fit)
  glm_ct <- CtFromFit(fit)
  br_ct <- CtFromFit(br_fit)
  data.table::data.table(
    predicted_species = species, n_reviewed = nrow(x), n_tp = sum(x$y), n_fp = sum(1L - x$y),
    n_source_files = data.table::uniqueN(x$source_source_file),
    n_point_days = data.table::uniqueN(paste(x$source_point, x$source_date_folder)),
    glm_intercept = b[1], glm_slope = b[2], glm_se_intercept = se[1], glm_se_slope = se[2],
    glm_converged = converged, glm_warnings = conventional$warnings,
    separation = SeparationStatus(x), ct90_glm = glm_ct,
    brglm_intercept = br_b[1], brglm_slope = br_b[2], ct90_brglm = br_ct,
    brglm_minus_glm_ct90 = br_ct - glm_ct,
    leave_one_out_max_ct90_shift = LeaveOneOutMaxShift(x, glm_ct)
  )
}))
diagnostics <- merge(diagnostics,
  ct[, .(predicted_species, primary_category = category, primary_ct90_raw = ct90_raw)],
  by = "predicted_species", all.x = TRUE
)
diagnostics <- merge(diagnostics,
  BootstrapSummary[, .(
    predicted_species, ct90_ci_lower, ct90_ci_upper,
    probability_within_sampled_range
  )],
  by = "predicted_species", all.x = TRUE
)
diagnostics[, `:=`(
  numerical_fit_issue = !glm_converged | separation != "none" | nchar(glm_warnings) > 0,
  penalization_sensitive = is.finite(brglm_minus_glm_ct90) & abs(brglm_minus_glm_ct90) > .10,
  single_record_sensitive = is.finite(leave_one_out_max_ct90_shift) & leave_one_out_max_ct90_shift > .10,
  limited_outcome_replication = n_tp < 5 | n_fp < 5
)]
diagnostics[, stability_class := data.table::fcase(
  numerical_fit_issue, "Numerically unstable or separated",
  penalization_sensitive | single_record_sensitive, "Point-estimate sensitive",
  limited_outcome_replication, "Limited outcome replication",
  primary_category == "CT90 estimable" & probability_within_sampled_range < .80, "Bootstrap range-unstable",
  default = "Stable by diagnostic criteria"
)]
data.table::fwrite(diagnostics, file.path(output_dir, "species_level_CT90_diagnostics.csv"))

# Exact audit of the validation-sampling rule and within-stratum confidence
# position. The retained BirdNET output already begins at confidence 0.25.
bin_levels <- c("0.250-0.399", "0.400-0.699", "0.700-0.899", "0.900-1.000")
birdnet[, confidence_bin := as.character(cut(detection_confidence,
  breaks = c(.25, .40, .70, .90, Inf), labels = bin_levels, right = FALSE
))]
output_strata <- birdnet[, .(n_output = .N), by = .(predicted_species, confidence_bin)]
reviewed_strata <- validation[, .(n_reviewed = .N),
  by = .(predicted_species, confidence_bin = as.character(confidence_bin))
]
sampling <- merge(output_strata, reviewed_strata,
  by = c("predicted_species", "confidence_bin"), all = TRUE
)
sampling[is.na(n_output), n_output := 0L]
sampling[is.na(n_reviewed), n_reviewed := 0L]
sampling[, `:=`(
  expected_reviewed = pmin(20L, n_output),
  protocol_compliant = n_reviewed == pmin(20L, n_output),
  sampling_fraction = data.table::fifelse(n_output > 0, n_reviewed / n_output, NA_real_),
  inverse_inclusion_weight = data.table::fifelse(n_reviewed > 0, n_output / n_reviewed, NA_real_)
)]
data.table::fwrite(sampling, file.path(output_dir, "species_stratum_sampling_fractions.csv"))

birdnet[, confidence_rank := data.table::frank(detection_confidence, ties.method = "average") / (.N + 1),
  by = .(predicted_species, confidence_bin)
]
rank_audit <- birdnet[detection_key %chin% validation$detection_key,
  .(mean_selected_rank = mean(confidence_rank), n_selected = .N),
  by = .(predicted_species, confidence_bin)
]
rank_audit <- merge(rank_audit,
  sampling[, .(predicted_species, confidence_bin, n_output, sampling_fraction)],
  by = c("predicted_species", "confidence_bin"), all.x = TRUE
)
rank_test <- stats::t.test(rank_audit[sampling_fraction < 1, mean_selected_rank], mu = .5)
protocol_summary <- data.table::data.table(
  full_output_detections = nrow(birdnet), reviewed_detections = nrow(validation),
  reviewed_keys_found_in_output = sum(validation$detection_key %chin% birdnet$detection_key),
  species_strata = nrow(sampling), protocol_noncompliant_strata = sampling[protocol_compliant == FALSE, .N],
  noncensus_strata = rank_audit[sampling_fraction < 1, .N],
  mean_selected_confidence_rank = mean(rank_audit[sampling_fraction < 1, mean_selected_rank]),
  rank_mean_ci_lower = rank_test$conf.int[1], rank_mean_ci_upper = rank_test$conf.int[2],
  rank_mean_test_p = rank_test$p.value
)
data.table::fwrite(rank_audit, file.path(output_dir, "within_stratum_confidence_rank_audit.csv"))
data.table::fwrite(protocol_summary, file.path(output_dir, "sampling_protocol_summary.csv"))

# Helpers for the downstream four-trait beta regressions.
trait_cols <- c("mean_f_min_hz", "mean_bandwidth_hz", "mean_duration_s", "mean_note_rate_hz")
z_cols <- paste0("z_", trait_cols)
StandardizeTraits <- function(x) {
  x <- data.table::copy(x)
  x[, (z_cols) := lapply(.SD, function(v) as.numeric(scale(v))), .SDcols = trait_cols]
  x
}
FitBeta <- function(x, scenario, interval_type = "Wald") {
  if (nrow(x) < 20L) {
    return(NULL)
  }
  fit <- suppressWarnings(tryCatch(betareg::betareg(stats::reformulate(z_cols, response = "ct90"),
    data = x, link = "logit", link.phi = "log", type = "ML"
  ), error = function(e) NULL))
  if (is.null(fit)) {
    return(NULL)
  }
  tab <- data.table::as.data.table(stats::coef(base::summary(fit))$mean, keep.rownames = "term")
  tab <- tab[term != "(Intercept)", .(term, estimate = Estimate, standard_error = `Std. Error`, p_value = `Pr(>|z|)`)]
  tab[, `:=`(
    lower = estimate - 1.96 * standard_error, upper = estimate + 1.96 * standard_error,
    p_value_fdr = stats::p.adjust(p_value, "BH"), scenario = scenario,
    n_species = nrow(x), interval_type = interval_type
  )]
  tab
}

primary <- StandardizeTraits(trait_data)
point_models <- list(FitBeta(primary, "Primary conventional CT90"))

# Targeted bias reduction: replace MLE thresholds only for explicitly
# separated/non-converged fits; global bias reduction is a conservative
# estimator-and-composition sensitivity.
hybrid <- diagnostics[
  primary_category == "CT90 estimable",
  .(predicted_species, ct90 = data.table::fifelse(
    separation != "none" | !glm_converged,
    ct90_brglm, ct90_glm
  ))
][ct90 > .25 & ct90 < 1]
hybrid <- merge(hybrid, trait_data[, c("predicted_species", trait_cols), with = FALSE], by = "predicted_species")
point_models[[2]] <- FitBeta(StandardizeTraits(hybrid), "Bias reduction for separated/non-converged fits")

global_br <- diagnostics[
  primary_category == "CT90 estimable" & ct90_brglm > .25 & ct90_brglm < 1,
  .(predicted_species, ct90 = ct90_brglm)
]
global_br <- merge(global_br, trait_data[, c("predicted_species", trait_cols), with = FALSE], by = "predicted_species")
point_models[[3]] <- FitBeta(StandardizeTraits(global_br), "Global bias-reduced calibration")

# Inverse-inclusion-weighted point thresholds. First-stage weighted standard
# errors are not interpreted as design-correct uncertainty.
weight_lookup <- sampling[
  n_reviewed > 0,
  .(predicted_species, confidence_bin, inverse_inclusion_weight)
]
weighted_binary <- merge(binary, weight_lookup,
  by = c("predicted_species", "confidence_bin"), all.x = TRUE
)
weighted_ct <- data.table::rbindlist(lapply(ct[category == "CT90 estimable", predicted_species], function(species) {
  x <- weighted_binary[predicted_species == species]
  fit <- FitGlmCaptured(x, x$inverse_inclusion_weight)$fit
  data.table::data.table(predicted_species = species, ct90 = CtFromFit(fit))
}))
weighted_set <- merge(weighted_ct[ct90 > .25 & ct90 < 1],
  trait_data[, c("predicted_species", trait_cols), with = FALSE],
  by = "predicted_species"
)
point_models[[4]] <- FitBeta(StandardizeTraits(weighted_set), "Inverse-inclusion-weighted CT90")
point_coefficients <- data.table::rbindlist(point_models, fill = TRUE)
data.table::fwrite(point_coefficients, file.path(output_dir, "CT90_trait_point_sensitivity_coefficients.csv"))

# Reusable cluster bootstrap. Frequency weights are exactly equivalent to
# physical replication of every record from a sampled block.
ClusterBootstrap <- function(block_variable, seed, replicates = 500L) {
  set.seed(seed)
  species <- ct[category == "CT90 estimable", predicted_species]
  data.table::rbindlist(lapply(sort(species), function(sp) {
    x <- data.table::copy(binary[predicted_species == sp])
    x[, block := get(block_variable)]
    blocks <- unique(x$block)
    data.table::rbindlist(lapply(seq_len(replicates), function(iteration) {
      selected <- sample(blocks, length(blocks), replace = TRUE)
      multiplicity <- table(selected)
      b <- data.table::copy(x)
      b[, cluster_weight := as.numeric(multiplicity[block])]
      b <- b[cluster_weight > 0]
      if (data.table::uniqueN(b$y) < 2L) {
        return(data.table::data.table(replicate = iteration, status = "one_outcome", ct90 = NA_real_))
      }
      fit <- suppressWarnings(tryCatch(stats::glm(y ~ detection_confidence, b,
        family = stats::binomial(), weights = cluster_weight
      ), error = function(e) NULL))
      value <- CtFromFit(fit)
      status <- if (!is.finite(value)) "failed" else if (value < .25) "below" else if (value > 1) "above" else "within"
      data.table::data.table(replicate = iteration, status = status, ct90 = value)
    }))[, predicted_species := sp]
  }))
}

binary[, point_day := paste(source_point, source_date_folder, sep = "__")]
file_draws <- ClusterBootstrap("source_source_file", 20261029)
point_day_draws <- ClusterBootstrap("point_day", 20261031)

BootstrapBeta <- function(draws, scenario) {
  traits <- StandardizeTraits(trait_data)[, c("predicted_species", z_cols), with = FALSE]
  coefficients <- data.table::rbindlist(lapply(sort(unique(draws$replicate)), function(iteration) {
    x <- draws[replicate == iteration & status == "within", .(predicted_species, ct90)]
    x <- merge(x, traits, by = "predicted_species")
    if (nrow(x) < 25L) {
      return(NULL)
    }
    fit <- suppressWarnings(tryCatch(betareg::betareg(stats::reformulate(z_cols, response = "ct90"),
      data = x, link = "logit", link.phi = "log", type = "ML"
    ), error = function(e) NULL))
    if (is.null(fit)) {
      return(NULL)
    }
    tab <- data.table::as.data.table(stats::coef(base::summary(fit))$mean, keep.rownames = "term")
    tab <- tab[term != "(Intercept)", .(term, estimate = Estimate, p_value = `Pr(>|z|)`)]
    tab[, `:=`(
      replicate = iteration, n_species = nrow(x),
      p_value_fdr = stats::p.adjust(p_value, "BH"), scenario = scenario
    )]
    tab
  }), fill = TRUE)
  summary <- coefficients[, .(
    n_species = median(n_species), n_species_min = min(n_species), n_species_max = max(n_species),
    estimate = median(estimate), lower = quantile(estimate, .025), upper = quantile(estimate, .975),
    proportion_negative = mean(estimate < 0), fdr_significant_fraction = mean(p_value_fdr < .05),
    interval_type = "Bootstrap percentile"
  ), by = .(scenario, term)]
  list(draws = coefficients, summary = summary)
}

file_beta <- BootstrapBeta(file_draws, "Source-file cluster bootstrap")
point_day_beta <- BootstrapBeta(point_day_draws, "Source-point x date cluster bootstrap")

# Existing variable-composition bootstrap reconstructed from archived draws.
bootstrap_draws[, status := data.table::fcase(
  bootstrap_status == "within_0_25_1", "within",
  bootstrap_status == "below_0_25", "below",
  bootstrap_status == "above_1", "above",
  default = "failed"
)]
data.table::setnames(bootstrap_draws, "ct90_raw", "ct90")
variable_beta <- BootstrapBeta(bootstrap_draws, "Variable-composition bootstrap")

# Fixed-composition conditional bootstrap samples one valid in-range threshold
# for each of the same 68 species in every replicate.
set.seed(20261030)
eligible_species <- ct[category == "CT90 estimable", predicted_species]
valid_by_species <- split(
  bootstrap_draws[status == "within", ct90],
  bootstrap_draws[status == "within", predicted_species]
)
fixed_draws <- data.table::rbindlist(lapply(seq_len(1000L), function(iteration) {
  data.table::data.table(
    replicate = iteration, status = "within",
    predicted_species = eligible_species,
    ct90 = vapply(eligible_species, function(sp) sample(valid_by_species[[sp]], 1), numeric(1))
  )
}))
fixed_beta <- BootstrapBeta(fixed_draws, "Fixed-68 conditional bootstrap")

bootstrap_coefficients <- data.table::rbindlist(list(
  variable_beta$draws, fixed_beta$draws, file_beta$draws, point_day_beta$draws
), fill = TRUE)
bootstrap_summaries <- data.table::rbindlist(list(
  variable_beta$summary, fixed_beta$summary, file_beta$summary, point_day_beta$summary
), fill = TRUE)
data.table::fwrite(bootstrap_summaries, file.path(output_dir, "CT90_trait_bootstrap_sensitivity_summary.csv"))

# Compact reader-facing note-rate comparison table.
point_note <- point_coefficients[
  term == "z_mean_note_rate_hz",
  .(scenario, n_species,
    n_species_min = NA_integer_, n_species_max = NA_integer_,
    estimate, lower, upper, robustness_value = p_value_fdr,
    robustness_metric = "FDR-adjusted p", interval_type
  )
]
boot_note <- bootstrap_summaries[
  term == "z_mean_note_rate_hz",
  .(scenario, n_species, n_species_min, n_species_max, estimate, lower, upper,
    robustness_value = proportion_negative,
    robustness_metric = "Proportion negative", interval_type
  )
]
scenario_order <- c(
  "Primary conventional CT90", "Bias reduction for separated/non-converged fits",
  "Inverse-inclusion-weighted CT90", "Variable-composition bootstrap",
  "Fixed-68 conditional bootstrap", "Source-file cluster bootstrap",
  "Source-point x date cluster bootstrap", "Global bias-reduced calibration"
)
comparison <- data.table::rbindlist(list(point_note, boot_note), fill = TRUE)
comparison[, scenario := factor(scenario, levels = scenario_order)]
data.table::setorder(comparison, scenario)
comparison[, scenario := as.character(scenario)]
data.table::fwrite(comparison, file.path(output_dir, "Table_S05_note_rate_sensitivity.csv"))

# Compact summaries used in the supplementary text.
inclusion <- bootstrap_draws[predicted_species %chin% eligible_species,
  .(inclusion_frequency = mean(status == "within")),
  by = predicted_species
]
inclusion <- merge(inclusion, trait_data[, c("predicted_species", "ct90", "n_binary", trait_cols), with = FALSE],
  by = "predicted_species"
)
association <- data.table::rbindlist(lapply(c("ct90", "n_binary", trait_cols), function(variable) {
  test <- suppressWarnings(stats::cor.test(inclusion$inclusion_frequency, inclusion[[variable]],
    method = "spearman", exact = FALSE
  ))
  data.table::data.table(variable = variable, spearman_rho = unname(test$estimate), p_value = test$p.value)
}))
association[, p_value_fdr := stats::p.adjust(p_value, "BH")]
data.table::fwrite(inclusion, file.path(output_dir, "species_bootstrap_inclusion_frequency.csv"))
data.table::fwrite(association, file.path(output_dir, "inclusion_frequency_associations.csv"))

concentration <- binary[predicted_species %chin% eligible_species, .(
  n_records = .N, n_source_files = data.table::uniqueN(source_source_file),
  n_point_days = data.table::uniqueN(point_day), n_source_points = data.table::uniqueN(source_point),
  n_dates = data.table::uniqueN(source_date_folder)
), by = predicted_species]
data.table::fwrite(concentration, file.path(output_dir, "detection_cluster_coverage_by_species.csv"))

message("CT90 sensitivity audit written to: ", output_dir)
}, envir = environment())

# Exploratory visualization of acoustic trait space and BirdNET validation
# response categories. This is descriptive: group separation is not treated as
# a formal test of multivariate group differences.

required_packages <- c("data.table", "ggplot2")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install: ", paste(missing_packages, collapse = ", "))
library(data.table)
library(ggplot2)

analysis_root <- file.path("outputs/work/analysis", "_technical_workspace", "analysis_data")
dir.create(analysis_root, recursive = TRUE, showWarnings = FALSE)
traits_file <- file.path("outputs", "derived_inputs", "vocal_traits_species_means_confirmed_validation.csv")
validation_file <- file.path("data", "01_validation", "birdnet_validation_clean.csv")
ct_file <- file.path(analysis_root, "approved", "results", "ct90_by_species.csv")
output_dir <- file.path(analysis_root, "approved", "results", "acoustic_space")
if (!all(file.exists(c(traits_file, validation_file, ct_file)))) stop("Missing clean trait, validation, or CT90 input.")
unlink(output_dir, recursive = TRUE, force = TRUE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

trait_variables <- c("mean_f_min_hz", "mean_bandwidth_hz", "mean_duration_s", "mean_duration_90_percent_s", "mean_n_notes", "mean_note_rate_hz")
trait_labels <- c(
  mean_f_min_hz = "Minimum frequency", mean_bandwidth_hz = "Bandwidth",
  mean_duration_s = "Duration", mean_duration_90_percent_s = "Duration 90%",
  mean_n_notes = "Number of notes", mean_note_rate_hz = "Note rate"
)
category_levels <- c("TP only", "CT90 < 0.25", "CT90 estimable", "CT90 > 1.00", "Non-positive slope")
category_colours <- c(
  "TP only" = "#56B4E9", "CT90 < 0.25" = "#66A61E",
  "CT90 estimable" = "#0072B2", "CT90 > 1.00" = "#E6AB02", "Non-positive slope" = "#D95F02"
)

traits <- data.table::fread(traits_file)
validation <- data.table::fread(validation_file)
ct <- data.table::fread(ct_file)
prediction_slugs <- unique(validation[, .(predicted_species, predicted_species_slug)])
ct <- merge(ct, prediction_slugs, by = "predicted_species", all.x = TRUE)
if (anyNA(ct$predicted_species_slug) || anyDuplicated(ct$predicted_species)) stop("Could not uniquely link CT90 taxa to trait species slugs.")

data <- merge(ct[, .(predicted_species, predicted_species_slug, category, ct90, ct90_raw, n_binary, n_tp, n_fp)],
  traits,
  by.x = "predicted_species_slug", by.y = "confirmed_species_slug", all.x = TRUE
)
if (nrow(data) != 150L || anyNA(data$trait_profile_available) || any(!data$trait_profile_available)) stop("Expected vocal profiles for all 150 CT90 target species.")
if (any(!is.finite(as.matrix(data[, ..trait_variables])))) stop("Non-finite balanced PCA input trait detected.")
data[, category := factor(category, levels = category_levels)]

pca <- prcomp(scale(data[, ..trait_variables]), center = FALSE, scale. = FALSE)
variance <- data.table::data.table(
  component = paste0("PC", 1:length(pca$sdev)), eigenvalue = pca$sdev^2,
  variance_explained = pca$sdev^2 / sum(pca$sdev^2), cumulative_variance = cumsum(pca$sdev^2 / sum(pca$sdev^2))
)
scores <- cbind(data[, .(predicted_species, predicted_species_slug, scientific_name, category, ct90, ct90_raw, n_binary, n_tp, n_fp)], data.table::as.data.table(pca$x))
scores[, category := factor(category, levels = category_levels)]
loadings <- data.table::as.data.table(pca$rotation, keep.rownames = "variable")
loadings[, label := trait_labels[variable]]
loadings_pc12 <- loadings[variable %chin% trait_variables, .(variable, label, PC1, PC2)]
loadings_pc12[, `:=`(PC1 = PC1 * 2.4, PC2 = PC2 * 2.4)]

category_counts <- scores[, .N, by = category]
category_centroids <- scores[, .(PC1 = mean(PC1), PC2 = mean(PC2), PC3 = mean(PC3), n_species = .N), by = category]
ellipse_scores <- merge(scores, category_counts[N >= 3, .(category)], by = "category")

category_plot <- ggplot2::ggplot(scores, ggplot2::aes(x = PC1, y = PC2, colour = category)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey88") +
  ggplot2::geom_vline(xintercept = 0, colour = "grey88") +
  ggplot2::stat_ellipse(data = ellipse_scores, ggplot2::aes(group = category, colour = category), type = "norm", level = .68, linewidth = .8, linetype = "dashed", show.legend = FALSE) +
  ggplot2::geom_point(size = 2.6, alpha = .78) +
  ggplot2::geom_point(
    data = category_centroids, ggplot2::aes(x = PC1, y = PC2, colour = category), inherit.aes = FALSE,
    shape = 4, stroke = 1.3, size = 4.8, show.legend = FALSE
  ) +
  ggplot2::geom_segment(
    data = loadings_pc12, ggplot2::aes(x = 0, y = 0, xend = PC1, yend = PC2, colour = NULL),
    inherit.aes = FALSE, arrow = grid::arrow(length = grid::unit(.14, "cm")), colour = "grey25"
  ) +
  ggplot2::geom_text(
    data = loadings_pc12, ggplot2::aes(x = PC1, y = PC2, label = label, colour = NULL),
    inherit.aes = FALSE, colour = "grey15", size = 2.9, vjust = -0.55
  ) +
  ggplot2::scale_colour_manual(values = category_colours, breaks = category_levels, labels = c("TP-only", "CT90 < 0.25", "CT90 within 0.25-1.00", "CT90 > 1.00", "Non-positive slope"), name = "Validation outcomes category", guide = ggplot2::guide_legend(nrow = 1, byrow = TRUE)) +
  ggplot2::labs(
    title = "Acoustic trait space across BirdNET validation response categories",
    x = sprintf("PC1 (%.1f%%)", 100 * variance[component == "PC1", variance_explained]),
    y = sprintf("PC2 (%.1f%%)", 100 * variance[component == "PC2", variance_explained]),
    caption = "Points: species; crosses: category centroids; dashed ellipses: 68% normal-dispersion contours for categories with >=3 species. This is descriptive, not a test of group differences."
  ) +
  ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(legend.position = "top")
ggplot2::ggsave(file.path(output_dir, "acoustic_space_by_ct90_category.png"), category_plot,
  width = 10.5, height = 7.5, units = "in", dpi = 300
)

estimable_scores <- scores[category == "CT90 estimable"]
ct90_plot <- ggplot2::ggplot(estimable_scores, ggplot2::aes(x = PC1, y = PC2, colour = ct90)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey88") +
  ggplot2::geom_vline(xintercept = 0, colour = "grey88") +
  ggplot2::geom_point(size = 3, alpha = .9) +
  ggplot2::geom_segment(
    data = loadings_pc12, ggplot2::aes(x = 0, y = 0, xend = PC1, yend = PC2, colour = NULL),
    inherit.aes = FALSE, arrow = grid::arrow(length = grid::unit(.14, "cm")), colour = "grey25"
  ) +
  ggplot2::geom_text(
    data = loadings_pc12, ggplot2::aes(x = PC1, y = PC2, label = label, colour = NULL),
    inherit.aes = FALSE, colour = "grey15", size = 2.9, vjust = -0.55
  ) +
  ggplot2::scale_colour_gradient(low = "#55C7EC", high = "#D73027", name = "CT90") +
  ggplot2::labs(
    title = "Acoustic trait space and continuous CT90 among estimable species",
    x = sprintf("PC1 (%.1f%%)", 100 * variance[component == "PC1", variance_explained]),
    y = sprintf("PC2 (%.1f%%)", 100 * variance[component == "PC2", variance_explained]),
    caption = "The PCA is fitted to all 150 CT90 target species. Colours show CT90 only for the 68 estimable species; this is descriptive, not an inferential model."
  ) +
  ggplot2::theme_classic(base_size = 11)
ggplot2::ggsave(file.path(output_dir, "acoustic_space_continuous_ct90_estimable_species.png"), ct90_plot,
  width = 10, height = 7.2, units = "in", dpi = 300
)

data.table::fwrite(variance, file.path(output_dir, "acoustic_space_pca_variance.csv"))
data.table::fwrite(loadings, file.path(output_dir, "acoustic_space_pca_loadings.csv"))
data.table::fwrite(scores, file.path(output_dir, "acoustic_space_pca_scores_all_target_species.csv"))
data.table::fwrite(category_counts, file.path(output_dir, "acoustic_space_category_counts.csv"))
data.table::fwrite(category_centroids, file.path(output_dir, "acoustic_space_category_centroids.csv"))
writeLines(c(
  "# Exploratory acoustic-space visualization", "",
  "PCA inputs are minimum frequency, bandwidth, duration, duration 90%, number of notes, and note rate; each trait was z-standardized.",
  "The PCA is fitted to all 150 BirdNET-predicted species with at least one manually confirmed true positive, allowing the full CT90 outcome spectrum to be displayed.",
  "Response-category ellipses are descriptive dispersion contours, not significance tests. The two CT90 < 0.25 species are displayed as points without an ellipse.",
  "The continuous CT90 plot is restricted to the 68 estimable species but retains the PCA coordinates fitted using all 150 target species.",
  "Use this visualization to motivate the mechanistic models; do not use it as the primary inferential test of trait effects."
), file.path(output_dir, "README.md"))
message("Acoustic-space response review written to: ", output_dir)



# 3.3 — Acoustic and phylogenetic proximity ----
message("3.3 — Acoustic and phylogenetic proximity")
# Conservative sensitivity analysis: FP-TC proximity against alternatives
# confirmed at the same recorder point, rather than elsewhere in the locality.
required_packages <- c("data.table", "ggplot2")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install: ", paste(missing_packages, collapse = ", "))
library(data.table)
library(ggplot2)

set.seed(20260828)
n_permutations <- 10000L
input_dir <- file.path("data", "02_acoustic", "perch_embeddings")
embedding_file <- file.path(input_dir, "perch_clip_embeddings.csv")
manifest_file <- file.path(input_dir, "perch_clip_manifest.csv")
validation_file <- file.path("data", "01_validation", "birdnet_validation_clean.csv")
output_dir <- file.path("outputs/work/analysis", "_technical_workspace", "analysis_data", "approved", "results", "perch_fp_tc")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (!all(file.exists(c(embedding_file, manifest_file, validation_file)))) stop("Create embeddings before running this test.")

embeddings <- data.table::fread(embedding_file)
manifest <- data.table::fread(manifest_file)
validation <- data.table::fread(validation_file)
tp_prediction_slugs <- unique(validation[error_class == "TP" & !is.na(predicted_species_slug) & predicted_species_slug != "", predicted_species_slug])
features <- grep("^perch_", names(embeddings), value = TRUE)
clip_data <- merge(manifest, embeddings, by = "clip_name", all.x = TRUE)
if (nrow(clip_data) != 483L || any(!is.finite(as.matrix(clip_data[, ..features])))) stop("All 483 clips require finite embeddings.")

NormaliseRows <- function(x) x / sqrt(rowSums(x^2))
species_profiles <- clip_data[, lapply(.SD, mean), by = species_slug, .SDcols = features]
profile_matrix <- NormaliseRows(as.matrix(species_profiles[, ..features]))
rownames(profile_matrix) <- species_profiles$species_slug

confirmed_point <- validation[error_class %chin% c("TP", "FP_TC") & !is.na(actual_species_slug) & actual_species_slug != "" & !is.na(source_point) & source_point != "", .(source_point, species_slug = actual_species_slug)]
confirmed_point <- unique(confirmed_point[species_slug %chin% species_profiles$species_slug])
candidates <- confirmed_point[, .(candidate_species = list(sort(unique(species_slug)))), by = source_point]

pairs <- validation[error_class == "FP_TC" & !is.na(actual_species_slug) & actual_species_slug != "" & !is.na(source_point) & source_point != "", .(predicted_species_slug, actual_species_slug, source_point)]
pairs <- pairs[predicted_species_slug %chin% tp_prediction_slugs]
pairs <- pairs[predicted_species_slug != actual_species_slug]
pairs <- pairs[predicted_species_slug %chin% species_profiles$species_slug & actual_species_slug %chin% species_profiles$species_slug]
pairs <- pairs[, .(n_validated_confusions = .N), by = .(predicted_species_slug, actual_species_slug, source_point)]
pairs <- merge(pairs, candidates, by = "source_point", all.x = TRUE)
pairs[, candidate_species := Map(function(x, predicted) setdiff(x, predicted), candidate_species, predicted_species_slug)]
pairs <- pairs[lengths(candidate_species) >= 2L]
if (!nrow(pairs)) stop("No source-point FP-TC pairs have at least two candidate species.")

DistanceBetween <- function(first, second) 1 - sum(profile_matrix[first, ] * profile_matrix[second, ])
pairs[, acoustic_cosine_distance := mapply(DistanceBetween, predicted_species_slug, actual_species_slug)]
observed <- mean(pairs$acoustic_cosine_distance)
observed_weighted <- weighted.mean(pairs$acoustic_cosine_distance, pairs$n_validated_confusions)
null_means <- numeric(n_permutations)
null_weighted_means <- numeric(n_permutations)
for (iteration in seq_len(n_permutations)) {
  null_actual <- mapply(function(x) sample(x, 1L), pairs$candidate_species)
  null_distances <- mapply(DistanceBetween, pairs$predicted_species_slug, null_actual)
  null_means[iteration] <- mean(null_distances)
  null_weighted_means[iteration] <- weighted.mean(null_distances, pairs$n_validated_confusions)
}

results <- data.table::data.table(
  statistic = c("Unique FP-TC pairs", "FP-TC pairs weighted by validated-event count"),
  observed_mean_cosine_distance = c(observed, observed_weighted),
  null_mean = c(mean(null_means), mean(null_weighted_means)),
  null_ci_lower = c(quantile(null_means, .025), quantile(null_weighted_means, .025)),
  null_ci_upper = c(quantile(null_means, .975), quantile(null_weighted_means, .975)),
  lower_tail_permutation_p = c((1 + sum(null_means <= observed)) / (1 + n_permutations), (1 + sum(null_weighted_means <= observed_weighted)) / (1 + n_permutations)),
  n_observed_pairs = nrow(pairs), n_points = data.table::uniqueN(pairs$source_point), n_permutations = n_permutations
)
data.table::fwrite(results, file.path(output_dir, "fp_tc_perch_source_point_null_results.csv"))
data.table::fwrite(pairs, file.path(output_dir, "fp_tc_perch_source_point_pairs.csv"))
data.table::fwrite(data.table::data.table(null_mean_cosine_distance = null_means, null_weighted_mean_cosine_distance = null_weighted_means), file.path(output_dir, "fp_tc_perch_source_point_null_draws.csv"))

plot_data <- rbind(data.table::data.table(distance = null_means, statistic = "Unique pairs"), data.table::data.table(distance = null_weighted_means, statistic = "Weighted pairs"))
observed_data <- data.table::data.table(distance = c(observed, observed_weighted), statistic = c("Unique pairs", "Weighted pairs"))
plot <- ggplot2::ggplot(plot_data, ggplot2::aes(distance)) +
  ggplot2::geom_histogram(bins = 45, fill = "grey75", colour = "white") +
  ggplot2::geom_vline(data = observed_data, ggplot2::aes(xintercept = distance), colour = "#D73027", linewidth = .9) +
  ggplot2::facet_wrap(~statistic, scales = "free_y") +
  ggplot2::labs(title = "FP-TC acoustic proximity: source-point constrained sensitivity", subtitle = "Red line: observed distance; grey: null species sampled among confirmations at the same recorder point", x = "Mean cosine distance", y = "Permutation frequency") +
  ggplot2::theme_classic(base_size = 11)
ggplot2::ggsave(file.path(output_dir, "fp_tc_perch_source_point_null.png"), plot, width = 9, height = 5.2, units = "in", dpi = 300)
message("Source-point constrained test written to: ", output_dir)


# Bootstrap the 2-3 reference recordings per species to test whether the
# source-point-constrained FP-TC proximity result depends on particular
# reference-recording selections. This uses exactly the same pairs and local
# candidate sets as 07_perch_fp_tc_source_point_null.R.
required_packages <- c("data.table", "ggplot2")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install: ", paste(missing_packages, collapse = ", "))
library(data.table)
library(ggplot2)

set.seed(20260828)
n_bootstrap <- 2000L
input_dir <- file.path("data", "02_acoustic", "perch_embeddings")
results_dir <- file.path("outputs/work/analysis", "_technical_workspace", "analysis_data", "approved", "results", "perch_fp_tc")
embedding_file <- file.path(input_dir, "perch_clip_embeddings.csv")
manifest_file <- file.path(input_dir, "perch_clip_manifest.csv")
pairs_file <- file.path(results_dir, "fp_tc_perch_source_point_pairs.csv")
if (!all(file.exists(c(embedding_file, manifest_file, pairs_file)))) stop("Run the Perch proximity test first.")

embeddings <- data.table::fread(embedding_file)
manifest <- data.table::fread(manifest_file)
pairs <- data.table::fread(pairs_file)
features <- grep("^perch_", names(embeddings), value = TRUE)
clip_data <- merge(manifest[, .(clip_name, species_slug)], embeddings, by = "clip_name")
if (nrow(clip_data) != 483L || any(!is.finite(as.matrix(clip_data[, ..features])))) stop("All clip embeddings must be available.")

species <- sort(unique(clip_data$species_slug))
species_index <- setNames(seq_along(species), species)
recording_vectors <- split(as.matrix(clip_data[, ..features]), factor(clip_data$species_slug, levels = species))
recording_vectors <- lapply(recording_vectors, function(x) matrix(x, ncol = length(features)))
candidate_lists <- strsplit(pairs$candidate_species, "|", fixed = TRUE)
predicted_index <- unname(species_index[pairs$predicted_species_slug])
actual_index <- unname(species_index[pairs$actual_species_slug])
candidate_index <- lapply(candidate_lists, function(x) unname(species_index[x]))
weights <- pairs$n_validated_confusions
if (nrow(pairs) != 335L || data.table::uniqueN(pairs$source_point) != 45L ||
  anyNA(predicted_index) || anyNA(actual_index) || any(lengths(candidate_index) < 2L) ||
  any(vapply(candidate_index, anyNA, logical(1)))) {
  stop("Source-point pair audit failed: expected 335 primary-analysis pairs across 45 points with valid candidate sets.")
}

NormaliseRows <- function(x) x / sqrt(rowSums(x^2))
OneDraw <- function() {
  centroids <- matrix(NA_real_, nrow = length(species), ncol = length(features))
  for (index in seq_along(recording_vectors)) {
    vectors <- recording_vectors[[index]]
    sampled <- vectors[sample.int(nrow(vectors), nrow(vectors), replace = TRUE), , drop = FALSE]
    centroids[index, ] <- colMeans(sampled)
  }
  centroids <- NormaliseRows(centroids)
  observed <- 1 - rowSums(centroids[predicted_index, , drop = FALSE] * centroids[actual_index, , drop = FALSE])
  # The mean distance over each local candidate set is the exact expectation
  # of the permutation null used in the primary source-point test.
  null_expected <- vapply(seq_along(candidate_index), function(index) {
    1 - mean(centroids[candidate_index[[index]], , drop = FALSE] %*% centroids[predicted_index[index], ])
  }, numeric(1))
  c(
    observed_mean = mean(observed),
    null_expected_mean = mean(null_expected),
    difference = mean(observed - null_expected),
    observed_weighted_mean = weighted.mean(observed, weights),
    null_expected_weighted_mean = weighted.mean(null_expected, weights),
    weighted_difference = weighted.mean(observed - null_expected, weights)
  )
}

draws <- t(replicate(n_bootstrap, OneDraw()))
draws <- data.table::as.data.table(draws)
draws[, bootstrap_draw := .I]
data.table::setcolorder(draws, c("bootstrap_draw", setdiff(names(draws), "bootstrap_draw")))

SummariseEffect <- function(column) {
  values <- draws[[column]]
  data.table::data.table(
    statistic = column,
    median = median(values),
    ci_lower = quantile(values, .025),
    ci_upper = quantile(values, .975),
    proportion_below_zero = mean(values < 0),
    n_bootstrap = n_bootstrap
  )
}
summary <- data.table::rbindlist(lapply(c("difference", "weighted_difference"), SummariseEffect))
summary[, `:=`(
  n_observed_pairs = nrow(pairs), n_points = data.table::uniqueN(pairs$source_point),
  null_definition = "Mean over candidates confirmed at the same source point"
)]
data.table::fwrite(draws, file.path(results_dir, "fp_tc_perch_reference_bootstrap_draws.csv"))
data.table::fwrite(summary, file.path(results_dir, "fp_tc_perch_reference_bootstrap_summary.csv"))

plot_data <- data.table::melt(draws, id.vars = "bootstrap_draw", measure.vars = c("difference", "weighted_difference"), variable.name = "statistic", value.name = "distance_difference")
plot <- ggplot2::ggplot(plot_data, ggplot2::aes(distance_difference)) +
  ggplot2::geom_histogram(bins = 45, fill = "grey75", colour = "white") +
  ggplot2::geom_vline(xintercept = 0, colour = "#D73027", linewidth = .9) +
  ggplot2::facet_wrap(~statistic, scales = "free_y", labeller = ggplot2::as_labeller(c(difference = "Unique pairs", weighted_difference = "Weighted pairs"))) +
  ggplot2::labs(title = "Reference-recording bootstrap of source-point FP-TC acoustic proximity", subtitle = "Negative values indicate observed FP-TC pairs are closer than alternatives confirmed at the same recorder point", x = "Observed distance minus expected source-point null distance", y = "Bootstrap frequency") +
  ggplot2::theme_classic(base_size = 11)
ggplot2::ggsave(file.path(results_dir, "fp_tc_perch_reference_bootstrap.png"), plot, width = 9, height = 5.2, units = "in", dpi = 300)

message("Reference-recording bootstrap written to: ", results_dir)

# FP-TC phylogenetic proximity under a recorder-point-constrained null model.
#
# Each validated FP-TC pair is compared with a random actual species drawn from
# taxa confirmed at the same source point (TP or FP-TC), excluding the predicted
# taxon. The calculation is repeated across 1,000 pruned BirdTree trees to
# propagate topological and branch-length uncertainty.
required_packages <- c("ape", "data.table", "ggplot2")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install: ", paste(missing_packages, collapse = ", "))
library(ape)
library(data.table)
library(ggplot2)

set.seed(20260829)
n_permutations <- 999L
phylo_input_dir <- file.path("data", "03_phylogenetic")
derived_dir <- file.path("outputs/work/analysis", "_technical_workspace", "analysis_data", "approved", "results", "phylogenetic_fp_tc")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)
tree_file <- file.path(phylo_input_dir, "birdtree_hackett_stage2_pruned_167_1000.tre")
mapping_file <- file.path(phylo_input_dir, "birdtree_taxon_coverage_audit.csv")
validation_file <- file.path("data", "01_validation", "birdnet_validation_clean.csv")
if (!all(file.exists(c(tree_file, mapping_file, validation_file)))) stop("Run 01_audit_and_prune_birdtree.R first.")

mapping <- data.table::fread(mapping_file)
validation <- data.table::fread(validation_file)
tp_prediction_slugs <- unique(validation[error_class == "TP" & !is.na(predicted_species_slug) & predicted_species_slug != "", predicted_species_slug])
if (anyDuplicated(mapping$species_slug) || anyDuplicated(mapping$tree_tip_label)) stop("Taxonomy mapping must be one-to-one.")

# Candidate taxa represent the independently manually confirmed community at a
# recorder point. This is intentionally not based on raw BirdNET detection
# counts, which confound vocal activity with classifier behaviour.
confirmed_point <- validation[
  error_class %chin% c("TP", "FP_TC") & !is.na(actual_species_slug) & actual_species_slug != "" &
    !is.na(source_point) & source_point != "",
  .(source_point, actual_species_slug)
]
confirmed_point <- merge(unique(confirmed_point), mapping[, .(actual_species_slug = species_slug)], by = "actual_species_slug")
candidates <- confirmed_point[, .(candidate_species = list(sort(unique(actual_species_slug)))), by = source_point]

pairs <- validation[
  error_class == "FP_TC" & !is.na(actual_species_slug) & actual_species_slug != "" &
    !is.na(predicted_species_slug) & predicted_species_slug != "" &
    !is.na(source_point) & source_point != "",
  .(predicted_species_slug, actual_species_slug, source_point)
]
pairs <- pairs[predicted_species_slug %chin% tp_prediction_slugs]
pairs <- pairs[predicted_species_slug != actual_species_slug, .(n_validated_confusions = .N), by = .(predicted_species_slug, actual_species_slug, source_point)]
pairs <- merge(pairs, candidates, by = "source_point", all.x = TRUE)
pairs <- merge(pairs, mapping[, .(predicted_species_slug = species_slug, predicted_tip = tree_tip_label)], by = "predicted_species_slug")
pairs <- merge(pairs, mapping[, .(actual_species_slug = species_slug, actual_tip = tree_tip_label)], by = "actual_species_slug")
pairs[, candidate_species := Map(function(x, predicted) setdiff(x, predicted), candidate_species, predicted_species_slug)]
pairs <- pairs[lengths(candidate_species) >= 2L]
if (!nrow(pairs)) stop("No eligible FP-TC pairs with two or more local candidates.")

# Make one set of null candidate draws. Holding the draws fixed across trees
# isolates phylogenetic uncertainty from Monte-Carlo variation.
tip_lookup <- setNames(mapping$tree_tip_label, mapping$species_slug)
all_tips <- mapping$tree_tip_label
predicted_index <- match(pairs$predicted_tip, all_tips)
actual_index <- match(pairs$actual_tip, all_tips)
candidate_indices <- lapply(pairs$candidate_species, function(x) match(unname(tip_lookup[x]), all_tips))
if (anyNA(predicted_index) || anyNA(actual_index) || any(vapply(candidate_indices, anyNA, logical(1)))) stop("A pair could not be mapped to a tree tip.")
null_actual_index <- do.call(rbind, lapply(candidate_indices, sample, size = n_permutations, replace = TRUE))

trees <- ape::read.tree(file = tree_file)
if (length(trees) != 1000L) stop("Expected 1,000 pruned trees; found ", length(trees), ".")
if (any(vapply(trees, function(x) length(x$tip.label) != nrow(mapping), logical(1)))) stop("At least one tree has an unexpected number of tips.")

tree_results <- vector("list", length(trees))
weights <- pairs$n_validated_confusions
for (tree_id in seq_along(trees)) {
  tree <- trees[[tree_id]]
  # Reorder the distance matrix to the fixed taxonomy-map ordering.
  distances <- ape::cophenetic.phylo(tree)[all_tips, all_tips]
  observed_distance <- distances[cbind(predicted_index, actual_index)]
  null_distances <- matrix(
    distances[cbind(rep(predicted_index, n_permutations), as.vector(null_actual_index))],
    nrow = nrow(null_actual_index), ncol = ncol(null_actual_index)
  )
  observed_unique <- mean(observed_distance)
  observed_weighted <- weighted.mean(observed_distance, weights)
  null_unique <- colMeans(null_distances)
  null_weighted <- colSums(null_distances * weights) / sum(weights)
  tree_results[[tree_id]] <- data.table::data.table(
    tree_id = tree_id,
    statistic = c("unique_pairs", "weighted_pairs"),
    observed_mean_patristic_distance = c(observed_unique, observed_weighted),
    null_mean = c(mean(null_unique), mean(null_weighted)),
    null_ci_lower = c(quantile(null_unique, .025), quantile(null_weighted, .025)),
    null_ci_upper = c(quantile(null_unique, .975), quantile(null_weighted, .975)),
    lower_tail_permutation_p = c(
      (1 + sum(null_unique <= observed_unique)) / (n_permutations + 1),
      (1 + sum(null_weighted <= observed_weighted)) / (n_permutations + 1)
    ),
    effect_observed_minus_null = c(observed_unique - mean(null_unique), observed_weighted - mean(null_weighted))
  )
  if (tree_id %% 100L == 0L) message("Completed tree ", tree_id, " of ", length(trees), ".")
}
tree_results <- data.table::rbindlist(tree_results)
summary_results <- tree_results[, .(
  median_observed_distance = median(observed_mean_patristic_distance),
  observed_ci_lower = quantile(observed_mean_patristic_distance, .025),
  observed_ci_upper = quantile(observed_mean_patristic_distance, .975),
  median_null_distance = median(null_mean),
  null_ci_lower_across_trees = quantile(null_mean, .025),
  null_ci_upper_across_trees = quantile(null_mean, .975),
  median_effect = median(effect_observed_minus_null),
  effect_ci_lower = quantile(effect_observed_minus_null, .025),
  effect_ci_upper = quantile(effect_observed_minus_null, .975),
  proportion_trees_effect_below_zero = mean(effect_observed_minus_null < 0),
  median_permutation_p = median(lower_tail_permutation_p),
  n_eligible_pairs = nrow(pairs),
  n_source_points = data.table::uniqueN(pairs$source_point),
  n_validated_fp_tc_events = sum(pairs$n_validated_confusions),
  n_trees = length(trees), n_permutations = n_permutations
), by = statistic]
data.table::fwrite(pairs, file.path(derived_dir, "fp_tc_phylogenetic_source_point_pairs.csv"))
data.table::fwrite(tree_results, file.path(derived_dir, "fp_tc_phylogenetic_source_point_tree_results.csv"))
data.table::fwrite(summary_results, file.path(derived_dir, "fp_tc_phylogenetic_source_point_summary.csv"))

plot_data <- data.table::melt(tree_results,
  id.vars = c("tree_id", "statistic"),
  measure.vars = c("observed_mean_patristic_distance", "null_mean"),
  variable.name = "quantity", value.name = "mean_distance"
)
plot_data[, quantity := data.table::fifelse(quantity == "observed_mean_patristic_distance", "Observed FP-TC pairs", "Point-constrained null")]
plot <- ggplot2::ggplot(plot_data, ggplot2::aes(quantity, mean_distance, fill = quantity)) +
  ggplot2::geom_violin(width = .75, colour = NA, alpha = .8) +
  ggplot2::geom_boxplot(width = .14, outlier.shape = NA, colour = "grey20", fill = "white") +
  ggplot2::facet_wrap(~statistic, scales = "free_y", labeller = ggplot2::as_labeller(c(unique_pairs = "Unique pairs (primary)", weighted_pairs = "Event-weighted sensitivity"))) +
  ggplot2::scale_fill_manual(values = c("Observed FP-TC pairs" = "#D55E00", "Point-constrained null" = "grey70")) +
  ggplot2::labs(
    title = "FP-TC pairs are phylogenetically closer than local alternatives",
    subtitle = "Distribution across 1,000 BirdTree topologies; lower patristic distance denotes closer relatedness",
    x = NULL, y = "Mean patristic distance"
  ) +
  ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(legend.position = "none")
ggplot2::ggsave(file.path(derived_dir, "fp_tc_phylogenetic_source_point_null.png"), plot, width = 8.5, height = 5.4, units = "in", dpi = 300)
message("Phylogenetic source-point null test written to: ", derived_dir)


# 3.4 — Joint conditional-choice models ----
message("3.4 — Joint conditional-choice models")
# Conditional-choice models of BirdNET taxonomic confusion.
#
# For every unique predicted x actual x source-point FP-TC pair, the manually
# resolved actual taxon (chosen = 1) is contrasted with every other taxon
# confirmed at that point (chosen = 0). Acoustic distance is derived from the
# independent Perch embedding profiles; phylogenetic distance is propagated
# across all 1,000 BirdTree topologies. Validation-event counts are deliberately
# not used as weights in this primary model because the validation design capped
# them by confidence stratum.
required_packages <- c("ape", "data.table", "survival", "ggplot2")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install: ", paste(missing_packages, collapse = ", "))
library(ape)
library(data.table)
library(survival)
library(ggplot2)

phylo_input_dir <- file.path("data", "03_phylogenetic")
derived_dir <- file.path("outputs/work/analysis", "_technical_workspace", "analysis_data", "approved", "results", "phylogenetic_fp_tc")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)
perch_dir <- file.path("data", "02_acoustic", "perch_embeddings")
tree_file <- file.path(phylo_input_dir, "birdtree_hackett_stage2_pruned_167_1000.tre")
mapping_file <- file.path(phylo_input_dir, "birdtree_taxon_coverage_audit.csv")
embedding_file <- file.path(perch_dir, "perch_clip_embeddings.csv")
manifest_file <- file.path(perch_dir, "perch_clip_manifest.csv")
validation_file <- file.path("data", "01_validation", "birdnet_validation_clean.csv")
if (!all(file.exists(c(tree_file, mapping_file, embedding_file, manifest_file, validation_file)))) stop("Missing phylogeny, Perch, or validation inputs.")

mapping <- data.table::fread(mapping_file)
embeddings <- data.table::fread(embedding_file)
manifest <- data.table::fread(manifest_file)
validation <- data.table::fread(validation_file)
tp_prediction_slugs <- unique(validation[error_class == "TP" & !is.na(predicted_species_slug) & predicted_species_slug != "", predicted_species_slug])
features <- grep("^perch_", names(embeddings), value = TRUE)
if (!length(features) || anyDuplicated(mapping$species_slug) || anyDuplicated(mapping$tree_tip_label)) stop("Embedding features or one-to-one taxonomy map missing.")

# Mean the 2--3 independent reference recordings per species, then use cosine
# distance among unit-normalised profiles.
clip_data <- merge(manifest, embeddings, by = "clip_name", all.x = TRUE)
if (any(!is.finite(as.matrix(clip_data[, ..features])))) stop("Perch embeddings contain non-finite values.")
profiles <- clip_data[, lapply(.SD, mean), by = species_slug, .SDcols = features]
profile_matrix <- as.matrix(profiles[, ..features])
profile_matrix <- profile_matrix / sqrt(rowSums(profile_matrix^2))
rownames(profile_matrix) <- profiles$species_slug
if (!all(mapping$species_slug %chin% rownames(profile_matrix))) stop("Every phylogenetic taxon must have a Perch profile.")

confirmed_point <- validation[
  error_class %chin% c("TP", "FP_TC") & !is.na(actual_species_slug) & actual_species_slug != "" &
    !is.na(source_point) & source_point != "",
  .(source_point, actual_species_slug)
]
confirmed_point <- merge(unique(confirmed_point), mapping[, .(actual_species_slug = species_slug)], by = "actual_species_slug")
candidates <- confirmed_point[, .(candidate_species = list(sort(unique(actual_species_slug)))), by = source_point]

pairs <- validation[
  error_class == "FP_TC" & !is.na(actual_species_slug) & actual_species_slug != "" &
    !is.na(predicted_species_slug) & predicted_species_slug != "" & !is.na(source_point) & source_point != "",
  .(predicted_species_slug, actual_species_slug, source_point)
]
pairs <- pairs[predicted_species_slug %chin% tp_prediction_slugs]
pairs <- unique(pairs[predicted_species_slug != actual_species_slug])
pairs <- merge(pairs, candidates, by = "source_point", all.x = TRUE)
pairs <- merge(pairs, mapping[, .(predicted_species_slug = species_slug, predicted_tip = tree_tip_label)], by = "predicted_species_slug")
pairs <- merge(pairs, mapping[, .(actual_species_slug = species_slug, actual_tip = tree_tip_label)], by = "actual_species_slug")
pairs[, candidate_species := Map(function(x, predicted) setdiff(x, predicted), candidate_species, predicted_species_slug)]
pairs <- pairs[lengths(candidate_species) >= 2L]
pairs[, stratum_id := sprintf("%04d", .I)]
if (nrow(pairs) < 2L) stop("Insufficient eligible FP-TC choice sets.")

# One matched choice set per observed confusion. Candidate community and
# predicted taxon are held fixed within each stratum.
choice_data <- pairs[, .(candidate_species_slug = unlist(candidate_species)),
  by = .(stratum_id, predicted_species_slug, actual_species_slug, source_point)
]
choice_data[, chosen := as.integer(candidate_species_slug == actual_species_slug)]
if (any(choice_data[, sum(chosen), by = stratum_id]$V1 != 1L)) stop("Every stratum must contain exactly one resolved taxon.")
choice_data[, acoustic_distance := 1 - rowSums(profile_matrix[predicted_species_slug, , drop = FALSE] * profile_matrix[candidate_species_slug, , drop = FALSE])]
choice_data[, acoustic_distance_z := as.numeric(scale(acoustic_distance))]

all_tips <- mapping$tree_tip_label
tip_lookup <- setNames(mapping$tree_tip_label, mapping$species_slug)
choice_data[, predicted_tip := unname(tip_lookup[predicted_species_slug])]
choice_data[, candidate_tip := unname(tip_lookup[candidate_species_slug])]
if (anyNA(choice_data$predicted_tip) || anyNA(choice_data$candidate_tip)) stop("Choice data cannot be mapped to BirdTree tips.")

trees <- ape::read.tree(file = tree_file)
if (length(trees) != 1000L) stop("Expected 1,000 trees; found ", length(trees), ".")

ExtractCoefficients <- function(fit, model, tree_id) {
  coefficient_table <- data.table::as.data.table(base::summary(fit)$coefficients, keep.rownames = "term")
  data.table::setnames(coefficient_table, c("coef", "exp(coef)", "se(coef)", "z", "Pr(>|z|)"), c("estimate", "odds_ratio", "standard_error", "z_value", "p_value"), skip_absent = TRUE)
  coefficient_table[, `:=`(tree_id = tree_id, model = model, log_likelihood = as.numeric(logLik(fit)), n_choice_rows = fit$n, n_strata = length(unique(choice_data$stratum_id)))]
  coefficient_table
}

model_results <- vector("list", length(trees))
comparison_results <- vector("list", length(trees))
for (tree_id in seq_along(trees)) {
  distances <- ape::cophenetic.phylo(trees[[tree_id]])[all_tips, all_tips]
  model_data <- data.table::copy(choice_data)
  model_data[, phylogenetic_distance := distances[cbind(match(predicted_tip, all_tips), match(candidate_tip, all_tips))]]
  model_data[, phylogenetic_distance_z := as.numeric(scale(phylogenetic_distance))]
  fit_acoustic <- survival::clogit(chosen ~ acoustic_distance_z + strata(stratum_id), data = model_data, method = "efron")
  fit_phylogenetic <- survival::clogit(chosen ~ phylogenetic_distance_z + strata(stratum_id), data = model_data, method = "efron")
  FitJoint <- survival::clogit(chosen ~ acoustic_distance_z + phylogenetic_distance_z + strata(stratum_id), data = model_data, method = "efron")
  model_results[[tree_id]] <- data.table::rbindlist(list(
    ExtractCoefficients(fit_acoustic, "acoustic_only", tree_id),
    ExtractCoefficients(fit_phylogenetic, "phylogenetic_only", tree_id),
    ExtractCoefficients(FitJoint, "joint", tree_id)
  ), fill = TRUE)
  lr_phylo <- 2 * (as.numeric(logLik(FitJoint)) - as.numeric(logLik(fit_acoustic)))
  lr_acoustic <- 2 * (as.numeric(logLik(FitJoint)) - as.numeric(logLik(fit_phylogenetic)))
  comparison_results[[tree_id]] <- data.table::data.table(
    tree_id = tree_id,
    test = c("phylogeny_added_to_acoustic", "acoustics_added_to_phylogeny"),
    likelihood_ratio = c(lr_phylo, lr_acoustic),
    p_value = pchisq(c(lr_phylo, lr_acoustic), df = 1, lower.tail = FALSE)
  )
  if (tree_id == 1L) data.table::fwrite(model_data, file.path(derived_dir, "fp_tc_joint_choice_model_data.csv"))
  if (tree_id %% 100L == 0L) message("Fitted tree ", tree_id, " of ", length(trees), ".")
}
model_results <- data.table::rbindlist(model_results)
comparison_results <- data.table::rbindlist(comparison_results)

coefficient_summary <- model_results[, .(
  median_estimate = median(estimate), ci_lower = quantile(estimate, .025), ci_upper = quantile(estimate, .975),
  median_odds_ratio = median(odds_ratio), odds_ratio_ci_lower = quantile(odds_ratio, .025), odds_ratio_ci_upper = quantile(odds_ratio, .975),
  proportion_estimates_below_zero = mean(estimate < 0), proportion_p_below_005 = mean(p_value < .05),
  n_trees = data.table::uniqueN(tree_id), n_choice_rows = unique(n_choice_rows), n_strata = unique(n_strata)
), by = .(model, term)]
comparison_summary <- comparison_results[, .(
  median_likelihood_ratio = median(likelihood_ratio), lr_ci_lower = quantile(likelihood_ratio, .025), lr_ci_upper = quantile(likelihood_ratio, .975),
  median_p_value = median(p_value), proportion_p_below_005 = mean(p_value < .05), n_trees = data.table::uniqueN(tree_id)
), by = test]
data.table::fwrite(model_results, file.path(derived_dir, "fp_tc_joint_choice_model_coefficients_by_tree.csv"))
data.table::fwrite(coefficient_summary, file.path(derived_dir, "fp_tc_joint_choice_model_coefficient_summary.csv"))
data.table::fwrite(comparison_results, file.path(derived_dir, "fp_tc_joint_choice_model_likelihood_tests_by_tree.csv"))
data.table::fwrite(comparison_summary, file.path(derived_dir, "fp_tc_joint_choice_model_likelihood_test_summary.csv"))

plot_data <- coefficient_summary[model == "joint", .(
  term, median_estimate, ci_lower, ci_upper, median_odds_ratio
)]
plot_data[, term := data.table::fifelse(term == "acoustic_distance_z", "Acoustic distance (Perch)", "Phylogenetic distance")]
plot_data[, term := factor(term, levels = c("Phylogenetic distance", "Acoustic distance (Perch)"))]
plot_data[, effect_label := sprintf("Estimate = %.2f\nOR = %.2f", median_estimate, median_odds_ratio)]

# A forest plot is preferable here to a violin plot: the acoustic coefficient
# varies very little across plausible BirdTree topologies, whereas the median
# and topology interval directly communicate the two independent effects.
plot <- ggplot2::ggplot(plot_data, ggplot2::aes(x = median_estimate, y = term, colour = term)) +
  ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey45", linewidth = .65) +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = ci_lower, xmax = ci_upper), width = .13, linewidth = .9) +
  ggplot2::geom_point(size = 3.6) +
  ggplot2::geom_text(ggplot2::aes(x = .12, label = effect_label), hjust = 0, colour = "grey15", size = 3.9) +
  ggplot2::scale_colour_manual(values = c("Acoustic distance (Perch)" = "#0072B2", "Phylogenetic distance" = "#CC79A7")) +
  ggplot2::coord_cartesian(xlim = c(-1.28, .52), clip = "off") +
  ggplot2::labs(
    title = "Independent predictors of taxonomic confusion",
    subtitle = paste(
      "BirdNET conditional-logistic model across 1,000 BirdTree topologies",
      "Negative coefficients indicate higher conditional odds of the resolved taxon at lower distance",
      sep = "\n"
    ),
    x = "Standardised conditional-logistic coefficient", y = NULL
  ) +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(
    legend.position = "none",
    plot.title = ggplot2::element_text(face = "bold", size = 14, margin = ggplot2::margin(b = 5)),
    plot.subtitle = ggplot2::element_text(size = 10.5, lineheight = 1.15, margin = ggplot2::margin(b = 12)),
    axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 9)),
    axis.text.y = ggplot2::element_text(face = "bold"),
    plot.margin = ggplot2::margin(36, 105, 16, 12)
  )
ggplot2::ggsave(file.path(derived_dir, "fp_tc_joint_choice_model_coefficients.png"), plot, width = 9.4, height = 5.4, units = "in", dpi = 300)
article_figure_dir <- file.path("outputs/work/figures", "article")
dir.create(article_figure_dir, recursive = TRUE, showWarnings = FALSE)
file.copy(
  file.path(derived_dir, "fp_tc_joint_choice_model_coefficients.png"),
  file.path(article_figure_dir, "Figure_07_joint_acoustic_phylogenetic_choice.png"),
  overwrite = TRUE
)
message("Joint acoustic--phylogenetic choice models written to: ", derived_dir)

# Robustness checks for the joint acoustic--phylogenetic conditional-choice model.
required_packages <- c("ape", "data.table", "survival", "ggplot2")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install: ", paste(missing_packages, collapse = ", "))
library(ape)
library(data.table)
library(survival)
library(ggplot2)

set.seed(20260829)
n_bootstrap <- 999L
phylo_input_dir <- file.path("data", "03_phylogenetic")
derived_dir <- file.path("outputs/work/analysis", "_technical_workspace", "analysis_data", "approved", "results", "phylogenetic_fp_tc")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)
tree_file <- file.path(phylo_input_dir, "birdtree_hackett_stage2_pruned_167_1000.tre")
mapping_file <- file.path(phylo_input_dir, "birdtree_taxon_coverage_audit.csv")
choice_file <- file.path(derived_dir, "fp_tc_joint_choice_model_data.csv")
if (!all(file.exists(c(tree_file, mapping_file, choice_file)))) stop("Run scripts 01 and 03 before robustness checks.")

mapping <- data.table::fread(mapping_file)
choice_data <- data.table::fread(choice_file)
trees <- ape::read.tree(file = tree_file)
if (length(trees) != 1000L) stop("Expected 1,000 trees.")
all_tips <- mapping$tree_tip_label

# Tree uncertainty was evaluated in script 03. Here, average the tree-specific
# patristic matrices to isolate pair-dependence and mapping robustness.
mean_distances <- matrix(0, length(all_tips), length(all_tips), dimnames = list(all_tips, all_tips))
for (tree_id in seq_along(trees)) {
  mean_distances <- mean_distances + ape::cophenetic.phylo(trees[[tree_id]])[all_tips, all_tips]
  if (tree_id %% 200L == 0L) message("Read tree ", tree_id, " of ", length(trees), ".")
}
mean_distances <- mean_distances / length(trees)

PrepareModelData <- function(data) {
  data <- data.table::copy(data)
  data[, phylogenetic_distance := mean_distances[cbind(match(predicted_tip, all_tips), match(candidate_tip, all_tips))]]
  data[, acoustic_distance_z := as.numeric(scale(acoustic_distance))]
  data[, phylogenetic_distance_z := as.numeric(scale(phylogenetic_distance))]
  valid_sets <- data[, .(n_rows = .N, n_chosen = sum(chosen)), by = stratum_id][n_rows >= 2L & n_chosen == 1L, stratum_id]
  data[stratum_id %chin% valid_sets]
}

FitJoint <- function(data) {
  fit <- survival::clogit(chosen ~ acoustic_distance_z + phylogenetic_distance_z + strata(stratum_id), data = data, method = "efron")
  tab <- data.table::as.data.table(base::summary(fit)$coefficients, keep.rownames = "term")
  data.table::setnames(tab, c("coef", "exp(coef)", "se(coef)", "z", "Pr(>|z|)"), c("estimate", "odds_ratio", "standard_error", "z_value", "p_value"), skip_absent = TRUE)
  tab
}

base_data <- PrepareModelData(choice_data)
full_fit <- FitJoint(base_data)
full_fit[, analysis := "full_mean_tree"]

# Taxonomic-mapping sensitivity: remove the two historical BirdTree lump taxa.
historical_lump_slugs <- mapping[mapping_status == "historical_lump", species_slug]
lump_data <- base_data[!predicted_species_slug %chin% historical_lump_slugs & !candidate_species_slug %chin% historical_lump_slugs]
lump_fit <- FitJoint(PrepareModelData(lump_data))
lump_fit[, analysis := "excluding_historical_lumps"]

# Leave one BirdNET predicted species out at a time.
predicted_species <- sort(unique(base_data$predicted_species_slug))
lopo <- data.table::rbindlist(lapply(predicted_species, function(species) {
  result <- FitJoint(base_data[predicted_species_slug != species])
  result[, omitted_predicted_species := species]
  result
}))
lopo_summary <- lopo[, .(
  median_estimate = median(estimate), ci_lower = quantile(estimate, .025), ci_upper = quantile(estimate, .975),
  min_estimate = min(estimate), max_estimate = max(estimate), proportion_p_below_005 = mean(p_value < .05), n_omissions = .N
), by = term]

# Cluster bootstrap: predicted labels are sampled with replacement, retaining all
# associated choice sets. New IDs prevent duplicated sets from being merged.
bootstrap <- vector("list", n_bootstrap)
for (replicate_id in seq_len(n_bootstrap)) {
  sampled_species <- sample(predicted_species, length(predicted_species), replace = TRUE)
  sampled_data <- data.table::rbindlist(lapply(seq_along(sampled_species), function(draw_id) {
    current <- data.table::copy(base_data[predicted_species_slug == sampled_species[[draw_id]]])
    current[, stratum_id := paste0("b", replicate_id, "_d", draw_id, "_", stratum_id)]
    current
  }))
  result <- FitJoint(sampled_data)
  result[, replicate_id := replicate_id]
  bootstrap[[replicate_id]] <- result[, .(replicate_id, term, estimate, odds_ratio)]
  if (replicate_id %% 100L == 0L) message("Completed bootstrap ", replicate_id, " of ", n_bootstrap, ".")
}
bootstrap <- data.table::rbindlist(bootstrap)
BootstrapSummary <- bootstrap[, .(
  median_estimate = median(estimate), ci_lower = quantile(estimate, .025), ci_upper = quantile(estimate, .975),
  median_odds_ratio = median(odds_ratio), odds_ratio_ci_lower = quantile(odds_ratio, .025), odds_ratio_ci_upper = quantile(odds_ratio, .975),
  proportion_estimates_below_zero = mean(estimate < 0), n_bootstrap = .N
), by = term]

data.table::fwrite(data.table::rbindlist(list(full_fit, lump_fit), fill = TRUE), file.path(derived_dir, "fp_tc_joint_choice_model_taxonomy_sensitivity.csv"))
data.table::fwrite(lopo, file.path(derived_dir, "fp_tc_joint_choice_model_leave_one_predicted_out.csv"))
data.table::fwrite(lopo_summary, file.path(derived_dir, "fp_tc_joint_choice_model_leave_one_predicted_out_summary.csv"))
data.table::fwrite(bootstrap, file.path(derived_dir, "fp_tc_joint_choice_model_predicted_species_bootstrap.csv"))
data.table::fwrite(BootstrapSummary, file.path(derived_dir, "fp_tc_joint_choice_model_predicted_species_bootstrap_summary.csv"))

plot_data <- data.table::rbindlist(list(
  lopo_summary[, .(term, method = "Leave-one-predicted-species-out\\n(range across omissions)", estimate = median_estimate, lower = min_estimate, upper = max_estimate)],
  BootstrapSummary[, .(term, method = "Predicted-species bootstrap\\n(95% interval)", estimate = median_estimate, lower = ci_lower, upper = ci_upper)]
))
plot_data[, term := data.table::fifelse(term == "acoustic_distance_z", "Acoustic distance (Perch)", "Phylogenetic distance")]
plot <- ggplot2::ggplot(plot_data, ggplot2::aes(estimate, method, colour = method)) +
  ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey35") +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = lower, xmax = upper), height = .12, linewidth = .8) +
  ggplot2::geom_point(size = 2.7) +
  ggplot2::facet_wrap(~term, scales = "free_x") +
  ggplot2::scale_colour_manual(values = c("Leave-one-predicted-species-out\\n(range across omissions)" = "#CC79A7", "Predicted-species bootstrap\\n(95% interval)" = "#56B4E9")) +
  ggplot2::labs(title = "Joint-model effects remain robust to predicted-species dependence", x = "Standardised conditional-logistic coefficient", y = NULL, colour = NULL) +
  ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(legend.position = "none", axis.text.y = ggplot2::element_text(size = 9))
ggplot2::ggsave(file.path(derived_dir, "fp_tc_joint_choice_model_predicted_species_robustness.png"), plot, width = 9.5, height = 5.2, units = "in", dpi = 300)
message("Robustness checks written to: ", derived_dir)


# Audit labels without a manually confirmed true positive and run sensitivities.
required_packages <- c("ape", "data.table", "survival")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install: ", paste(missing_packages, collapse = ", "))
library(ape)
library(data.table)
library(survival)
set.seed(20260905)
root <- file.path("outputs/work/analysis", "_technical_workspace", "analysis_data")
res <- file.path(root, "approved", "results")
out <- file.path(res, "no_tp_predicted_taxa")
# Perch and BirdTree inputs are read directly from the canonical data folders.
vfile <- file.path("data", "01_validation", "birdnet_validation_clean.csv")
perch_pairs_file <- file.path(res, "perch_fp_tc", "fp_tc_perch_source_point_pairs.csv")
phylo_pairs_file <- file.path(res, "phylogenetic_fp_tc", "fp_tc_phylogenetic_source_point_pairs.csv")
choice_file <- file.path(res, "phylogenetic_fp_tc", "fp_tc_joint_choice_model_data.csv")
embedding_file <- file.path("data", "02_acoustic", "perch_embeddings", "perch_clip_embeddings.csv")
manifest_file <- file.path("data", "02_acoustic", "perch_embeddings", "perch_clip_manifest.csv")
tree_file <- file.path("data", "03_phylogenetic", "birdtree_hackett_stage2_pruned_167_1000.tre")
mapping_file <- file.path("data", "03_phylogenetic", "birdtree_taxon_coverage_audit.csv")
needed <- c(vfile, perch_pairs_file, phylo_pairs_file, choice_file, embedding_file, manifest_file, tree_file, mapping_file)
if (!all(file.exists(needed))) stop("Run preceding approved modules first.")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Descriptive audit.
v <- data.table::fread(vfile)
b <- v[error_class %chin% c("TP", "FP_EN", "FP_TC")]
audit <- b[, .(n_binary = .N, n_tp = sum(error_class == "TP"), n_fp_en = sum(error_class == "FP_EN"), n_fp_tc = sum(error_class == "FP_TC")), by = .(predicted_species, predicted_species_slug)]
audit <- merge(audit, v[, .(n_uncertain = sum(error_class == "UNCERTAIN")), by = .(predicted_species, predicted_species_slug)], by = c("predicted_species", "predicted_species_slug"), all.x = TRUE)
audit[is.na(n_uncertain), n_uncertain := 0L]
no_tp <- audit[n_tp == 0L]
no_tp_slugs <- no_tp$predicted_species_slug
if (nrow(no_tp) != 136L) stop("Expected 136 predicted taxa without a manually confirmed TP.")
bins <- c("0.250-0.399", "0.400-0.699", "0.700-0.899", "0.900-1.000")
by_bin <- b[predicted_species_slug %chin% no_tp_slugs, .(n_binary = .N, n_fp_en = sum(error_class == "FP_EN"), n_fp_tc = sum(error_class == "FP_TC")), by = confidence_bin]
by_bin[, confidence_bin := factor(confidence_bin, levels = bins)]
data.table::setorder(by_bin, confidence_bin)
summary <- data.table::data.table(predicted_taxa_without_tp = nrow(no_tp), binary_records = sum(no_tp$n_binary), fp_en_records = sum(no_tp$n_fp_en), fp_tc_records = sum(no_tp$n_fp_tc), uncertain_records = sum(no_tp$n_uncertain), fp_tc_share_of_no_tp_binary = sum(no_tp$n_fp_tc) / sum(no_tp$n_binary), fp_tc_share_of_all_fp_tc = sum(no_tp$n_fp_tc) / sum(b$error_class == "FP_TC"))
data.table::fwrite(no_tp[order(-n_binary, predicted_species)], file.path(out, "predicted_taxa_without_manual_tp.csv"))
data.table::fwrite(by_bin, file.path(out, "predicted_taxa_without_manual_tp_by_confidence_class.csv"))
data.table::fwrite(summary, file.path(out, "predicted_taxa_without_manual_tp_summary.csv"))


writeLines(c(
  "# Predicted taxa without a manually confirmed TP",
  "",
  "These taxa are retained in the descriptive error architecture but excluded from CT90 because calibration requires at least one manually confirmed true positive.",
  "The primary Perch, phylogenetic, and joint-choice modules remove every eligible FP-TC pair whose BirdNET-predicted taxon had no TP in the stratified validation sample.",
  "This audit does not claim that no-TP taxa are absent from the study region or always false in the full BirdNET database."
), file.path(out, "README.md"))
message("No-TP predicted-taxa audit written to: ", out)

# Supplementary, interpretable decomposition of taxonomic-confusion structure.
# The primary Perch + phylogeny analysis above remains unchanged; this module
# adds parallel Raven proximity, Raven--Perch conditional-choice models, and
# leave-one-predicted-species-out validation.
evalq({
# Supplementary, interpretable extension of acoustic FP-TC analyses.

required_packages <- c("data.table", "survival", "ggplot2")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install: ", paste(missing_packages, collapse = ", "))
library(data.table)
library(survival)
library(ggplot2)

set.seed(20260910)
n_permutations <- 10000L
n_bootstrap <- 999L
validation_file <- file.path("data", "01_validation", "birdnet_validation_clean.csv")
raven_file <- file.path("outputs", "derived_inputs", "raven_traits_species_means.csv")
perch_results_file <- file.path("outputs/work/analysis", "_technical_workspace", "analysis_data", "approved", "results", "perch_fp_tc", "fp_tc_perch_source_point_null_results.csv")
perch_draws_file <- file.path("outputs/work/analysis", "_technical_workspace", "analysis_data", "approved", "results", "perch_fp_tc", "fp_tc_perch_source_point_null_draws.csv")
output_dir <- file.path("outputs/work/analysis", "_technical_workspace", "analysis_data", "approved", "results", "raven_fp_tc")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (!all(file.exists(c(validation_file, raven_file, perch_results_file, perch_draws_file)))) stop("Raven FP-TC inputs are missing.")

validation <- data.table::fread(validation_file)
raven <- data.table::fread(raven_file)
perch_results <- data.table::fread(perch_results_file)
perch_draws <- data.table::fread(perch_draws_file)
if (anyDuplicated(raven$species_slug)) stop("Raven species profiles must be unique.")

# The four traits were pre-specified by the direct Raven--CT90 model.
trait_columns <- c(
  delta_f_min = "mean_f_min_hz",
  delta_bandwidth = "mean_bandwidth_hz",
  delta_duration = "mean_duration_s",
  delta_note_rate = "mean_note_rate_hz"
)
trait_matrix <- as.matrix(raven[, ..trait_columns])
if (any(!is.finite(trait_matrix)) || any(trait_matrix <= 0)) stop("Raven traits must be finite and positive.")
trait_matrix <- scale(log(trait_matrix))
colnames(trait_matrix) <- names(trait_columns)
rownames(trait_matrix) <- raven$species_slug

tp_prediction_slugs <- unique(validation[error_class == "TP" & !is.na(predicted_species_slug) & predicted_species_slug != "", predicted_species_slug])
confirmed_point <- validation[
  error_class %chin% c("TP", "FP_TC") & !is.na(actual_species_slug) & actual_species_slug != "" &
    !is.na(source_point) & source_point != "",
  .(source_point, species_slug = actual_species_slug)
]
confirmed_point <- unique(confirmed_point[species_slug %chin% rownames(trait_matrix)])
candidates <- confirmed_point[, .(candidate_species = list(sort(unique(species_slug)))), by = source_point]
pairs <- validation[
  error_class == "FP_TC" & !is.na(actual_species_slug) & actual_species_slug != "" &
    !is.na(source_point) & source_point != "",
  .(predicted_species_slug, actual_species_slug, source_point)
]
pairs <- pairs[predicted_species_slug %chin% tp_prediction_slugs]
pairs <- pairs[predicted_species_slug != actual_species_slug]
pairs <- pairs[predicted_species_slug %chin% rownames(trait_matrix) & actual_species_slug %chin% rownames(trait_matrix)]
pairs <- pairs[, .(n_validated_confusions = .N), by = .(predicted_species_slug, actual_species_slug, source_point)]
pairs <- merge(pairs, candidates, by = "source_point", all.x = TRUE)
pairs[, candidate_species := Map(function(x, predicted) setdiff(x, predicted), candidate_species, predicted_species_slug)]
pairs <- pairs[lengths(candidate_species) >= 2L]
if (nrow(pairs) != 335L || data.table::uniqueN(pairs$source_point) != 45L) stop("Expected 335 FP-TC pairs across 45 source points.")

# Parallel source-point-constrained randomization test using a single Raven
# Euclidean distance. This is not combined with Perch because their scales do
# not support an objective composite distance.
RavenDistance <- function(first, second) sqrt(sum((trait_matrix[first, ] - trait_matrix[second, ])^2))
pairs[, raven_euclidean_distance := mapply(RavenDistance, predicted_species_slug, actual_species_slug)]
observed <- mean(pairs$raven_euclidean_distance)
observed_weighted <- weighted.mean(pairs$raven_euclidean_distance, pairs$n_validated_confusions)
null_means <- numeric(n_permutations)
null_weighted_means <- numeric(n_permutations)
for (iteration in seq_len(n_permutations)) {
  sampled <- mapply(function(x) sample(x, 1L), pairs$candidate_species)
  d <- mapply(RavenDistance, pairs$predicted_species_slug, sampled)
  null_means[iteration] <- mean(d)
  null_weighted_means[iteration] <- weighted.mean(d, pairs$n_validated_confusions)
}
raven_null <- data.table::data.table(
  representation = "Raven: Euclidean distance across four log-z-standardized traits",
  statistic = c("Unique FP-TC pairs", "FP-TC pairs weighted by validated-event count"),
  observed_mean_distance = c(observed, observed_weighted),
  null_mean = c(mean(null_means), mean(null_weighted_means)),
  null_ci_lower = c(quantile(null_means, .025), quantile(null_weighted_means, .025)),
  null_ci_upper = c(quantile(null_means, .975), quantile(null_weighted_means, .975)),
  observed_minus_null = c(observed - mean(null_means), observed_weighted - mean(null_weighted_means)),
  null_standardized_effect = c((observed - mean(null_means)) / sd(null_means), (observed_weighted - mean(null_weighted_means)) / sd(null_weighted_means)),
  lower_tail_randomization_p = c((1 + sum(null_means <= observed)) / (n_permutations + 1), (1 + sum(null_weighted_means <= observed_weighted)) / (n_permutations + 1)),
  n_observed_pairs = nrow(pairs), n_points = data.table::uniqueN(pairs$source_point), n_permutations = n_permutations
)
perch_compare <- data.table::copy(perch_results)
data.table::setnames(perch_compare, c("observed_mean_cosine_distance", "lower_tail_permutation_p"), c("observed_mean_distance", "lower_tail_randomization_p"))
perch_sd <- c(sd(perch_draws$null_mean_cosine_distance), sd(perch_draws$null_weighted_mean_cosine_distance))
perch_compare[, `:=`(representation = "Perch: cosine distance across 1,280-dimensional embeddings", observed_minus_null = observed_mean_distance - null_mean, null_standardized_effect = (observed_mean_distance - null_mean) / perch_sd)]
null_comparison <- data.table::rbindlist(list(
  raven_null,
  perch_compare[, names(raven_null), with = FALSE]
))
data.table::fwrite(pairs, file.path(output_dir, "raven_fp_tc_source_point_pairs.csv"))
data.table::fwrite(raven_null, file.path(output_dir, "raven_fp_tc_source_point_null_results.csv"))
data.table::fwrite(null_comparison, file.path(output_dir, "raven_vs_perch_source_point_null_comparison.csv"))
data.table::fwrite(data.table::data.table(null_mean_raven_distance = null_means, null_weighted_mean_raven_distance = null_weighted_means), file.path(output_dir, "raven_fp_tc_source_point_null_draws.csv"))
null_plot_data <- rbind(data.table::data.table(distance = null_means, statistic = "Unique pairs"), data.table::data.table(distance = null_weighted_means, statistic = "Weighted pairs"))
null_observed <- data.table::data.table(distance = c(observed, observed_weighted), statistic = c("Unique pairs", "Weighted pairs"))
null_plot <- ggplot2::ggplot(null_plot_data, ggplot2::aes(distance)) +
  ggplot2::geom_histogram(bins = 45, fill = "grey75", colour = "white") +
  ggplot2::geom_vline(data = null_observed, ggplot2::aes(xintercept = distance), colour = "#D73027", linewidth = .9) +
  ggplot2::facet_wrap(~statistic, scales = "free_y") +
  ggplot2::labs(title = "FP-TC proximity using conventional Raven traits", subtitle = "Red line: observed distance; grey: local candidate species sampled at the same recorder point", x = "Mean Euclidean distance across four log-z-standardized traits", y = "Randomization frequency") +
  ggplot2::theme_classic(base_size = 11)
ggplot2::ggsave(file.path(output_dir, "raven_fp_tc_source_point_null.png"), null_plot, width = 9, height = 5.2, units = "in", dpi = 300)

# Conditional-choice data retain each Raven difference separately. The Perch
# distance is read from its reference-profile calculation in the primary model.
pairs[, stratum_id := sprintf("%04d", .I)]
choice <- pairs[, .(candidate_species_slug = unlist(candidate_species)), by = .(stratum_id, predicted_species_slug, actual_species_slug, source_point)]
choice[, chosen := as.integer(candidate_species_slug == actual_species_slug)]
if (any(choice[, sum(chosen), by = stratum_id]$V1 != 1L)) stop("Each choice stratum must contain one resolved taxon.")
embedding_file <- file.path("data", "02_acoustic", "perch_embeddings", "perch_clip_embeddings.csv")
manifest_file <- file.path("data", "02_acoustic", "perch_embeddings", "perch_clip_manifest.csv")
embeddings <- data.table::fread(embedding_file)
manifest <- data.table::fread(manifest_file)
features <- grep("^perch_", names(embeddings), value = TRUE)
clips <- merge(manifest, embeddings, by = "clip_name", all.x = TRUE)
profiles <- clips[, lapply(.SD, mean), by = species_slug, .SDcols = features]
profile_matrix <- as.matrix(profiles[, ..features])
profile_matrix <- profile_matrix / sqrt(rowSums(profile_matrix^2))
rownames(profile_matrix) <- profiles$species_slug
if (!all(choice$predicted_species_slug %chin% rownames(profile_matrix)) || !all(choice$candidate_species_slug %chin% rownames(profile_matrix))) stop("A choice taxon lacks a Perch profile.")
choice[, acoustic_distance := 1 - rowSums(profile_matrix[predicted_species_slug, , drop = FALSE] * profile_matrix[candidate_species_slug, , drop = FALSE])]
for (trait in names(trait_columns)) choice[[trait]] <- abs(trait_matrix[choice$predicted_species_slug, trait] - trait_matrix[choice$candidate_species_slug, trait])
raw_raven <- names(trait_columns)
raw_predictors <- c("acoustic_distance", raw_raven)
for (variable in raw_predictors) choice[[paste0(variable, "_z")]] <- as.numeric(scale(choice[[variable]]))
raven_predictors <- paste0(raw_raven, "_z")
if (nrow(choice) != 11460L) stop("Expected 11,460 candidate rows.")

correlation <- data.table::as.data.table(cor(as.matrix(choice[, ..raven_predictors]), method = "spearman"), keep.rownames = "predictor")
vif <- data.table::data.table(predictor = raven_predictors, vif = vapply(raven_predictors, function(target) {
  fit <- lm(stats::reformulate(setdiff(raven_predictors, target), response = target), data = choice)
  1 / (1 - base::summary(fit)$r.squared)
}, numeric(1)))
null_log_likelihood <- -sum(log(choice[, .N, by = stratum_id][["N"]]))
raven_formula <- as.formula(paste("chosen ~", paste(raven_predictors, collapse = " + "), "+ strata(stratum_id)"))
perch_formula <- chosen ~ acoustic_distance_z + strata(stratum_id)
perch_raven_formula <- as.formula(paste("chosen ~ acoustic_distance_z +", paste(raven_predictors, collapse = " + "), "+ strata(stratum_id)"))
raven_fit <- survival::clogit(raven_formula, data = choice, method = "efron")
perch_fit <- survival::clogit(perch_formula, data = choice, method = "efron")
perch_raven_fit <- survival::clogit(perch_raven_formula, data = choice, method = "efron")
ExtractTerms <- function(fit, model) {
  tab <- data.table::as.data.table(base::summary(fit)$coefficients, keep.rownames = "term")
  data.table::setnames(tab, c("coef", "exp(coef)", "se(coef)", "z", "Pr(>|z|)"), c("estimate", "odds_ratio", "standard_error", "z_value", "p_value"), skip_absent = TRUE)
  tab[, `:=`(model = model, p_value_fdr = stats::p.adjust(p_value, method = "BH"))]
}
coefficients <- data.table::rbindlist(list(ExtractTerms(raven_fit, "Raven four-trait model"), ExtractTerms(perch_fit, "Perch-only model"), ExtractTerms(perch_raven_fit, "Perch + Raven four-trait model")))
model_comparison <- data.table::data.table(
  model = c("Null", "Raven four traits", "Perch", "Perch + Raven four traits"),
  degrees_of_freedom = c(0L, 4L, 1L, 5L),
  log_likelihood = c(null_log_likelihood, as.numeric(logLik(raven_fit)), as.numeric(logLik(perch_fit)), as.numeric(logLik(perch_raven_fit))),
  AIC = c(-2 * null_log_likelihood, AIC(raven_fit), AIC(perch_fit), AIC(perch_raven_fit))
)
model_comparison[, delta_AIC := AIC - min(AIC)]
lrt <- data.table::data.table(
  comparison = c("Raven four traits vs null", "Perch vs null", "Raven traits added to Perch"),
  likelihood_ratio = c(2 * (as.numeric(logLik(raven_fit)) - null_log_likelihood), 2 * (as.numeric(logLik(perch_fit)) - null_log_likelihood), 2 * (as.numeric(logLik(perch_raven_fit)) - as.numeric(logLik(perch_fit)))),
  df = c(4L, 1L, 4L)
)
lrt[, p_value := pchisq(likelihood_ratio, df = df, lower.tail = FALSE)]

# Resample complete predicted-taxon clusters to account for dependence among
# multiple confusions associated with the same BirdNET predicted label.
predicted_taxa <- unique(choice$predicted_species_slug)
BootstrapFit <- function(include_perch = FALSE) {
  output <- vector("list", n_bootstrap)
  variables <- if (include_perch) c("acoustic_distance_z", raven_predictors) else raven_predictors
  for (iteration in seq_len(n_bootstrap)) {
    sampled_taxa <- sample(predicted_taxa, length(predicted_taxa), replace = TRUE)
    boot <- data.table::rbindlist(lapply(seq_along(sampled_taxa), function(index) {
      x <- data.table::copy(choice[predicted_species_slug == sampled_taxa[index]])
      x[, bootstrap_stratum := paste0(stratum_id, "_", index)]
      x
    }))
    result <- tryCatch(
      {
        if (include_perch) {
          reduced <- survival::clogit(chosen ~ acoustic_distance_z + strata(bootstrap_stratum), data = boot, method = "efron")
          full <- survival::clogit(as.formula(paste("chosen ~", paste(variables, collapse = " + "), "+ strata(bootstrap_stratum)")), data = boot, method = "efron")
          rbind(data.table::data.table(iteration = iteration, record_type = "coefficient", term = variables, value = as.numeric(stats::coef(full)[variables])), data.table::data.table(iteration = iteration, record_type = "likelihood_ratio", term = "Raven traits added to Perch", value = 2 * (as.numeric(logLik(full)) - as.numeric(logLik(reduced)))))
        } else {
          fit <- survival::clogit(as.formula(paste("chosen ~", paste(variables, collapse = " + "), "+ strata(bootstrap_stratum)")), data = boot, method = "efron")
          data.table::data.table(iteration = iteration, record_type = "coefficient", term = variables, value = as.numeric(stats::coef(fit)[variables]))
        }
      },
      error = function(error) data.table::data.table(iteration = iteration, record_type = "coefficient", term = variables, value = NA_real_)
    )
    output[[iteration]] <- result
  }
  data.table::rbindlist(output)
}
raven_bootstrap <- BootstrapFit(FALSE)
joint_bootstrap <- BootstrapFit(TRUE)
BootstrapSummary <- function(draws) draws[record_type == "coefficient" & is.finite(value), .(bootstrap_median = median(value), bootstrap_ci_lower = quantile(value, .025), bootstrap_ci_upper = quantile(value, .975), proportion_negative = mean(value < 0), successful_replicates = data.table::uniqueN(iteration)), by = term]
raven_bootstrap_summary <- BootstrapSummary(raven_bootstrap)
joint_bootstrap_summary <- BootstrapSummary(joint_bootstrap)
joint_lr_summary <- joint_bootstrap[record_type == "likelihood_ratio" & is.finite(value), .(bootstrap_median = median(value), bootstrap_ci_lower = quantile(value, .025), bootstrap_ci_upper = quantile(value, .975), proportion_above_conventional_95_chisq_df4 = mean(value > qchisq(.95, df = 4)), successful_replicates = data.table::uniqueN(iteration)), by = term]

# Leave-one-predicted-species-out validation. Scaling is estimated in each
# training fold, and all choice sets for the focal predicted taxon are held out.
model_raw_predictors <- list(Raven = raw_raven, Perch = "acoustic_distance", `Perch + Raven` = raw_predictors)
fold_results <- list()
result_index <- 0L
for (focal in sort(predicted_taxa)) {
  train <- data.table::copy(choice[predicted_species_slug != focal])
  test <- data.table::copy(choice[predicted_species_slug == focal])
  for (model_name in names(model_raw_predictors)) {
    variables <- model_raw_predictors[[model_name]]
    means <- vapply(variables, function(x) mean(train[[x]]), numeric(1))
    sds <- vapply(variables, function(x) sd(train[[x]]), numeric(1))
    if (any(!is.finite(sds) | sds == 0)) stop("A cross-validation fold has zero variance.")
    train_fold <- data.table::copy(train)
    test_fold <- data.table::copy(test)
    standardized <- paste0(variables, "_fold_z")
    for (j in seq_along(variables)) {
      train_fold[[standardized[j]]] <- (train[[variables[j]]] - means[j]) / sds[j]
      test_fold[[standardized[j]]] <- (test[[variables[j]]] - means[j]) / sds[j]
    }
    fit <- survival::clogit(as.formula(paste("chosen ~", paste(standardized, collapse = " + "), "+ strata(stratum_id)")), data = train_fold, method = "efron")
    test_fold[, linear_predictor := as.numeric(as.matrix(test_fold[, standardized, with = FALSE]) %*% stats::coef(fit)[standardized])]
    test_fold[, predicted_probability := {
      z <- exp(linear_predictor - max(linear_predictor))
      z / sum(z)
    }, by = stratum_id]
    data.table::setorder(test_fold, stratum_id, -predicted_probability)
    test_fold[, rank := seq_len(.N), by = stratum_id]
    result_index <- result_index + 1L
    fold_results[[result_index]] <- test_fold[, .(stratum_id, predicted_species_slug, actual_species_slug, source_point, candidate_species_slug, chosen, predicted_probability, rank)][, model := model_name]
  }
}
cv_predictions <- data.table::rbindlist(fold_results)
SummariseCv <- function(x, by) {
  x[,
    {
      selected <- .SD[chosen == 1L]
      .(n_strata = data.table::uniqueN(stratum_id), mean_negative_log_probability = -mean(log(selected$predicted_probability)), mean_selected_probability = mean(selected$predicted_probability), top1_accuracy = mean(selected$rank == 1L), mean_rank = mean(selected$rank))
    },
    by = by
  ]
}
cv_performance <- SummariseCv(cv_predictions, "model")
cv_by_taxon <- SummariseCv(cv_predictions, c("model", "predicted_species_slug"))
cv_wide <- data.table::dcast(cv_by_taxon, predicted_species_slug ~ model, value.var = "mean_negative_log_probability")
cv_comparison <- data.table::data.table(
  comparison = c("Perch + Raven vs Perch", "Perch + Raven vs Raven"),
  mean_difference_negative_log_probability = c(mean(cv_wide[["Perch + Raven"]] - cv_wide[["Perch"]]), mean(cv_wide[["Perch + Raven"]] - cv_wide[["Raven"]])),
  proportion_predicted_species_with_lower_negative_log_probability = c(mean(cv_wide[["Perch + Raven"]] < cv_wide[["Perch"]]), mean(cv_wide[["Perch + Raven"]] < cv_wide[["Raven"]]))
)

data.table::fwrite(choice, file.path(output_dir, "raven_fp_tc_choice_model_data.csv"))
data.table::fwrite(correlation, file.path(output_dir, "raven_trait_difference_spearman_correlation.csv"))
data.table::fwrite(vif, file.path(output_dir, "raven_trait_difference_vif.csv"))
data.table::fwrite(coefficients, file.path(output_dir, "raven_choice_model_coefficients.csv"))
data.table::fwrite(model_comparison, file.path(output_dir, "raven_choice_model_fit_comparison.csv"))
data.table::fwrite(lrt, file.path(output_dir, "raven_choice_model_likelihood_tests.csv"))
data.table::fwrite(raven_bootstrap, file.path(output_dir, "raven_choice_model_predicted_species_bootstrap.csv"))
data.table::fwrite(raven_bootstrap_summary, file.path(output_dir, "raven_choice_model_predicted_species_bootstrap_summary.csv"))
data.table::fwrite(joint_bootstrap, file.path(output_dir, "perch_raven_joint_predicted_species_bootstrap.csv"))
data.table::fwrite(joint_bootstrap_summary, file.path(output_dir, "perch_raven_joint_predicted_species_bootstrap_summary.csv"))
data.table::fwrite(joint_lr_summary, file.path(output_dir, "perch_raven_joint_predicted_species_bootstrap_lr_summary.csv"))
data.table::fwrite(cv_predictions, file.path(output_dir, "raven_choice_model_leave_one_predicted_species_out_predictions.csv"))
data.table::fwrite(cv_performance, file.path(output_dir, "raven_choice_model_leave_one_predicted_species_out_performance.csv"))
data.table::fwrite(cv_by_taxon, file.path(output_dir, "raven_choice_model_leave_one_predicted_species_out_by_taxon.csv"))
data.table::fwrite(cv_comparison, file.path(output_dir, "raven_choice_model_leave_one_predicted_species_out_comparison.csv"))

joint_forest_data <- merge(coefficients[model == "Perch + Raven four-trait model", .(term, estimate, odds_ratio)], joint_bootstrap_summary, by = "term")
joint_forest_data[, label := factor(
  c(
    acoustic_distance_z = "Perch cosine distance",
    delta_f_min_z = "Difference in minimum frequency",
    delta_bandwidth_z = "Difference in bandwidth",
    delta_duration_z = "Difference in duration",
    delta_note_rate_z = "Difference in note rate"
  )[term],
  levels = rev(c(
    "Perch cosine distance",
    "Difference in minimum frequency",
    "Difference in bandwidth",
    "Difference in duration",
    "Difference in note rate"
  ))
)]
joint_forest_data[, representation := data.table::fifelse(term == "acoustic_distance_z", "Perch embedding", "Raven trait")]
joint_forest_data[, annotation := sprintf("Estimate = %.2f\nOR = %.2f", estimate, odds_ratio)]
annotation_x <- max(joint_forest_data$bootstrap_ci_upper, 0) + 0.15
joint_forest <- ggplot2::ggplot(joint_forest_data, ggplot2::aes(estimate, label, colour = representation)) +
  ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = bootstrap_ci_lower, xmax = bootstrap_ci_upper), height = .18, linewidth = .8) +
  ggplot2::geom_point(size = 2.8) +
  ggplot2::geom_text(ggplot2::aes(x = annotation_x, y = label, label = annotation), inherit.aes = FALSE, hjust = 0, colour = "grey15", size = 3.8, lineheight = .95) +
  ggplot2::scale_colour_manual(values = c("Perch embedding" = "#56B4E9", "Raven trait" = "#0072B2"), name = NULL) +
  ggplot2::labs(
    title = "Independent acoustic predictors of taxonomic confusion",
    subtitle = "Joint Perch + Raven model. Negative coefficients indicate that closer candidates\nwere more likely to be manually resolved.",
    x = "Standardized conditional-logistic coefficient",
    y = NULL
  ) +
  ggplot2::coord_cartesian(xlim = c(min(joint_forest_data$bootstrap_ci_lower) - 0.08, annotation_x + 0.34), clip = "off") +
  ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(plot.subtitle = ggplot2::element_text(size = 9.5), legend.position = "bottom", plot.margin = ggplot2::margin(5.5, 80, 5.5, 5.5))
ggplot2::ggsave(file.path(output_dir, "perch_raven_joint_choice_model_coefficients.png"), joint_forest, width = 10.5, height = 5.1, units = "in", dpi = 300)
fit_plot <- ggplot2::ggplot(model_comparison, ggplot2::aes(reorder(model, -delta_AIC), delta_AIC, fill = model)) +
  ggplot2::geom_col(show.legend = FALSE) +
  ggplot2::geom_hline(yintercept = 2, linetype = 2, colour = "grey40") +
  ggplot2::labs(title = "Conditional-choice model comparison", subtitle = "Lower AIC indicates better relative fit; models use identical local choice sets", x = NULL, y = expression(Delta * "AIC")) +
  ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 18, hjust = 1))
ggplot2::ggsave(file.path(output_dir, "raven_fp_tc_choice_model_fit_comparison.png"), fit_plot, width = 8.2, height = 4.8, units = "in", dpi = 300)
cv_plot_data <- data.table::melt(cv_performance, id.vars = "model", measure.vars = c("mean_negative_log_probability", "top1_accuracy"), variable.name = "metric", value.name = "value")
cv_plot_data[, metric := factor(metric, levels = c("mean_negative_log_probability", "top1_accuracy"), labels = c("Mean negative log probability\n(lower is better)", "Top-1 accuracy\n(higher is better)"))]
cv_plot <- ggplot2::ggplot(cv_plot_data, ggplot2::aes(model, value, fill = model)) +
  ggplot2::geom_col(width = .68, show.legend = FALSE) +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", value)), vjust = -0.35, size = 3.7) +
  ggplot2::facet_wrap(~metric, scales = "free_y") +
  ggplot2::scale_fill_manual(values = c(Raven = "#009E73", Perch = "#56B4E9", `Perch + Raven` = "#0072B2")) +
  ggplot2::expand_limits(y = max(cv_plot_data$value) * 1.12) +
  ggplot2::labs(title = "Blocked prediction of the resolved taxon", subtitle = "Leave-one-BirdNET-predicted-species-out conditional-choice validation", x = NULL, y = NULL) +
  ggplot2::theme_classic(base_size = 11)
ggplot2::ggsave(file.path(output_dir, "raven_choice_model_leave_one_predicted_species_out_performance.png"), cv_plot, width = 9, height = 4.8, units = "in", dpi = 300)

writeLines(c(
  "# Interpretable Raven extension of FP-TC analyses", "",
  "The Raven source-point randomization test exactly mirrors the primary Perch test but uses Euclidean distance across four log-z-standardized traits. Perch and Raven distances were not combined in the randomization test because their scales do not justify a composite distance.",
  "The conditional-choice models use the same 335 FP-TC strata and separate Raven differences. A negative trait coefficient means a locally available species that is more similar to the BirdNET-predicted taxon on that trait is more likely to be the manually resolved taxon.",
  "The Raven + Perch model is supplementary and interpretable; the Perch + phylogeny model remains the primary joint mechanism analysis.",
  "Cluster bootstraps resample BirdNET-predicted taxa while retaining complete choice sets. Leave-one-predicted-species-out validation recalculates predictor scaling in each training fold and evaluates every choice set associated with the held-out predicted taxon."
), file.path(output_dir, "README.md"))
message("Interpretable Raven FP-TC extension written to: ", output_dir)
}, envir = environment())
evalq({
# Supplementary sensitivity: the documented set of 31 BirdNET-predicted
# labels without a manually confirmed true positive.

required <- c("data.table", "ape", "survival", "ggplot2")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install: ", paste(missing, collapse = ", "))
library(data.table)
library(ape)
library(survival)
library(ggplot2)

validation <- data.table::fread("data/01_validation/birdnet_validation_clean.csv")
base_manifest <- data.table::fread("data/02_acoustic/perch_embeddings/perch_clip_manifest.csv")
base_embedding <- data.table::fread("data/02_acoustic/perch_embeddings/perch_clip_embeddings.csv")
external_dir <- "data/02_acoustic/no_tp_external_sensitivity"
external_manifest <- data.table::fread(file.path(external_dir, "no_tp_external_recording_manifest.csv"))
external_embedding <- data.table::fread(file.path(external_dir, "no_tp_external_perch_clip_embeddings.csv"))
external_taxa <- data.table::fread(file.path(external_dir, "no_tp_external_taxon_manifest.csv"))
mapping_direct <- data.table::fread("data/03_phylogenetic/birdtree_union_191_direct_taxon_mapping.csv")
trees_direct <- ape::read.tree("data/03_phylogenetic/birdtree_hackett_union_191_direct_1000.tre")
if (length(trees_direct) != 1000L) stop("Expected 1,000 trees.")

out <- "outputs/work/analysis/_technical_workspace/analysis_data/approved/results/no_tp_external_sensitivity"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "figures"), recursive = TRUE, showWarnings = FALSE)

features <- grep("^perch_", names(base_embedding), value = TRUE)
if (length(features) != 1280L || !identical(features, grep("^perch_", names(external_embedding), value = TRUE))) {
  stop("Perch feature mismatch.")
}
Profile <- function(manifest, embedding) {
  x <- merge(manifest[, .(clip_name, species_slug)], embedding, by = "clip_name")
  p <- x[, lapply(.SD, mean), by = species_slug, .SDcols = features]
  m <- as.matrix(p[, ..features])
  m <- m / sqrt(rowSums(m^2))
  rownames(m) <- p$species_slug
  m
}
base_matrix <- Profile(base_manifest, base_embedding)
external_matrix <- Profile(external_manifest, external_embedding)
new_species <- setdiff(rownames(external_matrix), rownames(base_matrix))
profile_matrix <- rbind(base_matrix, external_matrix[new_species, , drop = FALSE])

tp_taxa <- sort(unique(validation[error_class == "TP", predicted_species_slug]))
resolved <- unique(validation[error_class != "UNCERTAIN", predicted_species_slug])
no_tp <- setdiff(resolved, tp_taxa)
no_tp_tc <- intersect(no_tp, unique(validation[error_class == "FP_TC", predicted_species_slug]))
direct_species <- mapping_direct$species_slug
preexisting_selected <- intersect(no_tp_tc, intersect(rownames(base_matrix), direct_species))
newly_selected <- external_taxa[joint_choice_direct_eligible == TRUE, predicted_species_slug]
selected_no_tp <- sort(unique(c(preexisting_selected, newly_selected)))
if (length(selected_no_tp) != 31L || !all(selected_no_tp %chin% direct_species)) {
  stop("The no-TP sensitivity requires 31 selected taxa with direct BirdTree matches.")
}

confirmed_point <- unique(validation[
  error_class %chin% c("TP", "FP_TC") & !is.na(actual_species_slug) & actual_species_slug != "" &
    !is.na(source_point) & source_point != "", .(source_point, actual_species_slug)
])
confirmed_point <- confirmed_point[actual_species_slug %chin% rownames(base_matrix)]
candidates <- confirmed_point[, .(candidate_species = list(sort(unique(actual_species_slug)))), by = source_point]

BuildChoice <- function(predictions, scenario, mapping) {
  mapped <- mapping$species_slug
  events <- validation[
    error_class == "FP_TC" & predicted_species_slug %chin% predictions &
      predicted_species_slug != actual_species_slug & !is.na(actual_species_slug) &
      actual_species_slug != "" & !is.na(source_point) & source_point != "",
    .(n_validated_events = .N),
    by = .(predicted_species_slug, actual_species_slug, source_point)
  ]
  pairs <- merge(events, candidates, by = "source_point", all.x = TRUE)
  pairs <- pairs[predicted_species_slug %chin% rownames(profile_matrix) &
    actual_species_slug %chin% rownames(profile_matrix) &
    predicted_species_slug %chin% mapped & actual_species_slug %chin% mapped]
  pairs[, candidate_species := Map(function(pool, pred) setdiff(pool, pred), candidate_species, predicted_species_slug)]
  pairs[, candidate_species := lapply(candidate_species, intersect, mapped)]
  pairs <- pairs[lengths(candidate_species) >= 2L]
  data.table::setorder(pairs, source_point, predicted_species_slug, actual_species_slug)
  pairs[, stratum_id := sprintf("%s_%04d", scenario, .I)]
  choice <- pairs[, .(candidate_species_slug = unlist(candidate_species)),
    by = .(
      stratum_id, predicted_species_slug, actual_species_slug,
      source_point, n_validated_events
    )
  ]
  choice[, chosen := as.integer(candidate_species_slug == actual_species_slug)]
  if (any(choice[, sum(chosen), by = stratum_id]$V1 != 1L)) stop("Invalid choice set: ", scenario)
  choice[, acoustic_distance := 1 - rowSums(
    profile_matrix[predicted_species_slug, , drop = FALSE] *
      profile_matrix[candidate_species_slug, , drop = FALSE]
  )]
  choice[, acoustic_distance_z := as.numeric(scale(acoustic_distance))]
  lookup <- setNames(mapping$tree_tip_label, mapping$species_slug)
  choice[, predicted_tip := unname(lookup[predicted_species_slug])]
  choice[, candidate_tip := unname(lookup[candidate_species_slug])]
  list(pairs = pairs, choice = choice)
}

specifications <- list(
  primary = list(predictions = tp_taxa, mapping = mapping_direct, trees = trees_direct),
  expanded = list(
    predictions = union(tp_taxa, selected_no_tp),
    mapping = mapping_direct, trees = trees_direct
  ),
  no_tp_only = list(
    predictions = selected_no_tp,
    mapping = mapping_direct, trees = trees_direct
  )
)
sets <- lapply(names(specifications), function(s) {
  z <- specifications[[s]]
  BuildChoice(z$predictions, s, z$mapping)
})
names(sets) <- names(specifications)
if (nrow(sets$primary$pairs) != 335L) stop("Primary model did not reproduce 335 choice sets.")

sample_sizes <- data.table::rbindlist(lapply(names(sets), function(s) {
  p <- sets[[s]]$pairs
  data.table::data.table(
    scenario = s, allowed_predicted_taxa = length(specifications[[s]]$predictions),
    represented_predicted_taxa = data.table::uniqueN(p$predicted_species_slug),
    choice_sets = nrow(p), fp_tc_events = sum(p$n_validated_events),
    corrected_species = data.table::uniqueN(p$actual_species_slug), source_points = data.table::uniqueN(p$source_point)
  )
}))
data.table::fwrite(sample_sizes, file.path(out, "no_tp_sensitivity_sample_sizes.csv"))

Extract <- function(fit, scenario, model, tree_id) {
  z <- data.table::as.data.table(base::summary(fit)$coefficients, keep.rownames = "term")
  data.table::setnames(z, c("coef", "exp(coef)", "se(coef)", "z", "Pr(>|z|)"),
    c("estimate", "odds_ratio", "standard_error", "z_value", "p_value"),
    skip_absent = TRUE
  )
  z[, `:=`(scenario = scenario, model = model, tree_id = tree_id)]
  z
}
FitScenario <- function(s, object, trees, mapping) {
  all_tips <- mapping$tree_tip_label
  coefs <- vector("list", length(trees))
  tests <- vector("list", length(trees))
  for (i in seq_along(trees)) {
    distances <- ape::cophenetic.phylo(trees[[i]])[all_tips, all_tips]
    d <- data.table::copy(object$choice)
    d[, phylogenetic_distance := distances[cbind(
      match(predicted_tip, all_tips),
      match(candidate_tip, all_tips)
    )]]
    d[, phylogenetic_distance_z := as.numeric(scale(phylogenetic_distance))]
    a <- survival::clogit(chosen ~ acoustic_distance_z + strata(stratum_id), d, method = "efron")
    p <- survival::clogit(chosen ~ phylogenetic_distance_z + strata(stratum_id), d, method = "efron")
    j <- survival::clogit(chosen ~ acoustic_distance_z + phylogenetic_distance_z + strata(stratum_id), d, method = "efron")
    coefs[[i]] <- data.table::rbindlist(list(
      Extract(a, s, "acoustic_only", i),
      Extract(p, s, "phylogenetic_only", i),
      Extract(j, s, "joint", i)
    ))
    tests[[i]] <- data.table::data.table(
      scenario = s, tree_id = i,
      test = c("phylogeny_added_to_acoustic", "acoustics_added_to_phylogeny"),
      likelihood_ratio = c(
        2 * (as.numeric(logLik(j)) - as.numeric(logLik(a))),
        2 * (as.numeric(logLik(j)) - as.numeric(logLik(p)))
      )
    )
    tests[[i]][, p_value := pchisq(likelihood_ratio, 1, lower.tail = FALSE)]
  }
  list(coef = data.table::rbindlist(coefs), lr = data.table::rbindlist(tests))
}
runs <- lapply(names(sets), function(s) {
  message("No-TP sensitivity: ", s)
  FitScenario(s, sets[[s]], specifications[[s]]$trees, specifications[[s]]$mapping)
})
names(runs) <- names(sets)
coef <- data.table::rbindlist(lapply(runs, `[[`, "coef"))
lr <- data.table::rbindlist(lapply(runs, `[[`, "lr"))

coef_summary <- coef[, .(
  beta = median(estimate), beta_lower = quantile(estimate, .025), beta_upper = quantile(estimate, .975),
  odds_ratio = median(odds_ratio), or_lower = quantile(odds_ratio, .025),
  or_upper = quantile(odds_ratio, .975), proportion_below_zero = mean(estimate < 0),
  proportion_p_below_005 = mean(p_value < .05), trees = data.table::uniqueN(tree_id)
),
by = .(scenario, model, term)
]
lr_summary <- lr[, .(
  likelihood_ratio = median(likelihood_ratio), lr_lower = quantile(likelihood_ratio, .025),
  lr_upper = quantile(likelihood_ratio, .975), p_value = median(p_value),
  proportion_p_below_005 = mean(p_value < .05), trees = data.table::uniqueN(tree_id)
), by = .(scenario, test)]
data.table::fwrite(coef_summary, file.path(out, "no_tp_sensitivity_coefficient_summary.csv"))
data.table::fwrite(lr_summary, file.path(out, "no_tp_sensitivity_likelihood_tests.csv"))

# Reader-facing combined comparison table.
joint <- data.table::dcast(coef_summary[model == "joint"], scenario ~ term,
  value.var = c("beta", "beta_lower", "beta_upper", "odds_ratio", "or_lower", "or_upper")
)
lr_wide <- data.table::dcast(lr_summary, scenario ~ test, value.var = c("likelihood_ratio", "p_value"))
comparison <- Reduce(function(x, y) merge(x, y, by = "scenario"), list(sample_sizes, joint, lr_wide))
comparison[, scenario_label := data.table::fcase(
  scenario == "primary", "Primary: predicted taxa with >=1 TP",
  scenario == "expanded", "Primary analysis + selected subset of 31 no-TP taxa",
  scenario == "no_tp_only", "Selected no-TP subset only (n = 31)"
)]
data.table::setcolorder(comparison, c("scenario_label", setdiff(names(comparison), "scenario_label")))
data.table::fwrite(comparison, file.path(out, "Table_S04_no_tp_reference_sensitivity.csv"))

# Coverage bookkeeping for the selected sensitivity set.
no_tp_tc_events <- validation[predicted_species_slug %chin% no_tp_tc & error_class == "FP_TC", .N]
selected_events <- validation[predicted_species_slug %chin% selected_no_tp & error_class == "FP_TC", .N]
coverage <- data.table::data.table(
  set = c(
    "All no-TP labels with FP-TC", "Selected no-TP sensitivity subset",
    "Remaining no-TP labels with FP-TC"
  ),
  predicted_taxa = c(
    length(no_tp_tc), length(selected_no_tp),
    length(setdiff(no_tp_tc, selected_no_tp))
  ),
  fp_tc_events = c(
    no_tp_tc_events,
    selected_events, no_tp_tc_events - selected_events
  )
)
coverage[, `:=`(
  taxon_coverage = predicted_taxa / length(no_tp_tc),
  event_coverage = fp_tc_events / no_tp_tc_events
)]
data.table::fwrite(coverage, file.path(out, "no_tp_reference_coverage_comparison.csv"))

plot_data <- coef_summary[model == "joint" & scenario %chin%
  c("primary", "expanded", "no_tp_only")]
plot_data[, scenario := factor(scenario,
  levels = c("no_tp_only", "expanded", "primary"),
  labels = c(
    "Predicted taxa with no-TP only",
    paste0("Predicted taxa with ", intToUtf8(0x2265), "1 TP and no-TP only"),
    paste0("Predicted taxa with ", intToUtf8(0x2265), "1 TP")
  )
)]
plot_data[, term := factor(term,
  levels = c("acoustic_distance_z", "phylogenetic_distance_z"),
  labels = c("Perch cosine distance", "Patristic distance")
)]
p <- ggplot2::ggplot(plot_data, ggplot2::aes(beta, scenario, colour = term)) +
  ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey65") +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = beta_lower, xmax = beta_upper),
    orientation = "y", width = .16,
    position = ggplot2::position_dodge(width = .42)
  ) +
  ggplot2::geom_point(size = 2.5, position = ggplot2::position_dodge(width = .42)) +
  ggplot2::scale_colour_manual(values = c("#0072B2", "#D55E00"), name = NULL) +
  ggplot2::labs(
    x = "Conditional-logistic coefficient (95% interval across 1,000 trees)", y = NULL,
    title = "Sensitivity to predicted labels without a manually confirmed true positive",
    subtitle = "The selected 31-taxon expansion preserves the direction of both effects"
  ) +
  ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(
    legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
    plot.margin = ggplot2::margin(5.5, 5.5, 5.5, 150)
  )
ggplot2::ggsave(file.path(out, "figures/Figure_S09_no_tp_reference_sensitivity.png"), p,
  width = 11.5, height = 5.8, dpi = 320
)

message("No-TP external-reference sensitivity written to: ", out)
}, envir = environment())
evalq({
# Compact supplementary sensitivity: local availability pool for FP-TC null.
library(data.table)
set.seed(20261029)
out <- file.path(res, "phylogenetic_fp_tc")
v <- data.table::fread(file.path("data", "01_validation", "birdnet_validation_clean.csv"))
choice <- data.table::fread(file.path(out, "fp_tc_joint_choice_model_data.csv"))
e <- v[
  error_class %in% c("TP", "FP_TC") & !is.na(actual_species_slug) & actual_species_slug != "" & !is.na(source_point) & source_point != "",
  .(source_point, candidate_species_slug = actual_species_slug, predicted_species_slug, error_class)
]
e <- e[, .(n_evidence = .N, n_tp = sum(error_class == "TP")), by = .(source_point, candidate_species_slug)]
focal <- v[error_class == "FP_TC" & !is.na(predicted_species_slug) & !is.na(actual_species_slug) & !is.na(source_point),
  .(n_focal = .N),
  by = .(predicted_species_slug, actual_species_slug, source_point)
]
x <- merge(choice, e, by = c("source_point", "candidate_species_slug"), all.x = TRUE)
x <- merge(x, focal, by = c("predicted_species_slug", "actual_species_slug", "source_point"), all.x = TRUE)
x[is.na(n_focal), n_focal := 0L]
x[, independent := pmax(0L, n_evidence - data.table::fifelse(candidate_species_slug == actual_species_slug, n_focal, 0L)) > 0]
x[, direct_tp := n_tp > 0]
MakePool <- function(rule, label) {
  y <- data.table::copy(x)
  keep <- if (rule == "original") {
    rep(TRUE, nrow(y))
  } else if (rule == "independent") {
    y$stratum_id %in% y[chosen == 1L & independent, stratum_id]
  } else {
    y$chosen == 1L | (y$chosen == 0L & y$direct_tp)
  }
  y <- y[keep]
  y[, .(dist = list(acoustic_distance), observed = acoustic_distance[chosen == 1L][1], n_candidates = .N),
    by = .(stratum_id, source_point)
  ][n_candidates >= 2][, definition := label]
}
pools <- data.table::rbindlist(list(
  MakePool("original", "Original local confirmation"),
  MakePool("independent", "Independently supported corrected taxon"),
  MakePool("tp", "TP-confirmed alternatives")
))
null <- data.table::rbindlist(lapply(split(pools, pools$definition), function(y) {
  draws <- replicate(10000L, mean(vapply(seq_len(nrow(y)), function(i) {
    z <- y$dist[[i]]
    z[sample.int(length(z), 1)]
  }, numeric(1))))
  obs <- mean(y$observed)
  data.table::data.table(
    definition = y$definition[1], choice_sets = nrow(y), points = data.table::uniqueN(y$source_point),
    mean_candidate_set_size = mean(y$n_candidates), observed_mean_distance = obs, null_mean = mean(draws),
    observed_minus_null = obs - mean(draws), lower_tail_p = (1 + sum(draws <= obs)) / 10001
  )
}))
data.table::fwrite(null, file.path(out, "Table_S06_local_candidate_pool_sensitivity.csv"))
data.table::fwrite(x, file.path(out, "local_candidate_pool_evidence_audit.csv"))
message("Local candidate-pool sensitivity written to: ", out)
}, envir = environment())

# Results 3.5 and supplementary Results 3.5: Raven–Perch correspondence.

# 3.5 — Raven traits, phylogeny, and Perch correspondence ----
message("3.5 — Raven traits, phylogeny, and Perch correspondence")
# Prepare species-pair data for the approved Perch--Raven--phylogeny decoding analysis.
# This script does not fit inferential models and does not modify its inputs.

required_packages <- c("ape", "data.table", "ggplot2")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install: ", paste(missing_packages, collapse = ", "))
library(ape)
library(data.table)
library(ggplot2)

analysis_dir <- file.path("outputs/work/analysis", "_technical_workspace", "analysis_data", "approved", "results", "perch_raven_phylogeny_decoding")
derived_dir <- file.path(analysis_dir, "derived")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)
perch_file <- file.path("data", "02_acoustic", "perch_embeddings", "perch_species_embedding_profiles.csv")
raven_file <- file.path("outputs", "derived_inputs", "raven_traits_species_means.csv")
tree_file <- file.path("data", "03_phylogenetic", "birdtree_hackett_stage2_pruned_167_1000.tre")
taxon_file <- file.path("data", "03_phylogenetic", "birdtree_taxon_coverage_audit.csv")
if (!all(file.exists(c(perch_file, raven_file, tree_file, taxon_file)))) stop("Required Perch, Raven, or phylogenetic input is missing.")

perch <- data.table::fread(perch_file)
raven <- data.table::fread(raven_file)
taxa <- data.table::fread(taxon_file)
embedding_columns <- grep("^perch_", names(perch), value = TRUE)
if (!length(embedding_columns) || anyDuplicated(perch$species_slug) || anyDuplicated(raven$species_slug) || anyDuplicated(taxa$species_slug)) stop("Species identifiers must be unique and Perch features must be present.")

# Fmax is omitted because Fmax = Fmin + bandwidth, an exact arithmetic redundancy.
# The decoder uses the same four pre-specified traits as the direct CT90 model.
primary_traits <- c(f_min_hz = "mean_f_min_hz", bandwidth_hz = "mean_bandwidth_hz", duration_s = "mean_duration_s", note_rate_hz = "mean_note_rate_hz")
trait_columns <- unname(primary_traits)
if (!all(trait_columns %in% names(raven))) stop("Raven means lack one or more pre-specified primary traits.")

common_species <- Reduce(intersect, list(perch$species_slug, raven$species_slug, taxa$species_slug))
if (length(common_species) < 20L) stop("Too few matched species for species-pair decoding.")
perch <- perch[match(common_species, species_slug)]
raven <- raven[match(common_species, species_slug)]
taxa <- taxa[match(common_species, species_slug)]
if (!identical(perch$species_slug, raven$species_slug) || !identical(perch$species_slug, taxa$species_slug)) stop("Taxonomic matching failed.")

profile_matrix <- as.matrix(perch[, ..embedding_columns])
if (any(!is.finite(profile_matrix))) stop("Perch profiles contain non-finite values.")
profile_matrix <- profile_matrix / sqrt(rowSums(profile_matrix^2))
rownames(profile_matrix) <- perch$species_slug

trait_matrix <- as.matrix(raven[, ..trait_columns])
colnames(trait_matrix) <- names(primary_traits)
if (any(!is.finite(trait_matrix)) || any(trait_matrix <= 0)) stop("Primary Raven traits must be finite and strictly positive.")
trait_matrix <- scale(log(trait_matrix))
rownames(trait_matrix) <- raven$species_slug

trees <- ape::read.tree(tree_file)
if (length(trees) != 1000L) stop("Expected 1,000 pruned BirdTree trees; found ", length(trees), ".")
tip_lookup <- setNames(taxa$tree_tip_label, taxa$species_slug)
if (!all(tip_lookup[common_species] %chin% trees[[1]]$tip.label)) stop("At least one species does not occur in the first pruned tree.")
phylogenetic_matrix <- ape::cophenetic.phylo(trees[[1]])[tip_lookup[common_species], tip_lookup[common_species]]

pair_indices <- t(combn(seq_along(common_species), 2L))
pairs <- data.table::data.table(species_a = common_species[pair_indices[, 1]], species_b = common_species[pair_indices[, 2]])
pairs[, perch_distance := 1 - rowSums(profile_matrix[pair_indices[, 1], , drop = FALSE] * profile_matrix[pair_indices[, 2], , drop = FALSE])]
pairs[, phylogenetic_distance := phylogenetic_matrix[cbind(pair_indices[, 1], pair_indices[, 2])]]
for (trait in colnames(trait_matrix)) pairs[[paste0("delta_", trait)]] <- abs(trait_matrix[pair_indices[, 1], trait] - trait_matrix[pair_indices[, 2], trait])
# The primary decoder deliberately mirrors the four-trait CT90 model.
delta_columns <- c("delta_f_min_hz", "delta_bandwidth_hz", "delta_duration_s", "delta_note_rate_hz")
if (!all(delta_columns %chin% names(pairs))) stop("The pre-specified four-trait decoder set is incomplete.")
pairs[, raven_trait_distance := sqrt(rowSums(as.matrix(.SD)^2)), .SDcols = delta_columns]
if (any(!is.finite(as.matrix(pairs[, c("perch_distance", "phylogenetic_distance", delta_columns), with = FALSE])))) stop("Non-finite values were produced in pairwise data.")
data.table::fwrite(pairs, file.path(derived_dir, "perch_raven_phylogeny_species_pair_data.csv"))

trait_correlation <- data.table::as.data.table(cor(as.matrix(pairs[, ..delta_columns]), method = "spearman"), keep.rownames = "predictor")
data.table::fwrite(trait_correlation, file.path(derived_dir, "raven_pairwise_trait_difference_spearman_correlation.csv"))
vif_values <- vapply(delta_columns, function(target) {
  fit <- lm(stats::reformulate(setdiff(delta_columns, target), response = target), data = pairs)
  1 / (1 - base::summary(fit)$r.squared)
}, numeric(1))
data.table::fwrite(data.table::data.table(predictor = delta_columns, vif = vif_values), file.path(derived_dir, "raven_pairwise_trait_difference_vif.csv"))

input_audit <- data.table::data.table(metric = c("matched_species", "species_pairs", "perch_dimensions", "Raven_primary_traits", "BirdTree_topologies", "species_with_two_recordings", "species_with_three_or_more_recordings"), value = c(length(common_species), nrow(pairs), length(embedding_columns), length(primary_traits), length(trees), sum(raven$n_recordings == 2L), sum(raven$n_recordings >= 3L)))
data.table::fwrite(input_audit, file.path(derived_dir, "decoding_input_audit.csv"))

phylo_plot <- ggplot2::ggplot(pairs, ggplot2::aes(phylogenetic_distance, perch_distance)) +
  ggplot2::geom_point(alpha = .15, size = .65, colour = "#0072B2") +
  ggplot2::geom_smooth(method = "lm", se = TRUE, colour = "#D55E00", linewidth = .75) +
  ggplot2::labs(title = "Perch acoustic distance and phylogenetic distance", x = "Patristic distance (one pruned BirdTree)", y = "Perch cosine distance") +
  ggplot2::theme_classic(base_size = 11)
trait_plot <- ggplot2::ggplot(pairs, ggplot2::aes(raven_trait_distance, perch_distance)) +
  ggplot2::geom_point(alpha = .15, size = .65, colour = "#009E73") +
  ggplot2::geom_smooth(method = "lm", se = TRUE, colour = "#D55E00", linewidth = .75) +
  ggplot2::labs(title = "Perch acoustic distance and aggregate Raven trait distance", x = "Euclidean distance across four standardised Raven traits", y = "Perch cosine distance") +
  ggplot2::theme_classic(base_size = 11)
ggplot2::ggsave(file.path(derived_dir, "perch_distance_vs_phylogenetic_distance.png"), phylo_plot, width = 7.2, height = 5, units = "in", dpi = 300)
ggplot2::ggsave(file.path(derived_dir, "perch_distance_vs_raven_trait_distance.png"), trait_plot, width = 7.2, height = 5, units = "in", dpi = 300)

writeLines(c("# Perch--Raven--phylogeny decoding: preparation audit", "", paste0("* Matched species: ", length(common_species)), paste0("* Unordered species pairs: ", nrow(pairs)), paste0("* Perch embedding dimensions: ", length(embedding_columns)), paste0("* Primary Raven traits: ", paste(names(primary_traits), collapse = ", "), "."), "* Maximum frequency was excluded before modelling because it is exactly redundant with minimum frequency and bandwidth.", "* Pairwise trait-difference VIF values are an audit of predictor redundancy, not a biological test.", "* The single-tree phylogenetic distance in this preparation step is for inspection only; final models will propagate all 1,000 trees."), file.path(derived_dir, "preparation_audit.md"))
message("Decoding preparation outputs written to: ", derived_dir)


# Predictive decoding of Perch distance using Raven trait differences and phylogeny.
# Pairs are evaluated in leave-one-species-out blocks, not as independent rows.

required_packages <- c("ape", "data.table", "ggplot2")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Install: ", paste(missing_packages, collapse = ", "))
library(ape)
library(data.table)
library(ggplot2)

analysis_dir <- file.path("outputs/work/analysis", "_technical_workspace", "analysis_data", "approved", "results", "perch_raven_phylogeny_decoding")
derived_dir <- file.path(analysis_dir, "derived")
pair_file <- file.path(derived_dir, "perch_raven_phylogeny_species_pair_data.csv")
tree_file <- file.path("data", "03_phylogenetic", "birdtree_hackett_stage2_pruned_167_1000.tre")
taxon_file <- file.path("data", "03_phylogenetic", "birdtree_taxon_coverage_audit.csv")
if (!all(file.exists(c(pair_file, tree_file, taxon_file)))) stop("Run 01_prepare_decoding_data.R first and check phylogenetic inputs.")

pairs <- data.table::fread(pair_file)
taxa <- data.table::fread(taxon_file)
species <- sort(unique(c(pairs$species_a, pairs$species_b)))
tip_lookup <- setNames(taxa$tree_tip_label, taxa$species_slug)
trees <- ape::read.tree(tree_file)
if (length(trees) != 1000L || !all(species %chin% names(tip_lookup))) stop("BirdTree data are incomplete.")
delta_columns <- c("delta_f_min_hz", "delta_bandwidth_hz", "delta_duration_s", "delta_note_rate_hz")
if (!all(delta_columns %chin% names(pairs))) stop("The pre-specified four-trait decoder set is incomplete.")
pair_index_a <- match(pairs$species_a, species)
pair_index_b <- match(pairs$species_b, species)
tip_order <- unname(tip_lookup[species])

# Store the phylogenetic distance for every pair and topology, then use its
# median as the primary predictor. Tree-specific fits provide sensitivity.
phylo_by_tree <- matrix(NA_real_, nrow = nrow(pairs), ncol = length(trees))
for (tree_id in seq_along(trees)) {
  d <- ape::cophenetic.phylo(trees[[tree_id]])[tip_order, tip_order]
  phylo_by_tree[, tree_id] <- d[cbind(pair_index_a, pair_index_b)]
}
pairs[, phylogenetic_distance_median := apply(phylo_by_tree, 1L, median)]

PrepareDesign <- function(train, test, predictors) {
  means <- vapply(predictors, function(x) mean(train[[x]]), numeric(1))
  sds <- vapply(predictors, function(x) sd(train[[x]]), numeric(1))
  if (any(sds == 0 | !is.finite(sds))) stop("A predictor has zero variance in a training fold.")
  train_x <- as.data.frame(lapply(seq_along(predictors), function(i) (train[[predictors[i]]] - means[i]) / sds[i]))
  test_x <- as.data.frame(lapply(seq_along(predictors), function(i) (test[[predictors[i]]] - means[i]) / sds[i]))
  names(train_x) <- predictors
  names(test_x) <- predictors
  list(train = train_x, test = test_x)
}

BlockedPredict <- function(data, predictors, model) {
  output <- vector("list", length(species))
  for (i in seq_along(species)) {
    focal <- species[i]
    test <- data[species_a == focal | species_b == focal]
    train <- data[species_a != focal & species_b != focal]
    if (!length(predictors)) {
      predicted <- rep(mean(train$perch_distance), nrow(test))
    } else {
      design <- PrepareDesign(train, test, predictors)
      fit <- lm(stats::reformulate(predictors, response = "perch_distance"), data = cbind(perch_distance = train$perch_distance, design$train))
      predicted <- predict(fit, newdata = design$test)
    }
    output[[i]] <- data.table::data.table(species_a = test$species_a, species_b = test$species_b, observed = test$perch_distance, predicted = predicted, held_out_species = focal, model = model)
  }
  data.table::rbindlist(output)[, .(observed = data.table::first(observed), predicted = mean(predicted)), by = .(species_a, species_b, model)]
}

model_sets <- list(null = character(), raven = delta_columns, phylogeny = "phylogenetic_distance_median", joint = c(delta_columns, "phylogenetic_distance_median"))
predictions <- data.table::rbindlist(Map(function(x, y) BlockedPredict(data.table::copy(pairs), x, y), model_sets, names(model_sets)))
performance <- predictions[,
  {
    residual <- observed - predicted
    .(n_pairs = .N, rmse = sqrt(mean(residual^2)), mae = mean(abs(residual)), predictive_r2 = 1 - sum(residual^2) / sum((observed - mean(observed))^2), spearman_observed_predicted = cor(observed, predicted, method = "spearman"))
  },
  by = model
]
data.table::fwrite(predictions, file.path(derived_dir, "primary_decoder_leave_one_species_out_predictions.csv"))
data.table::fwrite(performance, file.path(derived_dir, "primary_decoder_leave_one_species_out_performance.csv"))
performance_plot <- ggplot2::ggplot(performance[model != "null"], ggplot2::aes(x = factor(model, levels = c("raven", "phylogeny", "joint")), y = predictive_r2, fill = model)) +
  ggplot2::geom_col(width = .68) +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f%%", 100 * predictive_r2)), vjust = -0.35, size = 4) +
  ggplot2::scale_fill_manual(values = c(raven = "#009E73", phylogeny = "#7B61A8", joint = "#0072B2")) +
  ggplot2::expand_limits(y = max(performance$predictive_r2) + .03) +
  ggplot2::labs(title = "What recovers Perch acoustic distance?", subtitle = "Blocked leave-one-species-out predictive performance", x = NULL, y = "Predictive R²", fill = NULL) +
  ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(legend.position = "none")
ggplot2::ggsave(file.path(derived_dir, "primary_decoder_predictive_performance.png"), performance_plot, width = 6.8, height = 4.6, units = "in", dpi = 300)

# Full-data fits are descriptive only; no naive pairwise p-values are interpreted.
DescriptiveFit <- function(data, predictors, model) {
  if (!length(predictors)) {
    return(data.table::data.table(model = model, term = "(Intercept)", estimate = mean(data$perch_distance)))
  }
  x <- as.data.frame(scale(as.matrix(data[, ..predictors])))
  names(x) <- predictors
  tab <- data.table::as.data.table(base::summary(lm(stats::reformulate(predictors, response = "perch_distance"), data = cbind(perch_distance = data$perch_distance, x)))$coefficients, keep.rownames = "term")
  data.table::setnames(tab, c("Estimate", "Std. Error", "t value", "Pr(>|t|)"), c("estimate", "standard_error", "t_value_naive", "p_value_naive"))
  tab[, model := model]
  tab
}
coefficients <- data.table::rbindlist(Map(function(x, y) DescriptiveFit(data.table::copy(pairs), x, y), model_sets, names(model_sets)), fill = TRUE)
data.table::fwrite(coefficients, file.path(derived_dir, "primary_decoder_full_data_standardised_coefficients_descriptive.csv"))

# Tree sensitivity: descriptive in-sample adjusted R2 across all phylogenies.
tree_results <- vector("list", length(trees))
for (tree_id in seq_along(trees)) {
  data <- data.table::copy(pairs)
  data[, phylogenetic_distance_tree := phylo_by_tree[, tree_id]]
  tree_models <- list(phylogeny = "phylogenetic_distance_tree", joint = c(delta_columns, "phylogenetic_distance_tree"))
  tree_results[[tree_id]] <- data.table::rbindlist(lapply(names(tree_models), function(model) {
    predictors <- tree_models[[model]]
    x <- as.data.frame(scale(as.matrix(data[, ..predictors])))
    fit <- lm(stats::reformulate(predictors, response = "perch_distance"), data = cbind(perch_distance = data$perch_distance, x))
    data.table::data.table(tree_id = tree_id, model = model, r2 = base::summary(fit)$r.squared, adjusted_r2 = base::summary(fit)$adj.r.squared)
  }))
}
tree_results <- data.table::rbindlist(tree_results)
data.table::fwrite(tree_results, file.path(derived_dir, "primary_decoder_phylogenetic_tree_sensitivity.csv"))
tree_summary <- tree_results[, .(median_adjusted_r2 = median(adjusted_r2), q025_adjusted_r2 = quantile(adjusted_r2, .025), q975_adjusted_r2 = quantile(adjusted_r2, .975)), by = model]
data.table::fwrite(tree_summary, file.path(derived_dir, "primary_decoder_phylogenetic_tree_sensitivity_summary.csv"))

joint <- predictions[model == "joint"]
figure <- ggplot2::ggplot(joint, ggplot2::aes(observed, predicted)) +
  ggplot2::geom_point(alpha = .15, size = .65, colour = "#0072B2") +
  ggplot2::geom_abline(ggplot2::aes(linetype = "1:1 agreement"), slope = 1, intercept = 0, colour = "#555555") +
  ggplot2::geom_smooth(ggplot2::aes(colour = "Fitted linear trend"), method = "lm", se = TRUE, linewidth = .75) +
  ggplot2::coord_equal() +
  ggplot2::scale_linetype_manual(values = c("1:1 agreement" = "dashed"), name = NULL) +
  ggplot2::scale_colour_manual(values = c("Fitted linear trend" = "#D55E00"), name = NULL) +
  ggplot2::labs(title = "Joint decoder: leave-one-species-out predictions", subtitle = "Each test fold excludes every pair containing the focal species.", x = "Observed Perch cosine distance", y = "Predicted Perch cosine distance") +
  ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(file.path(derived_dir, "primary_decoder_joint_leave_one_species_out_predictions.png"), figure, width = 6.8, height = 5.5, units = "in", dpi = 300)

ordered <- performance[match(c("null", "raven", "phylogeny", "joint"), model)]
writeLines(c("# Primary four-trait Perch decoder: blocked prediction summary", "", "The primary Raven predictor set is the same four pre-specified traits used in the direct CT90 model: minimum frequency, bandwidth, duration, and note rate.", "Predictive R2 values are leave-one-species-out estimates. They are the primary results; full-data pairwise regression p-values are not interpreted.", "", "| Model | Predictive R2 | RMSE | Spearman observed-predicted |", "|---|---:|---:|---:|", vapply(seq_len(nrow(ordered)), function(i) sprintf("| %s | %.3f | %.3f | %.3f |", ordered$model[i], ordered$predictive_r2[i], ordered$rmse[i], ordered$spearman_observed_predicted[i]), character(1)), "", "Phylogenetic uncertainty is summarised across all 1,000 BirdTree topologies in a separate sensitivity table."), file.path(derived_dir, "primary_decoder_summary.md"))
message("Primary decoder outputs written to: ", derived_dir)


evalq({
# Main-text composite figures for the two-stage mechanism narrative.
# Figure 4 presents the two source-point-constrained null tests; Figure 5
# presents the two complementary conditional-logistic model families. The
# analyses are unchanged: this script only creates reader-oriented panels.

perch_dir <- if (dir.exists(file.path(res, "perch_fp_tc"))) {
  file.path(res, "perch_fp_tc")
} else {
  file.path("outputs/work/analysis", "05_acoustic_confusion", "perch_fp_tc")
}
phylo_dir <- if (dir.exists(file.path(res, "phylogenetic_fp_tc"))) {
  file.path(res, "phylogenetic_fp_tc")
} else {
  file.path("outputs/work/analysis", "06_phylogeny_and_joint_choice", "phylogenetic_fp_tc")
}
raven_dir <- if (dir.exists(file.path(res, "raven_fp_tc"))) {
  file.path(res, "raven_fp_tc")
} else {
  file.path("outputs/work/analysis", "05_acoustic_confusion", "raven_fp_tc")
}
if (!all(file.exists(c(
  file.path(perch_dir, "fp_tc_perch_source_point_null_draws.csv"),
  file.path(perch_dir, "fp_tc_perch_source_point_null_results.csv"),
  file.path(phylo_dir, "fp_tc_phylogenetic_source_point_tree_results.csv"),
  file.path(phylo_dir, "fp_tc_joint_choice_model_coefficient_summary.csv"),
  file.path(raven_dir, "raven_choice_model_coefficients.csv"),
  file.path(raven_dir, "perch_raven_joint_predicted_species_bootstrap_summary.csv")
)))) {
  stop("Mechanism-analysis outputs are missing; run the preceding sections first.")
}

# These are the finalized main-text figures.  They are written directly to
# `figure_root`; the former mechanism_composites staging directory was removed
# to avoid retaining a duplicate, non-manuscript-facing figure set.
mechanism_figure_dir <- figure_root
dir.create(mechanism_figure_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# Figure 4: paired source-point constrained null tests
# -------------------------------------------------------------------------
perch_draws <- data.table::fread(file.path(perch_dir, "fp_tc_perch_source_point_null_draws.csv"))
perch_summary <- data.table::fread(file.path(perch_dir, "fp_tc_perch_source_point_null_results.csv"))[
  statistic == "Unique FP-TC pairs"
]
perch_panel_data <- data.table::data.table(distance = perch_draws$null_mean_cosine_distance)
# The original highest rendered bin is approximately 2,300 randomizations.
# Retaining a fixed upper limit of 2,800 reserves 500 units of clear space for
# the annotation without rescaling or clipping the histogram bars.
acoustic_y_upper <- 2800
acoustic_annotation_y <- 2790

acoustic_panel <- ggplot2::ggplot(perch_panel_data, ggplot2::aes(distance)) +
  ggplot2::geom_histogram(bins = 45, fill = "grey78", colour = "white", linewidth = .2) +
  ggplot2::geom_vline(xintercept = perch_summary$observed_mean_cosine_distance, colour = "#0072B2", linewidth = 1) +
  ggplot2::coord_cartesian(ylim = c(0, acoustic_y_upper)) +
  ggplot2::annotate(
    "label",
    x = Inf, y = acoustic_annotation_y,
    label = sprintf("Observed = %.3f\nNull mean = %.3f\np < 0.001", perch_summary$observed_mean_cosine_distance, perch_summary$null_mean),
    hjust = 1.06, vjust = 1, size = 3.1, label.size = .2,
    fill = ggplot2::alpha("white", .88), colour = "grey15"
  ) +
  ggplot2::labs(
    title = "A  Learned acoustic proximity",
    subtitle = "Perch cosine distance",
    x = "Mean distance among predicted-corrected pairs",
    y = "Randomization frequency"
  ) +
  ggplot2::theme_classic(base_size = 10.5) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12), plot.subtitle = ggplot2::element_text(size = 10))

phylo_results <- data.table::fread(file.path(phylo_dir, "fp_tc_phylogenetic_source_point_tree_results.csv"))[statistic == "unique_pairs"]
phylo_long <- data.table::melt(
  phylo_results,
  id.vars = "tree_id",
  measure.vars = c("observed_mean_patristic_distance", "null_mean"),
  variable.name = "comparison", value.name = "distance"
)
phylo_long[, comparison := factor(
  comparison,
  levels = c("observed_mean_patristic_distance", "null_mean"),
  labels = c("Observed FP-TC pairs", "Local null candidates")
)]
phylo_panel <- ggplot2::ggplot(phylo_long, ggplot2::aes(comparison, distance, fill = comparison)) +
  ggplot2::geom_violin(width = .78, colour = NA, alpha = .88) +
  ggplot2::geom_boxplot(width = .14, outlier.shape = NA, fill = "white", colour = "grey20", linewidth = .45) +
  ggplot2::scale_fill_manual(values = c("Observed FP-TC pairs" = "#CC79A7", "Local null candidates" = "grey72")) +
  ggplot2::labs(
    title = "B  Phylogenetic proximity",
    subtitle = "Across 1,000 BirdTree topologies",
    x = NULL,
    y = "Mean patristic distance"
  ) +
  ggplot2::theme_classic(base_size = 10.5) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 12),
    plot.subtitle = ggplot2::element_text(size = 10),
    axis.text.x = ggplot2::element_text(size = 9),
    legend.position = "none"
  )

figure_04_panels <- cowplot::plot_grid(acoustic_panel, phylo_panel, nrow = 1, align = "hv", axis = "tb")
figure_04 <- cowplot::ggdraw() +
  ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA)) +
  cowplot::draw_label("Taxonomic confusions involve unusually close local candidates", x = .01, y = .99, hjust = 0, vjust = 1, fontface = "bold", size = 15) +
  cowplot::draw_label("Observed BirdNET predicted-corrected pairs were compared with species confirmed at the same source point. Lower values indicate greater proximity.", x = .01, y = .94, hjust = 0, vjust = 1, size = 10.5) +
  cowplot::draw_plot(figure_04_panels, x = 0, y = .10, width = 1, height = .78) +
  cowplot::draw_label("Acoustic panel: 10,000 source-point-constrained permutations. Phylogenetic panel: paired distributions across 1,000 BirdTree topologies.", x = .01, y = .02, hjust = 0, vjust = 0, size = 8.5)
ggplot2::ggsave(file.path(mechanism_figure_dir, "Figure_04_acoustic_phylogenetic_proximity.png"), figure_04, width = 12.2, height = 5.6, units = "in", dpi = 300)

# -------------------------------------------------------------------------
# Figure 5: two complementary conditional-logistic model families
# -------------------------------------------------------------------------
phylo_coefficients <- data.table::fread(file.path(phylo_dir, "fp_tc_joint_choice_model_coefficient_summary.csv"))[model == "joint"]
phylo_coefficients[, `:=`(
  label = data.table::fifelse(term == "acoustic_distance_z", "Perch cosine distance", "Phylogenetic distance"),
  predictor_type = data.table::fifelse(term == "acoustic_distance_z", "Perch embedding", "Phylogenetic distance"),
  annotation = sprintf("Estimate = %.2f\nOR = %.2f", median_estimate, median_odds_ratio)
)]
phylo_coefficients[, label := factor(label, levels = rev(c("Perch cosine distance", "Phylogenetic distance")))]

raven_coefficients <- merge(
  data.table::fread(file.path(raven_dir, "raven_choice_model_coefficients.csv"))[model == "Perch + Raven four-trait model", .(term, estimate, odds_ratio)],
  data.table::fread(file.path(raven_dir, "perch_raven_joint_predicted_species_bootstrap_summary.csv")),
  by = "term"
)
raven_labels <- c(
  acoustic_distance_z = "Perch cosine distance",
  delta_f_min_z = "Difference in minimum frequency",
  delta_bandwidth_z = "Difference in bandwidth",
  delta_duration_z = "Difference in duration",
  delta_note_rate_z = "Difference in note rate"
)
raven_coefficients[, `:=`(
  label = raven_labels[term],
  predictor_type = data.table::fifelse(term == "acoustic_distance_z", "Perch embedding", "Raven trait"),
  annotation = sprintf("Estimate = %.2f\nOR = %.2f", estimate, odds_ratio)
)]
raven_coefficients[, label := factor(label, levels = rev(unname(raven_labels)))]

coefficient_colours <- c(
  "Perch embedding" = "#56B4E9",
  "Phylogenetic distance" = "#CC79A7",
  "Raven trait" = "#0072B2"
)

joint_phylo_panel <- ggplot2::ggplot(phylo_coefficients, ggplot2::aes(median_estimate, label, colour = predictor_type)) +
  ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey45") +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = ci_lower, xmax = ci_upper), height = .15, linewidth = .8) +
  ggplot2::geom_point(size = 3) +
  ggplot2::geom_text(ggplot2::aes(x = .27, y = label, label = annotation), inherit.aes = FALSE, hjust = 0, colour = "grey15", size = 3.1, lineheight = .92) +
  ggplot2::scale_colour_manual(values = coefficient_colours, name = NULL, drop = FALSE) +
  ggplot2::coord_cartesian(xlim = c(-1.30, .66), clip = "off") +
  ggplot2::labs(title = "A  Learned acoustic and phylogenetic distances", subtitle = "95% range across 1,000 BirdTree topologies", x = "Standardized conditional-logistic coefficient", y = NULL) +
  ggplot2::theme_classic(base_size = 10.5) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 11.5), plot.subtitle = ggplot2::element_text(size = 9), legend.position = "none", plot.margin = ggplot2::margin(5.5, 53, 5.5, 5.5))

joint_raven_panel <- ggplot2::ggplot(raven_coefficients, ggplot2::aes(estimate, label, colour = predictor_type)) +
  ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey45") +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = bootstrap_ci_lower, xmax = bootstrap_ci_upper), height = .15, linewidth = .8) +
  ggplot2::geom_point(size = 3) +
  ggplot2::geom_text(ggplot2::aes(x = .27, y = label, label = annotation), inherit.aes = FALSE, hjust = 0, colour = "grey15", size = 3.1, lineheight = .92) +
  ggplot2::scale_colour_manual(values = coefficient_colours, name = NULL, drop = FALSE) +
  ggplot2::coord_cartesian(xlim = c(-1.30, .66), clip = "off") +
  ggplot2::labs(title = "B  Learned and conventional acoustic descriptors", subtitle = "95% predicted-species cluster-bootstrap interval", x = "Standardized conditional-logistic coefficient", y = NULL) +
  ggplot2::theme_classic(base_size = 10.5) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 11.5), plot.subtitle = ggplot2::element_text(size = 9), legend.position = "none", plot.margin = ggplot2::margin(5.5, 53, 5.5, 5.5))

figure_05_panels <- cowplot::plot_grid(joint_phylo_panel, joint_raven_panel, nrow = 1, align = "hv", axis = "tb")
figure_05 <- cowplot::ggdraw() +
  ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA)) +
  cowplot::draw_label("Independent predictors of the manually resolved taxon", x = .01, y = .99, hjust = 0, vjust = 1, fontface = "bold", size = 15) +
  cowplot::draw_label("Negative coefficients indicate that candidates closer to the BirdNET-predicted species were more likely to represent the corrected taxon.", x = .01, y = .94, hjust = 0, vjust = 1, size = 10.5) +
  cowplot::draw_plot(figure_05_panels, x = 0, y = .10, width = 1, height = .78) +
  cowplot::draw_label("Panels show separate conditional-logistic model families on identical local choice sets; they are complementary analyses, not a single combined model.", x = .01, y = .02, hjust = 0, vjust = 0, size = 8.5)
ggplot2::ggsave(file.path(mechanism_figure_dir, "Figure_05_independent_mechanism_predictors.png"), figure_05, width = 13.6, height = 5.8, units = "in", dpi = 300)

# Page-width manuscript versions replace the earlier wide composites.  The
# vertical layout preserves legible labels at the final Word/manuscript width.
phylo_summary <- data.table::fread(file.path(phylo_dir, "fp_tc_phylogenetic_source_point_summary.csv"))[statistic == "unique_pairs"]
acoustic_summary <- data.table::data.table(
  comparison = factor(c("Observed FP-TC\npairs", "Local null\ncandidates"), levels = rev(c("Observed FP-TC\npairs", "Local null\ncandidates"))),
  estimate = c(perch_summary$observed_mean_cosine_distance, perch_summary$null_mean),
  lower = c(perch_summary$observed_mean_cosine_distance, perch_summary$null_ci_lower),
  upper = c(perch_summary$observed_mean_cosine_distance, perch_summary$null_ci_upper),
  type = c("Observed", "Null")
)
phylogenetic_summary <- data.table::data.table(
  comparison = factor(c("Observed FP-TC\npairs", "Local null\ncandidates"), levels = rev(c("Observed FP-TC\npairs", "Local null\ncandidates"))),
  estimate = c(phylo_summary$median_observed_distance, phylo_summary$median_null_distance),
  lower = c(phylo_summary$observed_ci_lower, phylo_summary$null_ci_lower_across_trees),
  upper = c(phylo_summary$observed_ci_upper, phylo_summary$null_ci_upper_across_trees),
  type = c("Observed", "Null")
)
page_theme <- ggplot2::theme_classic(base_size = 12) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 14, margin = ggplot2::margin(b = 3)), plot.subtitle = ggplot2::element_text(size = 10.5, margin = ggplot2::margin(b = 10)), axis.title = ggplot2::element_text(size = 11), axis.text = ggplot2::element_text(size = 10.5), plot.margin = ggplot2::margin(8, 12, 8, 8))
page_4a <- ggplot2::ggplot(acoustic_summary, ggplot2::aes(estimate, comparison, colour = type)) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = lower, xmax = upper), height = .19, linewidth = 1.15) +
  ggplot2::geom_point(size = 3.1) +
  ggplot2::scale_colour_manual(values = c(Observed = "#0072B2", Null = "grey52"), guide = "none") +
  ggplot2::coord_cartesian(xlim = c(.635, .742), clip = "off") +
  ggplot2::labs(title = "A  Perch embedding-based acoustic proximity", subtitle = sprintf("Perch cosine distance; 10,000 source-point-constrained permutations; p < 0.001\nObserved = %.3f; null mean = %.3f", perch_summary$observed_mean_cosine_distance, perch_summary$null_mean), x = "Mean cosine distance", y = NULL) +
  page_theme
page_4b <- ggplot2::ggplot(phylogenetic_summary, ggplot2::aes(estimate, comparison, colour = type)) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = lower, xmax = upper), height = .19, linewidth = 1.15) +
  ggplot2::geom_point(size = 3.1) +
  ggplot2::scale_colour_manual(values = c(Observed = "#CC79A7", Null = "grey52"), guide = "none") +
  ggplot2::coord_cartesian(xlim = c(82, 155), clip = "off") +
  ggplot2::labs(title = "B  Phylogenetic proximity", subtitle = sprintf("Median and 95%% range across 1,000 BirdTree topologies\nObserved = %.1f; null median = %.1f", phylo_summary$median_observed_distance, phylo_summary$median_null_distance), x = "Mean patristic distance", y = NULL) +
  page_theme
ggplot2::ggsave(file.path(mechanism_figure_dir, "Figure_04_acoustic_phylogenetic_proximity.png"), cowplot::plot_grid(page_4a, page_4b, ncol = 1, align = "v", axis = "lr"), width = 7.25, height = 5.7, units = "in", dpi = 400)

page_5_theme <- ggplot2::theme_classic(base_size = 11.5) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 14, margin = ggplot2::margin(b = 2)), plot.subtitle = ggplot2::element_text(size = 10, margin = ggplot2::margin(b = 8)), axis.title.x = ggplot2::element_text(size = 11), axis.text = ggplot2::element_text(size = 10.5), plot.margin = ggplot2::margin(7, 112, 8, 8))
page_5a <- ggplot2::ggplot(phylo_coefficients, ggplot2::aes(median_estimate, label, colour = predictor_type)) +
  ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey45", linewidth = .65) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = ci_lower, xmax = ci_upper), height = .19, linewidth = 1.05) +
  ggplot2::geom_point(size = 3.1) +
  ggplot2::geom_text(ggplot2::aes(x = .34, y = label, label = annotation), inherit.aes = FALSE, hjust = 0, colour = "grey15", size = 3.25, lineheight = .95) +
  ggplot2::scale_colour_manual(values = coefficient_colours, name = "Predictor") +
  ggplot2::coord_cartesian(xlim = c(-1.30, .93), clip = "off") +
  ggplot2::labs(title = "A  Perch embedding distance and phylogenetic distance", subtitle = "Joint conditional-logistic model: Perch embedding + phylogenetic distance\n95% range across 1,000 BirdTree topologies", x = "Standardized conditional-logistic coefficient", y = NULL) +
  page_5_theme
page_5b <- ggplot2::ggplot(raven_coefficients, ggplot2::aes(estimate, label, colour = predictor_type)) +
  ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey45", linewidth = .65) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = bootstrap_ci_lower, xmax = bootstrap_ci_upper), height = .19, linewidth = 1.05) +
  ggplot2::geom_point(size = 3.1) +
  ggplot2::geom_text(ggplot2::aes(x = .34, y = label, label = annotation), inherit.aes = FALSE, hjust = 0, colour = "grey15", size = 3.25, lineheight = .95) +
  ggplot2::scale_colour_manual(values = coefficient_colours, name = "Predictor") +
  ggplot2::coord_cartesian(xlim = c(-1.30, .93), clip = "off") +
  ggplot2::labs(title = "B  Perch embedding distance and conventional Raven traits", subtitle = "Joint conditional-logistic model: Perch embedding + four Raven traits\n95% predicted-species cluster-bootstrap interval", x = "Standardized conditional-logistic coefficient", y = NULL) +
  page_5_theme
page_5_legend <- cowplot::get_legend(page_5b + ggplot2::theme(legend.position = "bottom", legend.direction = "horizontal", legend.box.margin = ggplot2::margin(t = -4)))
page_5_panels <- cowplot::plot_grid(page_5a + ggplot2::theme(legend.position = "none"), page_5b + ggplot2::theme(legend.position = "none"), ncol = 1, align = "v", axis = "lr", rel_heights = c(.72, 1.28))
ggplot2::ggsave(file.path(mechanism_figure_dir, "Figure_05_independent_mechanism_predictors.png"), cowplot::plot_grid(page_5_panels, page_5_legend, ncol = 1, rel_heights = c(1, .07)), width = 8.60, height = 9.2, units = "in", dpi = 400)
}, envir = environment())


# Export — Tables, figures, and numerical results ----
message("Export — Tables, figures, and numerical results")
# Publish the technical workspace outputs into the short, manuscript-ordered
# output folders used for inspection and submission.
publish_root <- file.path("outputs/work/analysis")
technical_results <- file.path(publish_root, "_technical_workspace", "analysis_data", "approved", "results")
publish_map <- list(
  `01_validation_and_calibration` = c("ct90_by_species.csv", "ct90_curve_manifest.csv", "ct90_curve_grid_panel_key.csv", "ct90_species_without_logistic_curve.csv", "ct90_summary.csv", "ct90_bootstrap_draws.csv", "ct90_bootstrap_summary.csv", "ct90_bootstrap_overall_summary.csv", "ct90_bootstrap_status_probabilities.csv", "analytical_coverage_by_confidence_class.csv", "analytical_coverage_by_ct90_category.csv", "analytical_coverage_by_species.csv", "analytical_coverage_summary.csv", "coverage_by_species_and_confidence_class.csv"),
  `02_error_architecture` = c("error_structure_summary.csv", "error_structure_by_confidence_class.csv", "error_structure_by_confidence_class_long.csv", "species_error_structure_summary.csv", "species_error_structure_long.csv", "no_tp_predicted_taxa"),
  `03_vocal_traits_and_ct90` = c("vocal_trait_provenance_summary.csv", "vocal_trait_recording_provenance_all_confirmed_species.csv", "vocal_trait_species_provenance_summary.csv", "vocal_trait_within_species_variation.csv", "vocal_trait_profiles_all_confirmed_species_audited.csv", "vocal_trait_profile_mean_comparison_to_clean_data.csv", "vocal_trait_profiles_ct90_target_species.csv", "vocal_trait_profiles_ct90_estimable_species.csv", "ct90_raven_traits", "ct90_sensitivity"),
  `04_acoustic_space` = "acoustic_space",
  `05_acoustic_confusion` = c("perch_fp_tc", "raven_fp_tc"),
  `06_phylogeny_and_joint_choice` = c("phylogenetic_fp_tc", "no_tp_external_sensitivity"),
  `07_interpretability_boundary` = "perch_raven_phylogeny_decoding"
)
for (section in names(publish_map)) {
  destination <- file.path(publish_root, section)
  # Rebuild each published section from the current technical workspace so
  # retired outputs cannot persist across successive full pipeline runs.
  unlink(destination, recursive = TRUE, force = TRUE)
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  for (item in publish_map[[section]]) {
    source_item <- file.path(technical_results, item)
    if (!file.exists(source_item)) stop("Expected output missing: ", source_item)
    file.copy(source_item, destination, recursive = TRUE, overwrite = TRUE)
  }
}
message("Section-organized outputs published to: ", publish_root)

# Stage the finalized CT90--Raven tables used in the manuscript-facing
# directories. The stratified two-stage bootstrap is supplementary because it
# is a robustness analysis; the direct model and three-recording sensitivity
# are retained in both article and supplementary result folders.
ct90_publish_dir <- file.path(publish_root, "03_vocal_traits_and_ct90", "ct90_raven_traits")
article_result_dir <- file.path("outputs/work/results", "article", "03_vocal_traits_and_ct90")
supplementary_result_dir <- file.path("outputs/work/results", "supplementary", "03_vocal_traits_and_ct90")
dir.create(article_result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(supplementary_result_dir, recursive = TRUE, showWarnings = FALSE)
direct_ct90_files <- c(
  "ct90_four_trait_model_data.csv",
  "ct90_four_trait_model_coefficients.csv",
  "ct90_four_trait_model_summary.csv"
)
two_stage_ct90_files <- c(
  "ct90_two_stage_stratified_bootstrap_coefficient_draws.csv",
  "ct90_two_stage_stratified_bootstrap_replicate_summary.csv",
  "ct90_two_stage_stratified_bootstrap_coefficient_summary.csv",
  "ct90_two_stage_stratified_bootstrap_overall_summary.csv"
)
if (!all(file.exists(file.path(ct90_publish_dir, c(direct_ct90_files, two_stage_ct90_files))))) {
  stop("Final CT90--Raven outputs are missing from the manuscript-ordered output directory.")
}
file.copy(file.path(ct90_publish_dir, direct_ct90_files), article_result_dir, overwrite = TRUE)
file.copy(file.path(ct90_publish_dir, c(direct_ct90_files, two_stage_ct90_files)), supplementary_result_dir, overwrite = TRUE)
message("Final CT90--Raven result tables staged for article and supplementary use.")

# Stage the supplementary Raven FP-TC interpretation results. Perch proximity
# and Perch + phylogeny remain the manuscript's primary acoustic and joint
# analyses; these files document the interpretable Raven decomposition.
raven_publish_dir <- file.path(publish_root, "05_acoustic_confusion", "raven_fp_tc")
raven_supplementary_results <- file.path("outputs/work/results", "supplementary", "05_acoustic_confusion", "raven_fp_tc")
raven_supplementary_figures <- file.path("outputs/work/figures", "supplementary", "05_acoustic_confusion")
dir.create(raven_supplementary_results, recursive = TRUE, showWarnings = FALSE)
dir.create(raven_supplementary_figures, recursive = TRUE, showWarnings = FALSE)
raven_result_files <- c(
  "README.md", "raven_fp_tc_source_point_null_results.csv", "raven_vs_perch_source_point_null_comparison.csv",
  "raven_choice_model_coefficients.csv", "raven_choice_model_fit_comparison.csv", "raven_choice_model_likelihood_tests.csv",
  "raven_choice_model_predicted_species_bootstrap_summary.csv", "perch_raven_joint_predicted_species_bootstrap_summary.csv",
  "perch_raven_joint_predicted_species_bootstrap_lr_summary.csv", "raven_choice_model_leave_one_predicted_species_out_performance.csv",
  "raven_choice_model_leave_one_predicted_species_out_comparison.csv", "raven_trait_difference_vif.csv",
  "raven_trait_difference_spearman_correlation.csv"
)
raven_figure_files <- c(
  "raven_fp_tc_source_point_null.png", "perch_raven_joint_choice_model_coefficients.png",
  "raven_fp_tc_choice_model_fit_comparison.png", "raven_choice_model_leave_one_predicted_species_out_performance.png"
)
if (!all(file.exists(file.path(raven_publish_dir, c(raven_result_files, raven_figure_files))))) stop("Supplementary Raven FP-TC outputs are missing.")
file.copy(file.path(raven_publish_dir, raven_result_files), raven_supplementary_results, overwrite = TRUE)
file.copy(file.path(raven_publish_dir, raven_figure_files), raven_supplementary_figures, overwrite = TRUE)
message("Supplementary Raven FP-TC interpretation outputs staged.")

# -------------------------------------------------------------------------
# Final manuscript delivery stage
# -------------------------------------------------------------------------
# These folders are regenerated from the analysis workspace on every run.
# They are the only manuscript-facing copies of figures and tables; no manual
# copying or retained raw-export folders are used in the submission package.
CopyTree <- function(source, destination) {
  if (!dir.exists(source)) stop("Expected source directory is missing: ", source)
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  entries <- list.files(source, all.files = FALSE, full.names = TRUE, no.. = TRUE)
  if (length(entries)) file.copy(entries, destination, recursive = TRUE, overwrite = TRUE)
}
CopyMatching <- function(source, destination, pattern) {
  if (!dir.exists(source)) stop("Expected source directory is missing: ", source)
  files <- list.files(source, recursive = TRUE, full.names = TRUE)
  files <- files[grepl(pattern, basename(files), perl = TRUE)]
  for (file in files) {
    file_normalized <- normalizePath(file, winslash = "/", mustWork = TRUE)
    # All selected files are staged at the section level. Retaining only the
    # basename prevents Windows path separators from being interpreted as a
    # filename during cross-platform delivery assembly.
    CopyAsset(file_normalized, file.path(destination, basename(file_normalized)))
  }
}
CopyAsset <- function(source, destination) {
  if (!file.exists(source)) stop("Expected source file is missing: ", source)
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  if (!file.copy(source, destination, overwrite = TRUE)) stop("Could not stage: ", destination)
}
CopySelected <- function(source, destination, files) {
  for (file_name in files) CopyAsset(file.path(source, file_name), file.path(destination, file_name))
}

article_figure_dir <- file.path("outputs/work/figures", "article")
supplementary_figure_dir <- file.path("outputs/work/figures", "supplementary")
article_table_dir <- file.path("outputs/work/results", "article")
supplementary_table_dir <- file.path("outputs/work/results", "supplementary")
for (path in c(article_figure_dir, supplementary_figure_dir, article_table_dir, supplementary_table_dir)) {
  unlink(path, recursive = TRUE, force = TRUE)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

# Main-text figures follow the manuscript narrative. The bootstrap uncertainty,
# PCA, and Raven--Perch decoder are supplementary robustness/interpretation
# analyses rather than main-text results.
article_figures <- data.table::data.table(
  figure = sprintf("Figure_%02d", 1:5),
  source = c(
    file.path(figure_root, "ct90_curve_grid_overview.png"),
    file.path(figure_root, "error_structure", "error_composition_by_confidence_class.png"),
    file.path(technical_results, "ct90_raven_traits", "ct90_four_trait_model_coefficients.png"),
    file.path(figure_root, "Figure_04_acoustic_phylogenetic_proximity.png"),
    file.path(figure_root, "Figure_05_independent_mechanism_predictors.png")
  ),
  target = c(
    "Figure_01_CT90_curve_grid_overview.png",
    "Figure_02_validation_error_architecture.png",
    "Figure_03_CT90_Raven_traits.png",
    "Figure_04_acoustic_phylogenetic_proximity.png",
    "Figure_05_independent_mechanism_predictors.png"
  )
)
for (i in seq_len(nrow(article_figures))) {
  CopyAsset(article_figures$source[i], file.path(article_figure_dir, article_figures$target[i]))
}

# Presentation-ready clean alternatives are generated from the same final
# figure specifications. They retain all analytical content but offer versions
# with reduced editorial text for manuscript layout and presentations.
# Build the clean alternatives in an isolated environment. The clean-figure
# script temporarily redefines `figure_root` while composing Figures 4 and 5;
# isolation prevents that implementation detail from changing the canonical
# analysis figure path used by the supplementary-delivery stage below.
evalq({
# Creates two presentation-ready alternatives for every main-text figure:
# (1) title_only: title retained, subtitle and footer removed; and
# (2) plot_only: title, subtitle, and footer removed.
# Panel identifiers (A/B) are retained in both alternatives.

library(data.table)
library(ggplot2)
library(cowplot)
library(scales)

clean_root <- file.path("outputs/work/figures", "article_clean")
title_dir <- file.path(clean_root, "title_only")
plot_dir <- file.path(clean_root, "plot_only")
dir.create(title_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
for (path in c(title_dir, plot_dir)) {
  old_png <- list.files(path, pattern = "\\.png$", full.names = TRUE)
  if (length(old_png)) unlink(old_png)
}

SavePair <- function(title_version, plot_version, stem, width, height_title,
                      height_plot = height_title, dpi = 300) {
  ggplot2::ggsave(file.path(title_dir, paste0(stem, "_title_only.png")), title_version,
    width = width, height = height_title, units = "in", dpi = dpi, bg = "white"
  )
  ggplot2::ggsave(file.path(plot_dir, paste0(stem, "_plot_only.png")), plot_version,
    width = width, height = height_plot, units = "in", dpi = dpi, bg = "white"
  )
}

# Reuse the primary figure specifications and their data-derived plot objects.
evalq({
library(data.table)
library(ggplot2)
library(cowplot)
library(scales)

article_dir <- file.path("outputs/work/figures", "article")
ct <- data.table::fread(file.path("outputs/work/analysis", "01_validation_and_calibration", "ct90_by_species.csv"))
v <- data.table::fread(file.path("data", "01_validation", "birdnet_validation_clean.csv"))
d <- v[
  error_class %chin% c("TP", "FP_EN", "FP_TC") & detection_confidence >= .25 & detection_confidence <= 1,
  .(predicted_species, detection_confidence, y = as.integer(error_class == "TP"))
]

meta <- ct[
  category %chin% c("CT90 estimable", "CT90 < 0.25"),
  .(predicted_species, ct90 = ct90_raw, category)
]
data.table::setorder(meta, ct90, predicted_species)
meta[, panel_id := sprintf("%02d", .I)]
meta[, display_category := data.table::fifelse(category == "CT90 estimable", "CT90 estimable", "CT90 below 0.25")]
meta[, abbreviated_species := sub("^([[:alpha:]])[[:alpha:]]*\\s+(.+)$", "\\1. \\2", predicted_species)]
stopifnot(nrow(meta) == 70L)

curves <- data.table::rbindlist(lapply(seq_len(nrow(meta)), function(i) {
  x <- d[predicted_species == meta$predicted_species[i]]
  fit <- suppressWarnings(stats::glm(y ~ detection_confidence, data = x, family = stats::binomial()))
  confidence <- seq(.10, 1, length.out = 300)
  data.table::data.table(
    panel_id = meta$panel_id[i], display_category = meta$display_category[i],
    confidence, predicted_precision = plogis(predict(fit, newdata = data.frame(detection_confidence = confidence)))
  )
}))

cols <- c("CT90 estimable" = "#0072B2", "CT90 below 0.25" = "#E69F00")
grid_plot <- ggplot2::ggplot(curves, ggplot2::aes(confidence, predicted_precision, colour = display_category)) +
  ggplot2::annotate("rect", xmin = .10, xmax = .25, ymin = 0, ymax = 1, fill = "grey92", colour = NA) +
  ggplot2::geom_hline(yintercept = .90, linewidth = .42, colour = "black") +
  ggplot2::geom_line(linewidth = .85) +
  ggplot2::geom_point(data = meta, ggplot2::aes(x = ct90, y = .90), inherit.aes = FALSE, shape = 21, fill = "black", colour = "white", stroke = .35, size = 2.45) +
  ggplot2::geom_text(data = meta, ggplot2::aes(x = .35, y = .055, label = sprintf("CT = %.3f", ct90)), inherit.aes = FALSE, hjust = 0, vjust = 0, size = 5.6) +
  ggplot2::geom_text(data = meta, ggplot2::aes(x = .965, y = .205, label = panel_id, colour = display_category), inherit.aes = FALSE, hjust = 1, vjust = 0, size = 5.6, fontface = "bold") +
  ggplot2::facet_wrap(~panel_id, ncol = 7) +
  ggplot2::scale_colour_manual(values = cols, name = "CT90 category", labels = c("CT90 estimable", "CT90 below sampled range")) +
  ggplot2::scale_x_continuous(limits = c(.10, 1), breaks = c(.25, .50, .75, 1), labels = c(".25", ".50", ".75", "1.00")) +
  ggplot2::scale_y_continuous(limits = c(0, 1), breaks = c(0, .5, 1), labels = scales::percent_format(accuracy = 1)) +
  ggplot2::labs(x = "BirdNET confidence", y = "Predicted precision") +
  ggplot2::theme_minimal(base_size = 10) +
  ggplot2::theme(strip.text = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(), panel.grid.major = ggplot2::element_line(linewidth = .2, colour = "grey88"), panel.spacing = grid::unit(5, "pt"), legend.position = "bottom", axis.title = ggplot2::element_text(face = "bold", size = 16), axis.text = ggplot2::element_text(size = 16))

key <- data.table::copy(meta)[, key_y := .N:1]
key_plot <- ggplot2::ggplot(key, ggplot2::aes(y = key_y)) +
  ggplot2::geom_text(ggplot2::aes(x = .02, label = panel_id, colour = display_category), hjust = 0, size = 5.6, fontface = "bold") +
  ggplot2::geom_text(ggplot2::aes(x = .18, label = abbreviated_species), hjust = 0, size = 5.6, fontface = "italic") +
  ggplot2::scale_colour_manual(values = cols, guide = "none") +
  ggplot2::coord_cartesian(xlim = c(0, .98), ylim = c(1, 70), clip = "off") +
  ggplot2::theme_void()

body <- cowplot::plot_grid(grid_plot + ggplot2::theme(legend.position = "none"), key_plot, nrow = 1, rel_widths = c(6.55, 1.45), align = "hv")
legend_body <- ggplot2::ggplot(
  data.frame(
    x = c(.60, 5.25),
    label_x = c(.95, 5.60),
    label = c("CT90 estimable", "CT90 below sampled range"),
    category = c("CT90 estimable", "CT90 below 0.25")
  ),
  ggplot2::aes(x, 1, colour = category)
) +
  ggplot2::geom_point(size = 5.6) +
  ggplot2::geom_text(ggplot2::aes(x = label_x, label = label), colour = "black", hjust = 0, size = 5.6) +
  ggplot2::scale_colour_manual(values = cols, guide = "none") +
  ggplot2::coord_cartesian(xlim = c(0, 10.5), ylim = c(.7, 1.3), clip = "off") +
  ggplot2::theme_void()
final <- cowplot::ggdraw() +
  cowplot::draw_label("Species-specific confidence-precision curves", x = .01, y = .993, hjust = 0, vjust = 1, fontface = "bold", size = 16) +
  cowplot::draw_label("Curves are ordered by CT90; orange curves denote thresholds below the sampled confidence range.", x = .01, y = .975, hjust = 0, vjust = 1, size = 16) +
  cowplot::draw_plot(body, x = 0, y = .040, width = 1, height = .915) +
  cowplot::draw_plot(legend_body, x = .275, y = .003, width = .55, height = .037)
ggplot2::ggsave(file.path(article_dir, "Figure_01_CT90_curve_grid_overview.png"), final, width = 17, height = 20, units = "in", dpi = 300, bg = "white")
}, envir = environment())
evalq({
# Refresh visual-only revisions to main article Figures 1--3.
library(data.table)
library(ggplot2)
library(scales)
library(png)
article <- file.path("outputs/work/figures", "article")

# Figure 1 is rebuilt separately as a vector-style multi-panel figure.

v <- data.table::fread(file.path("data", "01_validation", "birdnet_validation_clean.csv"))
levels_conf <- c("0.250-0.399", "0.400-0.699", "0.700-0.899", "0.900-1.000")
x <- v[error_class %chin% c("TP", "FP_EN", "FP_TC")]
x[, error_class := factor(error_class, levels = c("TP", "FP_EN", "FP_TC"))]
z <- x[, .(n_records = .N), by = .(confidence_bin, error_class)]
z[, proportion := n_records / sum(n_records), by = confidence_bin]
z[, confidence_bin := factor(confidence_bin, levels = levels_conf)]
z[, rank := match(error_class, c("FP_TC", "FP_EN", "TP"))]
data.table::setorder(z, confidence_bin, rank)
z[, label_y := cumsum(proportion) - proportion / 2, by = confidence_bin]
z[proportion < .025 & error_class == "FP_TC", label_y := .012]
z[proportion < .025 & error_class == "FP_EN", label_y := .040]
p2 <- ggplot2::ggplot(z, ggplot2::aes(confidence_bin, proportion, fill = error_class)) +
  ggplot2::geom_col(width = .60) +
  ggplot2::geom_text(ggplot2::aes(y = label_y, label = n_records), size = 3) +
  ggplot2::scale_fill_manual(values = c(TP = "#55C7EC", FP_EN = "#D73027", FP_TC = "#FDBF11"), name = NULL, labels = c(TP = "True Positive (TP)", FP_EN = "False Positive - Environmental Noise (FP-EN)", FP_TC = "False Positive - Taxonomic Confusion (FP-TC)")) +
  ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
  ggplot2::labs(title = "Validation outcome composition across BirdNET confidence classes", subtitle = "Conditional composition of manually reviewed detections within each confidence class", x = "BirdNET confidence class", y = "Proportion within validation class") +
  ggplot2::theme_classic(base_size = 11.5) +
  ggplot2::theme(legend.position = "none", plot.title = ggplot2::element_text(face = "bold", size = 14, margin = ggplot2::margin(b = 2)), plot.subtitle = ggplot2::element_text(size = 10, margin = ggplot2::margin(b = 8)), axis.title = ggplot2::element_text(size = 11), axis.text = ggplot2::element_text(size = 10.5), plot.margin = ggplot2::margin(6, 8, 0, 8))
p2_legend_data <- data.frame(
  x = c(2.18, 6.58, 13.28), text_x = c(2.50, 6.90, 13.60), y = 1,
  label = c("True Positive (TP)", "False Positive - Environmental Noise (FP-EN)", "False Positive - Taxonomic Confusion (FP-TC)"),
  colour = c("#55C7EC", "#D73027", "#FDBF11")
)
p2_legend <- ggplot2::ggplot(p2_legend_data, ggplot2::aes(x, y)) +
  ggplot2::geom_point(ggplot2::aes(colour = colour), shape = 15, size = 3.8, show.legend = FALSE) +
  ggplot2::geom_text(ggplot2::aes(x = text_x, label = label), hjust = 0, vjust = .5, size = 2.52, colour = "black") +
  ggplot2::scale_colour_identity() +
  ggplot2::annotate("text", x = 22.1, y = .40, label = "Stratified validation sample; values describe conditional outcome composition.", hjust = 1, size = 2.55) +
  ggplot2::coord_cartesian(xlim = c(-.25, 22.3), ylim = c(0, 1.35), clip = "off") +
  ggplot2::theme_void()
p2 <- cowplot::plot_grid(p2, p2_legend, ncol = 1, rel_heights = c(.87, .13))
ggplot2::ggsave(file.path(article, "Figure_02_validation_error_architecture.png"), p2, width = 10.2, height = 5.5, units = "in", dpi = 300, bg = "white")

# Figure 3: redraw from its saved coefficients, adding the requested subtitle.
c3 <- data.table::fread(file.path("outputs/work/analysis", "03_vocal_traits_and_ct90", "ct90_raven_traits", "ct90_four_trait_model_coefficients.csv"))
forest_theme <- ggplot2::theme_classic(base_size = 11.5) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 14, margin = ggplot2::margin(b = 2)), plot.subtitle = ggplot2::element_text(size = 10, margin = ggplot2::margin(b = 8)), axis.title.x = ggplot2::element_text(size = 11), axis.text = ggplot2::element_text(size = 10.5), plot.margin = ggplot2::margin(7, 10, 8, 8))
MakeForest <- function(dat, label, subtitle) {
  ggplot2::ggplot(dat, ggplot2::aes(estimate, predictor_label)) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey45", linewidth = .65) +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = lower_95, xmax = upper_95), height = .19, colour = "#1B9ECA", linewidth = 1.05) +
    ggplot2::geom_point(size = 3.1, colour = "#1B9ECA") +
    ggplot2::labs(title = label, subtitle = subtitle, x = "Standardised beta-regression coefficient", y = NULL) +
    forest_theme
}
BlankPage <- function() cowplot::ggdraw() + ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
p3a <- MakeForest(c3[model == "All CT90-estimable species"], NULL, NULL)
p3b <- MakeForest(c3[model == "Three-recording sensitivity"], NULL, NULL) + ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(), axis.title.y = ggplot2::element_blank())
# Place the plots independently.  The panels must meet but never overlap:
# panel B has an opaque white background, so even a small overlap would mask
# the right-hand confidence interval of panel A (notably Bandwidth).
p3_panels <- BlankPage() +
  cowplot::draw_plot(p3a, x = 0, y = 0, width = .53, height = 1) +
  cowplot::draw_plot(p3b, x = .53, y = 0, width = .47, height = 1)
title_block <- BlankPage() +
  cowplot::draw_label("Direct Raven-trait associations with CT90", x = .01, y = .57, hjust = 0, vjust = .5, fontface = "bold", size = 14) +
  cowplot::draw_label("Species-level beta regression across 68 CT90-estimable taxa", x = .01, y = .30, hjust = 0, vjust = .5, size = 10)
panel_headers <- BlankPage() +
  cowplot::draw_label("A  All CT90-estimable species", x = .145, y = .5, hjust = 0, vjust = .5, fontface = "bold", size = 10.5) +
  cowplot::draw_label("B  Three-recording sensitivity", x = .555, y = .5, hjust = 0, vjust = .5, fontface = "bold", size = 10.5)
footer_block <- BlankPage() +
  cowplot::draw_label("Calibration uncertainty is evaluated separately using the stratified two-stage bootstrap.", x = .99, y = .5, hjust = 1, vjust = .5, size = 9)
p3 <- cowplot::plot_grid(title_block, panel_headers, p3_panels, footer_block,
  ncol = 1, rel_heights = c(.075, .050, .820, .055)
)
ggplot2::ggsave(file.path(article, "Figure_03_CT90_Raven_traits.png"), p3, width = 11.2, height = 6.9, units = "in", dpi = 300, bg = "white")
}, envir = environment())

# Figure 1 -----------------------------------------------------------------
f1_title <- cowplot::ggdraw() +
  cowplot::draw_label("Species-specific confidence-precision curves",
    x = .01, y = .992,
    hjust = 0, vjust = 1, fontface = "bold", size = 16
  ) +
  # The grid is expanded upward after removing the subtitle, eliminating the
  # title-to-grid gap while preserving the lower legend.
  cowplot::draw_plot(body, x = 0, y = .043, width = 1, height = .930) +
  cowplot::draw_plot(legend_body, x = .275, y = .002, width = .55, height = .040)
f1_plot <- cowplot::ggdraw() +
  cowplot::draw_plot(body, x = 0, y = .050, width = 1, height = .910) +
  cowplot::draw_plot(legend_body, x = .275, y = .006, width = .55, height = .040)
SavePair(f1_title, f1_plot, "Figure_01_CT90_curve_grid_overview", 17, 20)

# Figure 2 -----------------------------------------------------------------
MakeP2Base <- function(title = NULL) {
  ggplot2::ggplot(z, ggplot2::aes(confidence_bin, proportion, fill = error_class)) +
    ggplot2::geom_col(width = .60) +
    ggplot2::geom_text(ggplot2::aes(y = label_y, label = n_records), size = 3) +
    ggplot2::scale_fill_manual(values = c(TP = "#55C7EC", FP_EN = "#D73027", FP_TC = "#FDBF11")) +
    ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
    ggplot2::labs(title = title, x = "BirdNET confidence class", y = "Proportion within validation class") +
    ggplot2::theme_classic(base_size = 11.5) +
    ggplot2::theme(
      legend.position = "none", plot.title = ggplot2::element_text(face = "bold", size = 14, margin = ggplot2::margin(b = 7)),
      axis.title = ggplot2::element_text(size = 11), axis.text = ggplot2::element_text(size = 10.5),
      plot.margin = ggplot2::margin(6, 8, 0, 8)
    )
}
p2_clean_legend <- ggplot2::ggplot(p2_legend_data, ggplot2::aes(x, y)) +
  ggplot2::geom_point(ggplot2::aes(colour = colour), shape = 15, size = 3.8, show.legend = FALSE) +
  ggplot2::geom_text(ggplot2::aes(x = text_x, label = label), hjust = 0, vjust = .5, size = 2.52, colour = "black") +
  ggplot2::scale_colour_identity() +
  ggplot2::coord_cartesian(xlim = c(-.25, 22.3), ylim = c(.55, 1.35), clip = "off") +
  ggplot2::theme_void()
f2_title <- cowplot::plot_grid(MakeP2Base("Validation outcome composition across BirdNET confidence classes"), p2_clean_legend,
  ncol = 1, rel_heights = c(.89, .11)
)
f2_plot <- cowplot::plot_grid(MakeP2Base(NULL), p2_clean_legend, ncol = 1, rel_heights = c(.91, .09))
SavePair(f2_title, f2_plot, "Figure_02_validation_error_architecture", 10.2, 5.5)

# Figure 3 -----------------------------------------------------------------
title_block_clean <- BlankPage() +
  cowplot::draw_label("Direct Raven-trait associations with CT90",
    x = .01, y = .50,
    hjust = 0, vjust = .5, fontface = "bold", size = 14
  )
f3_title <- cowplot::plot_grid(title_block_clean, panel_headers, p3_panels,
  ncol = 1,
  rel_heights = c(.065, .055, .88)
)
f3_plot <- cowplot::plot_grid(panel_headers, p3_panels, ncol = 1, rel_heights = c(.06, .94))
SavePair(f3_title, f3_plot, "Figure_03_CT90_Raven_traits", 11.2,
  height_title = 6.35, height_plot = 6.10
)

# Figures 4 and 5 ----------------------------------------------------------
# The mechanism-composite script supplies the same page-width panel objects
# used by the main article figures. It is sourced only to rebuild those
# data-derived objects; no analysis is repeated.
res <- "outputs/work/analysis"
# Build the page-width mechanism panels in a disposable workspace. This keeps
# `figures/` restricted to the manuscript figure folders after this script
# finishes, while reusing the canonical specifications.
mechanism_build_root <- file.path("outputs/work/analysis", "_clean_figure_build")
unlink(mechanism_build_root, recursive = TRUE, force = TRUE)
figure_root <- mechanism_build_root
evalq({
# Main-text composite figures for the two-stage mechanism narrative.
# Figure 4 presents the two source-point-constrained null tests; Figure 5
# presents the two complementary conditional-logistic model families. The
# analyses are unchanged: this script only creates reader-oriented panels.

perch_dir <- if (dir.exists(file.path(res, "perch_fp_tc"))) {
  file.path(res, "perch_fp_tc")
} else {
  file.path("outputs/work/analysis", "05_acoustic_confusion", "perch_fp_tc")
}
phylo_dir <- if (dir.exists(file.path(res, "phylogenetic_fp_tc"))) {
  file.path(res, "phylogenetic_fp_tc")
} else {
  file.path("outputs/work/analysis", "06_phylogeny_and_joint_choice", "phylogenetic_fp_tc")
}
raven_dir <- if (dir.exists(file.path(res, "raven_fp_tc"))) {
  file.path(res, "raven_fp_tc")
} else {
  file.path("outputs/work/analysis", "05_acoustic_confusion", "raven_fp_tc")
}
if (!all(file.exists(c(
  file.path(perch_dir, "fp_tc_perch_source_point_null_draws.csv"),
  file.path(perch_dir, "fp_tc_perch_source_point_null_results.csv"),
  file.path(phylo_dir, "fp_tc_phylogenetic_source_point_tree_results.csv"),
  file.path(phylo_dir, "fp_tc_joint_choice_model_coefficient_summary.csv"),
  file.path(raven_dir, "raven_choice_model_coefficients.csv"),
  file.path(raven_dir, "perch_raven_joint_predicted_species_bootstrap_summary.csv")
)))) {
  stop("Mechanism-analysis outputs are missing; run the preceding sections first.")
}

# These are the finalized main-text figures.  They are written directly to
# `figure_root`; the former mechanism_composites staging directory was removed
# to avoid retaining a duplicate, non-manuscript-facing figure set.
mechanism_figure_dir <- figure_root
dir.create(mechanism_figure_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# Figure 4: paired source-point constrained null tests
# -------------------------------------------------------------------------
perch_draws <- data.table::fread(file.path(perch_dir, "fp_tc_perch_source_point_null_draws.csv"))
perch_summary <- data.table::fread(file.path(perch_dir, "fp_tc_perch_source_point_null_results.csv"))[
  statistic == "Unique FP-TC pairs"
]
perch_panel_data <- data.table::data.table(distance = perch_draws$null_mean_cosine_distance)
# The original highest rendered bin is approximately 2,300 randomizations.
# Retaining a fixed upper limit of 2,800 reserves 500 units of clear space for
# the annotation without rescaling or clipping the histogram bars.
acoustic_y_upper <- 2800
acoustic_annotation_y <- 2790

acoustic_panel <- ggplot2::ggplot(perch_panel_data, ggplot2::aes(distance)) +
  ggplot2::geom_histogram(bins = 45, fill = "grey78", colour = "white", linewidth = .2) +
  ggplot2::geom_vline(xintercept = perch_summary$observed_mean_cosine_distance, colour = "#0072B2", linewidth = 1) +
  ggplot2::coord_cartesian(ylim = c(0, acoustic_y_upper)) +
  ggplot2::annotate(
    "label",
    x = Inf, y = acoustic_annotation_y,
    label = sprintf("Observed = %.3f\nNull mean = %.3f\np < 0.001", perch_summary$observed_mean_cosine_distance, perch_summary$null_mean),
    hjust = 1.06, vjust = 1, size = 3.1, label.size = .2,
    fill = ggplot2::alpha("white", .88), colour = "grey15"
  ) +
  ggplot2::labs(
    title = "A  Learned acoustic proximity",
    subtitle = "Perch cosine distance",
    x = "Mean distance among predicted-corrected pairs",
    y = "Randomization frequency"
  ) +
  ggplot2::theme_classic(base_size = 10.5) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12), plot.subtitle = ggplot2::element_text(size = 10))

phylo_results <- data.table::fread(file.path(phylo_dir, "fp_tc_phylogenetic_source_point_tree_results.csv"))[statistic == "unique_pairs"]
phylo_long <- data.table::melt(
  phylo_results,
  id.vars = "tree_id",
  measure.vars = c("observed_mean_patristic_distance", "null_mean"),
  variable.name = "comparison", value.name = "distance"
)
phylo_long[, comparison := factor(
  comparison,
  levels = c("observed_mean_patristic_distance", "null_mean"),
  labels = c("Observed FP-TC pairs", "Local null candidates")
)]
phylo_panel <- ggplot2::ggplot(phylo_long, ggplot2::aes(comparison, distance, fill = comparison)) +
  ggplot2::geom_violin(width = .78, colour = NA, alpha = .88) +
  ggplot2::geom_boxplot(width = .14, outlier.shape = NA, fill = "white", colour = "grey20", linewidth = .45) +
  ggplot2::scale_fill_manual(values = c("Observed FP-TC pairs" = "#CC79A7", "Local null candidates" = "grey72")) +
  ggplot2::labs(
    title = "B  Phylogenetic proximity",
    subtitle = "Across 1,000 BirdTree topologies",
    x = NULL,
    y = "Mean patristic distance"
  ) +
  ggplot2::theme_classic(base_size = 10.5) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", size = 12),
    plot.subtitle = ggplot2::element_text(size = 10),
    axis.text.x = ggplot2::element_text(size = 9),
    legend.position = "none"
  )

figure_04_panels <- cowplot::plot_grid(acoustic_panel, phylo_panel, nrow = 1, align = "hv", axis = "tb")
figure_04 <- cowplot::ggdraw() +
  ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA)) +
  cowplot::draw_label("Taxonomic confusions involve unusually close local candidates", x = .01, y = .99, hjust = 0, vjust = 1, fontface = "bold", size = 15) +
  cowplot::draw_label("Observed BirdNET predicted-corrected pairs were compared with species confirmed at the same source point. Lower values indicate greater proximity.", x = .01, y = .94, hjust = 0, vjust = 1, size = 10.5) +
  cowplot::draw_plot(figure_04_panels, x = 0, y = .10, width = 1, height = .78) +
  cowplot::draw_label("Acoustic panel: 10,000 source-point-constrained permutations. Phylogenetic panel: paired distributions across 1,000 BirdTree topologies.", x = .01, y = .02, hjust = 0, vjust = 0, size = 8.5)
ggplot2::ggsave(file.path(mechanism_figure_dir, "Figure_04_acoustic_phylogenetic_proximity.png"), figure_04, width = 12.2, height = 5.6, units = "in", dpi = 300)

# -------------------------------------------------------------------------
# Figure 5: two complementary conditional-logistic model families
# -------------------------------------------------------------------------
phylo_coefficients <- data.table::fread(file.path(phylo_dir, "fp_tc_joint_choice_model_coefficient_summary.csv"))[model == "joint"]
phylo_coefficients[, `:=`(
  label = data.table::fifelse(term == "acoustic_distance_z", "Perch cosine distance", "Phylogenetic distance"),
  predictor_type = data.table::fifelse(term == "acoustic_distance_z", "Perch embedding", "Phylogenetic distance"),
  annotation = sprintf("Estimate = %.2f\nOR = %.2f", median_estimate, median_odds_ratio)
)]
phylo_coefficients[, label := factor(label, levels = rev(c("Perch cosine distance", "Phylogenetic distance")))]

raven_coefficients <- merge(
  data.table::fread(file.path(raven_dir, "raven_choice_model_coefficients.csv"))[model == "Perch + Raven four-trait model", .(term, estimate, odds_ratio)],
  data.table::fread(file.path(raven_dir, "perch_raven_joint_predicted_species_bootstrap_summary.csv")),
  by = "term"
)
raven_labels <- c(
  acoustic_distance_z = "Perch cosine distance",
  delta_f_min_z = "Difference in minimum frequency",
  delta_bandwidth_z = "Difference in bandwidth",
  delta_duration_z = "Difference in duration",
  delta_note_rate_z = "Difference in note rate"
)
raven_coefficients[, `:=`(
  label = raven_labels[term],
  predictor_type = data.table::fifelse(term == "acoustic_distance_z", "Perch embedding", "Raven trait"),
  annotation = sprintf("Estimate = %.2f\nOR = %.2f", estimate, odds_ratio)
)]
raven_coefficients[, label := factor(label, levels = rev(unname(raven_labels)))]

coefficient_colours <- c(
  "Perch embedding" = "#56B4E9",
  "Phylogenetic distance" = "#CC79A7",
  "Raven trait" = "#0072B2"
)

joint_phylo_panel <- ggplot2::ggplot(phylo_coefficients, ggplot2::aes(median_estimate, label, colour = predictor_type)) +
  ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey45") +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = ci_lower, xmax = ci_upper), height = .15, linewidth = .8) +
  ggplot2::geom_point(size = 3) +
  ggplot2::geom_text(ggplot2::aes(x = .27, y = label, label = annotation), inherit.aes = FALSE, hjust = 0, colour = "grey15", size = 3.1, lineheight = .92) +
  ggplot2::scale_colour_manual(values = coefficient_colours, name = NULL, drop = FALSE) +
  ggplot2::coord_cartesian(xlim = c(-1.30, .66), clip = "off") +
  ggplot2::labs(title = "A  Learned acoustic and phylogenetic distances", subtitle = "95% range across 1,000 BirdTree topologies", x = "Standardized conditional-logistic coefficient", y = NULL) +
  ggplot2::theme_classic(base_size = 10.5) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 11.5), plot.subtitle = ggplot2::element_text(size = 9), legend.position = "none", plot.margin = ggplot2::margin(5.5, 53, 5.5, 5.5))

joint_raven_panel <- ggplot2::ggplot(raven_coefficients, ggplot2::aes(estimate, label, colour = predictor_type)) +
  ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey45") +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = bootstrap_ci_lower, xmax = bootstrap_ci_upper), height = .15, linewidth = .8) +
  ggplot2::geom_point(size = 3) +
  ggplot2::geom_text(ggplot2::aes(x = .27, y = label, label = annotation), inherit.aes = FALSE, hjust = 0, colour = "grey15", size = 3.1, lineheight = .92) +
  ggplot2::scale_colour_manual(values = coefficient_colours, name = NULL, drop = FALSE) +
  ggplot2::coord_cartesian(xlim = c(-1.30, .66), clip = "off") +
  ggplot2::labs(title = "B  Learned and conventional acoustic descriptors", subtitle = "95% predicted-species cluster-bootstrap interval", x = "Standardized conditional-logistic coefficient", y = NULL) +
  ggplot2::theme_classic(base_size = 10.5) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 11.5), plot.subtitle = ggplot2::element_text(size = 9), legend.position = "none", plot.margin = ggplot2::margin(5.5, 53, 5.5, 5.5))

figure_05_panels <- cowplot::plot_grid(joint_phylo_panel, joint_raven_panel, nrow = 1, align = "hv", axis = "tb")
figure_05 <- cowplot::ggdraw() +
  ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA)) +
  cowplot::draw_label("Independent predictors of the manually resolved taxon", x = .01, y = .99, hjust = 0, vjust = 1, fontface = "bold", size = 15) +
  cowplot::draw_label("Negative coefficients indicate that candidates closer to the BirdNET-predicted species were more likely to represent the corrected taxon.", x = .01, y = .94, hjust = 0, vjust = 1, size = 10.5) +
  cowplot::draw_plot(figure_05_panels, x = 0, y = .10, width = 1, height = .78) +
  cowplot::draw_label("Panels show separate conditional-logistic model families on identical local choice sets; they are complementary analyses, not a single combined model.", x = .01, y = .02, hjust = 0, vjust = 0, size = 8.5)
ggplot2::ggsave(file.path(mechanism_figure_dir, "Figure_05_independent_mechanism_predictors.png"), figure_05, width = 13.6, height = 5.8, units = "in", dpi = 300)

# Page-width manuscript versions replace the earlier wide composites.  The
# vertical layout preserves legible labels at the final Word/manuscript width.
phylo_summary <- data.table::fread(file.path(phylo_dir, "fp_tc_phylogenetic_source_point_summary.csv"))[statistic == "unique_pairs"]
acoustic_summary <- data.table::data.table(
  comparison = factor(c("Observed FP-TC\npairs", "Local null\ncandidates"), levels = rev(c("Observed FP-TC\npairs", "Local null\ncandidates"))),
  estimate = c(perch_summary$observed_mean_cosine_distance, perch_summary$null_mean),
  lower = c(perch_summary$observed_mean_cosine_distance, perch_summary$null_ci_lower),
  upper = c(perch_summary$observed_mean_cosine_distance, perch_summary$null_ci_upper),
  type = c("Observed", "Null")
)
phylogenetic_summary <- data.table::data.table(
  comparison = factor(c("Observed FP-TC\npairs", "Local null\ncandidates"), levels = rev(c("Observed FP-TC\npairs", "Local null\ncandidates"))),
  estimate = c(phylo_summary$median_observed_distance, phylo_summary$median_null_distance),
  lower = c(phylo_summary$observed_ci_lower, phylo_summary$null_ci_lower_across_trees),
  upper = c(phylo_summary$observed_ci_upper, phylo_summary$null_ci_upper_across_trees),
  type = c("Observed", "Null")
)
page_theme <- ggplot2::theme_classic(base_size = 12) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 14, margin = ggplot2::margin(b = 3)), plot.subtitle = ggplot2::element_text(size = 10.5, margin = ggplot2::margin(b = 10)), axis.title = ggplot2::element_text(size = 11), axis.text = ggplot2::element_text(size = 10.5), plot.margin = ggplot2::margin(8, 12, 8, 8))
page_4a <- ggplot2::ggplot(acoustic_summary, ggplot2::aes(estimate, comparison, colour = type)) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = lower, xmax = upper), height = .19, linewidth = 1.15) +
  ggplot2::geom_point(size = 3.1) +
  ggplot2::scale_colour_manual(values = c(Observed = "#0072B2", Null = "grey52"), guide = "none") +
  ggplot2::coord_cartesian(xlim = c(.635, .742), clip = "off") +
  ggplot2::labs(title = "A  Perch embedding-based acoustic proximity", subtitle = sprintf("Perch cosine distance; 10,000 source-point-constrained permutations; p < 0.001\nObserved = %.3f; null mean = %.3f", perch_summary$observed_mean_cosine_distance, perch_summary$null_mean), x = "Mean cosine distance", y = NULL) +
  page_theme
page_4b <- ggplot2::ggplot(phylogenetic_summary, ggplot2::aes(estimate, comparison, colour = type)) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = lower, xmax = upper), height = .19, linewidth = 1.15) +
  ggplot2::geom_point(size = 3.1) +
  ggplot2::scale_colour_manual(values = c(Observed = "#CC79A7", Null = "grey52"), guide = "none") +
  ggplot2::coord_cartesian(xlim = c(82, 155), clip = "off") +
  ggplot2::labs(title = "B  Phylogenetic proximity", subtitle = sprintf("Median and 95%% range across 1,000 BirdTree topologies\nObserved = %.1f; null median = %.1f", phylo_summary$median_observed_distance, phylo_summary$median_null_distance), x = "Mean patristic distance", y = NULL) +
  page_theme
ggplot2::ggsave(file.path(mechanism_figure_dir, "Figure_04_acoustic_phylogenetic_proximity.png"), cowplot::plot_grid(page_4a, page_4b, ncol = 1, align = "v", axis = "lr"), width = 7.25, height = 5.7, units = "in", dpi = 400)

page_5_theme <- ggplot2::theme_classic(base_size = 11.5) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 14, margin = ggplot2::margin(b = 2)), plot.subtitle = ggplot2::element_text(size = 10, margin = ggplot2::margin(b = 8)), axis.title.x = ggplot2::element_text(size = 11), axis.text = ggplot2::element_text(size = 10.5), plot.margin = ggplot2::margin(7, 112, 8, 8))
page_5a <- ggplot2::ggplot(phylo_coefficients, ggplot2::aes(median_estimate, label, colour = predictor_type)) +
  ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey45", linewidth = .65) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = ci_lower, xmax = ci_upper), height = .19, linewidth = 1.05) +
  ggplot2::geom_point(size = 3.1) +
  ggplot2::geom_text(ggplot2::aes(x = .34, y = label, label = annotation), inherit.aes = FALSE, hjust = 0, colour = "grey15", size = 3.25, lineheight = .95) +
  ggplot2::scale_colour_manual(values = coefficient_colours, name = "Predictor") +
  ggplot2::coord_cartesian(xlim = c(-1.30, .93), clip = "off") +
  ggplot2::labs(title = "A  Perch embedding distance and phylogenetic distance", subtitle = "Joint conditional-logistic model: Perch embedding + phylogenetic distance\n95% range across 1,000 BirdTree topologies", x = "Standardized conditional-logistic coefficient", y = NULL) +
  page_5_theme
page_5b <- ggplot2::ggplot(raven_coefficients, ggplot2::aes(estimate, label, colour = predictor_type)) +
  ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey45", linewidth = .65) +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = bootstrap_ci_lower, xmax = bootstrap_ci_upper), height = .19, linewidth = 1.05) +
  ggplot2::geom_point(size = 3.1) +
  ggplot2::geom_text(ggplot2::aes(x = .34, y = label, label = annotation), inherit.aes = FALSE, hjust = 0, colour = "grey15", size = 3.25, lineheight = .95) +
  ggplot2::scale_colour_manual(values = coefficient_colours, name = "Predictor") +
  ggplot2::coord_cartesian(xlim = c(-1.30, .93), clip = "off") +
  ggplot2::labs(title = "B  Perch embedding distance and conventional Raven traits", subtitle = "Joint conditional-logistic model: Perch embedding + four Raven traits\n95% predicted-species cluster-bootstrap interval", x = "Standardized conditional-logistic coefficient", y = NULL) +
  page_5_theme
page_5_legend <- cowplot::get_legend(page_5b + ggplot2::theme(legend.position = "bottom", legend.direction = "horizontal", legend.box.margin = ggplot2::margin(t = -4)))
page_5_panels <- cowplot::plot_grid(page_5a + ggplot2::theme(legend.position = "none"), page_5b + ggplot2::theme(legend.position = "none"), ncol = 1, align = "v", axis = "lr", rel_heights = c(.72, 1.28))
ggplot2::ggsave(file.path(mechanism_figure_dir, "Figure_05_independent_mechanism_predictors.png"), cowplot::plot_grid(page_5_panels, page_5_legend, ncol = 1, rel_heights = c(1, .07)), width = 8.60, height = 9.2, units = "in", dpi = 400)
}, envir = environment())

f4a_title <- page_4a + ggplot2::labs(subtitle = NULL)
f4b_title <- page_4b + ggplot2::labs(subtitle = NULL)
f4a_plot <- page_4a + ggplot2::labs(title = "A", subtitle = NULL)
f4b_plot <- page_4b + ggplot2::labs(title = "B", subtitle = NULL)
SavePair(cowplot::plot_grid(f4a_title, f4b_title, ncol = 1, align = "v", axis = "lr"),
  cowplot::plot_grid(f4a_plot, f4b_plot, ncol = 1, align = "v", axis = "lr"),
  "Figure_04_acoustic_phylogenetic_proximity", 7.25,
  height_title = 4.95, height_plot = 4.55, dpi = 400
)

f5a_title <- page_5a + ggplot2::labs(subtitle = NULL)
f5b_title <- page_5b + ggplot2::labs(subtitle = NULL)
f5a_plot <- page_5a + ggplot2::labs(title = "A", subtitle = NULL)
f5b_plot <- page_5b + ggplot2::labs(title = "B", subtitle = NULL)
f5_title_panels <- cowplot::plot_grid(f5a_title + ggplot2::theme(legend.position = "none"), f5b_title + ggplot2::theme(legend.position = "none"),
  ncol = 1, align = "v", axis = "lr", rel_heights = c(.72, 1.28)
)
f5_plot_panels <- cowplot::plot_grid(f5a_plot + ggplot2::theme(legend.position = "none"), f5b_plot + ggplot2::theme(legend.position = "none"),
  ncol = 1, align = "v", axis = "lr", rel_heights = c(.72, 1.28)
)
SavePair(cowplot::plot_grid(f5_title_panels, page_5_legend, ncol = 1, rel_heights = c(1, .07)),
  cowplot::plot_grid(f5_plot_panels, page_5_legend, ncol = 1, rel_heights = c(1, .07)),
  "Figure_05_independent_mechanism_predictors", 8.6,
  height_title = 7.80, height_plot = 7.45, dpi = 400
)

writeLines(c(
  "Two alternatives are provided for each main-text figure.",
  "title_only: main title retained; subtitle and footer removed.",
  "plot_only: main title, subtitle, and footer removed; A/B panel identifiers retained."
), file.path(clean_root, "README.md"))

unlink(mechanism_build_root, recursive = TRUE, force = TRUE)
}, envir = new.env(parent = environment()))

# Supplementary figures: diagnostics, sensitivity analyses, and
# interpretability-boundary analyses. Calibration curves are generated as
# composites by the supplementary editorial builder below.
CopyMatching(file.path(figure_root, "ct90_bootstrap"), file.path(supplementary_figure_dir, "01_validation_and_calibration", "ct90_bootstrap"), "\\.png$")
CopyAsset(file.path(figure_root, "ct90_calibration_categories.png"), file.path(supplementary_figure_dir, "01_validation_and_calibration", "ct90_calibration_categories.png"))
CopySelected(file.path(figure_root, "error_structure"), file.path(supplementary_figure_dir, "02_error_architecture"), c("species_error_composition_target_taxa.png", "species_error_composition_taxa_without_true_positives.png"))
CopySelected(file.path(figure_root, "vocal_trait_provenance"), file.path(supplementary_figure_dir, "03_vocal_traits_and_ct90", "vocal_trait_provenance"), c("vocal_trait_source_recording_coverage.png"))
CopySelected(file.path(technical_results, "acoustic_space"), file.path(supplementary_figure_dir, "04_acoustic_space"), c("acoustic_space_by_ct90_category.png"))
CopySelected(file.path(technical_results, "perch_fp_tc"), file.path(supplementary_figure_dir, "05_acoustic_confusion", "perch_fp_tc"), c("fp_tc_perch_reference_bootstrap.png"))
CopySelected(file.path(technical_results, "raven_fp_tc"), file.path(supplementary_figure_dir, "05_acoustic_confusion", "raven_fp_tc"), c("raven_choice_model_leave_one_predicted_species_out_performance.png"))
CopySelected(file.path(technical_results, "phylogenetic_fp_tc"), file.path(supplementary_figure_dir, "06_phylogeny_and_joint_choice"), c("fp_tc_joint_choice_model_predicted_species_robustness.png"))
CopyAsset(file.path("outputs/work/analysis", "06_phylogeny_and_joint_choice", "no_tp_external_sensitivity", "figures", "Figure_S09_no_tp_reference_sensitivity.png"), file.path(supplementary_figure_dir, "06_phylogeny_and_joint_choice", "no_tp_external_sensitivity", "Figure_S09_no_tp_reference_sensitivity.png"))
CopySelected(file.path(technical_results, "perch_raven_phylogeny_decoding", "derived"), file.path(supplementary_figure_dir, "07_interpretability_boundary"), c("perch_distance_vs_raven_trait_distance.png", "primary_decoder_predictive_performance.png", "primary_decoder_joint_leave_one_species_out_predictions.png"))
CopyAsset(file.path(technical_results, "ct90_raven_traits", "ct90_two_stage_stratified_bootstrap_coefficients.png"), file.path(supplementary_figure_dir, "03_vocal_traits_and_ct90", "ct90_two_stage_stratified_bootstrap_coefficients.png"))

# Main-text tables are intentionally small, direct companions to the seven
# results sections. The complete generated tables are staged below as
# supplementary results in the same manuscript order.
article_tables <- data.table::data.table(
  section = c(
    "01_validation_and_calibration", "01_validation_and_calibration",
    "02_error_architecture", "02_error_architecture",
    "03_vocal_traits_and_ct90", "04_acoustic_space",
    "05_acoustic_confusion", "06_phylogeny_and_joint_choice", "06_phylogeny_and_joint_choice"
  ),
  source = c(
    file.path(technical_results, "ct90_summary.csv"),
    file.path(technical_results, "ct90_by_species.csv"),
    file.path(technical_results, "error_structure_summary.csv"),
    file.path(technical_results, "error_structure_by_confidence_class.csv"),
    file.path(technical_results, "ct90_raven_traits", "ct90_four_trait_model_coefficients.csv"),
    file.path(technical_results, "acoustic_space", "acoustic_space_pca_variance.csv"),
    file.path(technical_results, "perch_fp_tc", "fp_tc_perch_source_point_null_results.csv"),
    file.path(technical_results, "phylogenetic_fp_tc", "fp_tc_phylogenetic_source_point_summary.csv"),
    file.path(technical_results, "phylogenetic_fp_tc", "fp_tc_joint_choice_model_coefficient_summary.csv")
  )
)
for (i in seq_len(nrow(article_tables))) {
  CopyAsset(article_tables$source[i], file.path(article_table_dir, article_tables$section[i], basename(article_tables$source[i])))
}

# Curated supplementary result set. Record-level draws and repeated model
# matrices remain reproducible through this pipeline but are not staged as
# reader-facing supplementary tables.
supplementary_top_level <- list(
  `01_validation_and_calibration` = c(
    "ct90_by_species.csv", "ct90_curve_manifest.csv", "ct90_curve_grid_panel_key.csv", "ct90_summary.csv",
    "ct90_bootstrap_summary.csv", "ct90_bootstrap_overall_summary.csv", "ct90_bootstrap_status_probabilities.csv",
    "analytical_coverage_by_ct90_category.csv", "analytical_coverage_summary.csv"
  ),
  `02_error_architecture` = c("error_structure_summary.csv", "error_structure_by_confidence_class.csv", "species_error_structure_summary.csv"),
  `03_vocal_traits_and_ct90` = c("vocal_trait_provenance_summary.csv", "vocal_trait_profiles_all_confirmed_species_audited.csv", "vocal_trait_profiles_ct90_estimable_species.csv", "vocal_trait_within_species_variation.csv")
)
for (section in names(supplementary_top_level)) {
  for (file_name in supplementary_top_level[[section]]) {
    CopyAsset(file.path(technical_results, file_name), file.path(supplementary_table_dir, section, file_name))
  }
}
CopySelected(file.path(technical_results, "no_tp_predicted_taxa"), file.path(supplementary_table_dir, "02_error_architecture", "no_tp_predicted_taxa"), c("predicted_taxa_without_manual_tp_summary.csv", "predicted_taxa_without_manual_tp_by_confidence_class.csv"))
CopySelected(file.path(technical_results, "ct90_raven_traits"), file.path(supplementary_table_dir, "03_vocal_traits_and_ct90", "ct90_raven_traits"), c("ct90_four_trait_model_coefficients.csv", "ct90_four_trait_model_summary.csv", "ct90_two_stage_stratified_bootstrap_coefficient_summary.csv", "ct90_two_stage_stratified_bootstrap_overall_summary.csv"))
CopySelected(file.path(technical_results, "ct90_sensitivity"), file.path(supplementary_table_dir, "03_vocal_traits_and_ct90", "ct90_sensitivity"), c(
  "Table_S05_note_rate_sensitivity.csv", "species_level_CT90_diagnostics.csv",
  "species_stratum_sampling_fractions.csv", "sampling_protocol_summary.csv",
  "within_stratum_confidence_rank_audit.csv", "CT90_trait_point_sensitivity_coefficients.csv",
  "CT90_trait_bootstrap_sensitivity_summary.csv", "species_bootstrap_inclusion_frequency.csv",
  "inclusion_frequency_associations.csv", "detection_cluster_coverage_by_species.csv"
))
CopySelected(file.path(technical_results, "acoustic_space"), file.path(supplementary_table_dir, "04_acoustic_space"), c("acoustic_space_pca_variance.csv", "acoustic_space_pca_loadings.csv", "acoustic_space_category_counts.csv"))
CopySelected(file.path(technical_results, "perch_fp_tc"), file.path(supplementary_table_dir, "05_acoustic_confusion", "perch_fp_tc"), c("fp_tc_perch_source_point_null_results.csv", "fp_tc_perch_reference_bootstrap_summary.csv"))
CopySelected(file.path(technical_results, "raven_fp_tc"), file.path(supplementary_table_dir, "05_acoustic_confusion", "raven_fp_tc"), c("raven_choice_model_coefficients.csv", "raven_choice_model_fit_comparison.csv", "raven_choice_model_leave_one_predicted_species_out_performance.csv"))
CopySelected(file.path(technical_results, "phylogenetic_fp_tc"), file.path(supplementary_table_dir, "06_phylogeny_and_joint_choice"), c("fp_tc_phylogenetic_source_point_summary.csv", "fp_tc_joint_choice_model_coefficient_summary.csv", "fp_tc_joint_choice_model_likelihood_test_summary.csv", "fp_tc_joint_choice_model_predicted_species_bootstrap_summary.csv", "fp_tc_joint_choice_model_taxonomy_sensitivity.csv", "fp_tc_joint_choice_model_leave_one_predicted_out_summary.csv", "Table_S06_local_candidate_pool_sensitivity.csv", "local_candidate_pool_evidence_audit.csv"))
CopySelected(file.path("outputs/work/analysis", "06_phylogeny_and_joint_choice", "no_tp_external_sensitivity"), file.path(supplementary_table_dir, "06_phylogeny_and_joint_choice", "no_tp_external_sensitivity"), c("Table_S04_no_tp_reference_sensitivity.csv", "no_tp_reference_coverage_comparison.csv", "no_tp_sensitivity_sample_sizes.csv", "no_tp_sensitivity_coefficient_summary.csv", "no_tp_sensitivity_likelihood_tests.csv"))
CopySelected(file.path(technical_results, "perch_raven_phylogeny_decoding", "derived"), file.path(supplementary_table_dir, "07_interpretability_boundary"), c("primary_decoder_summary.md", "primary_decoder_leave_one_species_out_performance.csv", "primary_decoder_phylogenetic_tree_sensitivity_summary.csv", "raven_pairwise_trait_difference_vif.csv"))

# Assemble the reader-facing S1--S8 figures, the ordered individual-curve
# supplement, and the integrated supplementary tables from the staged files.
Sys.setenv(REBUILD_SUPPLEMENTARY_FIGURES = "true")
evalq({
# Build the reader-facing supplementary figures and tables.
#
# This script only curates already generated outputs. It does not refit any
# statistical model; it assembles results calculated above.

required <- c("magick", "data.table", "ggplot2")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required package(s): ", paste(missing, collapse = ", "))

root <- normalizePath(".", winslash = "/", mustWork = TRUE)
fig_source <- file.path(root, "outputs/work/figures", "supplementary")
result_source <- file.path(root, "outputs/work/results", "supplementary")
fig_out <- file.path(fig_source, "submission_figures")
table_out <- file.path(root, "outputs/work/tables", "supplementary")
data_out <- file.path(root, "outputs", "supplementary_data")
dir.create(fig_out, recursive = TRUE, showWarnings = FALSE)
dir.create(table_out, recursive = TRUE, showWarnings = FALSE)
dir.create(data_out, recursive = TRUE, showWarnings = FALSE)
stale_editorial_files <- file.path(fig_out, c(
  "Figure_S06_Perce_recording_bootstrap.png",
  "Figure_S08_Raven_Perce_decoder.png",
  "Figure_S03_species_error_composition.png",
  "Figure_S03_predicted_taxa_without_manual_TP.png",
  "Figure_S04_acoustic_reference_and_CT90_robustness.png"
))
unlink(stale_editorial_files[file.exists(stale_editorial_files)])
stale_table_files <- file.path(table_out, c(
  "Table_S01_CT90_by_species.csv",
  "Table_S02_CT90_bootstrap_by_species.csv",
  "Table_S03_species_error_structure.csv",
  "Table_S02_species_level_validation_outcomes.csv",
  "Table_S04_predicted_taxa_without_manual_TP.csv",
  "Table_S05_CT90_Raven_models.csv",
  "Table_S06_CT90_two_stage_bootstrap.csv",
  "Table_S07_Perch_source_point_null.csv",
  "Table_S08_Perch_recording_bootstrap.csv",
  "Table_S09_joint_choice_models.csv",
  "Table_S10_joint_choice_likelihood_tests.csv",
  "Table_S11_Raven_Perch_decoder_performance.csv",
  "Table_S03_Raven_CT90_model_and_two_stage_bootstrap.csv",
  "Table_S03a_Perch_source_point_null.csv",
  "Table_S03b_Perch_reference_recording_bootstrap.csv",
  "Table_S04a_Perch_source_point_null.csv",
  "Table_S04b_Perch_reference_recording_bootstrap.csv",
  "Table_S04a_joint_choice_model_coefficients.csv",
  "Table_S04b_joint_choice_likelihood_tests.csv",
  "Table_S05a_joint_choice_model_coefficients.csv",
  "Table_S05b_joint_choice_likelihood_tests.csv",
  "Table_S05_Raven_Perch_decoder_performance.csv",
  "Table_S06_Raven_Perch_decoder_performance.csv",
  "Table_S01_species_specific_CT90_calibration.csv",
  "Table_S02_Raven_CT90_model_and_two_stage_bootstrap.csv",
  "Table_S03_Raven_Perch_decoder_performance.csv",
  "Table_S04_no_tp_reference_sensitivity.csv",
  "Table_S05_note_rate_sensitivity.csv",
  "Table_S06_local_candidate_pool_sensitivity.csv",
  "Table_S07_data_traceability.csv"
))
unlink(stale_table_files[file.exists(stale_table_files)])
stale_data_files <- file.path(data_out, c(
  "Data_S03_CT90_bootstrap_draws.csv",
  "Data_S05_joint_choice_cluster_bootstrap.csv",
  "Data_S05_joint_choice_cluster_bootstrap_summary.csv",
  "Data_S05_predicted_taxa_without_manual_TP.csv",
  "Data_S06_joint_choice_cluster_bootstrap_summary.csv"
))
unlink(stale_data_files[file.exists(stale_data_files)])

ReadPng <- function(...) magick::image_read(file.path(...))
rebuild_figures <- TRUE
WritePng <- function(image, name, density = 350) {
  target <- file.path(fig_out, name)
  # The independent publication project always regenerates these figures.
  if (file.exists(target) && !rebuild_figures) {
    return(invisible(target))
  }
  magick::image_write(image, path = target, format = "png", density = density)
}
ScaleWidth <- function(image, width) magick::image_scale(image, paste0(width, "x"))
TrimToContent <- function(image, width = 2200) {
  image <- magick::image_trim(image)
  info <- magick::image_info(image)
  magick::image_extent(image, geometry = paste0(width, "x", info$height), gravity = "west", color = "white")
}
FramePanel <- function(image, width = 2200, vertical_padding = 36) {
  image <- magick::image_trim(image)
  info <- magick::image_info(image)
  magick::image_extent(image,
    geometry = sprintf("%dx%d", width, info$height + 2L * vertical_padding),
    gravity = "center", color = "white"
  )
}
AddPanelLabel <- function(image, label, x, y, size = 64) {
  label_image <- magick::image_blank(width = 110, height = 100, color = "none")
  label_image <- magick::image_annotate(label_image, label,
    gravity = "center",
    size = size, weight = 700, color = "black"
  )
  magick::image_composite(image, label_image, offset = sprintf("+%d+%d", x, y))
}
# Figure S1: bootstrap diagnostics only. The simple category counts are
# reported in the supplementary text and Table S1 rather than as a panel.
s1_left <- ScaleWidth(ReadPng(fig_source, "01_validation_and_calibration", "ct90_bootstrap", "ct90_bootstrap_classification_stability.png"), 1400)
s1_right <- ScaleWidth(ReadPng(fig_source, "01_validation_and_calibration", "ct90_bootstrap", "ct90_bootstrap_uncertainty.png"), 1400)
s1_left <- AddPanelLabel(s1_left, "A", 1250, 35)
s1_right <- AddPanelLabel(s1_right, "B", 1250, 35)
s1 <- magick::image_append(c(s1_left, s1_right))
WritePng(s1, "Figure_S01_CT90_calibration_and_bootstrap.png", density = 450)

# Figure S3: compact confidence-only calibration pages replace individual plots.
evalq({
# Approved 14-panel calibration compendium. Run from the submission package root.
local({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  pkg <- "."
  out <- file.path(pkg, "outputs/work/figures/supplementary/01_validation_and_calibration")
  composite <- file.path(out, "ct90_species_composites")
  dir.create(composite, recursive = TRUE, showWarnings = FALSE)
  base <- file.path(pkg, "outputs/work/results/supplementary/01_validation_and_calibration")
  index <- data.table::fread(file.path(base, "ct90_curve_manifest.csv"))[order(editorial_order)]
  # Update only the within-range block; preserve all other category ordering.
  slots <- which(index$category == "CT90 estimable")
  stopifnot(length(slots) == 68L)
  index[slots, ] <- index[slots][order(ct90_raw, predicted_species)]
  index[, editorial_order := .I]
  stopifnot(all(diff(index[category == "CT90 estimable", ct90_raw]) >= 0))
  data.table::fwrite(index, file.path(base, "ct90_curve_manifest.csv"))
  # Keep the editorial companion order sheets consistent with the actual pages.
  for (sheet in c(
    "outputs/work/figures/supplementary/submission_figures/Supplementary_File_2_curve_order.csv",
    "outputs/work/editorial/Supplementary_File_3_calibration_compendium/Figure_SS03_curve_order.csv"
  )) {
    dir.create(dirname(sheet), recursive = TRUE, showWarnings = FALSE)
    data.table::fwrite(index, sheet)
  }
  coeff <- data.table::fread(file.path(base, "ct90_by_species.csv"))
  v <- data.table::fread(file.path(pkg, "data/01_validation/birdnet_validation_clean.csv"))
  d <- v[error_class %chin% c("TP", "FP_EN", "FP_TC") & detection_confidence >= .25 & detection_confidence <= 1]
  d[, y := as.integer(error_class == "TP")]
  cols <- c("CT90 (90%)" = "#F4A300")
  plots <- list()
  audit <- list()
  for (i in seq_len(nrow(index))) {
    sp <- index$predicted_species[i]
    x <- data.table::copy(d[predicted_species == sp])
    cc <- coeff[predicted_species == sp]
    m <- suppressWarnings(stats::glm(y ~ detection_confidence, data = x, family = stats::binomial()))
    stopifnot(isTRUE(all.equal(unname(stats::coef(m)), c(cc$intercept, cc$slope_confidence), tolerance = 1e-7)))
    z <- data.frame(detection_confidence = seq(.25, 1, length.out = 2000))
    pr <- predict(m, z, type = "link", se.fit = TRUE)
    z$p <- plogis(pr$fit)
    z$lo <- plogis(pr$fit - 1.96 * pr$se.fit)
    z$hi <- plogis(pr$fit + 1.96 * pr$se.fit)
    th <- data.table::data.table(label = "CT90 (90%)", confidence = cc$ct90_raw)
    th[, in_range := cc$slope_confidence > 0 & is.finite(confidence) & confidence >= .25 & confidence <= 1]
    audit[[i]] <- cbind(data.table::data.table(editorial_order = i, predicted_species = sp), th, positive_slope = cc$slope_confidence > 0)
    ct_text <- if (cc$slope_confidence > 0) sprintf("CT90 = %.3f", cc$ct90_raw) else "CT90 not interpretable (slope <= 0)"
    set.seed(1000 + i)
    x[, yy := pmax(-.025, pmin(1.025, y + runif(.N, -.018, .018)))]
    p <- ggplot2::ggplot(z, ggplot2::aes(detection_confidence, p)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), fill = "#55C7EC", alpha = .28) +
      ggplot2::geom_point(data = x, ggplot2::aes(detection_confidence, yy), inherit.aes = FALSE, size = .9, alpha = .35) +
      ggplot2::geom_line(colour = "#55C7EC", linewidth = .65)
    p <- p + ggplot2::geom_segment(
      data = th[in_range == TRUE], ggplot2::aes(x = confidence, xend = confidence, y = 0, yend = 1, colour = label),
      inherit.aes = FALSE, linewidth = .65, show.legend = TRUE
    )
    p <- p + ggplot2::scale_colour_manual(values = cols, limits = names(cols), drop = FALSE, name = NULL) +
      ggplot2::scale_x_continuous(breaks = c(.25, .5, .75, 1), labels = c("0.25", "0.50", "0.75", "1.00"), expand = ggplot2::expansion(mult = c(.01, .01))) +
      ggplot2::scale_y_continuous(breaks = c(0, .5, 1), labels = c("0", "0.5", "1.0")) +
      ggplot2::coord_cartesian(xlim = c(.25, 1), ylim = c(-.04, 1.34), expand = FALSE) +
      ggplot2::annotate("text", x = .265, y = 1.27, label = sp, fontface = "italic", hjust = 0, size = 3.3) +
      ggplot2::annotate("text", x = .265, y = 1.12, label = paste0("n = ", nrow(x), "   |   ", ct_text), hjust = 0, size = 2.65) +
      ggplot2::labs(x = "BirdNET confidence", y = "Pr(true positive)") +
      ggplot2::theme_classic(base_size = 9) + ggplot2::theme(
        legend.position = "bottom", plot.margin = ggplot2::margin(3, 4, 2, 3),
        axis.title = ggplot2::element_text(size = 9), legend.margin = ggplot2::margin(0, 0, 0, 0)
      ) +
      ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(linewidth = 1.1)))
    plots[[i]] <- p
  }
  for (page in seq_len(ceiling(length(plots) / 14))) {
    ids <- seq.int((page - 1) * 14 + 1, min(page * 14, length(plots)))
    # Row-major sequence preserves normal reading order: left-to-right, top-to-bottom.
    panel <- patchwork::wrap_plots(plots[ids], ncol = 2, nrow = 7, guides = "collect") & ggplot2::theme(legend.position = "bottom")
    name <- sprintf("curves_%02d_species_%03d_to_%03d", page, min(ids), max(ids))
    ggplot2::ggsave(file.path(composite, paste0(name, ".png")), panel, width = 8.0, height = 13.0, dpi = 400, bg = "white")
    ggplot2::ggsave(file.path(composite, paste0(name, ".pdf")), panel, width = 8.0, height = 13.0, device = cairo_pdf, bg = "white")
  }
  data.table::fwrite(index, file.path(composite, "species_order.csv"))
  data.table::fwrite(data.table::rbindlist(audit), file.path(composite, "threshold_display_audit.csv"))
  # Publish the same pages in both reader-facing locations.
  for (dest in c(
    "outputs/work/figures/supplementary/submission_figures/Figure_S03_species_specific_calibration_composites",
    "outputs/work/editorial/Supplementary_File_3_calibration_compendium/Figure_SS03_composites"
  )) {
    dir.create(dest, recursive = TRUE, showWarnings = FALSE)
    stopifnot(all(file.copy(list.files(composite, full.names = TRUE), dest, overwrite = TRUE)))
  }
  message("Finished: ", length(plots), " species in ", ceiling(length(plots) / 14), " composite pages.")
})
}, envir = environment())

# Figure S3: composition of validation outcomes for both groups of predicted
# taxa, retaining the no-TP group as a distinct descriptive diagnostic.
s3_left <- ScaleWidth(ReadPng(fig_source, "02_error_architecture", "species_error_composition_target_taxa.png"), 1400)
s3_right <- ScaleWidth(ReadPng(fig_source, "02_error_architecture", "species_error_composition_taxa_without_true_positives.png"), 1400)
s3_left <- AddPanelLabel(s3_left, "A", 1250, 20)
s3_right <- AddPanelLabel(s3_right, "B", 1250, 20)
s3 <- magick::image_append(c(s3_left, s3_right))
WritePng(s3, "Figure_S03_species_error_composition.png", density = 450)

# Figure S4: retain only the inferential two-stage bootstrap. Recording
# coverage is documented in Data S01--S02 rather than shown as a panel.
s4 <- ScaleWidth(ReadPng(fig_source, "03_vocal_traits_and_ct90", "ct90_two_stage_stratified_bootstrap_coefficients.png"), 2200)
WritePng(s4, "Figure_S04_CT90_two_stage_bootstrap.png")

# Figure S5: descriptive Raven acoustic space.
s5 <- ScaleWidth(ReadPng(fig_source, "04_acoustic_space", "acoustic_space_by_ct90_category.png"), 2200)
WritePng(s5, "Figure_S05_Raven_acoustic_space.png")

# Figure S6: reference-recording bootstrap for the Perch source-point contrast.
s6 <- ScaleWidth(ReadPng(fig_source, "05_acoustic_confusion", "perch_fp_tc", "fp_tc_perch_reference_bootstrap.png"), 2200)
s6 <- AddPanelLabel(s6, "A", 1000, 110)
s6 <- AddPanelLabel(s6, "B", 2075, 110)
WritePng(s6, "Figure_S06_Perch_recording_bootstrap.png")

# Figure S7: present held-out prediction first (A--B), followed by the
# coefficient-robustness diagnostic (C). This matches the manuscript's
# results narrative: predictive value of Raven traits, then robustness of
# the primary Perch--phylogeny effects.
s7_top <- ScaleWidth(ReadPng(fig_source, "05_acoustic_confusion", "raven_fp_tc", "raven_choice_model_leave_one_predicted_species_out_performance.png"), 2200)
s7_lopo <- data.table::fread(file.path(result_source, "06_phylogeny_and_joint_choice", "fp_tc_joint_choice_model_leave_one_predicted_out_summary.csv"))
s7_boot <- data.table::fread(file.path(result_source, "06_phylogeny_and_joint_choice", "fp_tc_joint_choice_model_predicted_species_bootstrap_summary.csv"))
s7_data <- data.table::rbindlist(list(
  s7_lopo[, .(term, method = "Leave-one-predicted-species-out\n(range across omissions)", estimate = median_estimate, lower = min_estimate, upper = max_estimate)],
  s7_boot[, .(term, method = "Predicted-species bootstrap\n(95% interval)", estimate = median_estimate, lower = ci_lower, upper = ci_upper)]
))
s7_data[, term := data.table::fifelse(term == "acoustic_distance_z", "Acoustic distance (Perch)", "Phylogenetic distance")]
s7_data[, method := factor(method, levels = c("Predicted-species bootstrap\n(95% interval)", "Leave-one-predicted-species-out\n(range across omissions)"))]
s7_plot <- ggplot2::ggplot(s7_data, ggplot2::aes(estimate, method, colour = method)) +
  ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey35") +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = lower, xmax = upper), width = .12, linewidth = .8, orientation = "y") +
  ggplot2::geom_point(size = 2.7) +
  ggplot2::facet_grid(term ~ ., scales = "free_x") +
  ggplot2::scale_colour_manual(values = c("Leave-one-predicted-species-out\n(range across omissions)" = "#CC79A7", "Predicted-species bootstrap\n(95% interval)" = "#56B4E9")) +
  ggplot2::labs(title = "Joint-model effects remain robust to predicted-species dependence", x = "Standardised conditional-logistic coefficient", y = NULL, colour = NULL) +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(legend.position = "none", axis.text.y = ggplot2::element_text(size = 10), strip.text.y = ggplot2::element_text(angle = 0, face = "bold"))
s7_tmp <- file.path(fig_out, "_temporary_S7_joint_robustness.png")
ggplot2::ggsave(s7_tmp, s7_plot, width = 10, height = 6.8, units = "in", dpi = 300)
s7_bottom <- ScaleWidth(magick::image_read(s7_tmp), 2200)
s7_top <- AddPanelLabel(s7_top, "A", 980, 120)
s7_top <- AddPanelLabel(s7_top, "B", 2050, 120)
s7_bottom <- AddPanelLabel(s7_bottom, "C", 1570, 55)
s7 <- magick::image_append(c(s7_top, s7_bottom), stack = TRUE)
WritePng(s7, "Figure_S07_choice_model_robustness.png")
unlink(s7_tmp)

# Figure S8: the conventional-trait boundary of the learned Perch representation.
# Panels A and B show the pairwise association and blocked predictive performance.
s8_pairs <- data.table::fread(file.path(
  root, "outputs/work/analysis", "07_interpretability_boundary",
  "perch_raven_phylogeny_decoding", "derived", "perch_raven_phylogeny_species_pair_data.csv"
))
if (!nrow(s8_pairs)) stop("Missing species-pair data for Figure S8, panel A.")
s8_a_plot <- ggplot2::ggplot(s8_pairs, ggplot2::aes(raven_trait_distance, perch_distance)) +
  ggplot2::geom_point(alpha = .15, size = .65, colour = "#009E73") +
  ggplot2::geom_smooth(method = "lm", se = TRUE, colour = "#D55E00", linewidth = .8) +
  ggplot2::labs(
    title = "Perch acoustic distance and aggregate Raven trait distance",
    subtitle = "Pairwise association across 167 species",
    x = "Euclidean distance across four standardised Raven traits",
    y = "Perch cosine distance"
  ) +
  ggplot2::theme_classic(base_size = 14) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(margin = ggplot2::margin(b = 3)),
    plot.subtitle = ggplot2::element_text(margin = ggplot2::margin(b = 8))
  )
s8_a_tmp <- file.path(fig_out, "_temporary_S8_decoder_panel_a.png")
ggplot2::ggsave(s8_a_tmp, s8_a_plot, width = 10, height = 5.7, units = "in", dpi = 300)
s8_a <- FramePanel(ScaleWidth(magick::image_read(s8_a_tmp), 2200), vertical_padding = 36)
s8_b <- FramePanel(ScaleWidth(ReadPng(fig_source, "07_interpretability_boundary", "primary_decoder_predictive_performance.png"), 2200))
s8_a <- AddPanelLabel(s8_a, "A", 2050, 45)
s8_b <- AddPanelLabel(s8_b, "B", 2050, 45)
s8 <- magick::image_append(c(s8_a, s8_b), stack = TRUE)
WritePng(s8, "Figure_S08_Raven_Perch_decoder.png")
unlink(s8_a_tmp)

# Figure S9: sensitivity to the documented set of predicted labels
# without a manually confirmed true positive.
s9_data <- data.table::fread(file.path(
  result_source, "06_phylogeny_and_joint_choice",
  "no_tp_external_sensitivity", "no_tp_sensitivity_coefficient_summary.csv"
))
s9_data <- s9_data[model == "joint" & scenario %chin% c("primary", "expanded", "no_tp_only")]
s9_data[, scenario := factor(scenario,
  levels = c("no_tp_only", "expanded", "primary"),
  labels = c(
    "Predicted taxa with no-TP only",
    paste0("Predicted taxa with ", intToUtf8(0x2265), "1 TP and no-TP only"),
    paste0("Predicted taxa with ", intToUtf8(0x2265), "1 TP")
  )
)]
s9_data[, term := factor(term,
  levels = c("acoustic_distance_z", "phylogenetic_distance_z"),
  labels = c("Perch cosine distance", "Patristic distance")
)]
s9_plot <- ggplot2::ggplot(s9_data, ggplot2::aes(beta, scenario, colour = term)) +
  ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey65") +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = beta_lower, xmax = beta_upper),
    orientation = "y", width = .16, position = ggplot2::position_dodge(width = .42)
  ) +
  ggplot2::geom_point(size = 2.5, position = ggplot2::position_dodge(width = .42)) +
  ggplot2::scale_colour_manual(values = c("#0072B2", "#D55E00"), name = NULL) +
  ggplot2::labs(
    x = "Conditional-logistic coefficient (95% interval across 1,000 trees)", y = NULL,
    title = "Sensitivity to predicted labels without a manually confirmed true positive",
    subtitle = "The selected 31-taxon expansion preserves the direction of both effects"
  ) +
  ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(
    legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
    plot.margin = ggplot2::margin(5.5, 5.5, 5.5, 150)
  )
s9_tmp <- file.path(fig_out, "_temporary_S9_no_tp_sensitivity.png")
ggplot2::ggsave(s9_tmp, s9_plot, width = 11.5, height = 5.8, units = "in", dpi = 320)
s9 <- TrimToContent(ScaleWidth(magick::image_read(s9_tmp), 2200))
WritePng(s9, "Figure_S09_no_tp_reference_sensitivity.png")
unlink(s9_tmp)

# Reader-facing supplementary tables. Three integrated tables are sufficient;
# detailed draws and model-specific source files remain in the reproducible
# results directory.
ReadCsv <- function(...) read.csv(file.path(...), check.names = FALSE)
WriteCsv <- function(x, name) utils::write.csv(x, file.path(table_out, name), row.names = FALSE, na = "")

ct <- ReadCsv(result_source, "01_validation_and_calibration", "ct90_by_species.csv")
error_table <- ReadCsv(result_source, "02_error_architecture", "species_error_structure_summary.csv")
# Table S3 is the species-level calibration compendium for the 150 taxa with
# at least one manually confirmed TP. Counts, calibration slope, threshold,
# bootstrap yield and calibration diagnostics; reviewed-sample precision is derivable from
# the displayed counts and is deliberately omitted to avoid implying an
# estimate of precision in the complete BirdNET output.
validation <- data.table::fread(file.path(root, "data", "01_validation", "birdnet_validation_clean.csv"))
binary_validation <- validation[error_class %in% c("TP", "FP_EN", "FP_TC")]
table_s3 <- error_table[error_table$has_true_positive, ]
table_s3 <- merge(
  table_s3,
  ct[, c("predicted_species", "slope_confidence", "ct90_raw", "category")],
  by = "predicted_species", all.x = TRUE, sort = FALSE
)
ct_bootstrap <- ReadCsv(result_source, "01_validation_and_calibration", "ct90_bootstrap_summary.csv")
table_s3 <- merge(
  table_s3,
  ct_bootstrap[, c(
    "predicted_species", "ct90_ci_lower", "ct90_ci_upper",
    "valid_positive_slope_replicates", "bootstrap_replicates"
  )],
  by = "predicted_species", all.x = TRUE, sort = FALSE
)
calibration_diagnostics <- ReadCsv(
  result_source, "03_vocal_traits_and_ct90",
  "ct90_sensitivity", "species_level_CT90_diagnostics.csv"
)
table_s3 <- merge(table_s3,
  calibration_diagnostics[, c("predicted_species", "separation", "glm_converged", "glm_warnings")],
  by = "predicted_species", all.x = TRUE, sort = FALSE
)
stopifnot(
  nrow(table_s3) == 150L, !anyDuplicated(table_s3$predicted_species),
  all(!is.na(table_s3$separation[table_s3$category != "TP only"]))
)
# Total reviewed detections include uncertain outcomes; calibration excludes UN.
table_s3$n_detections <- table_s3$n_binary + table_s3$n_uncertain
table_s3$bootstrap_yield_pct <- round(100 * table_s3$valid_positive_slope_replicates /
  table_s3$bootstrap_replicates, 1)
classification_labels <- c(
  "TP only" = "TP only — not fitted",
  "CT90 < 0.25" = "Crossing < 0.25",
  "CT90 estimable" = "Crossing within 0.25–1.00",
  "CT90 > 1.00" = "Crossing > 1.00",
  "Non-positive slope" = "Non-positive slope"
)
table_s3$ct90_classification <- unname(classification_labels[as.character(table_s3$category)])
table_s3$calibration_diagnostic <- vapply(seq_len(nrow(table_s3)), function(i) {
  z <- table_s3[i, ]
  if (z$category == "TP only") {
    return("Not fitted")
  }
  flags <- character()
  if (z$separation == "complete") flags <- c(flags, "Complete separation")
  if (z$separation == "quasi") flags <- c(flags, "Quasi-complete separation")
  if (!isTRUE(z$glm_converged)) {
    flags <- c(
      flags,
      if (length(flags)) "non-converged" else "Non-converged"
    )
  }
  # Generic warnings remain in species_level_CT90_diagnostics.csv. Numerical
  # probabilities of 0/1 alone are not a diagnosis of separation.
  if (length(flags)) paste(flags, collapse = "; ") else "Converged; no separation"
}, character(1))
table_s3$ct90_with_bootstrap_ci <- ifelse(
  !is.na(table_s3$ct90_ci_lower),
  sprintf("%.3f [%.3f–%.3f]", table_s3$ct90_raw, table_s3$ct90_ci_lower, table_s3$ct90_ci_upper),
  ifelse(!is.na(table_s3$ct90_raw), sprintf("%.3f", table_s3$ct90_raw), NA_character_)
)
category_order <- c("TP only", "CT90 < 0.25", "CT90 estimable", "CT90 > 1.00", "Non-positive slope")
table_s3$category <- factor(table_s3$category, levels = category_order)
table_s3 <- table_s3[order(table_s3$category, table_s3$ct90_raw, table_s3$predicted_species, na.last = TRUE), ]
table_s3 <- table_s3[, c(
  "predicted_species", "n_detections", "n_tp", "n_fp_en", "n_fp_tc", "n_uncertain",
  "slope_confidence", "ct90_with_bootstrap_ci", "bootstrap_yield_pct",
  "ct90_classification", "calibration_diagnostic"
)]
names(table_s3) <- c(
  "Predicted taxon", "Detections (n)", "TP (n)",
  "FP-EN (n)", "FP-TC (n)", "UN (n)",
  "Slope", "CT90 (95% bootstrap CI)", "Bootstrap replicates yielding CT90 (%)",
  "CT90 classification", "Model diagnostic"
)
table_s3[["Slope"]] <- round(table_s3[["Slope"]], 3)
stopifnot(
  ncol(table_s3) == 11L,
  all(!is.na(table_s3[["CT90 classification"]]) & nzchar(table_s3[["CT90 classification"]])),
  all(!is.na(table_s3[["Model diagnostic"]]) & nzchar(table_s3[["Model diagnostic"]])),
  all(table_s3[["Detections (n)"]] == table_s3[["TP (n)"]] +
    table_s3[["FP-EN (n)"]] + table_s3[["FP-TC (n)"]] + table_s3[["UN (n)"]]),
  all(is.na(table_s3[["Bootstrap replicates yielding CT90 (%)"]]) |
    (table_s3[["Bootstrap replicates yielding CT90 (%)"]] >= 0 &
      table_s3[["Bootstrap replicates yielding CT90 (%)"]] <= 100))
)
data.table::fwrite(table_s3,
  file.path(table_out, "Table_S03_species_specific_CT90_calibration.csv"),
  bom = TRUE, na = ""
)

primary <- ReadCsv(result_source, "03_vocal_traits_and_ct90", "ct90_raven_traits", "ct90_four_trait_model_coefficients.csv")
primary <- primary[primary$model == "All CT90-estimable species", , drop = FALSE]
table_s2a <- data.frame(
  Predictor = primary$predictor_label,
  `β (95% Wald CI)` = sprintf("%.3f [%.3f–%.3f]", primary$estimate, primary$lower_95, primary$upper_95),
  `FDR-adjusted p` = sprintf("%.3f", primary$p_value_fdr),
  check.names = FALSE
)
WriteCsv(table_s2a, "Table_S02a_Raven_CT90_primary_model.csv")

no_tp_sensitivity <- ReadCsv(
  result_source, "06_phylogeny_and_joint_choice",
  "no_tp_external_sensitivity", "Table_S04_no_tp_reference_sensitivity.csv"
)
FormatEffect <- function(beta, lower, upper) sprintf("%.3f [%.3f–%.3f]", beta, lower, upper)
FormatLr <- function(lr, p) {
  sprintf(
    "%.2f (%s)", lr,
    ifelse(p < .001, "<0.001", sprintf("p = %.3f", p))
  )
}
table_s4 <- data.frame(
  `Analysis set` = no_tp_sensitivity$scenario_label,
  `Predicted taxa represented` = no_tp_sensitivity$represented_predicted_taxa,
  `Choice sets` = no_tp_sensitivity$choice_sets,
  `Validated FP-TC events` = no_tp_sensitivity$fp_tc_events,
  `Perch distance β [95% tree interval]` = FormatEffect(
    no_tp_sensitivity$beta_acoustic_distance_z,
    no_tp_sensitivity$beta_lower_acoustic_distance_z,
    no_tp_sensitivity$beta_upper_acoustic_distance_z
  ),
  `OR` = sprintf("%.3f", no_tp_sensitivity$odds_ratio_acoustic_distance_z),
  `Patristic distance β [95% tree interval]` = FormatEffect(
    no_tp_sensitivity$beta_phylogenetic_distance_z,
    no_tp_sensitivity$beta_lower_phylogenetic_distance_z,
    no_tp_sensitivity$beta_upper_phylogenetic_distance_z
  ),
  `OR` = sprintf("%.3f", no_tp_sensitivity$odds_ratio_phylogenetic_distance_z),
  `Acoustics added to phylogeny: LR (p)` = FormatLr(
    no_tp_sensitivity$likelihood_ratio_acoustics_added_to_phylogeny,
    no_tp_sensitivity$p_value_acoustics_added_to_phylogeny
  ),
  `Phylogeny added to acoustics: LR (p)` = FormatLr(
    no_tp_sensitivity$likelihood_ratio_phylogeny_added_to_acoustic,
    no_tp_sensitivity$p_value_phylogeny_added_to_acoustic
  ),
  check.names = FALSE
)
table_s4 <- table_s4[match(c(
  "Primary: predicted taxa with >=1 TP",
  "Selected no-TP subset only (n = 31)",
  "Primary analysis + selected subset of 31 no-TP taxa"
), table_s4[["Analysis set"]]), ]
table_s4[["Analysis set"]] <- c(
  "Predicted taxa with ≥1 TP",
  "Predicted taxa with no-TP only#",
  "Predicted taxa with ≥1 TP and no-TP only#"
)
WriteCsv(table_s4, "Table_S04a_no_TP_reference_sensitivity.csv")

# Table S2b: compact comparison of the pre-specified note-rate association and
# the selected calibration, inclusion, composition, and dependence
# sensitivities. Full diagnostics remain machine-readable as Data S10--S11.
ct90_sensitivity <- ReadCsv(
  result_source, "03_vocal_traits_and_ct90",
  "ct90_sensitivity", "Table_S05_note_rate_sensitivity.csv"
)
ct90_sensitivity$`Species included` <- ifelse(
  is.na(ct90_sensitivity$n_species_min),
  as.character(round(ct90_sensitivity$n_species)),
  sprintf(
    "median %d [%d–%d]", round(ct90_sensitivity$n_species),
    round(ct90_sensitivity$n_species_min), round(ct90_sensitivity$n_species_max)
  )
)
ct90_sensitivity$`Note-rate beta [95% interval]` <- sprintf(
  "%.3f [%.3f–%.3f]", ct90_sensitivity$estimate,
  ct90_sensitivity$lower, ct90_sensitivity$upper
)
ct90_sensitivity$`Robustness result` <- ifelse(
  ct90_sensitivity$robustness_metric == "FDR-adjusted p",
  sprintf("FDR-adjusted p = %.3f", ct90_sensitivity$robustness_value),
  sprintf("%.1f%% negative", 100 * ct90_sensitivity$robustness_value)
)
table_s5 <- ct90_sensitivity[, c(
  "scenario", "Species included", "Note-rate beta [95% interval]",
  "interval_type", "Robustness result"
)]
names(table_s5) <- c(
  "Analysis", "Species included", "Note-rate beta [95% interval]",
  "Interval", "Robustness result"
)
WriteCsv(table_s5, "Table_S02b_note_rate_robustness.csv")

# Table S6: one concise local-candidate-pool sensitivity for the FP-TC null.
# It documents availability-pool robustness without multiplying figures or
# adding a second family of conditional-choice models.
candidate_pool <- ReadCsv(
  result_source, "06_phylogeny_and_joint_choice",
  "Table_S06_local_candidate_pool_sensitivity.csv"
)
candidate_pool$`Observed mean distance` <- sprintf("%.3f", candidate_pool$observed_mean_distance)
candidate_pool$`Null mean distance` <- sprintf("%.3f", candidate_pool$null_mean)
candidate_pool$`Observed - null` <- sprintf("%.3f", candidate_pool$observed_minus_null)
candidate_pool$`Permutation p` <- ifelse(candidate_pool$lower_tail_p < .001, "< 0.001",
  sprintf("%.3f", candidate_pool$lower_tail_p)
)
table_s6 <- candidate_pool[, c(
  "definition", "choice_sets", "points", "mean_candidate_set_size",
  "Observed mean distance", "Null mean distance", "Observed - null", "Permutation p"
)]
names(table_s6) <- c(
  "Local candidate pool", "Choice sets", "Points", "Mean pool size",
  "Observed mean distance", "Null mean distance", "Observed - null", "Permutation p"
)
WriteCsv(table_s6, "Table_S04b_local_candidate_pool_sensitivity.csv")

# Table S5: phylogenetic-topology sensitivity followed by blocked decoder performance.
decoder <- ReadCsv(result_source, "07_interpretability_boundary", "primary_decoder_leave_one_species_out_performance.csv")
decoder$model <- factor(decoder$model,
  levels = c("null", "raven", "phylogeny", "joint"),
  labels = c("Null", "Raven traits", "Phylogeny", "Raven traits + phylogeny")
)
table_s5b <- data.frame(
  Model = as.character(decoder$model),
  `Predictive R²` = sprintf("%.3f", decoder$predictive_r2),
  RMSE = sprintf("%.3f", decoder$rmse),
  MAE = sprintf("%.3f", decoder$mae),
  `Spearman's ρ` = ifelse(decoder$model == "Null", "—", sprintf("%.3f", decoder$spearman_observed_predicted)),
  check.names = FALSE
)
WriteCsv(table_s5b, "Table_S05b_Raven_Perch_decoder_performance.csv")
decoder_tree <- ReadCsv(result_source, "07_interpretability_boundary", "primary_decoder_phylogenetic_tree_sensitivity_summary.csv")
decoder_tree$model <- factor(decoder_tree$model,
  levels = c("phylogeny", "joint"),
  labels = c("Phylogeny", "Raven traits + phylogeny")
)
table_s5a <- data.frame(
  Model = as.character(decoder_tree$model),
  `Median adjusted R²` = sprintf("%.3f", decoder_tree$median_adjusted_r2),
  `95% range across 1,000 topologies` = sprintf("%.3f to %.3f", decoder_tree$q025_adjusted_r2, decoder_tree$q975_adjusted_r2),
  check.names = FALSE
)
WriteCsv(table_s5a, "Table_S05a_Raven_Perch_phylogeny_sensitivity.csv")

# Table S1: a compact, reader-facing audit trail from retained BirdNET output
# to the analytical subsets. The flowchart is the visual counterpart.
full_output <- data.table::fread(file.path(root, "outputs", "derived_inputs", "birdnet_full_output_clean.csv"))
resolved_validation <- validation[error_class %in% c("TP", "FP_EN", "FP_TC")]
uncertain_validation <- validation[error_class == "UNCERTAIN"]
uncertain_only_taxa <- setdiff(unique(validation$predicted_species), unique(resolved_validation$predicted_species))
confirmed_taxa <- unique(c(
  validation[error_class == "TP", actual_species],
  validation[error_class == "FP_TC", actual_species]
))
primary_choice_sets <- candidate_pool[candidate_pool$definition == "Original local confirmation", "choice_sets"][1]
primary_choice_events <- no_tp_sensitivity$fp_tc_events[no_tp_sensitivity$scenario == "primary"][1]
primary_choice_taxa <- no_tp_sensitivity$represented_predicted_taxa[no_tp_sensitivity$scenario == "primary"][1]
primary_choice_points <- candidate_pool$points[candidate_pool$definition == "Original local confirmation"][1]
uncertain_only_detections <- sum(validation$predicted_species %in% uncertain_only_taxa & validation$error_class == "UNCERTAIN")
confirmed_identity_detections <- sum(validation$error_class %in% c("TP", "FP_TC"))
ct90_estimable_detections <- sum(ct$n_binary[ct$category == "CT90 estimable"])
traceability <- data.frame(
  `Stage or analytical subset` = c(
    "Retained BirdNET output", "Unreviewed detections", "Manually reviewed detections",
    "Uncertain outcomes", "Predicted taxa with uncertain outcomes only", "Resolved TP or FP outcomes",
    "True positives", "False positives", "False positives: taxonomic confusion",
    "False positives: environmental noise", "Confirmed taxa after manual correction",
    "CT90-estimable taxa", "Primary FP-TC conditional-choice sets"
  ),
  `Detections (n)` = c(
    nrow(full_output), nrow(full_output) - nrow(validation), nrow(validation),
    nrow(uncertain_validation), uncertain_only_detections, nrow(resolved_validation),
    sum(validation$error_class == "TP"), sum(validation$error_class %in% c("FP_EN", "FP_TC")),
    sum(validation$error_class == "FP_TC"), sum(validation$error_class == "FP_EN"),
    confirmed_identity_detections, ct90_estimable_detections, primary_choice_events
  ),
  `Predicted taxa (n)` = c(
    data.table::uniqueN(full_output$predicted_species),
    data.table::uniqueN(full_output[!(detection_key %in% validation$detection_key), predicted_species]),
    data.table::uniqueN(validation$predicted_species), data.table::uniqueN(uncertain_validation$predicted_species),
    length(uncertain_only_taxa), data.table::uniqueN(resolved_validation$predicted_species),
    data.table::uniqueN(validation[error_class == "TP", predicted_species]),
    data.table::uniqueN(validation[error_class %in% c("FP_EN", "FP_TC"), predicted_species]),
    data.table::uniqueN(validation[error_class == "FP_TC", predicted_species]),
    data.table::uniqueN(validation[error_class == "FP_EN", predicted_species]),
    length(confirmed_taxa), sum(ct$category == "CT90 estimable"), primary_choice_taxa
  ),
  `Rule or interpretation` = c(
    "BirdNET detections retained at confidence ≥ 0.25 after regional taxonomic filtering.",
    "Not selected for manual review; all 101 represented taxa were also included in the reviewed sample.",
    "Stratified sample of up to 20 detections within each of four confidence classes per predicted taxon.",
    "Insufficient evidence for a reliable TP or FP classification; excluded from validation-derived model fitting.",
    "Represented exclusively by Uncertain outcomes; no resolved TP, FP-EN, or FP-TC outcome. These taxa were not inferred to be absent.",
    "Binary TP, FP-EN, or FP-TC outcomes retained for validation-derived descriptive and modelling analyses.",
    "The manually identified vocalization matched the BirdNET-predicted taxon.",
    "Combined FP-EN and FP-TC outcomes.",
    "A biological vocalization was manually assigned to a taxon other than the BirdNET-predicted taxon.",
    "A non-biological acoustic signal was incorrectly assigned to a bird taxon.",
    "5,929 TP detections plus 1,850 manually resolved FP-TC detections, identifying 167 unique confirmed taxa.",
    "Resolved binary detections from taxa with a positive confidence slope and CT90 within 0.25–1.00; Uncertain outcomes were excluded.",
    paste0(
      primary_choice_sets, " unique predicted-taxon × corrected-taxon × source-point choice sets, constructed from ",
      primary_choice_events, " FP-TC events across ", primary_choice_points, " source points."
    )
  ), check.names = FALSE
)
WriteCsv(traceability, "Table_S01_data_traceability.csv")

# Editorial copies retain the temporary SS prefix used while the supplementary
# Word files are assembled. Their content is identical to the submission-facing
# tables above; the final manuscript uses the S prefix.
editorial_table_out <- file.path(root, "outputs/work/editorial", "Supplementary_File_2_tables")
dir.create(editorial_table_out, recursive = TRUE, showWarnings = FALSE)
stale_editorial_table_files <- file.path(editorial_table_out, c(
  "Table_SS02_Raven_CT90_model_and_two_stage_bootstrap.csv",
  "Table_SS02b_note_rate_sensitivity_component.csv",
  "Table_SS04a_no_TP_sensitivity_component.csv",
  "Table_SS04b_candidate_pool_sensitivity_component.csv",
  "Table_SS05_Raven_Perch_decoder_performance.csv"
))
unlink(stale_editorial_table_files[file.exists(stale_editorial_table_files)])
editorial_table_files <- c(
  "Table_SS01_data_traceability.csv" = "Table_S01_data_traceability.csv",
  "Table_SS02a_Raven_CT90_primary_model.csv" = "Table_S02a_Raven_CT90_primary_model.csv",
  "Table_SS02b_note_rate_robustness.csv" = "Table_S02b_note_rate_robustness.csv",
  "Table_SS03_species_specific_CT90_calibration.csv" = "Table_S03_species_specific_CT90_calibration.csv",
  "Table_SS04a_no_TP_reference_sensitivity.csv" = "Table_S04a_no_TP_reference_sensitivity.csv",
  "Table_SS04b_local_candidate_pool_sensitivity.csv" = "Table_S04b_local_candidate_pool_sensitivity.csv",
  "Table_SS05a_Raven_Perch_phylogeny_sensitivity.csv" = "Table_S05a_Raven_Perch_phylogeny_sensitivity.csv",
  "Table_SS05b_Raven_Perch_decoder_performance.csv" = "Table_S05b_Raven_Perch_decoder_performance.csv"
)
for (editorial_name in names(editorial_table_files)) {
  file.copy(file.path(table_out, editorial_table_files[[editorial_name]]),
    file.path(editorial_table_out, editorial_name),
    overwrite = TRUE
  )
}

data_files <- c(
  "Data_S01_acoustic_profiles_all_confirmed_species.csv" = file.path(result_source, "03_vocal_traits_and_ct90", "vocal_trait_profiles_all_confirmed_species_audited.csv"),
  "Data_S02_acoustic_profile_within_species_variation.csv" = file.path(result_source, "03_vocal_traits_and_ct90", "vocal_trait_within_species_variation.csv"),
  "Data_S03_CT90_bootstrap_species_summary.csv" = file.path(result_source, "01_validation_and_calibration", "ct90_bootstrap_summary.csv"),
  "Data_S04_acoustic_space_PCA_loadings.csv" = file.path(result_source, "04_acoustic_space", "acoustic_space_pca_loadings.csv"),
  "Data_S05_species_level_validation_outcomes.csv" = file.path(result_source, "02_error_architecture", "species_error_structure_summary.csv"),
  "Data_S06_predicted_taxa_without_manual_TP.csv" = file.path(result_source, "02_error_architecture", "no_tp_predicted_taxa", "predicted_taxa_without_manual_tp_summary.csv"),
  "Data_S07_joint_choice_cluster_bootstrap_summary.csv" = file.path(result_source, "06_phylogeny_and_joint_choice", "fp_tc_joint_choice_model_predicted_species_bootstrap_summary.csv"),
  "Data_S08_external_no_TP_reference_taxa.csv" = file.path(root, "data", "02_acoustic", "no_tp_external_sensitivity", "no_tp_external_taxon_manifest.csv"),
  "Data_S09_no_TP_reference_coverage.csv" = file.path(result_source, "06_phylogeny_and_joint_choice", "no_tp_external_sensitivity", "no_tp_reference_coverage_comparison.csv"),
  "Data_S10_species_level_CT90_diagnostics.csv" = file.path(result_source, "03_vocal_traits_and_ct90", "ct90_sensitivity", "species_level_CT90_diagnostics.csv"),
  "Data_S11_species_stratum_sampling_fractions.csv" = file.path(result_source, "03_vocal_traits_and_ct90", "ct90_sensitivity", "species_stratum_sampling_fractions.csv")
)
if (!all(file.exists(data_files))) stop("One or more selected supplementary-data sources are missing.")
for (name in names(data_files)) invisible(file.copy(data_files[[name]], file.path(data_out, name), overwrite = TRUE))

message("Submission-facing supplementary materials written to: ", fig_out, " and ", table_out)
}, envir = environment())
Sys.unsetenv("REBUILD_SUPPLEMENTARY_FIGURES")

# Machine-readable inventory of all figures and tables staged for delivery.
delivery_files <- c(
  list.files("outputs/work/figures", recursive = TRUE, full.names = TRUE),
  list.files("outputs/work/results", recursive = TRUE, full.names = TRUE)
)
delivery_files <- delivery_files[file.info(delivery_files)$isdir %in% FALSE]
delivery_manifest <- data.table::data.table(delivery_path = gsub("\\\\", "/", delivery_files))
delivery_manifest[, delivery_type := data.table::fifelse(
  startsWith(delivery_path, "outputs/work/figures/article_clean/"), "alternative_article_figure",
  data.table::fifelse(
    startsWith(delivery_path, "outputs/work/figures/article/"), "article_figure",
    data.table::fifelse(
      startsWith(delivery_path, "outputs/work/figures/supplementary/"), "supplementary_figure",
      data.table::fifelse(startsWith(delivery_path, "outputs/work/results/article/"), "article_table", "supplementary_table")
    )
  )
)]
delivery_manifest[, section := sub("^(figures|results)/(article|supplementary)/([^/]+).*$", "\\3", delivery_path)]
delivery_manifest[, bytes := file.info(delivery_files)$size]
data.table::setorder(delivery_manifest, delivery_type, section, delivery_path)
data.table::fwrite(delivery_manifest, file.path("outputs/work/results", "DELIVERY_MANIFEST.csv"))
data.table::fwrite(article_figures[, .(figure, source, target)], file.path("outputs/work/figures", "ARTICLE_FIGURE_MANIFEST.csv"))

# The workspace is an execution cache, not a delivery input. Removing it here
# prevents obsolete intermediate files and machine-specific paths from being
# carried in a submission archive. It is recreated automatically at the next run.
unlink(file.path("outputs/work/analysis", "_technical_workspace"), recursive = TRUE, force = TRUE)
evalq({
# Assemble manuscript-numbered publication files from the analytical pipeline.
# Run from the project root after complete_analysis.R has finished its analyses.

CopyPublicationFile <- function(source, destination) {
  if (!file.exists(source)) {
    stop("Required publication input is missing: ", source)
  }
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  if (!file.copy(source, destination, overwrite = TRUE)) {
    stop("Could not write publication file: ", destination)
  }
  return(invisible(destination))
}

publication_root <- "outputs/publication"
article_figures <- file.path(publication_root, "figures", "article")
supp_figures <- file.path(publication_root, "figures", "supplementary")
supp_tables <- file.path(publication_root, "tables", "supplementary")
clean_source <- file.path("outputs/work/figures", "article_clean", "title_only")
editorial_figures <- file.path("outputs/work/figures", "supplementary", "submission_figures")
editorial_tables <- file.path("outputs/work/editorial", "Supplementary_File_2_tables")

# The manuscript's study-area map and validation flowchart are included as
# static inputs; neither can be reconstructed without their original sources.
article_files <- c(
  "Figure_01_study_area.png" = "data/study_area_manuscript_image1.png",
  "Figure_02_sampling_and_validation_flowchart.png" = "data/Fluxograma_BirdNET_paper.png",
  "Figure_03_validation_error_architecture.png" = file.path(clean_source, "Figure_02_validation_error_architecture_title_only.png"),
  "Figure_04_CT90_curve_grid.png" = file.path(clean_source, "Figure_01_CT90_curve_grid_overview_title_only.png"),
  "Figure_05_CT90_Raven_traits.png" = file.path(clean_source, "Figure_03_CT90_Raven_traits_title_only.png"),
  "Figure_06_acoustic_phylogenetic_proximity.png" = file.path(clean_source, "Figure_04_acoustic_phylogenetic_proximity_title_only.png"),
  "Figure_07_joint_choice_models.png" = file.path(clean_source, "Figure_05_independent_mechanism_predictors_title_only.png")
)
for (name in names(article_files)) {
  CopyPublicationFile(article_files[[name]], file.path(article_figures, name))
}

figure_sources <- c(
  "Figure_S01_species_error_composition.png" = "Figure_S03_species_error_composition.png",
  "Figure_S03_CT90_calibration_and_bootstrap.png" = "Figure_S01_CT90_calibration_and_bootstrap.png",
  "Figure_S04_CT90_two_stage_bootstrap.png" = "Figure_S04_CT90_two_stage_bootstrap.png",
  "Figure_S05_Raven_acoustic_space.png" = "Figure_S05_Raven_acoustic_space.png",
  "Figure_S06_Perch_recording_bootstrap.png" = "Figure_S06_Perch_recording_bootstrap.png",
  "Figure_S07_choice_model_robustness.png" = "Figure_S07_choice_model_robustness.png",
  "Figure_S08_no_TP_reference_sensitivity.png" = "Figure_S09_no_tp_reference_sensitivity.png",
  "Figure_S09_Raven_Perch_decoder.png" = "Figure_S08_Raven_Perch_decoder.png"
)
for (name in names(figure_sources)) {
  CopyPublicationFile(
    file.path(editorial_figures, figure_sources[[name]]),
    file.path(supp_figures, name)
  )
}
atlas_source <- file.path("outputs/work/editorial", "Supplementary_File_3_calibration_compendium", "Figure_SS03_composites")
atlas_files <- list.files(atlas_source, pattern = "\\.(png|pdf)$", full.names = TRUE)
if (length(atlas_files) != 14L) stop("Expected seven PNG and seven PDF calibration composites.")
for (source in atlas_files) {
  CopyPublicationFile(source, file.path(supp_figures, "Figure_S02_calibration_curves", basename(source)))
}

table_sources <- c(
  
  "Table_S02_species_calibration.csv" = "Table_SS03_species_specific_CT90_calibration.csv",
  "Table_S03A_Raven_CT90_primary.csv" = "Table_SS02a_Raven_CT90_primary_model.csv",
  "Table_S03B_note_rate_robustness.csv" = "Table_SS02b_note_rate_robustness.csv",
  "Table_S04B_no_TP_sensitivity.csv" = "Table_SS04a_no_TP_reference_sensitivity.csv",
  "Table_S04A_local_pool_sensitivity.csv" = "Table_SS04b_local_candidate_pool_sensitivity.csv",
  "Table_S05A_phylogenetic_sensitivity.csv" = "Table_SS05a_Raven_Perch_phylogeny_sensitivity.csv",
  "Table_S05B_decoder_performance.csv" = "Table_SS05b_Raven_Perch_decoder_performance.csv"
)
for (name in names(table_sources)) {
  CopyPublicationFile(
    file.path(editorial_tables, table_sources[[name]]),
    file.path(supp_tables, name)
  )
}

# Table S1 in the supplied PDF contains deployment coordinates.
points <- data.table::fread("data/04_study_design/sampling_points.csv", colClasses = c(plot_number = "character"))
data.table::fwrite(points, file.path(supp_tables, "Table_S01_sampling_points.csv"), bom = TRUE)
CopyPublicationFile(file.path(editorial_tables, "Table_SS01_data_traceability.csv"),
  "outputs/supplementary_data/Data_S12_data_traceability.csv")

# Mirror the six-row editorial Table S3B rather than the broader diagnostic
# table retained in the analytical outputs. The original two-stage bootstrap
# is distinct from the alternative variable-composition sensitivity bootstrap.
traits_dir <- file.path("outputs/work/analysis", "03_vocal_traits_and_ct90", "ct90_raven_traits")
audit_dir <- file.path("outputs/work/analysis", "03_vocal_traits_and_ct90", "ct90_sensitivity")
coefficients <- data.table::fread(file.path(traits_dir, "ct90_four_trait_model_coefficients.csv"))
note <- coefficients[predictor == "note_rate_hz"]
primary <- note[model == "All CT90-estimable species"]
three <- note[model == "Three-recording sensitivity"]
two_stage <- data.table::fread(file.path(traits_dir, "ct90_two_stage_stratified_bootstrap_coefficient_summary.csv"))[predictor == "note_rate_hz"]
two_stage_sizes <- data.table::fread(file.path(traits_dir, "ct90_two_stage_stratified_bootstrap_replicate_summary.csv"))[model_fitted == TRUE, n_species]
checks <- data.table::fread(file.path(audit_dir, "Table_S05_note_rate_sensitivity.csv"))
weighted <- checks[scenario == "Inverse-inclusion-weighted CT90"]
audio_cluster <- checks[scenario == "Source-file cluster bootstrap"]
day_cluster <- checks[scenario == "Source-point x date cluster bootstrap"]
if (any(c(nrow(primary), nrow(three), nrow(two_stage), nrow(weighted), nrow(audio_cluster), nrow(day_cluster)) != 1L)) {
  stop("Unable to identify the six unique Table S3B scenarios.")
}
FormatInterval <- function(estimate, lower, upper) {
  return(sprintf("%.3f [%.3f to %.3f]", estimate, lower, upper))
}
FormatSampleSize <- function(x) {
  return(sprintf("median %d [%d–%d]", round(x$n_species), round(x$n_species_min), round(x$n_species_max)))
}
table_s3b <- data.frame(
  Analysis = c("Primary model", "Three-recording sensitivity", "Inverse-inclusion-weighted CT90", "Two-stage stratified bootstrap", "Source-file cluster bootstrap", "Source-point x date cluster bootstrap"),
  `Question addressed` = c(
    "What is the estimated association between note rate and CT90 under the prespecified primary model?",
    "Does the association persist when analyses are restricted to species represented by three reference recordings?",
    "Does the association persist when CT90 calibration accounts for unequal detection-sampling fractions across species-specific confidence strata?",
    "Does the association persist after propagating uncertainty from record-level validation through CT90 calibration into the trait model?",
    "Does the association persist when dependence among detections from the same source audio file is retained during resampling?",
    "Does the association persist under a more conservative spatial-temporal clustering of validated detections?"
  ),
  `Species included` = c(
    as.character(primary$n_species), as.character(three$n_species), as.character(weighted$n_species),
    sprintf("median %d [%d–%d]", median(two_stage_sizes), round(quantile(two_stage_sizes, .025)), round(quantile(two_stage_sizes, .975))),
    FormatSampleSize(audio_cluster), FormatSampleSize(day_cluster)
  ),
  `Beta (95% interval)` = c(
    FormatInterval(primary$estimate, primary$lower_95, primary$upper_95),
    FormatInterval(three$estimate, three$lower_95, three$upper_95),
    FormatInterval(weighted$estimate, weighted$lower, weighted$upper),
    FormatInterval(two_stage$median_estimate, two_stage$ci_lower, two_stage$ci_upper),
    FormatInterval(audio_cluster$estimate, audio_cluster$lower, audio_cluster$upper),
    FormatInterval(day_cluster$estimate, day_cluster$lower, day_cluster$upper)
  ),
  `Interval basis` = c(rep("Wald", 3), rep("Bootstrap percentile", 3)),
  `Evidence for negative association` = c(
    sprintf("FDR-adjusted p = %.3f", primary$p_value_fdr),
    sprintf("FDR-adjusted p = %.3f", three$p_value_fdr), sprintf("FDR-adjusted p = %.3f", weighted$robustness_value),
    sprintf("%.1f%% negative", 100 * two_stage$probability_negative),
    sprintf("%.1f%% negative", 100 * audio_cluster$robustness_value), sprintf("%.1f%% negative", 100 * day_cluster$robustness_value)
  ),
  check.names = FALSE
)
data.table::fwrite(table_s3b, file.path(supp_tables, "Table_S03B_note_rate_robustness.csv"), bom = TRUE)

# Match the panel layout in the current supplementary Word document, while
# keeping the uncombined, full-precision source tables under tables/.
panel_a <- data.table::fread(file.path(editorial_tables, "Table_SS04a_no_TP_reference_sensitivity.csv"), check.names = FALSE)
panel_a[, `Predicted taxa; choice sets; FP-TC events` := sprintf(
  "%s; %s; %s",
  `Predicted taxa represented`, `Choice sets`, `Validated FP-TC events`
)]
panel_a <- panel_a[, c(1L, 11L, 5L, 6L, 7L, 8L, 9L, 10L), with = FALSE]
data.table::fwrite(panel_a, file.path(supp_tables, "Table_S04B_no_TP_sensitivity.csv"), bom = TRUE)
panel_b <- data.table::fread(file.path(editorial_tables, "Table_SS04b_local_candidate_pool_sensitivity.csv"))
pool_order <- c("Original local confirmation", "Independently supported corrected taxon", "TP-confirmed alternatives")
if (!setequal(panel_b[[1]], pool_order)) stop("Unexpected local candidate pool labels.")
panel_b <- panel_b[match(pool_order, panel_b[[1]])]
panel_b[["Mean pool size"]] <- round(as.numeric(panel_b[["Mean pool size"]]), 1)
data.table::fwrite(panel_b, file.path(supp_tables, "Table_S04A_local_pool_sensitivity.csv"), bom = TRUE)

# Windows locales without UTF-8 support can turn Unicode characters into
# literal <U+XXXX> placeholders while R builds labels. Restore their UTF-8
# byte sequences in the exported CSVs without altering numeric results or BOMs.
for (csv_path in list.files(supp_tables, pattern = "\\.csv$", full.names = TRUE)) {
  bytes <- readBin(csv_path, what = "raw", n = file.info(csv_path)$size)
  content <- rawToChar(bytes)
  matches <- unique(regmatches(content, gregexpr("<U\\+[0-9A-Fa-f]{4,6}>", content))[[1]])
  if (length(matches)) {
    for (placeholder in matches) {
      code_point <- strtoi(substring(placeholder, 4L, nchar(placeholder) - 1L), 16L)
      content <- gsub(placeholder, intToUtf8(code_point), content, fixed = TRUE, useBytes = TRUE)
    }
    connection <- file(csv_path, open = "wb")
    writeBin(charToRaw(content), connection)
    close(connection)
  }
}

manifest_path <- file.path(publication_root, "PUBLICATION_MANIFEST.csv")
# Do not inventory the manifest itself: including a file's own hash creates a
# self-referential checksum that necessarily changes whenever it is rewritten.
publication_files <- setdiff(
  list.files(publication_root, recursive = TRUE, full.names = TRUE),
  manifest_path
)
inventory <- data.frame(
  path = gsub("\\\\", "/", publication_files),
  bytes = file.info(publication_files)$size,
  md5 = unname(tools::md5sum(publication_files))
)
utils::write.csv(inventory, manifest_path, row.names = FALSE)
message("Manuscript-numbered publication assets written to ", publication_root)
}, envir = environment())
message("Final article and supplementary delivery folders regenerated; temporary workspace removed.")

  # Keep one canonical analytical result tree and the manuscript-numbered assets.
  dir.create("outputs/results", recursive = TRUE, showWarnings = FALSE)
  section_dirs <- list.dirs("outputs/work/analysis", recursive = FALSE, full.names = TRUE)
  for (section_dir in section_dirs) {
    if (!file.copy(section_dir, "outputs/results", recursive = TRUE, overwrite = TRUE)) stop("Could not retain results: ", section_dir)
  }
  writeLines(capture.output(sessionInfo()), "outputs/verification/session_info.txt")
  return(invisible(NULL))
}

SafeRemoveOutput <- function(path) {
  # Remove only a generated descendant of this project's outputs directory.
  if (!file.exists(path) && !dir.exists(path)) return(invisible(NULL))
  root <- normalizePath("outputs", winslash = "/", mustWork = TRUE)
  target <- normalizePath(path, winslash = "/", mustWork = TRUE)
  if (!startsWith(target, paste0(root, "/"))) stop("Unsafe output path: ", path)
  unlink(target, recursive = TRUE, force = TRUE)
  return(invisible(NULL))
}

RebuildPhylogeneticTrees <- function() {
  raw_archive <- file.path("data/03_phylogenetic", "birdtree_hackett_raw_1000.zip")
  if (!file.exists(raw_archive)) stop("The optional raw BirdTree archive is not bundled. Obtain it separately to use --rebuild-trees.")
  # Prune each raw BirdTree topology and verify its entire patristic matrix
  # against the corresponding archived primary and expanded tree.
  maps <- c(primary = "birdtree_taxon_coverage_audit.csv",
            expanded = "birdtree_union_191_direct_taxon_mapping.csv")
  archived_files <- c(primary = "birdtree_hackett_stage2_pruned_167_1000.tre",
                      expanded = "birdtree_hackett_union_191_direct_1000.tre")
  base <- "data/03_phylogenetic"
  tips <- lapply(maps, function(x) unique(data.table::fread(file.path(base, x))$tree_tip_label))
  stopifnot(identical(unname(lengths(tips)), c(167L, 191L)))
  archived <- lapply(archived_files, function(x) ape::read.tree(file.path(base, x)))
  stopifnot(all(lengths(archived) == 1000L))
  temporary <- tempfile("birdtree_")
  dir.create(temporary)
  on.exit(unlink(temporary, recursive = TRUE), add = TRUE)
  member <- "mnt/data/projects/birdphylo/Tree_sets/Stage2_full_data/CombinedTrees/AllBirdsHackett1.tre"
  extracted <- utils::unzip(raw_archive,
                            files = member, exdir = temporary)
  stopifnot(length(extracted) == 1L, file.exists(extracted))
  input <- file(extracted, "r")
  on.exit(close(input), add = TRUE, after = FALSE)
  out <- "outputs/derived_inputs/phylogenetic"
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  connections <- lapply(names(maps), function(x) file(file.path(out, paste0(x, ".tre")), "w"))
  on.exit(lapply(connections, close), add = TRUE, after = FALSE)
  audit <- vector("list", 2000L)
  for (i in seq_len(1000L)) {
    line <- readLines(input, n = 1L, warn = FALSE)
    if (length(line) != 1L) stop("Raw tree distribution ended at topology ", i)
    tree <- ape::read.tree(text = line)
    for (j in seq_along(tips)) {
      if (!all(tips[[j]] %in% tree$tip.label)) stop("Mapped taxon missing in topology ", i)
      pruned <- ape::keep.tip(tree, tips[[j]])
      current <- ape::cophenetic.phylo(pruned)[tips[[j]], tips[[j]]]
      reference <- ape::cophenetic.phylo(archived[[j]][[i]])[tips[[j]], tips[[j]]]
      difference <- max(abs(current - reference))
      if (!is.finite(difference) || difference > 1e-6) stop("Tree reconstruction differs: ", i)
      ape::write.tree(pruned, file = connections[[j]], append = TRUE)
      audit[[(i - 1L) * 2L + j]] <- data.frame(
        distribution = names(maps)[j], topology = i, tips = length(tips[[j]]),
        maximum_patristic_difference = difference)
    }
    if (i %% 100L == 0L) message("Verified raw phylogenies: ", i, "/1000")
  }
  data.table::fwrite(data.table::rbindlist(audit), "outputs/verification/tree_reconstruction.csv")
  return(invisible(NULL))
}

VerifyResults <- function() {
  # Expected values are transcribed from the supplied PDFs, with tolerances
  # set by their displayed precision. They never enter an estimated model.
  targets <- data.table::fread("docs/manuscript_targets.csv", na.strings = NULL)
  observed <- vapply(seq_len(nrow(targets)), function(i) {
    row <- targets[i]
    x <- data.table::fread(file.path("outputs/results", row$file))
    if (nzchar(row$filter)) {
      for (condition in strsplit(row$filter, "|", fixed = TRUE)[[1]]) {
        pair <- strsplit(condition, "=", fixed = TRUE)[[1]]
        if (length(pair) != 2L || !pair[1] %in% names(x)) stop("Invalid result filter: ", condition)
        x <- x[as.character(x[[pair[1]]]) == pair[2]]
      }
    }
    if (nrow(x) != 1L || !row$column %in% names(x)) stop("Result is not uniquely identified: ", row$claim)
    return(as.numeric(x[[row$column]]))
  }, numeric(1))
  targets[, `:=`(observed = observed,
                 absolute_difference = abs(observed - expected),
                 passed = is.finite(observed) & abs(observed - expected) <= tolerance)]
  data.table::fwrite(targets, "outputs/verification/manuscript_checks.csv")
  if (!all(targets$passed)) stop("Manuscript checks failed; see outputs/verification/manuscript_checks.csv")
  expected_tables <- c("Table_S01_sampling_points.csv", "Table_S02_species_calibration.csv",
    "Table_S03A_Raven_CT90_primary.csv", "Table_S03B_note_rate_robustness.csv",
    "Table_S04A_local_pool_sensitivity.csv", "Table_S04B_no_TP_sensitivity.csv",
    "Table_S05A_phylogenetic_sensitivity.csv", "Table_S05B_decoder_performance.csv")
  stopifnot(setequal(list.files("outputs/publication/tables/supplementary"), expected_tables))
  stopifnot(length(list.files("outputs/publication/figures/article", pattern = "[.]png$")) == 7L,
    length(list.files("outputs/publication/figures/supplementary", pattern = "[.]png$")) == 8L,
    length(list.files("outputs/publication/figures/supplementary/Figure_S02_calibration_curves", pattern = "[.](png|pdf)$")) == 14L)
  return(invisible(nrow(targets)))
}

RunWorkflow <- function(arguments) {
  # Keep warnings and status even when a run fails; never mark a partial run
  # successful. Expected calibration warnings are also summarized in the
  # species-specific model diagnostics generated by the analytical sections.
  if (length(setdiff(arguments, c("--check-inputs", "--rebuild-trees")))) stop("Unknown command-line argument.")
  if (!file.exists("data/INPUT_MANIFEST.csv")) stop("Run from the project root containing data/INPUT_MANIFEST.csv.")
  CheckDependencies()
  data.table::setDTthreads(1L)
  dir.create("outputs/verification", recursive = TRUE, showWarnings = FALSE)
  started <- Sys.time()
  warning_records <- list()
  succeeded <- FALSE
  on.exit({
    warnings <- if (length(warning_records)) data.table::rbindlist(warning_records) else
      data.table::data.table(message = character(), call = character())
    if (nrow(warnings)) warnings <- warnings[, list(occurrences = .N), by = c("message", "call")]
    data.table::fwrite(warnings, "outputs/verification/warnings.csv")
    data.table::fwrite(data.frame(
      status = if (succeeded) "completed" else "failed",
      mode = if ("--check-inputs" %in% arguments) "inputs_only" else "full_analysis",
      started_utc = format(started, tz = "UTC", usetz = TRUE),
      finished_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
      elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs")),
      warning_count = length(warning_records),
      analysis_md5 = unname(tools::md5sum("complete_analysis.R"))
    ), "outputs/verification/run_status.csv")
    writeLines(capture.output(sessionInfo()), "outputs/verification/session_info.txt")
  }, add = TRUE)
  withCallingHandlers({
    if ("--check-inputs" %in% arguments) {
      CheckInputs()
      PrepareInputs()
    } else {
      for (path in c("outputs/work", "outputs/results", "outputs/publication", "outputs/supplementary_data")) SafeRemoveOutput(path)
      RunAnalysis()
      VerifyResults()
    }
    if ("--rebuild-trees" %in% arguments) RebuildPhylogeneticTrees()
  }, warning = function(w) {
    warning_records[[length(warning_records) + 1L]] <<- data.frame(
      message = conditionMessage(w), call = paste(deparse(conditionCall(w)), collapse = " "))
    invokeRestart("muffleWarning")
  })
  succeeded <- TRUE
  if (!"--check-inputs" %in% arguments) SafeRemoveOutput("outputs/work")
  message("Completed ", if ("--check-inputs" %in% arguments) "input verification" else "full manuscript reproduction", ".")
  return(invisible(NULL))
}

RunWorkflow(commandArgs(trailingOnly = TRUE))
