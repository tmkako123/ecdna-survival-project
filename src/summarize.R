# Reproducible descriptive summaries and scientific figures.
# Outer folds are not independent cohorts: no fold-wise significance test is used.

.summary_write <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, path, row.names = FALSE, na = "")
}

.summary_group <- function(data, keys, metrics) {
  if (!nrow(data)) return(data.frame())
  groups <- split(seq_len(nrow(data)), interaction(data[keys], drop = TRUE, lex.order = TRUE))
  result <- lapply(groups, function(i) {
    x <- data[i, , drop = FALSE]
    out <- x[1, keys, drop = FALSE]
    out$n_rows <- nrow(x)
    for (metric in intersect(metrics, names(x))) {
      values <- as.numeric(x[[metric]])
      values <- values[is.finite(values)]
      out[[paste0("mean_", metric)]] <- if (length(values)) mean(values) else NA_real_
      out[[paste0("n_valid_", metric)]] <- length(values)
      out[[paste0("min_", metric)]] <- if (length(values)) min(values) else NA_real_
      out[[paste0("max_", metric)]] <- if (length(values)) max(values) else NA_real_
    }
    out
  })
  result <- do.call(rbind, result)
  rownames(result) <- NULL
  result
}

.summary_pareto <- function(cost, error) {
  good <- is.finite(cost) & is.finite(error)
  out <- rep(FALSE, length(cost))
  for (i in which(good)) {
    dominated <- good & cost <= cost[i] & error <= error[i] &
      (cost < cost[i] | error < error[i])
    out[i] <- !any(dominated)
  }
  out
}

.summary_simulation_contrasts <- function(sim, out, mode) {
  required <- c("mechanism", "replicate", "feature_set", "nodesize", "mtry", "nsplit", "oracle_ise")
  status_path <- file.path(out, "simulation_parameter_contrast_status.csv")
  skip <- function(reason) {
    .summary_write(data.frame(status = "not_run", reason = reason,
                              mode = mode, stringsAsFactors = FALSE), status_path)
    invisible(FALSE)
  }
  if (!all(required %in% names(sim))) return(skip("Required simulation columns are missing."))
  x <- sim[sim$feature_set == "clinical_ecdna", , drop = FALSE]
  if (!setequal(unique(x$mechanism), c("null", "smooth", "context"))) {
    return(skip("All three prespecified mechanisms are required for the 15-test contrast family."))
  }
  expected <- expand.grid(nodesize = c(5, 20, 60), mtry = c(1, 2, 4), nsplit = c(1, 10))
  key <- function(d) paste(d$nodesize, d$mtry, d$nsplit, sep = ":")
  expected_key <- key(expected)
  groups <- split(x, interaction(x[c("mechanism", "replicate")], drop = TRUE))
  complete <- vapply(groups, function(d) {
    nrow(d) == 18L && !anyDuplicated(key(d)) && setequal(key(d), expected_key) &&
      all(is.finite(d$oracle_ise))
  }, logical(1))
  if (!length(groups) || !all(complete)) {
    return(skip("Incomplete full factorial: every mechanism-replicate requires all 18 configurations with finite oracle error. Reduced smoke grids are not tested."))
  }
  definitions <- data.frame(
    parameter = c("nodesize", "nodesize", "mtry", "mtry", "nsplit"),
    first = c(5, 20, 1, 2, 10), reference = c(60, 60, 4, 4, 1),
    stringsAsFactors = FALSE
  )
  paired <- list()
  for (d in groups) {
    for (j in seq_len(nrow(definitions))) {
      def <- definitions[j, ]
      first <- mean(d$oracle_ise[d[[def$parameter]] == def$first])
      reference <- mean(d$oracle_ise[d[[def$parameter]] == def$reference])
      paired[[length(paired) + 1L]] <- data.frame(
        mechanism = d$mechanism[1], replicate = d$replicate[1],
        parameter = def$parameter,
        contrast = paste0(def$parameter, "_", def$first, "_minus_", def$reference),
        first_level_mean_oracle_ise = first, reference_level_mean_oracle_ise = reference,
        difference_oracle_ise = first - reference, stringsAsFactors = FALSE
      )
    }
  }
  paired <- do.call(rbind, paired)
  groups <- split(paired, interaction(paired[c("mechanism", "contrast")], drop = TRUE))
  summaries <- lapply(groups, function(d) {
    values <- d$difference_oracle_ise
    n <- length(values)
    sd_value <- if (n >= 2L) stats::sd(values) else NA_real_
    se <- if (is.finite(sd_value)) sd_value / sqrt(n) else NA_real_
    inference_ok <- n >= 3L && is.finite(se) && se > 0
    half_width <- if (inference_ok) stats::qt(0.975, df = n - 1L) * se else NA_real_
    p_value <- if (inference_ok) 2 * stats::pt(-abs(mean(values) / se), df = n - 1L) else NA_real_
    data.frame(
      mechanism = d$mechanism[1], parameter = d$parameter[1], contrast = d$contrast[1],
      n_independent_outcome_replicates = n,
      mean_difference_oracle_ise = mean(values), sd_difference = sd_value,
      ci95_lower = mean(values) - half_width, ci95_upper = mean(values) + half_width,
      p_value = p_value,
      inference_status = if (inference_ok) "paired_t_descriptive_simulation" else if (n < 3L) "insufficient_replicates" else "zero_variance_no_t_test",
      stringsAsFactors = FALSE
    )
  })
  summaries <- do.call(rbind, summaries)
  rownames(summaries) <- NULL
  summaries$p_holm_15 <- NA_real_
  valid <- is.finite(summaries$p_value)
  if (any(valid)) summaries$p_holm_15[valid] <- stats::p.adjust(summaries$p_value[valid], method = "holm", n = 15L)
  summaries$interpretation <- "First minus reference; negative favors first. CI is unadjusted; p-values use a 15-contrast Holm family. Inference is conditional on fixed covariates and synthetic mechanisms."
  summaries$run_mode <- mode
  .summary_write(paired, file.path(out, "simulation_parameter_contrast_replicates.csv"))
  .summary_write(summaries, file.path(out, "simulation_parameter_contrasts.csv"))
  .summary_write(data.frame(status = "complete", reason = "All 18 configurations were available per mechanism-replicate; t inference requires at least three nonconstant replicate contrasts.",
                            mode = mode, stringsAsFactors = FALSE), status_path)
  invisible(TRUE)
}

summarize_run <- function(root, out, mode) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required for figures.")
  fig_dir <- file.path(root, "figures", basename(normalizePath(out, mustWork = FALSE)))
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  is_smoke <- grepl("smoke", mode, ignore.case = TRUE)
  prefix <- if (is_smoke) "SMOKE TEST | " else ""
  subtitle <- if (is_smoke) "Pipeline validation only; reduced grid and small forest are not scientific findings." else
    "Prespecified configurations; summaries are descriptive unless explicitly labeled simulation contrasts."
  theme <- ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(face = "bold", size = 15),
                   plot.subtitle = ggplot2::element_text(size = 10, colour = "#555555"),
                   strip.text = ggplot2::element_text(face = "bold"),
                   legend.position = "bottom", plot.background = ggplot2::element_rect(fill = "white", colour = NA))
  save_plot <- function(plot, name, height = 7) {
    ggplot2::ggsave(file.path(fig_dir, name), plot = plot, width = 11, height = height,
                    units = "in", dpi = 180, bg = "white")
  }
  read_optional <- function(name) {
    path <- file.path(out, name)
    if (!file.exists(path)) return(NULL)
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  }
  status <- list()
  record <- function(artifact, state, reason = "") {
    status[[length(status) + 1L]] <<- data.frame(artifact = artifact, status = state,
                                               reason = reason, run_mode = mode, stringsAsFactors = FALSE)
  }

  outer <- read_optional("real_outer_metrics.csv")
  if (!is.null(outer) && nrow(outer) && all(c("feature_set", "outer_fold", "uno_c", "ibs") %in% names(outer))) {
    outer_summary <- .summary_group(outer, "feature_set", c("uno_c", "ibs", "fit_seconds", "optimism_gap", "tau", "n_test", "n_events"))
    outer_summary$interpretation <- "Unweighted mean across outer folds; folds are not independent cohorts. IBS uses recorded fold-specific training-derived horizons."
    outer_summary$run_mode <- mode
    .summary_write(outer_summary, file.path(out, "real_outer_descriptive_summary.csv"))
    clinical <- outer[outer$feature_set == "clinical", , drop = FALSE]
    full <- outer[outer$feature_set == "clinical_ecdna", , drop = FALSE]
    if (nrow(clinical) && nrow(full)) {
      if (anyDuplicated(clinical$outer_fold) || anyDuplicated(full$outer_fold)) {
        stop("Outer metrics contain duplicated feature-set/fold records; cannot form unique paired comparisons.")
      }
      paired <- merge(clinical, full, by = "outer_fold", suffixes = c("_clinical", "_ecdna"), all = FALSE)
      paired$delta_uno_c <- paired$uno_c_ecdna - paired$uno_c_clinical
      paired$delta_ibs <- paired$ibs_ecdna - paired$ibs_clinical
      if (all(c("tau_clinical", "tau_ecdna") %in% names(paired))) {
        if (any(abs(paired$tau_clinical - paired$tau_ecdna) > 1e-8)) stop("Paired models used different evaluation horizons.")
      }
      paired$run_mode <- mode
      .summary_write(paired, file.path(out, "real_outer_paired_differences.csv"))
      overview <- data.frame(
        n_paired_folds = nrow(paired),
        mean_delta_uno_c = if (any(is.finite(paired$delta_uno_c))) mean(paired$delta_uno_c[is.finite(paired$delta_uno_c)]) else NA_real_,
        mean_delta_ibs = if (any(is.finite(paired$delta_ibs))) mean(paired$delta_ibs[is.finite(paired$delta_ibs)]) else NA_real_,
        valid_c_pairs = sum(is.finite(paired$delta_uno_c)),
        valid_ibs_pairs = sum(is.finite(paired$delta_ibs)),
        interpretation = "ecDNA model minus clinical model: positive C and negative IBS favor ecDNA. Descriptive paired outer-fold comparison; no fold-wise significance test.",
        run_mode = mode, stringsAsFactors = FALSE
      )
      .summary_write(overview, file.path(out, "real_outer_paired_summary.csv"))
    }
    record("real_outer_summaries", "complete")
  } else record("real_outer_summaries", "not_run", "No usable real_outer_metrics.csv was present.")

  inner <- read_optional("real_inner_scores.csv")
  if (!is.null(inner) && nrow(inner) && all(c("feature_set", "nodesize", "mtry", "nsplit", "uno_c") %in% names(inner))) {
    tab <- .summary_group(inner, c("feature_set", "nodesize", "mtry", "nsplit"), c("uno_c", "ibs", "fit_seconds"))
    tab$run_mode <- mode
    .summary_write(tab, file.path(out, "figure01_inner_parameter_source.csv"))
    line_key <- paste(tab$feature_set, tab$nsplit, tab$nodesize, sep = ":")
    line_tab <- tab[duplicated(line_key) | duplicated(line_key, fromLast = TRUE), , drop = FALSE]
    plot <- ggplot2::ggplot(tab, ggplot2::aes(x = factor(mtry), y = mean_uno_c,
                                             colour = factor(nodesize), group = factor(nodesize))) +
      ggplot2::geom_line(data = line_tab, linewidth = 0.65, na.rm = TRUE) +
      ggplot2::geom_point(size = 2.7, na.rm = TRUE) +
      ggplot2::facet_grid(feature_set ~ nsplit, labeller = ggplot2::label_both) +
      ggplot2::scale_colour_manual(values = c("5" = "#22577A", "20" = "#238A8D", "60" = "#B16C26")) +
      ggplot2::labs(title = paste0(prefix, "RSF settings and inner-fold discrimination"),
                    subtitle = subtitle, x = "Candidate predictors per split (mtry)",
                    y = "Mean inner-fold Uno C-index", colour = "Minimum node size",
                    caption = "Inner validation performance describes tuning behavior, not unbiased final performance; no fold-wise confidence intervals are shown.") + theme
    save_plot(plot, "01_inner_parameter_effects.png")
    record("figure01_inner_parameter_effects", "complete")
  } else record("figure01_inner_parameter_effects", "not_run", "No usable real_inner_scores.csv was present.")

  sim <- read_optional("simulation_metrics.csv")
  sim_required <- c("mechanism", "replicate", "feature_set", "nodesize", "mtry", "nsplit", "oracle_ise", "fit_seconds")
  if (!is.null(sim) && nrow(sim) && all(sim_required %in% names(sim))) {
    full <- sim[sim$feature_set == "clinical_ecdna", , drop = FALSE]
    all_summary <- .summary_group(sim, c("mechanism", "feature_set", "nodesize", "mtry", "nsplit"),
                                  c("uno_c", "ibs", "oracle_ise", "fit_seconds"))
    all_summary$run_mode <- mode
    .summary_write(all_summary, file.path(out, "simulation_configuration_summary.csv"))
    if (nrow(full)) {
      tab <- .summary_group(full, c("mechanism", "nodesize", "mtry", "nsplit"), c("oracle_ise", "fit_seconds", "uno_c", "ibs"))
      tab$run_mode <- mode
      .summary_write(tab, file.path(out, "figure02_simulation_signal_source.csv"))
      plot <- ggplot2::ggplot(tab, ggplot2::aes(x = factor(mtry), y = factor(nodesize), fill = mean_oracle_ise)) +
        ggplot2::geom_tile(colour = "white", linewidth = 0.6) +
        ggplot2::facet_grid(mechanism ~ nsplit, labeller = ggplot2::label_both) +
        ggplot2::scale_fill_viridis_c(option = "C", direction = -1, na.value = "#D9D9D9",
          labels = function(x) sprintf("%.3f", x),
          guide = ggplot2::guide_colourbar(barwidth = grid::unit(6, "cm"),
            barheight = grid::unit(0.35, "cm"), title.position = "top")) +
        ggplot2::labs(title = paste0(prefix, "Recovery of known synthetic survival curves"),
                      subtitle = subtitle, x = "Candidate predictors per split (mtry)",
                      y = "Minimum node size", fill = "Mean oracle\nerror",
                      caption = "Oracle error is time-integrated squared survival-probability error against the known generating mechanism; lower is better.") + theme
      save_plot(plot, "02_simulation_signal_recovery.png", height = 8)
      record("figure02_simulation_signal_recovery", "complete")

      tab$is_pareto <- FALSE
      for (mechanism in unique(tab$mechanism)) {
        index <- which(tab$mechanism == mechanism)
        tab$is_pareto[index] <- .summary_pareto(tab$mean_fit_seconds[index], tab$mean_oracle_ise[index])
      }
      tab$interpretation <- "Empirical lower-error/lower-runtime frontier within mechanism; not independently validated optimization and not real-data model selection."
      .summary_write(tab, file.path(out, "figure03_accuracy_runtime_source.csv"))
      .summary_write(tab[tab$is_pareto, , drop = FALSE], file.path(out, "simulation_pareto_frontier.csv"))
      frontier <- tab[tab$is_pareto, , drop = FALSE]
      frontier <- frontier[order(frontier$mechanism, frontier$mean_fit_seconds), , drop = FALSE]
      line_frontier <- frontier[duplicated(frontier$mechanism) |
                                  duplicated(frontier$mechanism, fromLast = TRUE), , drop = FALSE]
      plot <- ggplot2::ggplot(tab, ggplot2::aes(x = mean_fit_seconds, y = mean_oracle_ise,
                                               colour = factor(nodesize), shape = factor(mtry))) +
        ggplot2::geom_point(size = 2.8, alpha = 0.9, na.rm = TRUE) +
        ggplot2::geom_line(data = line_frontier,
                           mapping = ggplot2::aes(x = mean_fit_seconds, y = mean_oracle_ise, group = mechanism),
                           inherit.aes = FALSE, colour = "#333333", linewidth = 0.6, linetype = "dashed", na.rm = TRUE) +
        ggplot2::facet_wrap(~ mechanism, scales = "free") +
        ggplot2::scale_colour_manual(values = c("5" = "#22577A", "20" = "#238A8D", "60" = "#B16C26")) +
        ggplot2::labs(title = paste0(prefix, "Prediction accuracy and computational cost"),
                      subtitle = subtitle, x = "Mean forest fit time (seconds)",
                      y = "Mean oracle survival error (lower is better)",
                      colour = "Minimum node size", shape = "mtry",
                      caption = "Each point is one configuration averaged over outcome realizations. Dashed lines show the empirical Pareto frontier within each mechanism.") + theme
      save_plot(plot, "03_accuracy_runtime_tradeoff.png", height = 5.5)
      record("figure03_accuracy_runtime_tradeoff", "complete")
    }
    contrasts_done <- .summary_simulation_contrasts(sim, out, mode)
    record("simulation_parameter_contrasts", if (contrasts_done) "complete" else "not_run",
           if (contrasts_done) "" else "See simulation_parameter_contrast_status.csv.")
  } else record("simulation_summaries", "not_run", "No usable simulation_metrics.csv was present.")
  .summary_write(do.call(rbind, status), file.path(out, "summary_artifact_status.csv"))
  invisible(list(figures = fig_dir, status = do.call(rbind, status)))
}
