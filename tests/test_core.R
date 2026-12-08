# Structural tests plus a deliberately small forest. No performance claims.
# Source config/analysis_config.R, src/core.R and src/metrics.R first.
run_core_tests <- function(project_root, cfg) {
  x <- utils::read.csv(file.path(project_root, "data/processed/analysis_cohort.csv"),
                        stringsAsFactors = FALSE)
  x$sex <- factor(x$sex, levels = c("female", "male"))
  x$histology <- factor(x$histology)
  f1 <- make_folds(x, 5L, 8071L)
  f2 <- make_folds(x, 5L, 8071L)
  f3 <- make_folds(x, 5L, 8072L)
  stopifnot(identical(f1, f2), !identical(f1, f3),
            length(f1) == nrow(x), all(f1 %in% seq_len(5L)),
            max(tabulate(f1, 5L)) - min(tabulate(f1, 5L)) <= 1L)
  strata <- interaction(x$histology, x$event, drop = TRUE)
  for (s in levels(strata)) {
    counts <- tabulate(f1[strata == s], 5L)
    stopifnot(max(counts) - min(counts) <= 1L)
  }
  for (fold in seq_len(5L)) {
    train_ids <- x$id[f1 != fold]
    test_ids <- x$id[f1 == fold]
    stopifnot(!length(intersect(train_ids, test_ids)),
              setequal(c(train_ids, test_ids), x$id),
              sum(x$event[f1 == fold]) > 0L,
              sum(x$event[f1 != fold]) > 0L,
              setequal(unique(x$histology[f1 != fold]), levels(x$histology)))
    inner <- make_folds(x[f1 != fold, ], 3L, 8071L + fold)
    stopifnot(length(inner) == length(train_ids), all(inner %in% 1:3))
  }

  for (p in c(3L, 4L)) {
    g <- parameter_grid(p, cfg)
    stopifnot(nrow(g) == 18L, !anyDuplicated(g$config_id),
              !anyDuplicated(g[, c("nodesize", "mtry", "nsplit")]),
              setequal(g$mtry, c(1L, 2L, p)),
              all(g$mtry >= 1L & g$mtry <= p),
              setequal(g$nodesize, c(5L, 20L, 60L)),
              setequal(g$nsplit, c(1L, 10L)))
  }
  survival <- rbind(c(.9, .7, .4), c(.8, .6, .2))
  aligned <- step_survival(survival, c(2, 5, 9), c(0, 1, 2, 4, 5, 9, 10))
  expected <- rbind(c(1, 1, .9, .9, .7, .4, .4),
                    c(1, 1, .8, .8, .6, .2, .2))
  stopifnot(isTRUE(all.equal(aligned, expected)),
            isTRUE(all.equal(step_survival(survival[1, , drop = FALSE],
                                            c(2, 5, 9), c(0, 2, 5)),
                             matrix(c(1, .9, .7), nrow = 1L))))

  # Keep all histology categories represented while using a held-out outer fold.
  train <- x[f1 != 1L, , drop = FALSE]
  test <- x[f1 == 1L, , drop = FALSE]
  small_cfg <- cfg
  small_cfg$forest$ntree <- 30L
  small_cfg$forest$threads <- 1L
  params <- list(nodesize = 20L, mtry = 2L, nsplit = 1L)
  fit <- fit_rsf(train, cfg$feature_sets$clinical_ecdna, params, small_cfg, 9171L)
  stopifnot(fit$model$n == nrow(train), fit$model$ntree == 30L,
            length(fit$seconds) == 1L, is.finite(fit$seconds), fit$seconds >= 0,
            setequal(fit$predictors, c("age", "sex", "histology", "log_cn")),
            !any(c("id", "time", "event", "raw_cn", "endpoint_discordant") %in%
                 fit$model$xvar.names))
  grid <- make_eval_grid(train, cfg)
  pred <- predict_rsf(fit, test, grid$times)
  stopifnot(length(pred$risk) == nrow(test),
            identical(dim(pred$survival), c(nrow(test), length(grid$times))),
            all(is.finite(pred$risk)), all(pred$survival[, 1L] == 1),
            all(is.finite(pred$survival)),
            all(pred$survival >= 0 & pred$survival <= 1))

  # Outcomes/identifiers are deliberately corrupted and then removed entirely.
  # Predictions must depend only on the declared predictor fields.
  changed <- test
  changed$time <- rev(test$time) * 3 + 2
  changed$event <- 1L - test$event
  changed$id <- paste0("test_", seq_len(nrow(test)))
  p_changed <- predict_rsf(fit, changed, grid$times)
  p_predictors <- predict_rsf(fit, test[, fit$predictors, drop = FALSE], grid$times)
  stopifnot(isTRUE(all.equal(pred$risk, p_changed$risk, tolerance = 1e-12)),
            isTRUE(all.equal(pred$survival, p_changed$survival, tolerance = 1e-12)),
            isTRUE(all.equal(pred$risk, p_predictors$risk, tolerance = 1e-12)),
            isTRUE(all.equal(pred$survival, p_predictors$survival, tolerance = 1e-12)))
  evaluated <- measure_fit(fit, train, test, grid, cfg)
  stopifnot(is.finite(evaluated$metrics$uno_c),
            evaluated$metrics$uno_c >= 0 && evaluated$metrics$uno_c <= 1,
            is.finite(evaluated$metrics$ibs),
            evaluated$metrics$comparable_pairs > 0L)
  message("Core unit tests passed (folds, grid, step curves, tiny forest, outcome isolation).")
  invisible(TRUE)
}
