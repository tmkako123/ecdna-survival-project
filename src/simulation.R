# Semi-synthetic Weibull proportional-hazards outcomes.
# These are deliberately assumed mechanisms, not estimates of real ecDNA biology.
# Covariates are held fixed. No observed survival times or event indicators are
# used to choose coefficients, covariate scaling, or the censoring distribution.

.sim_with_seed <- function(seed, expr) {
  if (length(seed) != 1L || !is.finite(seed) || seed < 0 ||
      seed > .Machine$integer.max || seed != as.integer(seed)) {
    stop("Simulation seed must be one nonnegative integer.")
  }
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(as.integer(seed))
  force(expr)
}

.sim_covariates <- function(data) {
  required <- c("age", "sex", "histology", "log_cn")
  missing <- setdiff(required, names(data))
  if (length(missing)) {
    stop("Missing simulation covariates: ", paste(missing, collapse = ", "))
  }
  if (!nrow(data)) stop("Simulation data must contain at least one row.")
  if (!is.numeric(data$age) || !is.numeric(data$log_cn) ||
      any(!is.finite(data$age)) || any(!is.finite(data$log_cn)) ||
      any(data$log_cn < 0)) {
    stop("Simulation age and nonnegative log_cn must be finite numeric values.")
  }
  sex <- tolower(trimws(as.character(data$sex)))
  histology <- as.character(data$histology)
  if (anyNA(sex) || any(!sex %in% c("female", "male"))) {
    stop("Simulation sex must be 'female' or 'male'.")
  }
  if (anyNA(histology) || any(!nzchar(histology))) {
    stop("Simulation histology must be nonmissing and nonempty.")
  }
  list(age = data$age, male = as.numeric(sex == "male"),
       histology = histology, log_cn = data$log_cn)
}

.sim_linear_predictor <- function(data, mechanism, spec) {
  mechanism <- match.arg(mechanism, c("null", "smooth", "context"))
  x <- .sim_covariates(data)
  if (any(!x$histology %in% names(spec$histology_log_hr))) {
    stop("Simulation prediction contains histology absent from the fixed specification.")
  }
  eta <- spec$age_log_hr * ((x$age - spec$age_mean) / spec$age_sd) +
    spec$male_log_hr * x$male + unname(spec$histology_log_hr[x$histology])
  # Scale without centering: log_cn == 0 means no ecDNA contribution.
  z_cn <- x$log_cn / spec$log_cn_sd
  if (mechanism == "smooth") eta <- eta + spec$smooth_log_hr * z_cn
  if (mechanism == "context") {
    eta <- eta + spec$context_log_hr * z_cn *
      as.numeric(x$histology == spec$context_histology)
  }
  if (any(!is.finite(eta))) stop("Nonfinite simulated log-hazard.")
  eta
}

.sim_weibull_time <- function(uniform, eta, spec) {
  # S(t | x) = exp[-(t / scale)^shape * exp(eta)].
  value <- exp(log(spec$scale) +
                 (log(-log(pmax(uniform, .Machine$double.xmin))) - eta) /
                 spec$shape)
  if (any(!is.finite(value)) || any(value <= 0)) {
    stop("The configured simulation produced invalid event times.")
  }
  value
}

build_simulation_spec <- function(data, cfg = list()) {
  x <- .sim_covariates(data)
  if (nrow(data) < 3L) stop("At least three rows are needed to define a simulation.")
  defaults <- list(
    shape = 1.3, scale = 1000, target_censoring = 0.37,
    age_log_hr = 0.35, male_log_hr = 0.15,
    smooth_log_hr = log(1.6), context_log_hr = log(2),
    context_histology = "Skin-Melanoma", calibration_n = 50000L,
    calibration_seed = 76231L
  )
  settings <- cfg$simulation
  if (is.null(settings)) settings <- list()
  for (key in intersect(names(settings), names(defaults))) {
    defaults[[key]] <- settings[[key]]
  }
  spec <- defaults
  finite_keys <- c("shape", "scale", "target_censoring", "age_log_hr",
                   "male_log_hr", "smooth_log_hr", "context_log_hr")
  valid <- vapply(spec[finite_keys], function(z) {
    is.numeric(z) && length(z) == 1L && is.finite(z)
  }, logical(1))
  if (!all(valid) || spec$shape <= 0 || spec$scale <= 0 ||
      spec$target_censoring <= 0 || spec$target_censoring >= 1) {
    stop("Invalid simulation parameters: positive shape/scale and censoring in (0,1) required.")
  }
  if (length(spec$calibration_n) != 1L || !is.finite(spec$calibration_n) ||
      spec$calibration_n < 1000 ||
      spec$calibration_n != as.integer(spec$calibration_n)) {
    stop("calibration_n must be an integer of at least 1000.")
  }
  histologies <- sort(unique(x$histology))
  if (length(spec$context_histology) != 1L ||
      !spec$context_histology %in% histologies) {
    stop("Configured context_histology must occur in the covariate cohort.")
  }
  spec$age_mean <- mean(x$age)
  spec$age_sd <- stats::sd(x$age)
  spec$log_cn_sd <- stats::sd(x$log_cn)
  if (!is.finite(spec$age_sd) || spec$age_sd <= 0 ||
      !is.finite(spec$log_cn_sd) || spec$log_cn_sd <= 0) {
    stop("Simulation requires nonconstant age and log_cn covariates.")
  }
  # A fixed, explicitly artificial cancer-type effect spanning log-HR -0.6 to
  # +0.6. Alphabetical assignment makes this reproducible without real outcomes.
  offsets <- if (length(histologies) == 1L) 0 else
    seq(-0.6, 0.6, length.out = length(histologies))
  spec$histology_log_hr <- stats::setNames(offsets, histologies)
  if (!is.null(settings$histology_log_hr)) {
    supplied <- settings$histology_log_hr
    if (!is.numeric(supplied) || is.null(names(supplied)) ||
        anyDuplicated(names(supplied)) ||
        !setequal(names(supplied), histologies) || any(!is.finite(supplied))) {
      stop("histology_log_hr must be a finite named value for every observed histology.")
    }
    spec$histology_log_hr <- supplied[histologies]
  }
  spec$n_covariates <- nrow(data)
  spec$cn_scaling <- "log_cn / cohort SD; not centered"
  spec$time_units <- "synthetic time units; not validated clinical days"
  spec$censoring_definition <- paste(
    "C ~ Exponential(rate), independent of X and T; fixed rate per mechanism",
    "calibrated once in an independent Monte Carlo population."
  )

  # This pilot is generated separately from every analysis replicate. Its rate
  # is frozen before any replicate outcomes are drawn; observed replicate T is
  # never used to tune censoring. The target is approximate for the true mixture.
  calibration <- .sim_with_seed(spec$calibration_seed, {
    list(index = sample.int(nrow(data), spec$calibration_n, replace = TRUE),
         uniform = stats::runif(spec$calibration_n))
  })
  pilot <- data[calibration$index, , drop = FALSE]
  mechanisms <- c("null", "smooth", "context")
  diagnostics <- vector("list", length(mechanisms))
  spec$censoring_rates <- stats::setNames(numeric(length(mechanisms)), mechanisms)
  for (i in seq_along(mechanisms)) {
    mechanism <- mechanisms[[i]]
    eta <- .sim_linear_predictor(pilot, mechanism, spec)
    event_time <- .sim_weibull_time(calibration$uniform, eta, spec)
    objective <- function(rate) {
      mean(-expm1(-rate * event_time)) - spec$target_censoring
    }
    upper <- 1 / spec$scale
    while (objective(upper) < 0) {
      upper <- 2 * upper
      if (!is.finite(upper)) stop("Failed to bracket the censoring rate.")
    }
    rate <- stats::uniroot(objective, c(0, upper),
                           tol = max(1e-14, upper * 1e-10))$root
    probability <- -expm1(-rate * event_time)
    spec$censoring_rates[[mechanism]] <- rate
    diagnostics[[i]] <- data.frame(
      mechanism = mechanism, censoring_rate = rate,
      target_censoring = spec$target_censoring,
      pilot_expected_censoring = mean(probability),
      pilot_mc_se_at_fixed_rate = stats::sd(probability) / sqrt(length(probability)),
      calibration_n = length(probability),
      calibration_seed = spec$calibration_seed,
      stringsAsFactors = FALSE
    )
  }
  spec$calibration <- do.call(rbind, diagnostics)
  class(spec) <- c("rsf_simulation_spec", "list")
  spec
}

true_survival <- function(data, times, mechanism, spec) {
  if (!is.numeric(times) || !length(times) || any(!is.finite(times)) ||
      any(times < 0)) {
    stop("Survival evaluation times must be finite and nonnegative.")
  }
  eta <- .sim_linear_predictor(data, mechanism, spec)
  # Always return n x length(times), including when n or length(times) is one.
  survival <- exp(-outer(exp(eta), (times / spec$scale)^spec$shape, "*"))
  dimnames(survival) <- list(NULL, as.character(times))
  survival
}

simulate_survival <- function(data, mechanism, spec, seed) {
  mechanism <- match.arg(mechanism, c("null", "smooth", "context"))
  eta <- .sim_linear_predictor(data, mechanism, spec)
  rate <- spec$censoring_rates[[mechanism]]
  if (length(rate) != 1L || !is.finite(rate) || rate <= 0) {
    stop("A positive, pre-calibrated censoring rate is required.")
  }
  draws <- .sim_with_seed(seed, {
    # The same seed across mechanisms supplies paired latent event/censoring
    # uniforms. Distinct replicate seeds produce independent outcome draws.
    u_event <- stats::runif(nrow(data))
    u_censor <- stats::runif(nrow(data))
    list(event = .sim_weibull_time(u_event, eta, spec),
         censor = -log(pmax(u_censor, .Machine$double.xmin)) / rate)
  })
  result <- data
  result$time <- pmin(draws$event, draws$censor)
  result$event <- as.integer(draws$event <= draws$censor)
  # Audit-only truth columns must never be included in a model predictor list.
  result$true_event_time <- draws$event
  result$censoring_time <- draws$censor
  diagnostics <- list(
    mechanism = mechanism, seed = as.integer(seed), n = nrow(data),
    events = sum(result$event), censored = sum(result$event == 0L),
    realized_censoring = mean(result$event == 0L),
    target_censoring = spec$target_censoring, censoring_rate = rate,
    context_histology = spec$context_histology
  )
  list(data = result, diagnostics = diagnostics)
}
