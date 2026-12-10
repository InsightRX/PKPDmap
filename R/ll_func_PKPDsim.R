#' Likelihood function for MAP optimization using PKPDsim
#' 
#' @inheritParams get_map_estimates
#' @param sim_object design (event-table) obtained from PKPDsim to be used in simulations/optimizations
#' @param nonfixed non-fixed (i.e. estimated) parameters
#' @param omega_full full omega matrix
#' @param omega_inv inverse of omega matrix. Passed to this function to avoid doing computations in each iteration of the search.
#' @param omega_eigen eigenvalue decomposation (logged) of omega matrix. Passed to this function to avoid doing computations in each iteration of the search.
#' @param sig signficance, used in optimization
#' @param transf transformation function for data, if needed. E.g. `log(x)`. Default is `function(x) = x`.
#' @param censoring_idx censoring indices, used for <LOQ data.
#' @param censoring_label censoring label, used for <LOQ data
#' @param calc_ofv function to calculate OFV based on simulated data and set of parameters and omega matrix
#' @param steady_state_analytic list object with settings for steady state MAP estimation.
#' @param include_omega include omega in calculation of OFV?
#' @param include_error include residual error in calculation of OFV?
#' @param ll_cache optional environment created by `new_ll_cache()` holding
#'   quantities that do not change between iterations (transformed DV,
#'   censoring splits, residual error components) and a cache for the
#'   observation index into the simulation output. Pass the same environment
#'   to every iteration of a fit to avoid recomputing these. If `NULL`
#'   (default), a fresh cache is created on each call, which gives identical
#'   results but no speed-up.
#' @param eta01 eta1 
#' @param eta02 eta2 
#' @param eta03 eta3 
#' @param eta04 eta4 
#' @param eta05 eta5 
#' @param eta06 eta6 
#' @param eta07 eta7 
#' @param eta08 eta8 
#' @param eta09 eta9 
#' @param eta10 eta10 
#' @param eta11 eta11 
#' @param eta12 eta12 
#' @param eta13 eta13 
#' @param eta14 eta14 
#' @param eta15 eta15 
#' @param eta16 eta16 
#' @param eta17 eta17 
#' @param eta18 eta19
#' @param eta19 eta19
#' @param eta20 eta20
#' @param eta21 eta21
#' @param eta22 eta22
#' @param eta23 eta23
#' @param eta24 eta24 
#' @param ... passed on to PKPDsim
#' @export
ll_func_PKPDsim <- function(
  data,
  sim_object,
  parameters,
  covariates = covariates,
  nonfixed,
  # unfortunately seems no other way to do this using the optim package...
  eta01, eta02, eta03, eta04, eta05, eta06, eta07, eta08, eta09, eta10,
  eta11, eta12, eta13, eta14, eta15, eta16, eta17, eta18, eta19, eta20,
  eta21, eta22, eta23, eta24,
  error = error,
  transf,
  model,
  omega_full,
  omega_inv,
  omega_eigen,
  sig,
  weights,
  as_eta = NULL,
  censoring_idx,
  censoring_label,
  iov_bins,
  t_init = 0,
  calc_ofv,
  regimen,
  lagtime = c(0),
  steady_state_analytic,
  include_omega,
  include_error,
  verbose = FALSE,
  ll_cache = NULL,
  ...) {
  if(is.null(ll_cache)) {
    ll_cache <- new_ll_cache(
      data = data,
      transf = transf,
      error = error,
      weights = weights,
      censoring_idx = censoring_idx,
      censoring_label = censoring_label,
      nonfixed = nonfixed,
      as_eta = as_eta
    )
  }
  ## Collect etas supplied by the optimizer (always the first n etas, in order)
  et_list <- mget(ll_cache$eta_names, envir = environment())
  par <- parameters
  for(i in seq_along(nonfixed)) {
    key <- nonfixed[i]
    if(ll_cache$is_as_eta[i]) {
      par[[key]] <- et_list[[i]]
    } else {
      par[[key]] <- par[[key]] * exp(et_list[[i]])
    }
  }
  sim_object$p <- par
  if(!is.null(steady_state_analytic)) {
    sim_object$A_init <- PKPDsim::calc_ss_analytic(
      f = steady_state_analytic$f,
      dose = regimen$dose_amts[1],
      interval = regimen$interval[1],
      model = model,
      parameters = par,
      covariates = covariates,
      map = steady_state_analytic$map,
      n_transit_compartments = PKPDsim::ifelse0(steady_state_analytic$n_transit_compartments, FALSE),
      auc = PKPDsim::ifelse0(steady_state_analytic$auc, FALSE)
    )
    sim_object$design <- sim_object$design[sim_object$design$t >= regimen$dose_times[1],]
  }
  ipred <- transf(sim_ipred_core(
    sim_object,
    ode = model,
    lagtime = lagtime,
    ll_cache = ll_cache
  ))
  ofv_cens <- NULL
  if(!is.null(censoring_idx)) {
    ipred_cens <- ipred[censoring_idx]
    ipred <- ipred[!censoring_idx]
    res_sd_cens <- sqrt(ll_cache$prop2_cens*ipred_cens^2 + ll_cache$add2_cens)
    ofv_cens <- -2 * stats::pnorm(
      (ll_cache$dv_cens - ipred_cens) * ll_cache$cens,
      0, res_sd_cens, log=TRUE
    ) * ll_cache$weights_cens
  }
  res_sd <- sqrt(ll_cache$prop2*ipred^2 + ll_cache$add2)
  ## Note: the round trip through character (15 significant digits) is kept
  ## for backwards compatibility of results, the prior term has always been
  ## calculated from these rounded etas.
  ## All supplied etas enter the prior, also any beyond `length(nonfixed)`.
  ## Which etas are supplied is determined once per cache (i.e. per fit).
  if(is.null(ll_cache$eta_prior_names)) {
    et_all <- mget(eta_arg_names, envir = environment())
    ll_cache$eta_prior_names <- eta_arg_names[
      !vapply(et_all, identical, logical(1), quote(expr = ))
    ]
  }
  et <- mget(ll_cache$eta_prior_names, envir = environment())
  et <- et[et != ""]
  et <- as.numeric(as.character(et))
  ofv <- calc_ofv(
    eta = matrix(et, nrow=1),
    omega = omega_full,
    omega_inv = omega_inv,
    omega_eigen = omega_eigen,
    dv = ll_cache$dv,
    ipred = ipred,
    res_sd = res_sd,
    weights = ll_cache$weights,
    include_omega = include_omega,
    include_error = include_error)
  ofv <- c(ofv, ofv_cens)
  if(verbose) {
    cat("-------------------------------------------------------------\n")
    cat(paste0("Eta\t: [", paste(signif(et,5), collapse=", "),"]\n"))
    cat(paste0("y_hat\t: [", paste(ipred, collapse=", "),"]\n"))
    cat(paste0("P(y)\t: [", paste(signif(exp(ofv[-1]),5), collapse=", "),"]\n"))
    cat(paste0("OFV\t: [", paste(signif(sum(ofv),5), collapse=", "), "]\n"))
  }
  sum(ofv)
}

## Names of the eta arguments of `ll_func_PKPDsim()`
eta_arg_names <- sprintf("eta%02d", 1:24)

#' Create cache of iteration-invariant quantities for `ll_func_PKPDsim()`
#'
#' Computes once per fit the quantities in the likelihood function that do not
#' depend on the etas, so they don't need to be recomputed at every iteration
#' of the optimizer. The returned environment also stores the index of the
#' observations in the simulation output (see `sim_ipred_core()`).
#'
#' @inheritParams ll_func_PKPDsim
#'
#' @returns environment
#' @keywords internal
new_ll_cache <- function(
  data,
  transf,
  error,
  weights,
  censoring_idx,
  censoring_label,
  nonfixed,
  as_eta
) {
  cache <- new.env(parent = emptyenv())
  cache$eta_names <- sprintf("eta%02d", seq_along(nonfixed)) # character(0) if no etas
  cache$is_as_eta <- nonfixed %in% as_eta
  dv <- transf(data$y)
  obs_type <- data$obs_type
  if(!is.null(censoring_idx)) {
    cens <- data[[censoring_label]][censoring_idx] # if <0 then LLOQ, if >0 ULOQ
    cache$cens <- ifelse(cens > 0, -1, 1)
    obs_type_cens <- obs_type[censoring_idx]
    obs_type <- obs_type[!censoring_idx]
    cache$dv_cens <- dv[censoring_idx]
    dv <- dv[!censoring_idx]
    cache$weights_cens <- weights[censoring_idx]
    weights <- weights[!censoring_idx]
    cache$prop2_cens <- error$prop[obs_type_cens]^2
    cache$add2_cens <- error$add[obs_type_cens]^2
  }
  cache$dv <- dv
  cache$weights <- weights
  cache$prop2 <- error$prop[obs_type]^2
  cache$add2 <- error$add[obs_type]^2
  cache
}

#' Simulate individual predictions at the observations
#'
#' Equivalent to `PKPDsim::sim_core(sim_object, ode, duplicate_t_obs = TRUE,
#' lagtime = lagtime)$y`, but avoids creating a data.frame and re-matching the
#' observations to the simulation output in each iteration. The match index
#' is stored in `ll_cache` and only recomputed when the output times or
#' observation types of the simulation change.
#'
#' @inheritParams ll_func_PKPDsim
#' @param ode PKPDsim model
#'
#' @returns numeric vector of predictions
#' @keywords internal
sim_ipred_core <- function(sim_object, ode, lagtime, ll_cache) {
  ## NOTE: for speed, this duplicates the `ode()` call and the observation
  ## matching from `PKPDsim::sim_core()`. Keep in sync with PKPDsim.
  ## TODO: consolidate when PKPDsim and PKPDmap are merged.
  tmp <- ode(
    A = sim_object$A_init,
    design = sim_object$design,
    par = sim_object$p,
    iov_bins = sim_object$iov_bins,
    lagtime = lagtime,
    step_size = sim_object$int_step_size
  )
  ## If the output vectors are not of equal length, follow the exact behavior
  ## of `PKPDsim::sim_core()` (recycling via data.frame()), without caching.
  ## Also when predictions are not a plain vector (e.g. named, matrix, or
  ## data.frame), as data.frame() may normalize those.
  n_out <- length(tmp$time)
  if(length(tmp$obs) != n_out || length(tmp$obs_type) != n_out ||
     !is.atomic(tmp$obs) || !is.null(attributes(tmp$obs))) {
    out <- data.frame(t = tmp$time, y = tmp$obs, obs_type = tmp$obs_type)
    idx <- match(
      paste(sim_object$obs_type, round(sim_object$t_obs, 6), sep = "_"),
      paste(out$obs_type, round(out$t, 6), sep = "_")
    )
    return(out$y[idx])
  }
  if(!(identical(tmp$time, ll_cache$idx_time) &&
       identical(tmp$obs_type, ll_cache$idx_obs_type) &&
       identical(sim_object$t_obs, ll_cache$idx_t_obs) &&
       identical(sim_object$obs_type, ll_cache$idx_obs_type_obs))) {
    ll_cache$idx <- match(
      paste(sim_object$obs_type, round(sim_object$t_obs, 6), sep = "_"),
      paste(tmp$obs_type, round(tmp$time, 6), sep = "_")
    )
    ll_cache$idx_time <- tmp$time
    ll_cache$idx_obs_type <- tmp$obs_type
    ll_cache$idx_t_obs <- sim_object$t_obs
    ll_cache$idx_obs_type_obs <- sim_object$obs_type
  }
  tmp$obs[ll_cache$idx]
}
