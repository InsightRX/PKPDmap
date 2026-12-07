mod_ll <- PKPDsim::new_ode_model("pk_1cmt_iv")
par_ll <- list(CL = 5, V = 50)
reg_ll <- PKPDsim::new_regimen(amt = 100, interval = 12, n = 3, type = "infusion", t_inf = 1)

make_sim_object <- function(t_obs, obs_type = rep(1, length(t_obs)), model = mod_ll) {
  suppressMessages(
    PKPDsim::sim(
      ode = model,
      parameters = par_ll,
      regimen = reg_ll,
      t_obs = t_obs,
      obs_type = obs_type,
      only_obs = TRUE,
      checks = FALSE,
      n_ind = 1,
      t_max = max(t_obs) + 1,
      return_design = TRUE
    )
  )
}

test_that("sim_ipred_core() matches PKPDsim::sim_core()", {
  # includes a duplicated observation time
  sim_object <- make_sim_object(c(2, 6, 6, 11.5, 30))
  cache <- new.env(parent = emptyenv())
  ref <- PKPDsim::sim_core(sim_object, ode = mod_ll, duplicate_t_obs = TRUE, lagtime = 0)$y
  expect_identical(sim_ipred_core(sim_object, mod_ll, lagtime = 0, ll_cache = cache), ref)
  expect_false(is.null(cache$idx))

  # cached index reused for new parameters
  sim_object$p$CL <- 8
  ref2 <- PKPDsim::sim_core(sim_object, ode = mod_ll, duplicate_t_obs = TRUE, lagtime = 0)$y
  expect_identical(sim_ipred_core(sim_object, mod_ll, lagtime = 0, ll_cache = cache), ref2)

  # index recomputed when the design changes
  sim_object2 <- make_sim_object(c(1, 3, 20))
  ref3 <- PKPDsim::sim_core(sim_object2, ode = mod_ll, duplicate_t_obs = TRUE, lagtime = 0)$y
  expect_identical(sim_ipred_core(sim_object2, mod_ll, lagtime = 0, ll_cache = cache), ref3)
})

test_that("ll_func_PKPDsim() gives identical OFV with and without ll_cache", {
  t_obs <- c(2, 6, 11.5, 30)
  dat <- data.frame(t = t_obs, y = c(1.5, 1.1, 0.4, 2), obs_type = 1, cens = c(0, 0, 0, -1))
  sim_object <- make_sim_object(t_obs)
  omega <- matrix(c(0.1, 0.02, 0.02, 0.2), 2, 2)
  for(cens_idx in list(NULL, dat$cens != 0)) {
    for(as_eta in list(c(), "CL")) {
      args <- list(
        data = dat,
        sim_object = sim_object,
        parameters = par_ll,
        nonfixed = c("CL", "V"),
        eta01 = 0.123456789012345678,
        eta02 = -0.2,
        error = list(prop = 0.1, add = 0.1),
        transf = function(x) x,
        model = mod_ll,
        omega_full = omega,
        omega_inv = solve(omega),
        omega_eigen = sum(log(eigen(omega)$values)),
        weights = c(1, 0.5, 1, 1),
        as_eta = as_eta,
        censoring_idx = cens_idx,
        censoring_label = "cens",
        calc_ofv = calc_ofv_map,
        regimen = reg_ll,
        steady_state_analytic = NULL,
        include_omega = TRUE,
        include_error = TRUE
      )
      cache <- new_ll_cache(
        data = dat,
        transf = args$transf,
        error = args$error,
        weights = args$weights,
        censoring_idx = cens_idx,
        censoring_label = "cens",
        nonfixed = args$nonfixed,
        as_eta = as_eta
      )
      ofv_nocache <- do.call(ll_func_PKPDsim, args)
      ofv_cache1 <- do.call(ll_func_PKPDsim, c(args, ll_cache = cache))
      ofv_cache2 <- do.call(ll_func_PKPDsim, c(args, ll_cache = cache))
      expect_true(is.finite(ofv_nocache))
      expect_identical(ofv_cache1, ofv_nocache)
      expect_identical(ofv_cache2, ofv_nocache)
    }
  }
})

test_that("custom ll_func without `...` or `ll_cache` argument still works", {
  ## Same likelihood as ll_func_PKPDsim, but with an explicit argument list
  ## (no `...`, no `ll_cache`), as a custom likelihood function might have.
  fmls <- formals(ll_func_PKPDsim)
  fmls <- fmls[!names(fmls) %in% c("...", "ll_cache")]
  fmls <- c(fmls, alist(t_obs = , weight_prior = ))
  env <- new.env(parent = asNamespace("PKPDmap"))
  env$ll_cache <- NULL
  ll_custom <- function() NULL
  formals(ll_custom) <- fmls
  body(ll_custom) <- body(ll_func_PKPDsim)
  environment(ll_custom) <- env
  expect_false("ll_cache" %in% names(formals(ll_custom)))

  dat <- data.frame(t = c(2, 6, 11.5, 30), y = c(1.5, 1.1, 0.4, 2))
  args <- list(
    parameters = par_ll,
    model = mod_ll,
    regimen = reg_ll,
    omega = c(0.1, 0.02, 0.2),
    error = list(prop = 0.1, add = 0.1),
    data = dat
  )
  fit_default <- do.call(get_map_estimates, args)
  fit_custom <- do.call(get_map_estimates, c(args, ll_func = ll_custom))
  expect_false(inherits(fit_custom, "error"))
  expect_identical(fit_custom$fit$par, fit_default$fit$par)
  expect_identical(fit_custom$fit$value, fit_default$fit$value)
})

test_that("ll_func_PKPDsim() works when all parameters are fixed (no etas)", {
  t_obs <- c(2, 6, 11.5, 30)
  dat <- data.frame(t = t_obs, y = c(1.5, 1.1, 0.4, 2), obs_type = 1)
  sim_object <- make_sim_object(t_obs)
  error <- list(prop = 0, add = 1)
  args <- list(
    data = dat,
    sim_object = sim_object,
    parameters = par_ll,
    nonfixed = character(0),
    error = error,
    transf = function(x) x,
    model = mod_ll,
    omega_full = NULL,
    omega_inv = NULL,
    omega_eigen = NULL,
    weights = rep(1, 4),
    as_eta = c(),
    censoring_idx = NULL,
    censoring_label = NULL,
    calc_ofv = calc_ofv_ls,
    regimen = reg_ll,
    steady_state_analytic = NULL,
    include_omega = TRUE,
    include_error = TRUE
  )
  cache <- new_ll_cache(
    data = dat, transf = args$transf, error = error, weights = args$weights,
    censoring_idx = NULL, censoring_label = NULL,
    nonfixed = character(0), as_eta = c()
  )
  expect_identical(cache$eta_names, character(0))
  ipred <- PKPDsim::sim_core(sim_object, ode = mod_ll, duplicate_t_obs = TRUE, lagtime = 0)$y
  expected <- sum(calc_ofv_ls(dv = dat$y, ipred = ipred, res_sd = rep(1, 4), weights = rep(1, 4)))
  expect_identical(do.call(ll_func_PKPDsim, args), expected)
  expect_identical(do.call(ll_func_PKPDsim, c(args, ll_cache = cache)), expected)
})

test_that("ll_func_PKPDsim() can be called directly without `as_eta`", {
  t_obs <- c(2, 6, 11.5, 30)
  dat <- data.frame(t = t_obs, y = c(1.5, 1.1, 0.4, 2), obs_type = 1)
  omega <- matrix(c(0.1, 0.02, 0.02, 0.2), 2, 2)
  args <- list(
    data = dat,
    sim_object = make_sim_object(t_obs),
    parameters = par_ll,
    nonfixed = c("CL", "V"),
    eta01 = 0.1,
    eta02 = -0.2,
    error = list(prop = 0.1, add = 0.1),
    transf = function(x) x,
    model = mod_ll,
    omega_full = omega,
    omega_inv = solve(omega),
    omega_eigen = sum(log(eigen(omega)$values)),
    weights = rep(1, 4),
    censoring_idx = NULL,
    censoring_label = NULL,
    calc_ofv = calc_ofv_map,
    regimen = reg_ll,
    steady_state_analytic = NULL,
    include_omega = TRUE,
    include_error = TRUE
  )
  ofv <- do.call(ll_func_PKPDsim, args)
  expect_true(is.finite(ofv))
  expect_identical(ofv, do.call(ll_func_PKPDsim, c(args, list(as_eta = NULL))))
})

test_that("cache is not injected into custom ll_func with own `ll_cache` argument", {
  seen <- new.env()
  seen$n_calls <- 0
  seen$n_cache <- 0
  ll_custom <- function(..., ll_cache = NULL) {
    seen$n_calls <- seen$n_calls + 1
    if(!is.null(ll_cache)) seen$n_cache <- seen$n_cache + 1
    ll_func_PKPDsim(...)
  }
  dat <- data.frame(t = c(2, 6, 11.5, 30), y = c(1.5, 1.1, 0.4, 2))
  fit <- get_map_estimates(
    parameters = par_ll,
    model = mod_ll,
    regimen = reg_ll,
    omega = c(0.1, 0.02, 0.2),
    error = list(prop = 0.1, add = 0.1),
    data = dat,
    ll_func = ll_custom
  )
  expect_false(inherits(fit, "error"))
  expect_true(seen$n_calls > 0)
  expect_identical(seen$n_cache, 0)
})

test_that("sim_ipred_core() matches sim_core() when model output is recycled", {
  sim_object <- make_sim_object(c(2, 6, 11.5, 30))
  ## model returning a single (constant) prediction for all output times
  mod_const <- function(...) {
    tmp <- mod_ll(...)
    tmp$obs <- 1.23
    tmp
  }
  attributes(mod_const) <- attributes(mod_ll)
  ref <- PKPDsim::sim_core(sim_object, ode = mod_const, duplicate_t_obs = TRUE, lagtime = 0)$y
  cache <- new.env(parent = emptyenv())
  res <- sim_ipred_core(sim_object, mod_const, lagtime = 0, ll_cache = cache)
  expect_true(all(is.finite(res)))
  expect_identical(res, ref)
})

test_that("sim_ipred_core() matches sim_core() for named predictions", {
  sim_object <- make_sim_object(c(2, 6, 11.5, 30))
  mod_named <- function(...) {
    tmp <- mod_ll(...)
    names(tmp$obs) <- paste0("obs", seq_along(tmp$obs))
    tmp
  }
  attributes(mod_named) <- attributes(mod_ll)
  ref <- PKPDsim::sim_core(sim_object, ode = mod_named, duplicate_t_obs = TRUE, lagtime = 0)$y
  cache <- new.env(parent = emptyenv())
  expect_identical(sim_ipred_core(sim_object, mod_named, lagtime = 0, ll_cache = cache), ref)
})

test_that("all supplied etas enter the prior, also beyond length(nonfixed)", {
  t_obs <- c(2, 6, 11.5, 30)
  dat <- data.frame(t = t_obs, y = c(1.5, 1.1, 0.4, 2), obs_type = 1)
  sim_object <- make_sim_object(t_obs)
  omega <- matrix(c(0.1, 0.02, 0.02, 0.2), 2, 2)
  error <- list(prop = 0.1, add = 0.1)
  ofv <- ll_func_PKPDsim(
    data = dat,
    sim_object = sim_object,
    parameters = par_ll,
    nonfixed = "CL",
    eta01 = 0.1,
    eta02 = -0.2,
    error = error,
    transf = function(x) x,
    model = mod_ll,
    omega_full = omega,
    omega_inv = solve(omega),
    omega_eigen = sum(log(eigen(omega)$values)),
    weights = rep(1, 4),
    censoring_idx = NULL,
    censoring_label = NULL,
    calc_ofv = calc_ofv_map,
    regimen = reg_ll,
    steady_state_analytic = NULL,
    include_omega = TRUE,
    include_error = TRUE
  )
  sim_object$p$CL <- par_ll$CL * exp(0.1)
  ipred <- PKPDsim::sim_core(sim_object, ode = mod_ll, duplicate_t_obs = TRUE, lagtime = 0)$y
  expected <- sum(calc_ofv_map(
    eta = matrix(c(0.1, -0.2), nrow = 1),
    omega = omega,
    omega_inv = solve(omega),
    omega_eigen = sum(log(eigen(omega)$values)),
    dv = dat$y,
    ipred = ipred,
    res_sd = sqrt(error$prop^2 * ipred^2 + error$add^2),
    weights = rep(1, 4)
  ))
  expect_identical(ofv, expected)
})
