## Reproducible example from https://github.com/InsightRX/PKPDmap/issues/65:
## creatinine supplied in umol/L instead of mg/dL makes BFGS run off into a
## flat region of the objective function, where it hits the iteration limit.
mod_vanco <- PKPDsim::new_ode_model(
  code = "
    dAdt[0] = -CL / V1 * A[0] - Q / V1 * A[0] + Q / V2 * A[1];
    dAdt[1] =  Q / V1 * A[0] - Q / V2 * A[1];",
  pk_code = "
    if (SEX == 0) { FFEM = 0.66; } else { FFEM = 1.0; }
    SCT = SCR * 88.4;
    if (DIABETES == 1) { FDM = 0.30; } else { FDM = 1.0; }
    SAPSII = 50.0;
    CL = 1.91 * FFEM * pow(WEIGHT / 70.0, 0.75) * pow(SAPSII / 50.0, -0.5) * pow(SCT / 100.0, -0.9) * exp(ETA1);
    V1 = 21.9 * (WEIGHT / 70.0);
    Q  = 5.71 * FDM * pow(WEIGHT / 70.0, 0.75) * exp(ETA2);
    V2 = 68.0 * (WEIGHT / 70.0) * exp(ETA3);",
  declare_variables = c("FFEM", "SCT", "FDM", "SAPSII", "CL", "V1", "V2", "Q"),
  covariates = c("SEX", "WEIGHT", "AGE", "SCR", "DIABETES"),
  parameters = list(ETA1 = 0, ETA2 = 0, ETA3 = 0),
  obs = list(cmt = 1, scale = "V1")
)
reg_vanco <- PKPDsim::new_regimen(
  amt = c(2000, rep(1250, 11)),
  times = 12 * (0:11),
  t_inf = c(2, rep(1.25, 11)),
  type = "infusion"
)
dat_vanco <- data.frame(t = c(35.5, 59.5, 83.5, 107.5), y = c(26.4, 33.2, 45.1, 41.9))
fit_vanco <- function(scr, ...) {
  covariates <- list(
    SEX = PKPDsim::new_covariate(1),
    WEIGHT = PKPDsim::new_covariate(42),
    AGE = PKPDsim::new_covariate(92),
    SCR = PKPDsim::new_covariate(scr),
    DIABETES = PKPDsim::new_covariate(1)
  )
  get_map_estimates(
    model = mod_vanco,
    data = dat_vanco,
    regimen = reg_vanco,
    covariates = covariates,
    parameters = list(ETA1 = 0, ETA2 = 0, ETA3 = 0),
    as_eta = c("ETA1", "ETA2", "ETA3"),
    omega = c(0.084, 0, 1.02, 0, 0, 0.2809),
    error = list(prop = 0, add = sqrt(53.58)),
    residuals = FALSE,
    ...
  )
}

test_that("converged fit is flagged as converged without retry", {
  fit <- fit_vanco(0.4)
  expect_true(fit$converged)
  expect_null(fit$fit$retry)
  expect_equal(fit$fit$value, 32.75, tolerance = 1e-3)
})

test_that("non-converged BFGS fit is recovered by retry with Nelder-Mead (#65)", {
  expect_warning(
    fit <- fit_vanco(35.4),
    "method `BFGS` did not converge \\(code 1, iteration limit `maxit` reached\\), but converged after retry with method `Nelder-Mead`"
  )
  expect_true(fit$converged)
  expect_equal(fit$fit$retry$initial_method, "BFGS")
  expect_equal(fit$fit$retry$initial_convergence, 1)
  expect_equal(fit$fit$retry$selected, "retry")
  expect_equal(fit$fit$method, "Nelder-Mead")
  expect_equal(fit$fit$value, 39.08, tolerance = 1e-3)
  expect_true(fit$fit$value < fit$fit$retry$initial_value)
})

test_that("non-converged fit warns when retry is disabled (#65)", {
  expect_warning(
    expect_warning(
      fit <- fit_vanco(35.4, retry = FALSE),
      "Optimization did not converge"
    ),
    "not positive-definite"
  )
  expect_false(fit$converged)
  expect_null(fit$fit$retry)
})

test_that("convergence is checked for each group in mixture models", {
  model <- PKPDsim::new_ode_model(
    code = "dAdt[0] = -(CL/V)*A[0];",
    pk_code = " ",
    obs = list(cmt = 1, scale = "V"),
    mixture = list(CL = list(values = c(5, 9), probability = 0.3))
  )
  dat <- read.table(file = test_path("nm", "pktab1"), skip = 1, header = TRUE)
  colnames(dat)[1:3] <- c("id", "t", "y")
  fit_mixture <- function(...) {
    get_map_estimates(
      parameters = list(CL = 7.67, V = 97.7),
      model = model,
      regimen = PKPDsim::new_regimen(amt = 100000, times = c(0, 24), type = "bolus"),
      omega = c(0.0406, 0.0623, 0.117),
      error = list(prop = 0, add = sqrt(1.73E+04)),
      data = dat[dat$id == 1 & dat$EVID == 0, ],
      residuals = FALSE,
      skip_hessian = TRUE,
      ...
    )
  }

  fit <- fit_mixture()
  expect_true(fit$converged)
  expect_null(fit$fit$retry)

  ## neither method can converge in one iteration: warns once for each group
  warnings <- testthat::capture_warnings(
    fit <- fit_mixture(control = list(maxit = 1))
  )
  expect_equal(sum(grepl("Optimization did not converge", warnings)), 2)
  expect_false(fit$converged)
  expect_equal(fit$fit$retry$initial_method, "BFGS")
  expect_equal(fit$fit$retry$method, "Nelder-Mead")

  ## no retry when disabled
  warnings <- testthat::capture_warnings(
    fit <- fit_mixture(control = list(maxit = 1), retry = FALSE)
  )
  expect_equal(sum(grepl("Optimization did not converge", warnings)), 2)
  expect_false(fit$converged)
  expect_null(fit$fit$retry)
})
