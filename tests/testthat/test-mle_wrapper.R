rosenbrock <- function(a, b) {
  (1 - a)^2 + 100 * (b - a^2)^2
}

test_that("mle_wrapper does not warn or retry when optimizer converges", {
  expect_silent(
    fit <- mle_wrapper(
      rosenbrock,
      start = c(a = 0.5, b = 0.5),
      data = list(),
      control = list(reltol = 1e-10, maxit = 1000),
      skip_hessian = TRUE
    )
  )
  expect_equal(fit$convergence, 0)
  expect_equal(fit$method, "BFGS")
  expect_null(fit$retry)
  expect_equal(unname(fit$par), c(1, 1), tolerance = 1e-3)
})

test_that("mle_wrapper retries with another method and warns if still not converged", {
  expect_warning(
    fit <- mle_wrapper(
      rosenbrock,
      start = c(a = -1.2, b = 1),
      data = list(),
      control = list(maxit = 3),
      skip_hessian = TRUE
    ),
    "Optimization did not converge"
  )
  expect_equal(fit$convergence, 1)
  expect_equal(fit$retry$initial_method, "BFGS")
  expect_equal(fit$retry$method, "Nelder-Mead")
  expect_equal(fit$retry$initial_convergence, 1)
  expect_true(fit$retry$selected %in% c("initial", "retry"))
  ## lowest objective function value is returned
  expect_true(fit$value <= fit$retry$initial_value)
})

test_that("mle_wrapper warns when initial fit fails but retry converges", {
  ## flat objective far from the optimum: BFGS crawls and hits `maxit`,
  ## similar to https://github.com/InsightRX/PKPDmap/issues/65
  flat <- function(a, b) {
    log1p(a^2) + log1p(b^2)
  }
  expect_warning(
    fit <- mle_wrapper(
      flat,
      start = c(a = 100, b = 100),
      data = list(),
      skip_hessian = TRUE
    ),
    "method `BFGS` did not converge \\(code 1, iteration limit `maxit` reached\\), but converged after retry with method `Nelder-Mead`"
  )
  expect_equal(fit$convergence, 0)
  expect_equal(fit$method, "Nelder-Mead")
  expect_equal(fit$retry$selected, "retry")
  expect_true(fit$value < fit$retry$initial_value)
  expect_equal(unname(fit$par), c(0, 0), tolerance = 1e-2)
})

test_that("mle_wrapper retries with BFGS when initial method is Nelder-Mead", {
  expect_warning(
    fit <- mle_wrapper(
      rosenbrock,
      start = c(a = -1.2, b = 1),
      method = "Nelder-Mead",
      data = list(),
      control = list(maxit = 3),
      skip_hessian = TRUE
    ),
    "Optimization did not converge"
  )
  expect_equal(fit$retry$initial_method, "Nelder-Mead")
  expect_equal(fit$retry$method, "BFGS")
})

test_that("mle_wrapper does not retry when retry = FALSE", {
  expect_warning(
    fit <- mle_wrapper(
      rosenbrock,
      start = c(a = -1.2, b = 1),
      data = list(),
      control = list(maxit = 3),
      skip_hessian = TRUE,
      retry = FALSE
    ),
    "method `BFGS`: code 1, iteration limit `maxit` reached"
  )
  expect_null(fit$retry)
  expect_equal(fit$method, "BFGS")
})

test_that("mle_wrapper reports retry when verbose", {
  expect_message(
    suppressWarnings(
      mle_wrapper(
        rosenbrock,
        start = c(a = -1.2, b = 1),
        data = list(),
        control = list(maxit = 3),
        skip_hessian = TRUE,
        verbose = TRUE
      )
    ),
    "retrying with method `Nelder-Mead`"
  )
})

test_that("describe_convergence returns readable description", {
  expect_equal(
    describe_convergence(list(convergence = 1, message = NULL)),
    "code 1, iteration limit `maxit` reached"
  )
  expect_equal(
    describe_convergence(list(convergence = 52, message = "ABNORMAL")),
    "code 52, error from L-BFGS-B: ABNORMAL"
  )
  expect_equal(
    describe_convergence(list(convergence = 99, message = "")),
    "code 99, unknown reason"
  )
})
