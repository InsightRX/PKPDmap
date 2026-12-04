#' Wrapper function around optimization function (e.g. `optim`)
#'
#' Originally the function used for this was bbmle::mle(), but that
#' function was needlessly complex and had several outstanding
#' development issues.
#'
#' @param minuslogl function that calculates -log(L) based on parameters and other additional `data` passed to it.
#' @param start initial estimates for the parameters
#' @param method estimation method passed to optimization library.
#' @param optimizer optimizer used. Currently only `optim` is supported.
#' @param data additional data required for `minuslogl` function to perform optimization.
#' @param control additional parameters that control the optimization process.
#' @param skip_hessian skip the calculation of the Hessian and variance-covariance matrix at the MAP estimates?
#' @param retry if the optimizer does not report convergence, retry the
#' optimization once from the same initial estimates using a different method
#' (`Nelder-Mead`, or `BFGS` if `method` already was `Nelder-Mead`). The fit
#' with the lowest objective function value is returned. Information about the
#' retry is stored in the `retry` element of the returned object. A warning is
#' issued when the retry was needed, also if it converged.
#' @param verbose show more output
#'
#' @returns The output object from the optimizer (e.g. `optim()`), with
#' additional elements `method`, `coef`, `log_likelihood`, and optionally
#' `hessian`, `vcov`, and `retry`. A warning is issued if the initial fit did
#' not converge, both when the retry converged and when the returned fit did
#' not converge.
#' 
mle_wrapper <- function(minuslogl,
                        start,
                        method = "BFGS",
                        optimizer = c("optim"),
                        data = NULL,
                        control = list(reltol = 1e-5),
                        skip_hessian = FALSE,
                        retry = TRUE,
                        verbose = FALSE) {

  optimizer <- match.arg(optimizer)
  
  ## get eta's from global environment
  ## TODO: find better way to do this, but leave for now
  denv <- local(environment(), data)
  argnames_in_data <- intersect(names(data), names(formals(minuslogl)))
  args_in_data <- lapply(argnames_in_data, get, env = denv)
  names(args_in_data) <- argnames_in_data
  
  objective_function <- function(par) {
    do.call("minuslogl", args = c(par, data))
  }
  
  run_optimizer <- function(method) {
    fit <- do.call(
      optimizer,
      list(
        par = start,
        fn = objective_function,
        method = method,
        hessian = FALSE,
        gr = NULL,
        control = control
      )
    )
    fit$method <- method
    fit
  }

  ## Perform optimization
  fit <- run_optimizer(method)

  ## Retry with a different method if optimizer did not converge. Gradient-based
  ## methods (BFGS) can run off into a flat region of the objective function
  ## and get stuck there, e.g. when a covariate is supplied in the wrong unit
  ## (see https://github.com/InsightRX/PKPDmap/issues/65).
  if(fit$convergence != 0 && retry) {
    retry_method <- ifelse(method == "Nelder-Mead", "BFGS", "Nelder-Mead")
    if(verbose) {
      message(
        "Optimization with method `", method, "` did not converge (",
        describe_convergence(fit), "), retrying with method `",
        retry_method, "`."
      )
    }
    fit_retry <- tryCatch(
      run_optimizer(retry_method),
      error = function(e) {
        if(verbose) message("Retry failed: ", conditionMessage(e))
        NULL
      }
    )
    retry_info <- list(
      method = retry_method,
      initial_method = method,
      initial_value = fit$value,
      initial_convergence = fit$convergence,
      selected = "initial"
    )
    initial_fit <- fit
    if(!is.null(fit_retry) && is.finite(fit_retry$value) &&
       (!is.finite(fit$value) || fit_retry$value < fit$value)) {
      fit <- fit_retry
      retry_info$selected <- "retry"
    }
    fit$retry <- retry_info
    if(retry_info$selected == "retry" && fit$convergence == 0) {
      warning(
        "Optimization with method `", method, "` did not converge (",
        describe_convergence(initial_fit), "), but converged after retry ",
        "with method `", retry_method, "` (objective function value ",
        signif(fit$value, 5), " vs ", signif(initial_fit$value, 5),
        "). This may indicate an issue with the input data, covariates, ",
        "or model.",
        call. = FALSE
      )
    }
  }
  if(fit$convergence != 0) {
    warning(
      "Optimization did not converge (method `", fit$method, "`: ",
      describe_convergence(fit), "). MAP estimates may be unreliable, ",
      "please check the input data, covariates, and model.",
      call. = FALSE
    )
  }
  
  ## Post-processing
  ## Note: may be different for different optimizers, currently supports optim only.
  if (!skip_hessian) {
    ## optimization libraries are commonly also able to calculate the Hessian, 
    ## but re-implementing here wrapped in try() to make it safer.
    try(
      {
        fit$hessian <- numDeriv::hessian(objective_function, fit$par)
        ## objective_function is on the -2*logLik (NONMEM OFV) scale, so its
        ## Hessian is twice the observed Fisher information. The asymptotic
        ## vcov is the inverse of the Fisher information, hence the factor 2.
        fit$vcov <- 2 * solve(fit$hessian)
      }, 
      silent = FALSE
    )
  }
  fit$coef <- fit$par
  fit$log_likelihood <- -fit$value
  
  fit
  
}
#' Human-readable description of `optim()` convergence code
#'
#' @param fit output object from `optim()`
#'
#' @returns character string
#' @keywords internal
describe_convergence <- function(fit) {
  desc <- switch(
    as.character(fit$convergence),
    "1" = "iteration limit `maxit` reached",
    "10" = "degeneracy of the Nelder-Mead simplex",
    "51" = "warning from L-BFGS-B",
    "52" = "error from L-BFGS-B",
    "unknown reason"
  )
  out <- paste0("code ", fit$convergence, ", ", desc)
  if(!is.null(fit$message) && nchar(fit$message) > 0) {
    out <- paste0(out, ": ", fit$message)
  }
  out
}
