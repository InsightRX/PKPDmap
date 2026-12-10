# Changes in master compared to last release (20240610)

- `get_map_estimates()` now checks convergence of the optimizer. If the
  optimizer does not converge (e.g. `BFGS` hits the iteration limit), the fit
  is retried once with a different method (`Nelder-Mead`, or `BFGS` if
  `Nelder-Mead` was used) and the fit with the lowest objective function value
  is returned. A warning is issued if the initial fit did not converge, also
  when the fit converged after the retry. The
  retry can be disabled with `retry = FALSE`. Convergence status is returned
  in the `converged` element of the output (#65).
- `get_mahalanobis()` no longer emits a warning when no predictions are
  available (e.g. `residuals = FALSE`).
- `get_map_estimates()` is faster (about 1.5-2.5x for typical models): quantities in the likelihood that do not change between iterations are now computed once per fit, and individual predictions are extracted from the model output without going through `PKPDsim::sim_core()`. Results are bit-identical. (#70)

- many code chunks in main estimation function now separated off to their own function
- improved handling of floating points during warning check
- The print method for map_estimates() now uses 
  `sqrt(diag(PKPDsim::triangle_to_full(x$prior$omega$full)))` instead of 
  `sqrt(diag(PKPDsim::triangle_to_full(x$prior$omega)))` for etas
- fix for mixture models: ipreds for mixture models were found not to be correct
- censoring information is now returned with the fit object
