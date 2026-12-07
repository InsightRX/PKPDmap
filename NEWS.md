# Changes in master compared to last release (20240610)

- `get_map_estimates()` is faster (about 1.5-2.5x for typical models): quantities in the likelihood that do not change between iterations are now computed once per fit, and individual predictions are extracted from the model output without going through `PKPDsim::sim_core()`. Results are bit-identical. (#70)

- many code chunks in main estimation function now separated off to their own function
- improved handling of floating points during warning check
- The print method for map_estimates() now uses 
  `sqrt(diag(PKPDsim::triangle_to_full(x$prior$omega$full)))` instead of 
  `sqrt(diag(PKPDsim::triangle_to_full(x$prior$omega)))` for etas
- fix for mixture models: ipreds for mixture models were found not to be correct
- censoring information is now returned with the fit object
