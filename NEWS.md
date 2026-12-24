# likelihood.contr 0.3.0

* Standard errors were wrong when a parameter was large next to its standard
  error, such as the location of a logistic or Cauchy distribution far from zero:
  adding 1e5 to the data changed a standard error from 0.55 to 2.5. Fits failed
  with an error for parameters below about 2e-5, such as a failure rate per hour.
  Contributions without analytical derivatives, which includes every
  `contr_name()` contribution, now use the numerical derivatives of
  `likelihood.model`, whose steps suit the log-likelihood. Recompute standard
  errors and intervals for parameters more than about 1000 times their standard
  error. `likelihood.model` 1.1.0 is now required, because it has this correction.
* If any observed type has no analytical Hessian, the Hessian of the whole
  log-likelihood is computed numerically. Analytical scores are still used type
  by type.
* `likelihood.model` 1.1.0 also corrects `fit()`, `sampler()` and
  `likelihood_interval()` for models built with this package. `fit()` no longer
  reports convergence when the score or Hessian at the solution is not finite. See
  its NEWS.

# likelihood.contr 0.2.0

* Document usage of re-exported generics, resolving the Rd-contents note on current CRAN R-devel checks.
* Reject duplicate contribution names and malformed observation callbacks before they can silently recycle or misroute observations.
* Add `contr_freq()` for counted independent observations and histogram bins, with analytical derivative preservation and numerical fallback.
* Add a reproducible timeout-aware latency benchmarking vignette and demo, with explicit censoring and extrapolation assumptions.

# likelihood.contr 0.1.1

* Improved documentation: enriched `\value` tags on all exported Rd files
  per CRAN reviewer feedback.
* Added `\arguments` and `\value` to re-exported generics page (`loglik.Rd`).
* Removed single quotes around function names in DESCRIPTION.

# likelihood.contr 0.1.0

* Initial release.
* `contr_fn()` and `contr_name()` for building likelihood contributions.
* `likelihood_contr()` composes contributions into a `likelihood_model`.
* Support for exact, right-censored, left-censored, and interval-censored data.
* Automatic numerical differentiation fallback via `numDeriv`.
