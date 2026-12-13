# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [1.2] - 2026-12-13

**If you used the `ARD` model, or a rate matrix `Q` that is not symmetric, please run your analyses
again.** The dwelling times and numbers of transitions returned by previous versions were wrong. See
the first item under [Fixed](#fixed).

### Added

- The probability of each state at the root of the tree can be set with a vector named after the
  states, as in `prior = c(colonial = 0.9, solitary = 0.1)`. Numeric priors were already accepted, but
  they were not documented and the names were ignored, so the values could be applied to the wrong
  states. ([#21], [#29])
- A list of priors can be used with a single `Q`, or with an estimated one. Before, it needed a list
  of `Q` matrices of the same size. ([#29])
- README: a quick start, how to load your own data, how to set the root probabilities, how to cite
  the paper, the license and where to get help. ([#28], [#29])
- Tests for the plots, the root probabilities and rate matrices that are not symmetric.
  ([#26], [#29], [#30])

### Changed

- R 4.2 or newer is required, instead of R 3.6. Some of the packages `sfreemap` depends on can no
  longer be installed on older versions. ([#26], [#28])
- `sfreemap()` stops with an error when `prior` is not valid: negative values, the wrong number of
  values, or names that don't match the states. ([#29])
- `sfreemap()` stops with an error when a numeric `prior` is given for `type = "dna"` without `Q`.
  Before, the prior was ignored. ([#29])
- The expected values are calculated with a matrix exponential instead of the eigenvalues of `Q`. It
  works for any rate matrix and is slightly faster. Results for symmetric rates, such as the `SYM` and
  `ER` models, are the same. ([#30])
- The install instructions use `remotes` instead of `devtools`, and list everything needed to build
  the vignette and to compile the package on macOS. ([#26], [#28])
- `RcppArmadillo` is only needed to build the package. ([#27])
- The datasets are about 15% smaller, with the same contents. ([#27])

### Fixed

- Wrong dwelling times and numbers of transitions when the rate matrix is not symmetric, which
  includes the `ARD` model. ([#30])
- Error, or wrong results, for rate matrices with three or more states that have complex eigenvalues
  or no eigenvalue decomposition. ([#30])
- Missing results when only one type of transition is possible, as in an irreversible character with
  two states. ([#30])
- Errors that happened while running in parallel were returned as if they were results. Now
  `sfreemap()` stops and shows the error. ([#29])
- `could not find function "hasArg"` when R runs without its default packages attached. ([#27])
- The compiled code is linked to BLAS and LAPACK explicitly, instead of relying on R having loaded
  them. ([#27])
- `plot_distribution_chart()` no longer uses deprecated `ggplot2` features. ([#26])
- The plot of a correlation matrix restores the plot settings correctly after drawing each
  panel. ([#26])
- The internal function `plot_mutation_rate()` works again. ([#26])
- The manual of `plot_distribution_tree()` lists the argument `cex` under its real name, instead of
  `fsize`. ([#26])
- The HTML version of the vignette can be built. ([#26])

### Removed

- Instructions to install the package from CRAN, where it is not available. ([#26])

[1.2]: https://github.com/dpasqualin/sfreemap/releases/tag/v1.2
[#21]: https://github.com/dpasqualin/sfreemap/issues/21
[#26]: https://github.com/dpasqualin/sfreemap/pull/26
[#27]: https://github.com/dpasqualin/sfreemap/pull/27
[#28]: https://github.com/dpasqualin/sfreemap/pull/28
[#29]: https://github.com/dpasqualin/sfreemap/pull/29
[#30]: https://github.com/dpasqualin/sfreemap/pull/30
