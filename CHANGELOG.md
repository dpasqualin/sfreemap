# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added

- `map_posterior_distribution` and `rescale` have the argument `mc.cores`, the number of cores to use
  when running in parallel. ([#40])
- `citation("sfreemap")` shows the paper to cite. ([#40])
- Examples in the manual of all the functions. ([#40])

### Changed

- **Only 2 cores are used by default**, instead of all of them. This is the usual default in R, and also
  the limit for the checks that CRAN runs. To use more, set `mc.cores` in each call or
  `options(mc.cores = parallel::detectCores())` for the whole session. ([#40])
- The class of the objects returned by `correlation` is now `sfreemap_correlation`, because `nlme` has
  a class called `correlation`. `plot` and `+` work as before, but `plot.correlation` can't be called
  directly anymore, and objects saved by older versions have to be created again. ([#40])
- The authors of the code adapted from `phytools`, `ape` and `phangorn` are listed as contributors. ([#40])

### Fixed

- Loading `sfreemap` replaced the function that prints the correlation structures of `nlme`. ([#40])
- The manual of `sfreemap` had the wrong name and default value for `n_simulation`. ([#40])

## [1.5] - 2026-12-18

### Changed

- `sfreemap` is faster, with the same results: about 5 times when estimating `Q` for standard data, 3 times
  for nucleotides and 4 times with `method = "mcmc"`. ([#36])
- Characters that are equal, which are common in alignments, are mapped only once. When running with
  `parallel = FALSE`, warnings about them are also given only once. ([#36])
- `map_posterior_distribution` is about 10 times faster. ([#36])
- `map_posterior_distribution` stops with an error when the trees don't have the same number of states or
  transitions as `base_tree`. Before, values could be silently repeated. ([#36])

### Fixed

- `read_tips` returned wrong states, or an error, when one of them is a symbol like `?`, `.` or `(`. It is
  also much faster for files with many taxa. ([#36])
- The title of `plot_distribution_chart` was always "Posterior Distribution of Branch Lengths". Now it says
  what is in the chart: dwelling times, state transitions or mutation rates. ([#38])
- The vignette had wrong percentages in the explanation of the dwelling times of a branch. ([#38])

## [1.4] - 2026-12-13

### Changed

- Newer versions of some dependencies are required, because most of the old ones can't be installed in
  R 4.6: `Rcpp` 1.1.1-1.1, `ape` 5.7, `phytools` 2.3-0 and `ggplot2` 3.4.3. To run the tests and build
  the vignette, `testthat` 3.3.0 and `knitr` 1.50. ([#33])
- `map_posterior_distribution` is about 2.5 times faster than with versions of `phytools` older than
  2.3-0. ([#33])

### Removed

- `reshape2` and `seqinr` are no longer dependencies. ([#33])

### Fixed

- `pruning` with `reroot` returned an unrooted tree, which `sfreemap` doesn't accept. ([#33])

## [1.3] - 2026-12-13

**If you used `type = "dna"`, or trees with polytomies, please run your analyses again.** The results of
previous versions were wrong. The same goes for analyses that use a matrix `Q` whose states are not in
alphabetical order. Other results are the same.

### Added

- Nodes can have any number of children. ([#1])
- All the IUPAC codes are accepted for ambiguous nucleotides, in lower or upper case.
- `Q` can have states that are not seen at the tips.
- Warnings when there is not enough information to estimate the rates of nucleotides, and when the states
  at the tips are not possible with the given rates, branch lengths and prior.

### Changed

- The unnamed values of a numeric `prior` follow the order of the states in `Q`.
- Clear errors when `Q` has the wrong number of states, when all the tips have the same state, so `Q`
  can't be estimated, and for unknown nucleotides.
- The rates of nucleotides are estimated by `sfreemap` itself instead of `phangorn`, which hides errors
  that happen during the estimation and returns unfinished results. `phangorn` is no longer a dependency.

### Fixed

- Wrong results for `type = "dna"`:
  - times and transitions were assigned to the wrong nucleotides;
  - the rates didn't include the base frequencies, and were relative to branch lengths different from
    the ones in the tree, so the number of transitions could be thousands of times too high;
  - in most of the models, some of the rates were shared by the wrong pairs of nucleotides;
  - errors while estimating the rates were hidden, in about 5% of the characters of the example dataset
    with the default model;
  - tips with ambiguous nucleotides resulted in `NaN`.
- Wrong results, or an error, for trees with polytomies. ([#1])
- `NaN` in all the results of trees with many tips, somewhere between 500 and 1,500.
- Wrong results when the states of `Q` are not in alphabetical order.
- Error when `tip_states` is a matrix with a single column.
- Warnings about `NaNs produced` that had no effect on the results.
- The DNA examples in the vignette use `type = "dna"`.
- Tests that compared maps only looked at the trees, and not at the results.

## [1.2] - 2026-12-13

**If you used the `ARD` model, or a rate matrix `Q` that is not symmetric, please run your analyses
again.** The dwelling times and numbers of transitions returned by previous versions were wrong. See
the first item under "Fixed" below.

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

[Unreleased]: https://github.com/dpasqualin/sfreemap/compare/v1.5...HEAD
[1.5]: https://github.com/dpasqualin/sfreemap/compare/v1.4...v1.5
[1.4]: https://github.com/dpasqualin/sfreemap/compare/v1.3...v1.4
[1.3]: https://github.com/dpasqualin/sfreemap/compare/v1.2...v1.3
[1.2]: https://github.com/dpasqualin/sfreemap/releases/tag/v1.2
[#1]: https://github.com/dpasqualin/sfreemap/issues/1
[#21]: https://github.com/dpasqualin/sfreemap/issues/21
[#26]: https://github.com/dpasqualin/sfreemap/pull/26
[#27]: https://github.com/dpasqualin/sfreemap/pull/27
[#28]: https://github.com/dpasqualin/sfreemap/pull/28
[#29]: https://github.com/dpasqualin/sfreemap/pull/29
[#30]: https://github.com/dpasqualin/sfreemap/pull/30
[#33]: https://github.com/dpasqualin/sfreemap/pull/33
[#36]: https://github.com/dpasqualin/sfreemap/pull/36
[#38]: https://github.com/dpasqualin/sfreemap/pull/38
[#40]: https://github.com/dpasqualin/sfreemap/pull/40
