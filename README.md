# SFREEMAP

`sfreemap` is an R package for simulation-free stochastic character mapping on phylogenetic trees.
It calculates, analytically, the expected number of state transitions and the expected dwelling
times (the time spent in each state) for every branch of a tree.

It can also summarize the results of many trees, such as a posterior sample, onto a reference
topology that you provide (a consensus or MAP tree, for example), and plot them.

The method is described in
[SFREEMAP - A simulation-free tool for stochastic mapping](https://doi.org/10.1186/s12859-017-1554-7)
(BMC Bioinformatics, 2017).

## Installation

`sfreemap` is not on CRAN, so it has to be installed from GitHub or from source. It needs R 4.2 or
newer and, because it contains C++ code, a compiler.

### 1. Install R and a compiler

**Debian/Ubuntu**

```bash
sudo apt-get install r-base r-base-dev
```

`r-base-dev` brings the compilers and the BLAS/LAPACK headers. To get a newer version of R than the
one your distribution provides, add the [CRAN repository](https://cloud.r-project.org/bin/linux/)
first.

**Windows**

Install [R](https://cran.r-project.org/bin/windows/base/) and the version of
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) that matches it.

**macOS**

Install [R](https://cran.r-project.org/bin/macosx/) and the Xcode command line tools:

```bash
xcode-select --install
```

You also need the GNU Fortran compiler that matches your version of R, available from the
[R for macOS tools page](https://mac.r-project.org/tools/).

### 2. Install the package

#### From GitHub

In the R console:

```r
install.packages("remotes")
remotes::install_github("dpasqualin/sfreemap")
```

This also installs the R packages that `sfreemap` depends on.

#### From source

You need `git`. First install the dependencies from the R console:

```r
install.packages(c("Rcpp", "RcppArmadillo", "ape", "phytools", "phangorn", "reshape2", "ggplot2", "seqinr"))
```

Then clone the repository and install the package from a terminal:

```bash
git clone https://github.com/dpasqualin/sfreemap.git
R CMD INSTALL sfreemap
```

## Quick start

This example uses a dataset that comes with the package: 901 trees of the same 81 coral taxa, each
taxon being either `colonial` or `solitary`.

```r
library(sfreemap)

data(sfreemap.corals.trees)
data(sfreemap.corals.tips)

# Map the character onto every tree
maps <- sfreemap(sfreemap.corals.trees, sfreemap.corals.tips)

# Results for the first tree, with one row per branch
head(maps[[1]]$mapped.edge)      # expected dwelling time in each state
head(maps[[1]]$mapped.edge.lmt)  # expected number of transitions between states

# Summarize all trees onto a reference tree, here the first one
mpd <- map_posterior_distribution(maps[[1]], maps)

# Percentage of time spent in the state "colonial", on every branch
plot_distribution_tree(mpd, "colonial", type = "emr")

# Distribution of the dwelling times on the branch that ends at node 89
plot_distribution_chart(mpd, 89, type = "emr")
```

When given several trees, `sfreemap` uses all the cores of your machine. Use `parallel = FALSE` to
turn this off. Running in parallel is not supported on Windows.

### Using your own data

You need one or more rooted trees and the state of each tip. The states are a vector named after the
tip labels:

```r
trees <- ape::read.tree("trees.nwk")

# A file without a header and with two columns separated by spaces or tabs: tip label and state
tips <- read.table("tips.txt", colClasses = "character")
states <- setNames(tips[[2]], tips[[1]])

maps <- sfreemap(trees, states)
```

For nucleotide data, see `type = "dna"` in `?sfreemap`.

### Setting the root probabilities

By default all states have the same probability at the root of the tree. Use `prior` to change that:

```r
# The root is more likely to be colonial
sfreemap(trees, states, prior = c(colonial = 0.9, solitary = 0.1))

# The root is solitary
sfreemap(trees, states, prior = c(colonial = 0, solitary = 1))
```

The prior does not affect the estimation of the rate matrix. See `?sfreemap` for details.

### Known limitation

Use the `SYM` (default) or `ER` model for standard characters. Results of the `ARD` model are
currently not reliable, because part of the calculation assumes that the rate matrix is symmetric.

## Documentation

The reference manual describes all the available functions:

```r
help(package = "sfreemap")
```

The vignette is a longer tutorial. It is not installed by default, because building it requires
[pandoc](https://pandoc.org/installing.html) and LaTeX. On Debian/Ubuntu, install them with:

```bash
sudo apt-get install libuv1-dev pandoc texlive-latex-recommended texlive-latex-extra texlive-fonts-recommended lmodern
```

Then install `sfreemap` again, this time with the vignette, and open it:

```r
remotes::install_github("dpasqualin/sfreemap", dependencies = TRUE, build_vignettes = TRUE, force = TRUE)
browseVignettes("sfreemap")
```

You can also read its [source](vignettes/sfreemap.Rmd) on GitHub.

## Development

Development needs the same system packages as the vignette (see above) and a few more R packages:

```r
install.packages(c("testthat", "knitr", "rmarkdown"))
```

Run the commands below from the root of the repository. To run the tests, install the package first:

```bash
R CMD INSTALL .
(cd tests && Rscript testthat.R)
```

To run all the package checks, including building the vignette:

```bash
R CMD build .
R CMD check --no-manual sfreemap_1.1.tar.gz
```

## Getting help

Please report bugs and ask questions on the
[issue tracker](https://github.com/dpasqualin/sfreemap/issues).

## Citation

If you use `sfreemap` in your research, please cite:

> Pasqualin D, Barbeitos M, Silva F. SFREEMAP - A simulation-free tool for stochastic mapping.
> *BMC Bioinformatics* 18, 123 (2017). https://doi.org/10.1186/s12859-017-1554-7

## License

GPL, version 2 or later.
