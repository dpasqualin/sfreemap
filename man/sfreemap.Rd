\name{sfreemap}
\alias{sfreemap}
\title{Simulation free stochastic character mapping on a phylogenetic tree}
\usage{
sfreemap(tree, tip_states, Q=NULL, type="standard", model="SYM"
    , method="empirical", ...)

}
\arguments{
	\item{tree}{a phylogenetic tree as an object of class \code{"phylo"},
	or a list of trees as an object of class \code{"multiPhylo"}. Trees must be rooted, and nodes can
	have any number of children. When more than two branches start at the root, use
	\code{tree$root.edge <- 0} to tell that the tree is rooted.}

	\item{tip_states}{Two formats are accepted:
		\itemize{
			\item A named vector containing the states of the nodes at the
			tips as values, and the taxa labels as names;
            \item A matrix with characters as columns, tip labels
            as rows and the state as values.
		}
	}

	\item{Q}{
		The transition rate matrix. Can be given as a matrix with state names on dimensons, in any order, or estimated by the
		program. Options for estimation depend on argumentos \code{method}, \code{model} and \code{type}.
		Without names, the states should be in sorted order or, when \code{type="dna"}, in the order a, c, g, t and -.
    }

    \item{type}{
        The type of the \code{tip_states} being analysed. It can be "standard", usually used for morphological characters, or "dna", for nucleotideos. Default to "standard".

        For "dna", the states are a, c, g, t and - (gap). The other IUPAC codes, such as n and r, and ? are
        accepted for ambiguous tips.
    }

    \item{model}{
    By choosing to estimate Q user can then select a model.

    When \code{type="standard"} the available methods are:
    \itemize{
        \item \code{"SYM" (default)}: symmetrical model, e.g, \code{matric(c(0,1,2,1,0,3,2,3,0))};
        \item \code{"ER"}: equal rates model, for example \code{matrix(c(0,1,1,0))};
        \item \code{"ARD"}: all rates different model, for example \code{matrix(c(0,1,2,0))};
    }

    When \code{type="dna"} the available methods are JC, F81, K80, HKY, TrNe, TrN, TPM1, K81, TPM1u, TPM2, TPM2u, TPM3, TPM3u, TIM1e, TIM1, TIM2e, TIM2, TIM3e, TIM3, TVMe, TVM, SYM and GTR.
    All of them have an additional rate for gaps. The rates are estimated for each character with the branch
    lengths of \code{tree}, which are not changed. A single character has little information, so be careful
    with the results of models with many parameters. There is a warning when the states at the tips are not
    enough to estimate how fast the character evolves, which is common in the models that also estimate the base
    frequencies (F81, HKY, TrN, TPM1u, TPM2u, TPM3u, TIM1, TIM2, TIM3, TVM and GTR).

    }

    \item{method}{
        The \code{method} argument is only used when \code{type='standard'} and the available options are:

		\itemize{
			\item \code{empirical (default)}: first it fits a continuous-time reversible Markov model for the evolution of x
and then simulates stochastic character histories using that model and the tip states on the tree. This
is the same procedure that is described in Bollback (2006), except that simulation is performed using
a fixed value of the transition matrix, Q, instead of by sampling Q from its posterior distribution (\link[phytools]{phytools}).
			\item \code{"mcmc"}: samples \code{n_simulation} Q matrices from the
            posterior probability distribution of Q using MCMC, then
            performs stochastic maps conditioned on each sampled value of Q.
		}
	}

	\item{...}{Optional parameters, listed below:

    \itemize{
		\item \code{"prior"}: the probability of each state at the root node of the tree, the equivalent
		of the argument \code{pi} of \code{\link[phytools]{make.simmap}}. Options are:
		\itemize{
			\item \code{"equal"} (default): all states have the same probability;
			\item \code{"estimated"}: the stationary distribution is estimated by numerically
			solving \code{pi*Q=0};
			\item A numeric vector with one value for each state, preferably named after the states, as in
			\code{c(a=0.9, b=0.1)}. Use 1 for one state and 0 for the others to fix the state of the root.
			Values are divided by their sum. Without names, they should follow the same order as \code{Q};
			\item A list with any of the above, to use a different prior for each tree, \code{Q} matrix or
			character. With a single one of these, the result has one mapped tree for each prior.
		}

		The prior is used to map the characters, but not to estimate \code{Q} or to calculate \code{logL}.
		This is different from \code{\link[phytools]{make.simmap}}, where \code{pi} also affects the estimated
		rates. When \code{type="dna"}, the prior can only be set if \code{Q} is given. Otherwise the base
		frequencies of the fitted model are used;

		\item \code{"tol"} (default: 1e-8): the tolerance for zero elements in Q, elements less then
		tol will be set to tol;

		\item \code{"parallel"} (default: TRUE): when \code{tree} is of type \code{multiPhylo} we can run
		sfreemap in parallel. It is also used for multiple characters, \code{Q} matrices or priors. It is
		not supported on Windows.

		\item \code{"mc.cores"} (default: \code{getOption("mc.cores", 2L)}): the number of processes to use
		when running in parallel. Use \code{parallel::detectCores()} for all the cores of your machine. To
		change the default, set the option, as in \code{options(mc.cores=8)}.

		\item When \code{method="mcmc"} some other parameters might be set:
		\itemize{
			\item \code{"n_simulation"} (default: 10): The number of Q matrices that will be generated;
			\item \code{"burn_in"} (default: 1000): the burn in for the MCMC;
			\item \code{"sample_freq"} (default: 100): number of generations for each sample taken;
		}
    }
    }

}

\description{
  This function performs an analitic stochastic character mapping on a
	phylogenetic tree (algorithym proposed by Minin and Suchard).

 It can be called with a combination of parameters, much like any vectorized
 function in R. In other words, calling it with \code{N} trees (\code{multiPhylo}
 object) and a single rate matrix \code{Q} will return \code{N} mapped trees.
 Calling \code{sfreemap} with a single tree (\code{phylo} object) and \code{M}
 \code{Q} matrices will result in \code{M} mapped trees, replicas of the single
 tree with the algorithm applied to it using all \code{Q} matrices. Same logic
 applies to \code{prior} as well. It is important to note though that it you
 pass on \code{N > 1} trees and \code{M > 1} rate matrices (or priors), \code{M}
  and \code{N} should be equal.
}

%\details{
%	By now only symmetrical model is allowed.
%}

\value{
    Returns a modified object of class "phylo", adding the following data:

		\item{mapped.edge}{a matrix containing the expected value for dwelling times for each state along each edge of the tree;}

		\item{mapped.edge.lmt}{a matrix containing the expected number of labelled markov transitions for each state along each edge of the tree;}

		\item{Q}{the given or estimated value of Q;}

		\item{logL}{The log-likelihood of the given or estimated Q. It is the sum over the states at the root,
		without the \code{prior}, except when Q is estimated for \code{type="dna"}, where they are weighted by the
		base frequencies;}

        \item{prior}{The prior given or calculated for the root node;}
}

\references{
Diego Pasqualin, Marcos Barbeitos and Fabiano Silva. SFREEMAP - A simulation-free tool for
stochastic mapping. BMC Bioinformatics, 18:123, 2017. \doi{10.1186/s12859-017-1554-7}

Vladimir N Minin and Marc A Suchard. Fast, accurate and simulation-free
stochastic mapping. Philosophical Transactions of the Royal Society B:
Biological Sciences, 363 (1512): 3985-3995, 2008. \doi{10.1098/rstb.2008.0176}
}

\examples{
tree <- sfreemap.corals.trees[[1]]

# Root can be in any state, with the same probability
sfreemap(tree, sfreemap.corals.tips)$prior

# Set the probability of each state at the root
prior <- c(colonial=0.9, solitary=0.1)
sfreemap(tree, sfreemap.corals.tips, prior=prior)$prior

# Fix the state of the root
prior <- c(colonial=0, solitary=1)
sfreemap(tree, sfreemap.corals.tips, prior=prior)$prior
}

\author{Diego Pasqualin \email{dpasqualin@inf.ufpr.br}}

\keyword{phylogenetics}
%\keyword{simulation}
