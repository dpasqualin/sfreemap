# Fit a nucleotide substitution model to a single character.
#   states  matrix with the possible states of each tip
#
# The rate from i to j is R[i,j] * bf[j], where bf are the base frequencies and R is
# symmetric. The tree given by the user is not changed, what we look for is how fast
# the character evolves on it.
#
# Returns the rate matrix, the base frequencies, used as the prior for the root, and
# the log-likelihood.
Q_dna <- function(tree, states, model, tol, omp) {

    model <- getModels()[[model]]

    # Frequencies of the states at the tips, ignoring the ambiguous ones. With a
    # single state there would be nowhere to go, so use equal frequencies.
    bf <- colSums(states[rowSums(states) == 1,,drop=FALSE])
    if (!model$optBf || sum(bf > 0) < 2) {
        bf[] <- 1
    }
    bf <- bf / sum(bf)

    # Which of the parameters is used in each position of R
    index <- matrix(0, 5, 5, dimnames=list(names(bf), names(bf)))
    index[lower.tri(index)] <- add_gap(model$subs) + 1
    index <- index + t(index)

    # Use a tree with height 1, so the limits below don't depend on the time unit
    height <- max(nodeHeights(tree))
    tree$edge.length <- tree$edge.length / height
    likelihood <- tree_likelihood(tree, states, omp)

    # Parameters are the logarithm of the rates
    build_Q <- function(params) {
        Q <- t(c(0, exp(params))[index + 1] * matrix(bf, 5, 5))
        dimnames(Q) <- dimnames(index)
        diag(Q) <- -rowSums(Q)
        return (Q)
    }
    minus_logL <- function(params) {
        res <- -likelihood(build_Q(params), bf)
        return (if (is.finite(res)) res else 1e50)
    }

    # Start from the best solution with the same rate for everything
    n_params <- max(index)
    start <- optimize(function(x) minus_logL(rep(x, n_params)), c(-10, 10))$minimum
    fit <- nlminb(rep(start, n_params), minus_logL, lower=-20, upper=10)

    # Does the 95% confidence interval include the highest rates? Check all of them
    # together, and each one with more than 10 transitions from the root to the tips.
    for (rates in c(list(1:n_params), which(fit$par > log(10)))) {
        if (minus_logL(replace(fit$par, rates, 10)) - fit$objective < 1.92) {
            warning("the states at the tips are not enough to estimate how fast this character evolves, "
                    , "so the number of transitions is not reliable.", call.=FALSE)
            break
        }
    }

    Q <- build_Q(fit$par) / height

    # Value smaller than tol are set to tol
    Q[Q<tol] <- tol

    # set diagonal
    diag(Q) <- 0
    diag(Q) <- -rowSums(Q)

    return (list(Q=Q, prior=bf, logL=-fit$objective))
}

# Models describe the 6 exchanges between nucleotides (ac, ag, at, cg, ct, gt).
# Include the exchanges with gaps, which all have the same rate.
add_gap <- function(subs) {
    res <- matrix(max(subs) + 1, 5, 5)
    res[1:4,1:4][lower.tri(diag(4))] <- subs
    return (res[lower.tri(res)])
}

# from package phangorn
# helps to get parameters for different DNA models
getModels <- function() {
    models <- list(
         JC = list(optQ=FALSE, optBf=FALSE,   subs=c(0, 0, 0, 0, 0, 0)),
         F81 = list(optQ=FALSE, optBf=TRUE,   subs=c(0, 0, 0, 0, 0, 0)),
         K80 = list(optQ=TRUE, optBf=FALSE,   subs=c(0, 1, 0, 0, 1, 0)),
         HKY = list(optQ=TRUE, optBf=TRUE,    subs=c(0, 1, 0, 0, 1, 0)),
         TrNe = list(optQ=TRUE, optBf=FALSE,  subs=c(0, 1, 0, 0, 2, 0)),
         TrN = list(optQ=TRUE, optBf=TRUE,    subs=c(0, 1, 0, 0, 2, 0)),
         TPM1 = list(optQ=TRUE, optBf=FALSE,  subs=c(0, 1, 2, 2, 1, 0)),
         K81 = list(optQ=TRUE, optBf=FALSE,   subs=c(0, 1, 2, 2, 1, 0)),
         TPM1u = list(optQ=TRUE, optBf=TRUE,  subs=c(0, 1, 2, 2, 1, 0)),
         TPM2 = list(optQ=TRUE, optBf=FALSE,  subs=c(1, 2, 1, 0, 2, 0)),
         TPM2u = list(optQ=TRUE, optBf=TRUE,  subs=c(1, 2, 1, 0, 2, 0)),
         TPM3 = list(optQ=TRUE, optBf=FALSE,  subs=c(1, 2, 0, 1, 2, 0)),
         TPM3u = list(optQ=TRUE, optBf=TRUE,  subs=c(1, 2, 0, 1, 2, 0)),
         TIM1e = list(optQ=TRUE, optBf=FALSE, subs=c(0, 1, 2, 2, 3, 0)),
         TIM1 = list(optQ=TRUE, optBf=TRUE,   subs=c(0, 1, 2, 2, 3, 0)),
         TIM2e = list(optQ=TRUE, optBf=FALSE, subs=c(1, 2, 1, 0, 3, 0)),
         TIM2 = list(optQ=TRUE, optBf=TRUE,   subs=c(1, 2, 1, 0, 3, 0)),
         TIM3e = list(optQ=TRUE, optBf=FALSE, subs=c(1, 2, 0, 1, 3, 0)),
         TIM3 = list(optQ=TRUE, optBf=TRUE,   subs=c(1, 2, 0, 1, 3, 0)),
         TVMe = list(optQ=TRUE, optBf=FALSE,  subs=c(1, 2, 3, 4, 2, 0)),
         TVM = list(optQ=TRUE, optBf=TRUE,    subs=c(1, 2, 3, 4, 2, 0)),
         SYM = list(optQ=TRUE, optBf=FALSE,   subs=c(1, 2, 3, 4, 5, 0)),
         GTR = list(optQ=TRUE, optBf=TRUE,    subs=c(1, 2, 3, 4, 5, 0))
    )
    return (models)
}
