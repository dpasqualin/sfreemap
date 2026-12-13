# Return the probability of each state at the root of the tree, also known as
# "pi", as a vector named after the states and in the same order.
#   prior   "equal", "estimated" or a numeric vector with one value per state.
#           Values are matched to states by name or, when there are no names,
#           by position. They don't need to sum to 1.
#   states  names of the states, in the order used by the calculations
#   Q       transition rate matrix, used only when prior is "estimated"
root_prior <- function(prior, states, Q) {
    n_states <- length(states)

    if (identical(prior, "equal")) {
        return (setNames(rep(1/n_states, n_states), states))
    }

    if (identical(prior, "estimated")) {
        # The numerical optimization might return values slightly below zero
        prior <- pmax(statdist(Q), 0)
        return (setNames(prior/sum(prior), states))
    }

    if (!is.numeric(prior)) {
        stop("'prior' should be \"equal\", \"estimated\" or a numeric vector ",
             "with the probability of each state at the root.", call.=FALSE)
    }

    if (length(prior) != n_states) {
        stop("'prior' should have one value for each state (",
             paste(states, collapse=", "), "), but it has ", length(prior), ".",
             call.=FALSE)
    }

    if (any(!is.finite(prior)) || any(prior < 0) || sum(prior) == 0) {
        stop("'prior' values should be finite, non-negative and not all zero.",
             call.=FALSE)
    }

    if (!is.null(names(prior))) {
        # There is one value per state, so this also rejects repeated names
        if (!setequal(names(prior), states)) {
            stop("the names of 'prior' (", paste(names(prior), collapse=", "),
                 ") should match the states (", paste(states, collapse=", "),
                 ").", call.=FALSE)
        }
        prior <- prior[states]
    }

    return (setNames(prior/sum(prior), states))
}
