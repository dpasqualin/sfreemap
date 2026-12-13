# Compare everything in the results. expect_equal() alone is not enough because ape
# defines how to compare trees, and it ignores everything but the topology and the
# branch lengths.
expect_same_maps <- function(x, y, ...) {
    plain <- function(map) {
        if (inherits(map, "multiPhylo")) lapply(unclass(map), unclass) else unclass(map)
    }
    expect_equal(plain(x), plain(y), ...)
}

# Matrix exponential by definition, the Taylor series. ape::matexpo can't be used
# because it is wrong when the matrix has complex eigenvalues.
taylor_exp <- function(A) {
    ret <- term <- diag(nrow(A))
    for (i in 1:50) {
        term <- term %*% A / i
        ret <- ret + term
    }
    return (ret)
}

# Expected dwelling times and number of transitions calculated straight from
# their definition, to have something independent to compare sfreemap with. It
# goes through all the combinations of states at the internal nodes, and
# integrates numerically along each branch. Only works for really small trees.
reference_map <- function(tree, tip_states, Q, prior, steps=100) {
    n <- nrow(Q)
    edge <- tree$edge
    tips <- match(tip_states[tree$tip.label], rownames(Q))
    root <- length(tips) + 1
    P <- lapply(tree$edge.length, function(t) taylor_exp(Q*t))

    # joint probability of the tips and the states at both ends of each branch
    joint <- rep(list(matrix(0, n, n)), nrow(edge))
    nodes <- as.matrix(expand.grid(rep(list(1:n), tree$Nnode)))
    for (i in 1:nrow(nodes)) {
        states <- c(tips, nodes[i,])
        ends <- cbind(states[edge[,1]], states[edge[,2]])
        p <- prior[states[root]] * prod(sapply(1:nrow(edge), function(e) P[[e]][ends[e,,drop=FALSE]]))
        for (e in 1:nrow(edge)) {
            joint[[e]][ends[e,,drop=FALSE]] <- joint[[e]][ends[e,,drop=FALSE]] + p
        }
    }
    likelihood <- sum(joint[[1]])

    off_diagonal <- which(t(row(Q) != col(Q) & Q > 0), arr.ind=TRUE)[,2:1]
    simpson <- c(1, rep(c(4,2), steps/2 - 1), 4, 1) / (3*steps)

    result <- lapply(1:nrow(edge), function(e) {
        t <- tree$edge.length[e]
        outside <- ifelse(joint[[e]] == 0, 0, joint[[e]] / P[[e]])
        at <- lapply(0:steps, function(i) taylor_exp(Q*t*i/steps))
        moments <- Reduce(`+`, lapply(0:steps, function(i) {
            simpson[i+1] * t * t(at[[i+1]]) %*% outside %*% t(at[[steps-i+1]])
        })) / likelihood
        list(diag(moments), (moments*Q)[off_diagonal])
    })
    list(dwelling_times=do.call(rbind, lapply(result, `[[`, 1))
         , transitions=do.call(rbind, lapply(result, `[[`, 2)))
}

rate_matrix <- function(...) {
    Q <- matrix(c(...), sqrt(length(c(...))), byrow=TRUE)
    diag(Q) <- -rowSums(Q)
    dimnames(Q) <- list(letters[1:nrow(Q)], letters[1:nrow(Q)])
    return (Q)
}

# Log-likelihood of the states at the tips. Works for trees of any size.
#   tips    matrix with one row for each tip and one column for each state
reference_logL <- function(tree, tips, Q, prior) {
    n <- nrow(tips)
    below <- matrix(1, n + tree$Nnode, ncol(tips))
    below[1:n,] <- tips[tree$tip.label,]
    logL <- 0
    for (e in ape::reorder.phylo(tree, "pruningwise", index.only=TRUE)) {
        parent <- tree$edge[e,1]
        # taylor_exp is only accurate for small values
        half <- taylor_exp(Q * tree$edge.length[e] / 16)
        P <- Reduce(`%*%`, rep(list(half), 16))
        f <- below[parent,] * as.vector(P %*% below[tree$edge[e,2],])
        below[parent,] <- f / max(f)
        logL <- logL + log(max(f))
    }
    logL + log(sum(below[n+1,] * prior))
}

# One row for each tip, with 1 for its state
tip_matrix <- function(tip_states, states) {
    res <- 1 * outer(tip_states, states, "==")
    dimnames(res) <- list(names(tip_states), states)
    res
}
