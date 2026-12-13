context('asymmetric rates')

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

expect_matches_reference <- function(Q, tip_states, prior=rep(1/nrow(Q), nrow(Q))) {
    tree <- ape::read.tree(text='(((t1:0.4,t2:1.1):0.7,t3:0.9):0.3,(t4:1.3,t5:0.2):0.8);')
    names(tip_states) <- tree$tip.label

    sm <- sfreemap(tree, tip_states, Q=Q, prior=prior, parallel=FALSE)
    ref <- reference_map(tree, tip_states, Q, prior)

    expect_equal(sm$edge, tree$edge)
    expect_equal(unname(sm$mapped.edge), ref$dwelling_times, tolerance=1e-6)
    expect_equal(unname(sm$mapped.edge.lmt), ref$transitions, tolerance=1e-6)
}

test_that ('symmetric rates match the reference', {
    expect_matches_reference(rate_matrix(0,.6, .6,0), c('a','b','a','b','b'))
})

test_that ('two states with different rates match the reference', {
    Q <- rate_matrix(0,.3, 1.2,0)
    expect_matches_reference(Q, c('a','b','a','b','b'))
    expect_matches_reference(Q, c('a','b','a','b','b'), prior=c(.9,.1))
})

test_that ('three states with different rates match the reference', {
    expect_matches_reference(rate_matrix(0,.3,.6, .2,0,.3, .8,.7,0), c('a','b','c','b','a'))
})

test_that ('a rate matrix with complex eigenvalues matches the reference', {
    Q <- rate_matrix(0,1,.1, .1,0,1, 1,.1,0)
    expect_true(is.complex(eigen(Q)$values))
    expect_matches_reference(Q, c('a','b','c','b','a'))
})

test_that ('a rate matrix without eigen decomposition matches the reference', {
    Q <- rate_matrix(0,.7,0, 0,0,.7, 0,0,0)
    expect_error(solve(eigen(Q)$vectors))
    expect_matches_reference(Q, c('a','b','c','c','b'))
})

test_that ('an irreversible character with a single transition works', {
    sm <- sfreemap(ape::read.tree(text='((t1:1,t2:1):1,t3:2);'), c(t1='a', t2='b', t3='b')
                   , Q=rate_matrix(0,.5, 0,0), parallel=FALSE)
    expect_equal(colnames(sm$mapped.edge.lmt), 'a,b')
    expect_equal(unname(rowSums(sm$mapped.edge)), sm$edge.length)
})

test_that ('a rate matrix without state names gives the same values', {
    tree <- ape::read.tree(text='((t1:1,t2:1):1,t3:2);')
    tip_states <- c(t1='a', t2='b', t3='b')
    Q <- rate_matrix(0,.3, 1.2,0)
    named <- sfreemap(tree, tip_states, Q=Q, parallel=FALSE)
    unnamed <- sfreemap(tree, tip_states, Q=unname(Q), parallel=FALSE)
    expect_equal(unname(unnamed$mapped.edge), unname(named$mapped.edge))
    expect_equal(unname(unnamed$mapped.edge.lmt), unname(named$mapped.edge.lmt))
})

test_that ('dwelling times of an estimated ARD model add up to the branch lengths', {
    sm <- sfreemap(sfreemap.corals.trees[[1]], sfreemap.corals.tips, model='ARD', parallel=FALSE)
    expect_false(isTRUE(all.equal(sm$Q[1,2], sm$Q[2,1])))
    expect_equal(unname(rowSums(sm$mapped.edge)), sm$edge.length)
})

test_that ('using more than one thread does not change the result', {
    map <- function(omp) {
        sfreemap(sfreemap.corals.trees[[1]], sfreemap.corals.tips, model='ARD', omp=omp)
    }
    expect_equal(map(1), map(4))
})
