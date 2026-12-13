context('order of the states')

tree <- ape::read.tree(text='((t1:0.4,t2:1.1):0.3,(t3:0.9,t4:0.2):1.3);')
tip_states <- c(t1='a', t2='b', t3='b', t4='b')
Q <- rate_matrix(0,.1, .9,0)

map <- function(...) sfreemap(tree, tip_states, parallel=FALSE, ...)

test_that('states of Q can be in any order', {
    sm1 <- map(Q=Q, prior=c(a=.9, b=.1))
    sm2 <- map(Q=Q[2:1,2:1], prior=c(a=.9, b=.1))

    expect_equal(sm2$logL, sm1$logL)
    expect_equal(sm2$mapped.edge[,c('a','b')], sm1$mapped.edge)
    expect_equal(sm2$mapped.edge.lmt[,c('a,b','b,a')], sm1$mapped.edge.lmt)
    expect_equal(sm2$prior, c(b=.1, a=.9))
})

test_that('Q can have states that are not at the tips', {
    Q <- rate_matrix(0,.3,.6, .2,0,.3, .8,.7,0)
    sm <- map(Q=Q)
    ref <- reference_map(tree, tip_states, Q, rep(1/3, 3))
    expect_equal(unname(sm$mapped.edge), ref$dwelling_times, tolerance=1e-6)

    sm <- sfreemap(tree, c(t1='b', t2='b', t3='b', t4='b'), Q=Q, parallel=FALSE)
    expect_equal(colnames(sm$mapped.edge), c('a','b','c'))
    expect_equal(unname(rowSums(sm$mapped.edge)), tree$edge.length)
})

test_that('Q without names is in the sorted order of the states', {
    expect_same_maps(map(Q=unname(Q)), map(Q=Q))
})

test_that('a Q that does not match the states is reported', {
    expect_error(map(Q=unname(rate_matrix(0,1,1, 1,0,1, 1,1,0))), 'one row for each state')

    other <- Q
    dimnames(other) <- list(c('x','y'), c('x','y'))
    expect_warning(sm <- map(Q=other), 'don\'t match the states')
    expect_equal(unname(sm$mapped.edge), unname(map(Q=Q)$mapped.edge))
})

test_that('estimating Q needs at least two states', {
    same <- c(t1='a', t2='a', t3='a', t4='a')
    expect_error(sfreemap(tree, same, parallel=FALSE), 'all tips have the same state')
    expect_error(sfreemap(tree, same, method='mcmc', parallel=FALSE), 'all tips have the same state')
})
