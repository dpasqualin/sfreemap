context('root prior')

tree <- sfreemap.corals.trees[[1]]
tips <- sfreemap.corals.tips
Q <- matrix(c(-1,1,1,-1), 2, dimnames=rep(list(c("colonial", "solitary")), 2))
Q <- Q * 0.01
root_colonial <- c(colonial=1, solitary=0)
root_solitary <- c(colonial=0, solitary=1)

map <- function(...) sfreemap(tree, tips, parallel=FALSE, ...)

test_that('mapping with a root prior matches a direct calculation', {
    # Root (R) has children C and N, and N has children A and B
    small <- ape::read.tree(text="((A:0.3,B:0.5):0.4,C:0.9);")
    states <- c(A="a", B="b", C="b")
    Q <- matrix(c(-1.2,1.2,1.2,-1.2), 2, dimnames=list(c("a","b"), c("a","b")))
    P <- function(t) ape::matexpo(Q*t)

    # likelihood of what is below N, then at the top of the edge R-N
    below_n <- P(0.3)[,1] * P(0.5)[,2]
    sister <- as.vector(P(0.4) %*% below_n)

    for (prior in list(c(a=0.5, b=0.5), c(a=0.9, b=0.1), c(a=1, b=0), c(a=0, b=1))) {
        # expected time in state k and number of transitions k -> l on edge R-C
        moment <- function(k, l) {
            f <- function(s) sapply(s, function(u) {
                sum(prior * sister * P(u)[,k]) * P(0.9-u)[l,2]
            })
            total <- sum(prior * sister * P(0.9)[,2])
            integrate(f, 0, 0.9, rel.tol=1e-10)$value / total
        }

        sm <- sfreemap(small, states, Q=Q, prior=prior)
        edge <- which(sm$edge[,2] == which(sm$tip.label == "C"))

        expect_equal(unname(sm$mapped.edge[edge,]), c(moment(1,1), moment(2,2)))
        expect_equal(unname(sm$mapped.edge.lmt[edge,c("a,b","b,a")]),
                     1.2 * c(moment(1,2), moment(2,1)))
    }
})

test_that('prior is matched to states by name', {
    sm <- map(Q=Q, prior=root_colonial)

    expect_equal(sm$prior, root_colonial)
    expect_same_maps(map(Q=Q, prior=rev(root_colonial)), sm)
    expect_same_maps(map(Q=Q, prior=c(1, 0)), sm)
    expect_false(isTRUE(all.equal(map(Q=Q, prior=root_solitary)$mapped.edge, sm$mapped.edge)))
})

test_that('prior is normalized', {
    expect_equal(map(Q=Q, prior=c(colonial=3, solitary=1))$prior,
                 c(colonial=0.75, solitary=0.25))
})

test_that('"equal" and "estimated" priors still work', {
    half <- c(colonial=0.5, solitary=0.5)
    expect_equal(map(Q=Q)$prior, half)
    expect_equal(map(Q=Q, prior="equal")$prior, half)
    expect_equal(map(Q=Q, prior="estimated")$prior, half, tolerance=1e-4)
})

test_that('prior works when estimating Q', {
    expect_equal(map(prior=rev(root_solitary))$prior, root_solitary)

    sm <- map(prior=rev(root_solitary), method="mcmc", burn_in=5, sample_freq=2, n_simulation=2)
    expect_equal(lapply(sm, function(x) x$prior), list(root_solitary, root_solitary))
})

test_that('invalid priors are rejected', {
    expect_error(map(Q=Q, prior="foo"), "should be \"equal\"")
    expect_error(map(Q=Q, prior=NULL), "should be \"equal\"")
    expect_error(map(Q=Q, prior=c(1, 0, 0)), "one value for each state")
    expect_error(map(Q=Q, prior=c(2, -1)), "non-negative")
    expect_error(map(Q=Q, prior=c(0, 0)), "not all zero")
    expect_error(map(Q=Q, prior=c(NA, 1)), "finite")
    expect_error(map(Q=Q, prior=c(colonial=1, other=0)), "should match the states")
    expect_error(map(Q=Q, prior=c(colonial=1, colonial=0)), "should match the states")
})

test_that('invalid priors are rejected when running in parallel', {
    skip_on_os("windows")
    expect_error(
        suppressWarnings(sfreemap(sfreemap.corals.trees[1:2], tips, Q=Q, prior=c(2, -1)
                                  , parallel=TRUE, mc.cores=2)),
        "non-negative")
})

test_that('a list of priors works', {
    priors <- list(root_colonial, root_solitary)
    get_priors <- function(x) lapply(x, function(y) y$prior)

    # single tree, with Q given, estimated, and one for each prior
    one_q <- map(Q=Q, prior=priors)
    expect_equal(get_priors(one_q), priors)
    expect_same_maps(one_q[[2]], map(Q=Q, prior=root_solitary))
    expect_equal(get_priors(map(prior=priors)), priors)
    expect_same_maps(map(Q=list(Q, Q), prior=priors), one_q)

    # one prior for each tree
    trees <- sfreemap.corals.trees[1:2]
    sm <- sfreemap(trees, tips, Q=Q, prior=priors, parallel=FALSE)
    expect_equal(get_priors(sm), priors)

    expect_error(sfreemap(sfreemap.corals.trees[1:3], tips, Q=Q, prior=priors), "must match")
    expect_error(map(Q=list(Q, Q, Q), prior=priors), "must match")
    expect_error(sfreemap(tree, cbind(tips, tips, tips), Q=Q, prior=priors), "must match")
})

test_that('prior is rejected for dna when Q is estimated', {
    expect_error(
        sfreemap(sfreemap.primates.trees[[1]], sfreemap.primates.dna.tips[,1], type="dna"
                 , prior=c(a=1, c=0, g=0, t=0, "-"=0)),
        "only be set if 'Q' is given")
})
