context('tree shapes')

Q <- rate_matrix(0,.3,.6, .2,0,.3, .8,.7,0)
prior <- c(a=.5, b=.3, c=.2)

read_tree <- function(text) ape::read.tree(text=text)

random_states <- function(tree, states) {
    setNames(rep(states, length.out=length(tree$tip.label)), tree$tip.label)
}

# 'tree' without some of its internal branches
add_polytomies <- function(tree) {
    internal <- which(tree$edge[,2] > length(tree$tip.label))
    tree$edge.length[internal[c(TRUE, FALSE)]] <- 0
    tree <- ape::di2multi(tree)
    tree$root.edge <- 0
    tree
}

expect_matches_reference <- function(tree) {
    tip_states <- random_states(tree, c('a','b','c'))
    sm <- sfreemap(tree, tip_states, Q=Q, prior=prior, parallel=FALSE)
    ref <- reference_map(tree, tip_states, Q, prior)

    expect_equal(sm$edge, tree$edge)
    expect_equal(unname(sm$mapped.edge), ref$dwelling_times, tolerance=1e-6)
    expect_equal(unname(sm$mapped.edge.lmt), ref$transitions, tolerance=1e-6)
    expect_equal(sm$logL, reference_logL(tree, tip_matrix(tip_states, names(prior)), Q, 1))
}

test_that('nodes with more than two children match the reference', {
    # three, which used to be an error, and four, which used to be wrong
    expect_matches_reference(read_tree('((t1:0.4,t2:1.1,t3:0.9):0.3,t4:1.3);'))
    expect_matches_reference(read_tree('((t1:0.4,t2:1.1,t3:0.9,t4:0.2):0.3,(t5:0.5,t6:0.1):1.3);'))
})

test_that('nodes with a single child match the reference', {
    expect_matches_reference(read_tree('(((t1:0.4,t2:1.1):0.5):0.3,t3:1.3);'))
})

test_that('the root can have more than two children', {
    tree <- read_tree('(t1:0.4,t2:1.1,t3:0.9,(t4:0.1,t5:0.2):0.7);')
    tip_states <- random_states(tree, c('a','b','c'))
    expect_error(sfreemap(tree, tip_states, Q=Q), 'must be rooted')

    tree$root.edge <- 0
    expect_matches_reference(tree)
})

test_that('a polytomy is the same as a binary tree with branches of length zero', {
    tree <- add_polytomies(sfreemap.corals.trees[[1]])
    expect_false(ape::is.binary(tree))
    binary <- ape::multi2di(tree, random=FALSE)

    for (model in c('SYM', 'ARD')) {
        sm1 <- sfreemap(tree, sfreemap.corals.tips, model=model, parallel=FALSE)
        sm2 <- sfreemap(binary, sfreemap.corals.tips, model=model, parallel=FALSE)
        expect_equal(sm1$logL, sm2$logL)
        expect_equal(sm1$Q, sm2$Q, tolerance=1e-4)

        sm2 <- sfreemap(binary, sfreemap.corals.tips, Q=sm1$Q, parallel=FALSE)
        keep <- sm2$edge.length > 0
        expect_equal(unname(sm1$mapped.edge), unname(sm2$mapped.edge[keep,]))
        expect_equal(unname(sm1$mapped.edge.lmt), unname(sm2$mapped.edge.lmt[keep,]))
    }
})

test_that('polytomies work with mcmc and with the summary of many trees', {
    tree <- add_polytomies(sfreemap.corals.trees[[1]])
    maps <- sfreemap(tree, sfreemap.corals.tips, method='mcmc', burn_in=5, sample_freq=2
                     , n_simulation=2, parallel=FALSE)
    mpd <- map_posterior_distribution(maps[[1]], maps, parallel=FALSE)
    nodes <- tree$edge[,2]
    expect_false(anyNA(mpd$emr[,,nodes]))

    pdf(NULL)
    on.exit(dev.off())
    expect_error(plot_distribution_tree(mpd, 'colonial'), NA)
})

test_that('trees with thousands of tips work', {
    set.seed(1)
    binary <- ape::rtree(3000)
    star <- ape::stree(3000, 'star')
    star$edge.length <- runif(3000)
    star$root.edge <- 0

    for (tree in list(binary, add_polytomies(binary), star)) {
        tip_states <- random_states(tree, c('a','b','c'))
        tips <- tip_matrix(tip_states, names(prior))
        sm <- sfreemap(tree, tip_states, Q=Q, prior=prior, parallel=FALSE)

        expect_equal(sm$logL, reference_logL(tree, tips, Q, 1))
        expect_equal(unname(rowSums(sm$mapped.edge)), tree$edge.length)

        # The expected values are the derivatives of the log-likelihood, with
        # respect to the rates
        derivative <- function(i, j) {
            change <- replace(matrix(0, 3, 3), cbind(i, j), 1e-5)
            (reference_logL(tree, tips, Q + change, prior) -
                reference_logL(tree, tips, Q - change, prior)) / 2e-5
        }
        expect_equal(sum(sm$mapped.edge[,'b']), derivative(2, 2), tolerance=1e-5)
        expect_equal(sum(sm$mapped.edge.lmt[,'a,c']), derivative(1, 3) * Q[1,3], tolerance=1e-5)
    }
})

test_that('the rates of trees with thousands of tips can be estimated', {
    set.seed(1)
    tree <- ape::rtree(2000)
    tip_states <- setNames(sample(c('a','b'), 2000, TRUE, c(.7,.3)), tree$tip.label)
    sm <- sfreemap(tree, tip_states, model='ER', parallel=FALSE)
    logL <- function(Q) reference_logL(tree, tip_matrix(tip_states, c('a','b')), Q, 1)

    expect_equal(sm$logL, logL(sm$Q))
    expect_true(logL(sm$Q) > logL(sm$Q * 1.1))
    expect_true(logL(sm$Q) > logL(sm$Q * 0.9))
})

test_that('impossible states at the tips give a warning', {
    tree <- read_tree('((t1:0,t2:0):1,t3:1);')
    expect_warning(
        sfreemap(tree, c(t1='a', t2='b', t3='c'), Q=Q, parallel=FALSE),
        'not possible')
})
