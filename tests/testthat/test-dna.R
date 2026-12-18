context('dna')

states <- c('a','c','g','t','-')
tree <- sfreemap.primates.trees[[1]]
site <- function(i) sfreemap.primates.dna.tips[,i]
map <- function(tip_states, ...) sfreemap(tree, tip_states, type='dna', parallel=FALSE, ...)

# Many sites don't have enough information for the more complex models
map_quietly <- function(...) suppressWarnings(map(...))

test_that('the likelihood is the one of the rates and tree of the result', {
    for (model in c('JC', 'F81', 'K80', 'HKY', 'SYM', 'GTR')) {
        for (i in c(1, 9, 20)) {
            sm <- map_quietly(site(i), model=model)
            expect_equal(sm$logL, reference_logL(tree, tip_matrix(site(i), states), sm$Q, sm$prior)
                         , tolerance=1e-6)
        }
    }
})

test_that('rates follow the model', {
    relative_rates <- function(model) {
        # this site has all the states
        sm <- map_quietly(site(408), model=model)
        expect_equal(dimnames(sm$Q), list(states, states))
        expect_equal(names(sm$prior), states)
        # remove the base frequencies
        R <- t(t(sm$Q) / sm$prior)
        diag(R) <- 0
        # not exactly the same because rates can't be smaller than 'tol'
        expect_true(max(abs(R - t(R))) < 1e-5)
        R
    }

    for (model in c('JC', 'F81', 'K80', 'HKY')) {
        R <- relative_rates(model)
        transversions <- c(R['a','c'], R['a','t'], R['c','g'], R['g','t'])
        expect_true(diff(range(transversions)) < 1e-5)
        expect_equal(unname(R[1:4,'-']), rep(R['a','-'], 4))
        # transitions
        expect_equal(R['a','g'], R['c','t'])
        expect_equal(isTRUE(all.equal(R['a','g'], R['a','c'])), model %in% c('JC', 'F81'))
    }
})

test_that('time is assigned to the right states', {
    # all sites in which most of the tips have the same state
    for (state in states) {
        tip_states <- setNames(rep(state, 59), tree$tip.label)
        tip_states[1:2] <- setdiff(states, state)[1:2]
        sm <- map_quietly(tip_states)
        expect_equal(names(which.max(colSums(sm$mapped.edge))), state)

        # at the end of a short branch we know the state
        tip <- which(sm$edge[,2] == which(sm$tip.label == tree$tip.label[3]))
        expect_equal(names(which.max(sm$mapped.edge[tip,])), state)
    }
})

test_that('results with a given Q match the reference', {
    small <- ape::read.tree(text='((t1:0.4,t2:1.1,t3:0.9):0.3,t4:1.3);')
    tip_states <- c(t1='g', t2='-', t3='g', t4='t')
    Q <- rate_matrix(0,.1,.5,.2,.3, .4,0,.1,.6,.1, .2,.3,0,.1,.2, .1,.7,.2,0,.3, .3,.1,.4,.2,0)
    dimnames(Q) <- list(states, states)
    prior <- setNames(c(.1,.2,.3,.25,.15), states)
    ref <- reference_map(small, tip_states, Q, prior)

    # in the order used when Q is estimated and in another one
    for (order in list(1:5, 5:1)) {
        sm <- sfreemap(small, tip_states, Q=Q[order,order], prior=prior, type='dna')
        expect_equal(unname(sm$mapped.edge[,states]), ref$dwelling_times, tolerance=1e-6)
    }
    expect_error(sfreemap(small, tip_states, Q=Q[1:4,1:4], type='dna'), 'one row for each state')
})

test_that('the time unit of the tree does not matter', {
    longer <- tree
    longer$edge.length <- tree$edge.length * 1e6
    sm1 <- map(site(9))
    sm2 <- sfreemap(longer, site(9), type='dna', parallel=FALSE)
    expect_equal(sm2$mapped.edge.lmt, sm1$mapped.edge.lmt, tolerance=1e-2)
    expect_equal(sm2$mapped.edge / 1e6, sm1$mapped.edge, tolerance=1e-2)
})

test_that('sites that don\'t change have no transitions', {
    tip_states <- setNames(rep('c', 59), tree$tip.label)
    for (model in c('JC', 'GTR')) {
        sm <- map(tip_states, model=model)
        expect_true(sum(sm$mapped.edge.lmt) < 0.01)
        expect_equal(unname(sm$mapped.edge[,'c']), tree$edge.length, tolerance=1e-2)
    }
})

test_that('ambiguous nucleotides are accepted', {
    tip_states <- site(9)
    tip_states[1:4] <- c('n', 'r', 'y', '?')
    tips <- tip_matrix(tip_states, states)
    tips[1:4,] <- rbind(c(1,1,1,1,0), c(1,0,1,0,0), c(0,1,0,1,0), 1)

    for (model in c('SYM', 'HKY')) {
        sm <- map_quietly(tip_states, model=model)
        expect_equal(sm$logL, reference_logL(tree, tips, sm$Q, sm$prior), tolerance=1e-6)
        expect_equal(unname(rowSums(sm$mapped.edge)), tree$edge.length)
    }
    expect_error(map(replace(tip_states, 1, 'z')), 'unknown nucleotides .* z')
})

test_that('upper case and matrices with one column are accepted', {
    sm <- map(site(9))
    expect_same_maps(map(toupper(site(9))), sm)
    expect_same_maps(map(sfreemap.primates.dna.tips[,9,drop=FALSE]), sm)
})

test_that('repeated characters have the same results as when they are mapped alone', {
    sites <- c(9, 20, 9, 408, 20, 9)
    for (parallel in c(FALSE, TRUE)) {
        sm <- suppressWarnings(sfreemap(tree, sfreemap.primates.dna.tips[,sites], type='dna', model='JC'
                                        , parallel=parallel))
        expect_equal(length(sm), length(sites))
        for (i in seq_along(sites)) {
            expect_same_maps(sm[[i]], map_quietly(site(sites[i]), model='JC'))
        }
    }
})

test_that('polytomies and large trees work', {
    set.seed(1)
    large <- ape::rtree(2000)
    large$edge.length[which(large$edge[,2] > 2000)[c(TRUE, FALSE)]] <- 0
    large <- ape::di2multi(large)
    large$root.edge <- 0
    tip_states <- setNames(sample(states, 2000, TRUE, c(.5,.2,.1,.1,.1)), large$tip.label)
    sm <- sfreemap(large, tip_states, type='dna', model='JC', parallel=FALSE)
    expect_equal(sm$logL, reference_logL(large, tip_matrix(tip_states, states), sm$Q, sm$prior))
    expect_equal(unname(rowSums(sm$mapped.edge)), large$edge.length)
})

test_that('there is a warning when the rate can not be estimated', {
    # states as if the tips were not related
    expect_warning(map(site(900), model='F81'), 'not enough to estimate')
    # states that don't change or that follow the tree
    expect_warning(map(setNames(rep('c', 59), tree$tip.label), model='F81'), NA)
    expect_warning(map(site(9)), NA)
})

test_that('the fit can\'t be improved by changing the rates', {
    for (model in c('HKY', 'GTR')) {
        sm <- map_quietly(site(408), model=model)
        tips <- tip_matrix(site(408), states)
        for (pair in list(c('a','c'), c('a','g'), c('c','t'), c('c','-'))) {
            for (change in c(0.8, 1.25)) {
                Q <- sm$Q
                # the models share rates between pairs, so change all of the same kind
                R <- t(t(Q) / sm$prior)
                same <- abs(R / R[pair[1],pair[2]] - 1) < 1e-6
                Q[same] <- Q[same] * change
                diag(Q) <- 0
                diag(Q) <- -rowSums(Q)
                expect_true(reference_logL(tree, tips, Q, sm$prior) < sm$logL + 1e-6)
            }
        }
    }
})
