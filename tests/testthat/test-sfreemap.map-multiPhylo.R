context('sfreemap')

test_that ('works for multiphylo, standard, empirical', {

    sm <- sfreemap(sfreemap.corals.trees[1:10], sfreemap.corals.tips, type="standard", method="empirical")

    expect_true(inherits(sm, "multiPhylo"))
    expect_equal(length(sm), 10)

    expect_false(any(sapply(sm, function(x) any(is.nan(x$mapped.edge)))))
    expect_false(any(sapply(sm, function(x) any(is.nan(x$mapped.edge.lmt)))))

})

test_that ('works for multiphylo, standard, empirical, Q given', {

    sm1 <- sfreemap(sfreemap.corals.trees[1:10], sfreemap.corals.tips, type="standard", method="empirical")
    Q <- lapply(sm1, function(x) x$Q)
    sm2 <- sfreemap(sfreemap.corals.trees[1:10], sfreemap.corals.tips, Q=Q, type="standard", method="empirical")

    expect_true(inherits(sm1, "multiPhylo"))
    expect_equal(length(sm1), 10)
    expect_same_maps(sm1, sm2)
})

test_that ('works for multiphylo, standard, mcmc', {

    sm <- sfreemap(sfreemap.corals.trees[1:5], sfreemap.corals.tips, type="standard", method="mcmc", n_simulation=10)

    expect_true(inherits(sm, "multiPhylo"))
    expect_equal(length(sm), 50) # 5 trees X 10 simulations

    expect_false(any(sapply(sm, function(x) any(is.nan(x$mapped.edge)))))
    expect_false(any(sapply(sm, function(x) any(is.nan(x$mapped.edge.lmt)))))

})

test_that ('works for multiphylo, standard, mcmc, Q given', {

    sm1 <- sfreemap(sfreemap.corals.trees[1:5], sfreemap.corals.tips, type="standard", method="mcmc", n_simulation=5)
    Q <- lapply(sm1, function(x) x$Q)
    sm2 <- sfreemap(sfreemap.corals.trees[rep(1:5, each=5)], sfreemap.corals.tips, Q=Q, type="standard", method="mcmc", n_simulation=5)

    expect_true(inherits(sm1, "multiPhylo"))
    expect_equal(length(sm1), 25) # 5 trees X 5 simulations
    expect_same_maps(sm1, sm2)
})
