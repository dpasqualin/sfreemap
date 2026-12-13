context('sfreemap')

test_that ('works for phylo, standard, empirical', {

    sm <- sfreemap(sfreemap.corals.trees[[1]], sfreemap.corals.tips, type="standard", method="empirical")

    expect_true(inherits(sm, "phylo"))

    expect_false(any(is.nan(sm$mapped.edge)))
    expect_false(any(is.nan(sm$mapped.edge.lmt)))

})

test_that ('works for phylo, standard, empirical, Q given', {

    sm1 <- sfreemap(sfreemap.corals.trees[[1]], sfreemap.corals.tips, type="standard", method="empirical")
    sm2 <- sfreemap(sfreemap.corals.trees[[1]], sfreemap.corals.tips, Q=sm1$Q, type="standard", method="empirical")

    expect_true(inherits(sm1, "phylo"))
    expect_true(inherits(sm2, "phylo"))
    expect_same_maps(sm1, sm2)
})

test_that ('works for phylo, standard, mcmc', {

    sm <- sfreemap(sfreemap.corals.trees[[1]], sfreemap.corals.tips, type="standard", method="mcmc", n_simulation=10)

    expect_true(inherits(sm, "multiPhylo"))
    expect_equal(length(sm), 10)

    expect_false(any(sapply(sm, function(x) any(is.nan(x$mapped.edge)))))
    expect_false(any(sapply(sm, function(x) any(is.nan(x$mapped.edge.lmt)))))
})

test_that ('works for phylo, dna, single taxa', {

    sm <- sfreemap(sfreemap.primates.trees[[1]], sfreemap.primates.dna.tips[,1], type="dna")

    expect_true(inherits(sm, "phylo"))

    expect_false(any(is.nan(sm$mapped.edge)))
    expect_false(any(is.nan(sm$mapped.edge.lmt)))

})

test_that ('works for phylo, dna, multiple taxa', {

    sm <- sfreemap(sfreemap.primates.trees[[1]], sfreemap.primates.dna.tips[,1:10], type="dna")

    expect_true(inherits(sm, "multiPhylo"))
    expect_equal(length(sm), 10)

    expect_false(any(sapply(sm, function(x) any(is.nan(x$mapped.edge)))))
    expect_false(any(sapply(sm, function(x) any(is.nan(x$mapped.edge.lmt)))))

})

test_that ('works for phylo, dna, multiple taxa, Q given', {

    sm1 <- sfreemap(sfreemap.primates.trees[[1]], sfreemap.primates.dna.tips[,1:10], type="dna")
    Q <- lapply(sm1, function(x) x$Q)
    prior <- lapply(sm1, function(x) x$prior)
    sm2 <- sfreemap(sfreemap.primates.trees[[1]], sfreemap.primates.dna.tips[,1:10], Q=Q, prior=prior, type="dna")

    expect_true(inherits(sm1, "multiPhylo"))
    expect_true(inherits(sm2, "multiPhylo"))

    # logL is different because it only uses the prior when Q is estimated
    for (i in 1:10) {
        sm1[[i]]$logL <- sm2[[i]]$logL <- NULL
    }
    expect_same_maps(sm1, sm2)
})
