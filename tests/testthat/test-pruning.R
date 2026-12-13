context('pruning')

tree <- sfreemap.corals.trees[[1]]
outgroup <- tree$tip.label[40]

test_that ('pruning keeps only the tips that are in both trees', {
    other <- ape::drop.tip(tree, tree$tip.label[1:10])
    expect_setequal(pruning(tree, other)$tip.label, other$tip.label)
    expect_error(pruning(tree, other, reroot=tree$tip.label[1]), "doesn't exist")
})

test_that ('rerooted trees can be used with sfreemap', {

    rerooted <- pruning(tree, tree, reroot=outgroup)
    expect_true(ape::is.rooted(rerooted))

    # the outgroup is attached to the new root
    root <- length(rerooted$tip.label) + 1
    tip <- match(outgroup, rerooted$tip.label)
    expect_equal(rerooted$edge[rerooted$edge[,2] == tip, 1], root)

    # no artificial branches
    expect_true(all(rerooted$edge.length > 0))
    expect_equal(sum(rerooted$edge.length), sum(tree$edge.length))

    # the position of the root makes no difference when rates are symmetric and
    # the prior is uniform, so the results must be the same
    states <- c('colonial', 'solitary')
    Q <- matrix(c(-0.02, 0.02, 0.02, -0.02), 2, dimnames=list(states, states))
    map <- function(x) sfreemap(x, sfreemap.corals.tips, Q=Q, parallel=FALSE)
    before <- map(tree)
    after <- map(rerooted)
    expect_equal(after$logL, before$logL)
    expect_equal(colSums(after$mapped.edge), colSums(before$mapped.edge))
    expect_equal(sum(after$mapped.edge.lmt), sum(before$mapped.edge.lmt))
})

test_that ('rerooted trees give a complete posterior distribution', {

    trees <- lapply(sfreemap.corals.trees[1:3], function(x) pruning(x, x, reroot=outgroup))
    class(trees) <- 'multiPhylo'
    maps <- sfreemap(trees, sfreemap.corals.tips, parallel=FALSE)
    posterior <- map_posterior_distribution(maps[[1]], maps, parallel=FALSE)

    # NA is used for branches that are not in a tree, but NaN is always an error
    for (type in c('emr', 'lmt', 'mr')) {
        expect_false(any(is.nan(posterior[[type]])))
    }
})
