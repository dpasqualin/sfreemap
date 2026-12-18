context('map_posterior_distribution')

states <- c('colonial', 'solitary')
Q <- matrix(c(-0.02, 0.02, 0.02, -0.02), 2, dimnames=list(states, states))
map <- function(trees, Q) sfreemap(trees, sfreemap.corals.tips, Q=Q, parallel=FALSE)
maps <- map(sfreemap.corals.trees[1:6], Q)

# the values must be the ones of the node that has the same tips
expect_right_nodes <- function(base_tree, trees, posterior) {
    n_tips <- length(base_tree$tip.label)
    for (i in seq_along(trees)) {
        tree <- trees[[i]]
        nodes <- rbind(phytools::matchNodes(base_tree, tree)
                       , cbind(1:n_tips, match(base_tree$tip.label, tree$tip.label)))
        nodes <- nodes[nodes[,1] != n_tips + 1,] # there is no branch above the root
        edges <- match(nodes[,2], tree$edge[,2])
        expect_equal(unname(t(posterior$emr[i,,nodes[,1]])), unname(tree$mapped.edge[edges,]))
        expect_equal(unname(t(posterior$lmt[i,,nodes[,1]])), unname(tree$mapped.edge.lmt[edges,]))
        expect_equal(unname(t(posterior$mr[i,,nodes[,1]]))
                     , unname(tree$mapped.edge.lmt[edges,] / tree$edge.length[edges]))
    }
}

test_that('values are assigned to the right nodes', {
    for (parallel in c(FALSE, TRUE)) {
        posterior <- map_posterior_distribution(maps[[1]], maps, scale.branches=FALSE, parallel=parallel)
        expect_right_nodes(maps[[1]], maps, posterior)
    }
    # some of the branches are not in all the trees
    expect_true(anyNA(posterior$emr[,,-(length(maps[[1]]$tip.label) + 1)]))
})

test_that('trees can have different tips', {
    fewer <- lapply(sfreemap.corals.trees[1:6], function(x) ape::drop.tip(x, x$tip.label[1:7]))
    class(fewer) <- 'multiPhylo'
    fewer <- map(fewer, Q)
    for (x in list(list(maps, fewer), list(fewer, maps))) {
        posterior <- map_posterior_distribution(x[[1]][[1]], x[[2]], scale.branches=FALSE, parallel=FALSE)
        expect_right_nodes(x[[1]][[1]], x[[2]], posterior)
    }
})

test_that('trees must have the same transitions', {
    irreversible <- Q
    irreversible['solitary',] <- 0
    other <- map(sfreemap.corals.trees[1:2], irreversible)
    expect_error(map_posterior_distribution(maps[[1]], other, parallel=FALSE), 'same states and transitions')
})

test_that('nodes are matched like phytools::matchNodes does', {
    expect_same_matches <- function(base_tree, tree) {
        base_clades <- clades(base_tree, base_tree$tip.label)
        nodes <- match_clades(base_clades, clades(tree, base_tree$tip.label))
        expected <- phytools::matchNodes(base_tree, tree, method='descendants')[,2]
        expect_equal(nodes + length(tree$tip.label), as.numeric(expected))
    }

    # swap some of the tips, so only part of the nodes are in both trees
    swap_tips <- function(tree) {
        tips <- sample(length(tree$tip.label), 4)
        tree$tip.label[tips] <- tree$tip.label[rev(tips)]
        tree
    }
    add_polytomies <- function(tree) {
        internal <- which(tree$edge[,2] > length(tree$tip.label))
        tree$edge.length[sample(internal, 5)] <- 0
        ape::di2multi(tree)
    }

    set.seed(42)
    for (i in 1:10) {
        tree <- ape::rtree(20)
        other <- swap_tips(tree)
        tips <- sample(tree$tip.label, 3)

        expect_same_matches(tree, other)
        expect_same_matches(tree, ape::rtree(20))
        expect_same_matches(tree, ape::root(tree, tips[1], resolve.root=TRUE))
        expect_same_matches(add_polytomies(tree), add_polytomies(other))

        # tips that are in only one of the trees
        expect_same_matches(tree, ape::drop.tip(other, tips))
        expect_same_matches(ape::drop.tip(tree, tips), other)

        # nodes with a single child have the same tips as the child
        singles <- ape::drop.tip(tree, tips, collapse.singles=FALSE)
        expect_true(ape::has.singles(singles))
        expect_same_matches(singles, singles)

        repeated <- tree
        repeated$tip.label[2] <- repeated$tip.label[1]
        expect_same_matches(repeated, other)
        expect_same_matches(repeated, swap_tips(repeated))
    }
})
