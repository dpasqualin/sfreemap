map_posterior_distribution <- function(base_tree, trees, scale.branches=TRUE, scale.trees=FALSE
                                       , parallel=TRUE, mc.cores=getOption("mc.cores", 2L)) {

    # all but the root node
    all_nodes <- unique(base_tree$edge[,2])

    # create tree dimensional matrix for the result
    states <- colnames(base_tree$mapped.edge)
    transitions <- colnames(base_tree$mapped.edge.lmt)
    tree_names <- 1:length(trees)
    node_names <- 1:max(all_nodes)
    result_emr_dim <- c(length(trees), length(states), max(all_nodes))
    result_lmt_dim <- c(length(trees), length(transitions), max(all_nodes))

    result <- list(
        base_tree = base_tree
        , emr = array(NA, result_emr_dim, dimnames=list(tree_names, states))
        , lmt = array(NA, result_lmt_dim, dimnames=list(tree_names, transitions))
        , mr = array(NA, result_lmt_dim, dimnames=list(tree_names, transitions))
    )

    base_clades <- clades(base_tree, base_tree$tip.label)

    # values of one tree, as matrices with one row for each node in all_nodes. They
    # are NA when there is no correspondent node in the tree.
    get_values <- function(tree) {

        if (is.numeric(scale.trees)) {
            tree <- rescale(tree, scale.trees)
        }

        # correspondent nodes of base_tree in tree, tips first
        internal <- match_clades(base_clades, clades(tree, base_tree$tip.label))
        nodes <- c(match(base_tree$tip.label, tree$tip.label)
                   , length(tree$tip.label) + internal)

        # branches that end on these nodes
        edges <- match(nodes[all_nodes], tree$edge[,2])

        values <- list(emr = tree$mapped.edge[edges,,drop=FALSE])
        if (!is.null(tree$mapped.edge.lmt)) {
            values$lmt <- tree$mapped.edge.lmt[edges,,drop=FALSE]
            values$mr <- values$lmt / tree$edge.length[edges]
        }
        return (values)
    }

    if (isTRUE(parallel) && support_parallel_mode()) {
        values <- mclapply(trees, get_values, mc.cores=mc.cores)
    } else {
        values <- lapply(trees, get_values)
    }

    for (type in c('emr', 'lmt', 'mr')) {
        n_columns <- dim(result[[type]])[2]
        for (i in seq_along(values)) {
            x <- values[[i]][[type]]
            # there are no transitions in trees that are not from sfreemap
            if (is.null(x) || n_columns == 0) {
                next
            }
            if (ncol(x) != n_columns) {
                stop("tree ", i, " doesn't have the same states and transitions as 'base_tree'."
                     , call.=FALSE)
            }
            result[[type]][i,,all_nodes] <- t(x)
        }
    }

    if (isTRUE(scale.branches)) {
        result$emr <- freq_to_prob(result$emr)
    }

    return(result)
}

# For each of the base_clades, the position of the same one in tree_clades, or NA. Nodes
# with a single child have the same tips as the child, so use the last one, which is
# what matchNodes() from phytools does.
match_clades <- function(base_clades, tree_clades) {
    return (length(tree_clades) + 1 - match(base_clades, rev(tree_clades)))
}

# For each internal node, a string that identifies the tips that descend from it. Two
# nodes have the same string when they have the same tips.
#   labels  names of the tips, used to number them. The ones that are not here are
#           all the same, so nodes that have them should not be compared.
clades <- function(tree, labels) {
    n_tips <- length(tree$tip.label)
    tips <- vector("list", n_tips + tree$Nnode)
    tips[1:n_tips] <- match(tree$tip.label, labels)

    # children come before their parents
    edge <- tree$edge[reorder.phylo(tree, "postorder", index.only=TRUE),,drop=FALSE]
    for (e in seq_len(nrow(edge))) {
        parent <- edge[e,1]
        tips[[parent]] <- c(tips[[parent]], tips[[edge[e,2]]])
    }

    return (vapply(tips[-(1:n_tips)], function(x) {
        paste(sort(unique(x), na.last=TRUE), collapse=",")
    }, ""))
}
