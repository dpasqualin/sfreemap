# Returns a function that calculates the log-likelihood of a rate matrix. Based on
# ace(), from package ape, written by Emmanuel Paradis, but nodes can have any
# number of children.
#   states  matrix with one row for each tip and one column for each state, as
#           returned by build_states_matrix
tree_likelihood <- function(tree, states, omp=1) {

    tree <- reorder.phylo(tree, "pruningwise")
    parent <- tree$edge[,1]
    child <- tree$edge[,2]
    tips <- 1:nrow(states)
    n_nodes <- nrow(states) + tree$Nnode
    root <- nrow(states) + 1

    # edges that start at each node, with children before their parents
    siblings <- split(seq_along(parent), factor(parent, levels=unique(parent)))

    liks <- matrix(0, n_nodes, ncol(states))
    liks[tips,] <- states

    # prior is the weight of each state at the root
    function(Q, prior=NULL) {
        tp <- transition_probabilities(Q, tree$edge.length, omp)

        # log-likelihood added by each node
        logL <- numeric(n_nodes)

        for (edges in siblings) {
            node <- parent[edges[1]]
            x <- 1
            for (i in seq_along(edges)) {
                e <- edges[i]
                x <- x * (tp[,,e] %*% liks[child[e],])
                # from time to time, so it never gets too close to zero. Only
                # once for nodes with two children
                if (i %% 2 == 0 || i == length(edges)) {
                    total <- sum(x)
                    x <- x / total
                    logL[node] <- logL[node] + log(total)
                }
            }
            liks[node,] <- x
        }

        if (!is.null(prior)) {
            logL[root] <- logL[root] + log(sum(liks[root,] * prior))
        }

        return (sum(logL[-tips]))
    }
}
