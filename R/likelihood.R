# Returns a function that calculates the log-likelihood of a rate matrix. Based on
# ace(), from package ape, written by Emmanuel Paradis, but nodes can have any
# number of children.
#   states  matrix with one row for each tip and one column for each state, as
#           returned by build_states_matrix
tree_likelihood <- function(tree, states, omp=1) {

    tree <- reorder.phylo(tree, "pruningwise")
    n_nodes <- nrow(states) + tree$Nnode

    function(Q, prior=numeric(0)) {
        log_likelihood(Q, tree$edge, tree$edge.length, states, n_nodes, prior, omp)
    }
}
