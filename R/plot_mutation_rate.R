plot_mutation_rate <- function(tree, combination=3) {
    if (!inherits(tree, "multiPhylo")) {
        stop("tree must be a 'multiPhylo' object")
    }
    if (length(tree) %% combination != 0) {
        stop("number of trees must be a multiple of 'combination'")
    }

    groups <- list()
    for (i in 1:combination) {
        # all trees of the ith group
        group <- tree[seq(i, length(tree), combination)]
        # mutation rate for every branch on every tree of the group
        group <- c(sapply(group, function(t) rowSums(t$mapped.edge.lmt)/t$edge.length))
        # drop outliers, using NA so all groups keep the same number of values
        group[group > boxplot.stats(group)$stats[5]] <- NA
        groups[[i]] <- group
    }
    groups <- sapply(groups, cbind)

    # one row for each value of each group
    to_plot <- data.frame(
        n=rep(seq_len(nrow(groups)), times=combination)
        , color=rep(as.character(1:combination), each=nrow(groups))
        , value=c(groups)
    )

    p <- ggplot(to_plot, aes(x=.data$value, fill=.data$color)) +
            geom_density(position='stack', na.rm=TRUE)

    print(p)

    return(data.frame(to_plot))
}
