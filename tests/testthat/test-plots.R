context('plots')

# Plots go to a null device, so running the tests doesn't create an Rplots.pdf
with_null_device <- function(code) {
    pdf(NULL)
    on.exit(dev.off())
    force(code)
}

map_corals <- function(n) {
    sfreemap(sfreemap.corals.trees[1:n], sfreemap.corals.tips, parallel=FALSE)
}

test_that ('plot_distribution_chart draws all types without warnings', {

    # fail if a deprecated function or argument is used. Deprecation warnings
    # are not enough, testthat doesn't count them in expect_warning(x, NA)
    old <- options(lifecycle_verbosity='error')
    on.exit(options(old))

    sm <- map_corals(5)
    map <- map_posterior_distribution(sm[[1]], sm, parallel=FALSE)

    for (type in c('emr', 'lmt', 'mr')) {
        expect_warning(
            with_null_device(print(plot_distribution_chart(map, type=type)))
            , NA
        )
    }
})

test_that ('the title of plot_distribution_chart says what is in the chart', {

    sm <- map_corals(2)
    map <- map_posterior_distribution(sm[[1]], sm, parallel=FALSE)

    titles <- c(emr='Dwelling Times', lmt='State Transitions', mr='Mutation Rates')
    for (type in names(titles)) {
        title <- plot_distribution_chart(map, type=type)$labels$title
        expect_match(paste(deparse(title), collapse='')
                     , paste('Posterior Distribution of', titles[[type]])
                     , fixed=TRUE)
    }
})

test_that ('the plot of a correlation draws without warnings', {

    sm <- map_corals(2)
    cor <- correlation(sm[[1]], 'colonial', 'a') +
           correlation(sm[[2]], 'colonial', 'b')

    expect_warning(with_null_device(plot(cor)), NA)
})

test_that ('plot_mutation_rate separates the trees in groups', {

    old <- options(lifecycle_verbosity='error')
    on.exit(options(old))

    sm <- map_corals(6)
    res <- with_null_device(sfreemap:::plot_mutation_rate(sm, combination=3))

    n_values <- 2 * nrow(sm[[1]]$edge) # 2 trees per group
    expect_equal(c(table(res$color)), c('1'=n_values, '2'=n_values, '3'=n_values))

    # the first group has trees 1 and 4, and only outliers are removed
    rates <- unlist(lapply(sm[c(1, 4)], function(x) {
        rowSums(x$mapped.edge.lmt) / x$edge.length
    }), use.names=FALSE)
    upper <- grDevices::boxplot.stats(rates)$stats[5]
    expect_equal(res$value[res$color == '1'], ifelse(rates > upper, NA, rates))
})

test_that ('plot_mutation_rate validates its input', {

    sm <- map_corals(4)

    expect_error(sfreemap:::plot_mutation_rate(sm[[1]]), 'multiPhylo')
    expect_error(sfreemap:::plot_mutation_rate(sm, combination=3), 'multiple of')
})
