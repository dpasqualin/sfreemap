context('number of cores')

# Runs the code and returns the number of cores it asked for, without starting any
# process, so it is safe to ask for more than CRAN allows
cores_used <- function(code) {
    used <- NULL
    local_mocked_bindings(
        mclapply = function(X, FUN, ..., mc.cores) {
            used <<- c(used, mc.cores)
            lapply(X, FUN, ...)
        }
        , support_parallel_mode = function() TRUE
        , .package = 'sfreemap'
    )
    force(code)
    return (used)
}

trees <- sfreemap.corals.trees[1:3]
maps <- sfreemap(trees, sfreemap.corals.tips, parallel=FALSE)

# every function that can run in parallel
run <- list(
    sfreemap = function(...) sfreemap(trees, sfreemap.corals.tips, ...)
    , map_posterior_distribution = function(...) map_posterior_distribution(maps[[1]], maps, ...)
    , rescale = function(...) rescale(maps, 1, parallel=TRUE, ...)
)

for (name in names(run)) {
    test_that(paste(name, 'uses 2 cores unless told otherwise'), {
        old <- options(mc.cores=NULL)
        on.exit(options(old))

        expect_equal(cores_used(run[[name]]()), 2)
        expect_equal(cores_used(run[[name]](mc.cores=5)), 5)

        options(mc.cores=7)
        expect_equal(cores_used(run[[name]]()), 7)
        expect_equal(cores_used(run[[name]](mc.cores=5)), 5)
    })
}
