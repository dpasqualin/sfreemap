# Generate the figures used in README.md, with the same code as its quick start.
# Install the package first, then run from the root of the repository:
#
#   Rscript man/figures/README-figures.R

library(sfreemap)

save_png <- function(name, width, height, plot) {
    png(file.path("man", "figures", name), width = width, height = height
        , units = "in", res = 150, type = "cairo", bg = "white")
    on.exit(dev.off())
    force(plot) # lazy evaluation: the plot is drawn here, with the device open
}

data(sfreemap.corals.trees)
data(sfreemap.corals.tips)

maps <- sfreemap(sfreemap.corals.trees, sfreemap.corals.tips)
mpd <- map_posterior_distribution(maps[[1]], maps)

save_png("README-tree.png", 10, 11
         , plot_distribution_tree(mpd, "colonial", type = "emr"))
save_png("README-chart.png", 8, 4.5
         , print(plot_distribution_chart(mpd, 89, type = "emr")))
