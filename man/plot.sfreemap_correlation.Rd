\name{plot.sfreemap_correlation}
\alias{plot.sfreemap_correlation}
\title{Plot a correlation matrix}
\usage{
\method{plot}{sfreemap_correlation}(x, y=NULL, ...)
}
\examples{
tree <- sfreemap.corals.trees[[1]]
r1 <- sfreemap(tree, sfreemap.corals.tips, model='SYM')
r2 <- sfreemap(tree, sfreemap.corals.tips, model='ARD')

cor <- correlation(r1, 'colonial', 'SYM') + correlation(r2, 'colonial', 'ARD')
plot(cor)
}
\arguments{
    \item{x}{A result of \link{correlation} function;}
    \item{y}{Not used;}
    \item{...}{Not used.}
}
\description{
    Plot a correlation matrix.
}
\details{
    Each mapping added to \code{x} is a row and a column of the matrix. The
    diagonal has the histograms of the dwelling times, the panels below it
    have the scatter plots for each pair of mappings, and the ones above it
    have the absolute values of the correlations. Branches that end in a tip are
    green, and the others are grey.
}
\value{
    No return value, called to draw the plot.
}

\author{Diego Pasqualin \email{dpasqualin@inf.ufpr.br}}
\seealso{
    \link{correlation}
}
\keyword{utilities}
