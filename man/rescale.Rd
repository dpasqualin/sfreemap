\name{rescale}
\alias{rescale}
\title{Rescale branches of a \code{phylo} or \code{multiPhylo} object to a given height}
\usage{
rescale(tree, height=NULL, parallel=FALSE, mc.cores=getOption("mc.cores", 2L))
}
\examples{
tree <- sfreemap(sfreemap.corals.trees[[1]], sfreemap.corals.tips)
rescaled <- rescale(tree, height=1)

# dwelling times are in the same unit as the branch lengths
sum(tree$mapped.edge)
sum(rescaled$mapped.edge)
}
\arguments{
    \item{tree}{One or more trees, result of a \link{sfreemap} execution;}
    \item{height}{The desired height to scale branches to.}
    \item{parallel}{Whether computation should run in parallel. Only useful for \code{multiPhylo};}
    \item{mc.cores}{The number of processes to use when running in parallel. Defaults to the option
    \code{mc.cores} or, when it is not set, to 2.}
}
\description{
    Rescale a \code{phylo} or \code{multiPhylo} object to a given height.
}
%\details{
%    Details
%}
\value{
    A phylogenetic tree of class \code{phylo} or \code{multiPhylo} with its branches
    rescaled.
}

%\references{
%    \code{\link{sfreemap}}
%}

\author{Diego Pasqualin \email{dpasqualin@inf.ufpr.br}}
\seealso{
    \code{\link{sfreemap}}
}
\keyword{phylogenetics}
%\keyword{simulation}
