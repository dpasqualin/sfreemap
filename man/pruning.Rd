\name{pruning}
\alias{pruning}
\title{Prune a phylogetic tree}
\usage{
pruning(t1, t2, reroot=NULL)
}
\examples{
t1 <- ape::read.tree(text='(((a:1,b:1):1,c:2):1,(d:1,e:1):2);')
t2 <- ape::read.tree(text='((a:1,b:1):1,(c:1,d:1):1);')

# only e is not in t2
pruning(t1, t2)

# use d as the outgroup
pruning(t1, t2, reroot='d')
}
\arguments{
    \item{t1}{The tree to be prunned (\code{phylo} object.}
    \item{t2}{The base tree (\code{phylo} object.)}
    \item{reroot}{Optional. The label of the tip to use as the outgroup when
    rerooting \code{t1}.}
}
\description{
Returns t1 with only the tips that are in t2 too. Optionally reroot t1.

The new root usually has three branches. The returned tree has a \code{root.edge} of length
zero in this case, so it is still a rooted tree and can be used with \code{\link{sfreemap}}.
}
\value{
A \code{phylo} object representing the prunned tree.
}

%\references{
%    References
%}

\author{Diego Pasqualin \email{dpasqualin@inf.ufpr.br}}
%\seealso{
%    See Also
%}
%\keyword{phylogenetics}
\keyword{utilities}
