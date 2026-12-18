# adds legend to an open stochastic map style plot
# modified from phytools (written by Liam J. Revell 2013)
add_subtitle <- function(leg=NULL, colors, cex=0.7, shape="rect", ...) {

    # height and width of legend squares
    h <- strheight(LETTERS[1])
    w <- 25

    x <- y <- -4

    if (is.null(leg)) {
      leg <- names(colors)
    }

    x <- x + (0:(length(leg)-2) * w)
    # add NA a bit separate from the rest
    x <- c(x, w*length(leg))
    y <- rep(y,length(x))

    labels <- leg

    text(x, y+h*0.75, labels, pos=3, cex=par()$cex*1.5)

    if (shape=="rect") {
        rects <- cbind(rep(w, length(x)), rep(h*1, length(x)))
        y <- y + h/2
        symbols(x, y, rectangles=rects, bg=colors, add=TRUE, inches=FALSE)
    } else if (shape=="square") {
        symbols(x, y, squares=rep(w,length(x)), bg=colors, add=TRUE, inches=FALSE)
    } else if (shape=="circle") {
        symbols(x, y, circles=rep(w,length(x)), bg=colors, add=TRUE, inches=FALSE)
    } else {
        stop(paste("shape=\"",shape,"\" is not a recognized option.",sep=""))
    }
}

read_tips <- function(file, character=1, sep="\t") {

    data <- read.csv(file, sep=sep, header=FALSE, colClasses = "character"
                         , fill=FALSE, strip.white = TRUE)

    # data representing the state or states (when ambiguous) in which every taxa # is in
    taxa_state <- data[,character+1]             # first column is the label
    taxa_labels <- names(taxa_state) <- data[,1] # use taxa as state name
    # we have to split ambiguous states to find out how many there are
    possible_states <- paste(taxa_state, collapse='')
    possible_states <- unique(strsplit(possible_states, split='')[[1]])

    # check whether each taxon is in each state. States can be symbols that have a
    # meaning in regular expressions, like "?"
    res <- matrix(0, length(taxa_labels), length(possible_states)
                  , dimnames=list(taxa_labels, possible_states))
    for (state in possible_states) {
        res[grepl(state, taxa_state[taxa_labels], fixed=TRUE),state] <- 1
    }

    return (res)
}

# return t1 only with tips that are in t2 too
# optionally reroot t1, using the tip 'reroot' as the outgroup
pruning <- function(t1, t2, reroot=NULL) {
    tips_to_remove <- t1$tip.label[!t1$tip.label %in% t2$tip.label]
    t <- drop.tip(t1, tips_to_remove)
    if (!is.null(reroot)) {
        if (reroot %in% t$tip.label) {
            t <- root(t, reroot)
            # the new root usually has three branches, which ape takes as an
            # unrooted tree unless there is a root edge. Using resolve.root=TRUE
            # instead would add a branch of length zero, for which there are no
            # dwelling time percentages or mutation rates.
            if (!is.rooted(t)) {
                t$root.edge <- 0
            }
        } else {
            msg <- paste('trying to root tree but tip', reroot, 'doesn\'t exist')
            stop(msg)
        }
    }
    return(t)
}

describe.sfreemap <- function (tree, ...) {
    if (inherits(tree, "phylo")) {
        lmt <- colSums(tree$mapped.edge.lmt)
        emr <- colSums(tree$mapped.edge)
    } else if (inherits(tree, "multiPhylo")) {
        lmt <- t(sapply(tree, function(x) colSums(x$mapped.edge.lmt)))
        lmt <- colMeans(lmt)

        emr <- t(sapply(tree, function(x) colSums(x$mapped.edge)))
        emr <- colMeans(emr)
    } else {
        stop ("tree must be an object of type \"phylo\" or \"multiPhylo\"")
    }

    emr_total <- sum(emr)
    names(emr_total) <- 'total'
    emr <- c(emr, emr_total)
    emr <- rbind(emr, prop=emr/emr_total)

    return (list(transitions=lmt, dwelling_times=emr))
}

# Alias for describe.sfreemap
summary.sfreemap <- function (object, ...) {
    describe.sfreemap(object, ...)
}

# function reorders sfreemap tree
# based on reorderSimmap, written by Liam Revell 2011, 2013
reorder.sfreemap <- function(x, ...) {

    tree <- x

    order <- "cladewise"
    if (hasArg(order)) {
        order <- list(...)$order
    }

    index.only <- FALSE
    if (hasArg(index.only)) {
        index.only <- list(...)$index.only
    }

    index <- reorder.phylo(tree, order, index.only=TRUE, ...)
    if (!index.only) {
        if (inherits(index, "phylo")) {
            ## bug workaround, from phytools package
            index <- whichorder(index$edge[,2], tree$edge[,2])
        }
        tree$edge <- tree$edge[index,]
        tree$edge.length <- tree$edge.length[index]
        if (!is.null(tree$mapped.edge)) {
            tree$mapped.edge <- tree$mapped.edge[index,,drop=FALSE]
            tree$mapped.edge.lmt <- tree$mapped.edge.lmt[index,,drop=FALSE]
        }
        attr(tree, "order") <- order
        return (tree)
    } else {
        return (index)
    }
}

# function whichorder
# written by Liam Revell 2011, 2013
whichorder <- function(x,y) sapply(x,function(x,y) which(x==y),y=y)

freq_to_prob <- function(x) {

    if (is.null(dim(x))) {
        # vector
        result <- (x*100)/sum(x)
    } else if (length(dim(x)) == 2) {
        # matrix
        result <- (x*100)/rowSums(x)
    } else if (length(dim(x)) == 3) {
        # 3-dimentional array
        result <- x
        for (i in 1:dim(x)[3]) {
            tmp <- x[,,i]
            result[,,i] <- (tmp*100) / rowSums(tmp)
        }
    } else {
        stop("dim(x) cannot be greater than 3")
    }
    return (result)
}

## based on function to rescale simmap style trees
## written by Liam J. Revell 2012, 2013, 2014, 2015
rescale <- function(tree, height=NULL, parallel=FALSE, mc.cores=getOption("mc.cores", 2L)) {
    if (inherits(tree, "multiPhylo")){
        tree <- unclass(tree)
        if (parallel==TRUE && support_parallel_mode()) {
            tree <- mclapply(tree, rescale, height, mc.cores=mc.cores)
        } else {
            tree <- lapply(tree, rescale, height)
        }
        class(tree) <- "multiPhylo"
        return (tree)
    } else if (inherits(tree, "phylo")) {
        max_height <- max(nodeHeights(tree))
        if (is.null(height)) {
            height <- max_height
        }
        if (height != max_height) {
            s <- height/max_height
            tree$edge.length <- tree$edge.length * s
            if (inherits(tree, "sfreemap")) {
                tree$mapped.edge <- tree$mapped.edge * s
                tree$mapped.edge.lmt <- tree$mapped.edge.lmt * s
            }
        }
        return(tree)
    } else {
        message("tree should be an object of class \"phylo\" or \"multiPhylo\"")
    }
}

# Currently parallelism is only supported on linux
support_parallel_mode <- function() {
    os <- Sys.info()['sysname']
    return(os %in% c('Linux',  'Darwin'))
}
