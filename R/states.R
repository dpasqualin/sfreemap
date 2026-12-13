# States of nucleotide data, in the order used by the rate matrix
dna_states <- c("a", "c", "g", "t", "-")

# One row for each symbol that nucleotide data can have, with 1 for the states it
# might be in. "-" is a gap, "?" can be anything and the others are the IUPAC
# codes for nucleotides.
dna_symbols <- function() {
    nucleotides <- c(a="a", c="c", g="g", t="t", u="t", r="ag", y="ct", s="cg", w="at"
                     , k="gt", m="ac", b="cgt", d="agt", h="act", v="acg", n="acgt"
                     , "-"="-", "?"="acgt-")
    res <- t(sapply(strsplit(nucleotides, ""), function(x) as.numeric(dna_states %in% x)))
    colnames(res) <- dna_states
    return (res)
}

# Name of the states in the same order as the rows of Q. Everything that has one
# value for each state, such as the tips and the prior, must use this order.
#   Q   transition rate matrix, or NULL when it is going to be estimated
order_states <- function(tip_states, type, Q=NULL) {

    if (type == "dna") {
        states <- dna_states
    } else {
        states <- as.character(sort(unique(tip_states)))
    }

    if (is.null(Q)) {
        return (states)
    }

    Q_states <- rownames(Q)
    if (is.null(Q_states)) {
        Q_states <- colnames(Q)
    }

    # Q might have states that are not seen at the tips
    if (!is.null(Q_states) && all(states %in% Q_states)) {
        return (Q_states)
    }

    if (nrow(Q) != length(states)) {
        stop("'Q' should have one row for each state (", paste(states, collapse=", ")
             , "), but it has ", nrow(Q), ".", call.=FALSE)
    }

    if (!is.null(Q_states)) {
        warning("the names of 'Q' (", paste(Q_states, collapse=", "), ") don't match the states ("
                , paste(states, collapse=", "), "). Assuming they are in this order.", call.=FALSE)
    }

    return (states)
}

# Matrix with one row for each tip and one column for each state. Values are 1
# for the state of the tip and 0 otherwise. Ambiguous nucleotides have more than
# one state.
build_states_matrix <- function(tip_labels, tip_states, states=order_states(tip_states, "standard")
                                , type="standard") {
    if (type == "dna") {
        symbols <- dna_symbols()
        unknown <- setdiff(clean_dna(tip_states), rownames(symbols))
        if (length(unknown) > 0) {
            stop("unknown nucleotides in 'tip_states': ", paste(unknown, collapse=", "), call.=FALSE)
        }
        res <- symbols[clean_dna(tip_states), states, drop=FALSE]
        rownames(res) <- names(tip_states)
    } else {
        res <- to.matrix(tip_states, states)
    }
    return (res[tip_labels,,drop=FALSE])
}

# Nucleotides can be given in upper case
clean_dna <- function(tip_states) {
    return (tolower(as.character(tip_states)))
}
