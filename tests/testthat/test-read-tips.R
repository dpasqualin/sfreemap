context('read_tips')

read <- function(...) {
    file <- tempfile()
    on.exit(unlink(file))
    writeLines(c(...), file)
    read_tips(file)
}

test_that('taxa can have one or more states', {
    expected <- matrix(c(1,0,1, 1,1,0), 3, dimnames=list(c('A','B','C'), c('a','b')))
    expect_equal(read('A\tab', 'B\tb', 'C\ta'), expected)
    expect_equal(read('A\ta'), matrix(1, 1, 1, dimnames=list('A', 'a')))
})

test_that('states can be symbols used in regular expressions', {
    for (symbol in c('?', '.', '*', '+', '(', '[', '^', '$', '\\')) {
        expected <- matrix(c(1,0,0, 0,1,0, 0,0,1), 3
                           , dimnames=list(c('A','B','C'), c('a',symbol,'b')))
        expect_equal(read('A\ta', paste0('B\t', symbol), 'C\tb'), expected)
    }
})
