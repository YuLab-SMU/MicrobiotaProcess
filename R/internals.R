.dist_to_df <- function(x){
    nms <- attr(x, 'Labels')
    n <- length(nms)
    if (n == 0L) {
        return(data.frame(x = character(0), y = character(0), d = numeric(0), stringsAsFactors = FALSE))
    }
    if (n > 1L) {
        len_each <- seq.int(n - 1L, 1L, by = -1L)
        col_idx <- rep.int(seq_len(n - 1L), times = len_each)
        row_idx <- sequence(len_each, from = seq.int(2L, n))
        all_x <- c(nms, nms[col_idx])
        all_y <- c(nms, nms[row_idx])
        all_d <- c(rep.int(0, n), as.numeric(x))
    } else {
        all_x <- nms
        all_y <- nms
        all_d <- 0
    }
    res <- data.frame(x = all_x, y = all_y, d = all_d, stringsAsFactors = FALSE)
    res %<>% dplyr::arrange(!!rlang::sym("x"))
    return(res)
}

.df_to_dist <- function(x, diag = FALSE, upper = FALSE){
    nms <- x$x[!duplicated(x$x)]
    x <- x[x$x != x$y,]
    d <- x$d
    attr(d, 'Labels') <- nms
    attr(d, "Size") <- length(nms)
    attr(d, 'call') <- call('as.dist')
    attr(d, 'diag') <- diag
    attr(d, 'upper') <- upper
    attr(d, 'method') <- NULL
    class(d) <- 'dist'
    return(d)
}


