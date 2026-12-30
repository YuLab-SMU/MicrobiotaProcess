#' @author GhuangChuangYu
#' @importFrom grDevices colorRampPalette
#' @keywords internal
# this is from `ggtree`
get_cols <- function (n){
    col <- c("#8dd3c7", "#ffffb3", "#bebada", "#fb8072", "#80b1d3",
             "#fdb462", "#b3de69", "#fccde5", "#d9d9d9", "#bc80bd",
             "#ccebc5", "#ffed6f")
    col2 <- c("#1f78b4", "#ffff33", "#c2a5cf", "#ff7f00", "#810f7c",
              "#a6cee3", "#006d2c", "#4d4d4d", "#8c510a", "#d73027",
              "#78c679", "#7f0000", "#41b6c4", "#e7298a", "#54278f")
    col3 <- c("#a6cee3", "#1f78b4", "#b2df8a", "#33a02c", "#fb9a99",
              "#e31a1c", "#fdbf6f", "#ff7f00", "#cab2d6", "#6a3d9a",
              "#ffff99", "#b15928")
    colorRampPalette(col2)(n)
}

#' @keywords internal 
setfactorlevels <- function(data, factorlist){
    factornames <- intersect(colnames(data), names(factorlist))
    if (length(factornames)>0){
            for(i in factornames){
                    data[[match(i,colnames(data))]] <- factor(data[[match(i, colnames(data))]], 
                               levels=as.vector(factorlist[[match(i,names(factorlist))]]))
            }
    }
    return(data)
}

#' @keywords internal
get_otudata <- function(obj){
    otudata <- obj@otu_table
    otudata <- data.frame(otudata, check.names=FALSE)
    if(obj@otu_table@taxa_are_rows){
        otudata <- data.frame(t(otudata), check.names=FALSE)
    }
    return (otudata)
}

#' @keywords internal
checkotu <- function(obj){
    if (is.null(obj@otu_table)){
    	stop("The otu table is empty!")
    }else{
    	otuda <- get_otudata(obj)
    	return(otuda)
    }
}

#' @keywords internal
checksample <- function(obj){
    if (is.null(obj@sam_data)){
    	stop("The sample_data is empty")
    }else{
    	sampleda <- get_sample(obj)
    	return(sampleda)
    }
}

#' @keywords internal.
get_sample <- function(obj){
    if (is.null(obj@sam_data)){
    	sampleda <- NULL
    }else{
    	sampleda <- data.frame(obj@sam_data, check.names=FALSE)
    }
    return(sampleda)
}

#' @keywords internal
taxlevelchar <- c("k", "p", "c", "o", "f", "g", "s", "st")

newtaxname <- function(x, y){
    y <- as.vector(y)
    x[y] <- paste(taxlevelchar[y], x[y], sep="__un_")
    x
}

#' @importFrom zoo na.locf
#' @keywords internal
filltaxname <- function(taxdf, type="species"){
    tmprownames <- rownames(taxdf)
    tmpcolnames <- colnames(taxdf)
    mat <- as.matrix(taxdf)
    storage.mode(mat) <- "character"
    nc <- ncol(mat)
    nr <- nrow(mat)
    if (nr == 0L || nc == 0L) {
        out <- data.frame(mat, check.names = FALSE, stringsAsFactors = FALSE)
        rownames(out) <- tmprownames
        colnames(out) <- tmpcolnames
        return(out)
    }

    lvl_chars <- if (type != "species" || nc >= 9L) {
        paste0("d", seq_len(nc))
    } else {
        taxlevelchar[seq_len(nc)]
    }

    bad_len <- is.na(mat) | (nchar(mat, keepNA = TRUE) <= 4L)
    mat[bad_len] <- NA_character_

    if (anyNA(mat[, 1L])) {
        prefix <- if (type == "species") "k__" else "d1__"
        mat[is.na(mat[, 1L]), 1L] <- paste0(prefix, "Unknown")
    }

    is_missing <- is.na(mat)
    if (!any(is_missing)) {
        out <- data.frame(mat, check.names = FALSE, stringsAsFactors = FALSE)
        rownames(out) <- tmprownames
        colnames(out) <- tmpcolnames
        return(out)
    }

    if (nc >= 2L) {
        for (j in 2L:nc) {
            miss_j <- is_missing[, j]
            if (any(miss_j)) {
                mat[miss_j, j] <- mat[miss_j, j - 1L]
            }
        }
        for (j in 2L:nc) {
            miss_j <- is_missing[, j]
            if (any(miss_j)) {
                mat[miss_j, j] <- paste(lvl_chars[j], mat[miss_j, j], sep = "__un_")
            }
        }
    }

    out <- data.frame(mat, check.names = FALSE, stringsAsFactors = FALSE)
    rownames(out) <- tmprownames
    colnames(out) <- tmpcolnames
    return(out)
}

#' @keywords internal
addtaxlevel <- function(taxdf, taxlevelchar){
    taxlevelchar <- taxlevelchar[seq_len(length(taxdf))]
    paste(taxlevelchar, taxdf, sep="__")
}

#' @importFrom tibble column_to_rownames
#' @keywords internal
fillNAtax <- function(taxdf, type="species"){
    taxdf <- remove_na_taxonomy_rank(taxdf)
    nc <- ncol(taxdf)
    if (nc == 0L || nrow(taxdf) == 0L) {
        taxdf <- data.frame(taxdf, check.names = FALSE, stringsAsFactors = FALSE)
        attr(taxdf, "fillNAtax") <- TRUE
        return(taxdf)
    }
    lvl_chars <- if (type != "species" || nc >= 9L){
        paste0('d', seq_len(nc))
    }else{
        c("k", "p", "c", "o", "f", "g", "s", "st")[seq_len(nc)]
    }
    col1_chr <- as.character(taxdf[, 1L])
    non_empty_col1 <- col1_chr[!is.na(col1_chr) & nzchar(col1_chr)]
    probe_val <- if (length(non_empty_col1) > 0L) non_empty_col1[1L] else NA_character_
    has_prefix <- !is.na(probe_val) && (
        grepl("^k__", probe_val, ignore.case = TRUE) ||
        grepl("^d[0-9]*__", probe_val, ignore.case = TRUE)
    )
    if (!has_prefix){
        tmprownames <- rownames(taxdf)
        tmpcolnames <- colnames(taxdf)
        mat <- as.matrix(taxdf)
        storage.mode(mat) <- "character"
        mat[is.na(mat)] <- ""
        for (j in seq_len(nc)) {
            mat[, j] <- paste(lvl_chars[j], mat[, j], sep = "__")
        }
        taxdf <- data.frame(mat, check.names = FALSE, stringsAsFactors = FALSE)
        rownames(taxdf) <- tmprownames
        colnames(taxdf) <- tmpcolnames
    }
    taxdf <- filltaxname(taxdf, type = type)
    taxdf <- repduplicatedtaxcheck(taxdf)
    attr(taxdf, "fillNAtax") <- TRUE 
    return(taxdf)
}

#' @keywords internal
remove_unclassfied <- function(taxdf){
    taxdf[grepl.data.frame("Unclassified|Unknown|unknown|Unassig", taxdf, ignore.case=TRUE)] <- NA
    return(taxdf)
}

grepl.data.frame <- function(pattern, x, ...){
    y <- if (length(x)) {
             do.call("cbind", lapply(x, "grepl", pattern=pattern, ...))
         }else{
             matrix(FALSE, length(row.names(x)), 0)
         }
    if (.row_names_info(x) > 0L)
        rownames(y) <- row.names(x)
    y
}

.disambiguate_tax_cols <- function(df, start_col = 2L) {
    nc <- ncol(df)
    if (nc < start_col || nrow(df) <= 1L) {
        return(list(data = df, changed = FALSE))
    }
    any_changed <- FALSE
    for (i in seq.int(nc, start_col, by = -1L)) {
        child <- as.character(df[[i]])
        parent <- as.character(df[[i - 1L]])
        pair_key <- paste(child, parent, sep = "\r")
        uniq_mask <- !duplicated(pair_key)
        u_child <- child[uniq_mask]
        dup_children <- unique(u_child[duplicated(u_child)])
        if (length(dup_children) > 0L) {
            hit <- child %in% dup_children
            df[[i]][hit] <- paste(child[hit], parent[hit], sep = "_")
            any_changed <- TRUE
        }
    }
    list(data = df, changed = any_changed)
}

#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column column_to_rownames
#' @keywords internal
duplicatedtaxcheck <- function(taxdf){
    if (ncol(taxdf) <= 1L){
        return(taxdf)
    }
    taxdf <- taxdf %>% rownames_to_column()
    if (ncol(taxdf) >= 3L) {
        taxdf <- .disambiguate_tax_cols(taxdf, start_col = 3L)$data
    }
    return(taxdf)
}

#' @keywords internal
repduplicatedtaxcheck <- function(taxdf){
    if (ncol(taxdf) <= 1L || nrow(taxdf) <= 1L) {
        return(taxdf)
    }
    rn <- rownames(taxdf)
    max_iter <- max(1L, ncol(taxdf))
    for (iter in seq_len(max_iter)) {
        res <- .disambiguate_tax_cols(taxdf, start_col = 2L)
        taxdf <- res$data
        if (!res$changed) {
            break
        }
    }
    rownames(taxdf) <- rn
    return(taxdf)
}

## #' @keywords internal
## ## reference https://rdrr.io/cran/stackoverflow/man/match.call.defaults.html
## match.call.defaults <- function(fun) {
##     if (!is.na(fun)){
##         print(args(diff_analysis.data.frame))
##         args(diff_analysis.data.frame)
##     }else{
##         call <- evalq(match.call(expand.dots=TRUE), parent.frame(1))
##         formals <- evalq(formals(), parent.frame(1))
##         for(i in setdiff(names(formals), c(names(call)))){
##             call[i] <- list(formals[[i]])
##         }
##         match.call(sys.function(sys.parent()), call)
##     }
## }

#' @keywords internal
extract_args <- function(obj, arg){
    if (!"someparams" %in% methods::slotNames(obj)){
        stop("The object don't have someparams slot!")
    }else{
        args <- obj@someparams
        argres <- args[[arg]]
        return(argres)
    }
}

# #' @importFrom utils globalVariables
# utils::globalVariables('taxlevelchar')

#' @importFrom stats sd 
#' @importFrom plyr ddply
# Adapted from Rmisc
summarySE <- function (data = NULL, measurevar, groupvars = NULL, na.rm = FALSE,
                       conf.interval = 0.95, .drop = TRUE){
    length2 <- function(x, na.rm = FALSE) {
        if (na.rm)
            sum(!is.na(x))
        else length(x)
    }
    datac <- ddply(data, 
                   groupvars, 
                   .drop = .drop, 
                   .fun = function(xx, col, na.rm) {
          c(N = length2(xx[, col], na.rm = na.rm), mean = mean(xx[, col], na.rm = na.rm), 
            sd = sd(xx[, col], na.rm = na.rm))
          }, measurevar, na.rm)
    datac %<>% dplyr::rename(!!measurevar:="mean")
    datac$se <- datac$sd/sqrt(datac$N)
    ciMult <- qt(conf.interval/2 + 0.5, datac$N - 1)
    datac$ci <- datac$se * ciMult
    return(datac)
}

#' @importFrom stats qt
# reference to Rmisc
CI <- function (x, ci = 0.95, na.rm=FALSE){
    a <- mean(x, na.rm = na.rm)
    s <- sd(x, na.rm = na.rm)
    if (na.rm){
        x <- x[!is.na(x)]
    }
    n <- length(x)
    error <- qt(ci + (1 - ci)/2, df = n - 1) * s/sqrt(n)
    return(c(upper = a + error, mean = a, lower = a - error))
}

.return_wrap <- function(...){
    msg <- paste(..., collapse = "", sep = "")
    wrapped <- strwrap(msg, width = getOption("width") - 2) %>%
               glue::glue_collapse(., "\n", last = "\n")
    wrapped
}

message_wrap <- function(...){
    msg <- .return_wrap(...)
    message(msg)
}

stop_wrap <- function(...){
    msg <- .return_wrap(...)
    stop(msg, call. = FALSE)
}

warning_wrap <- function(...){
    msg <- .return_wrap(...)
    warning(msg, call. = FALSE)
}

remove_MP_internal_res <- function(x){
    x <- x[,!vapply(x, function(i)is.list(i), logical(1))]
    index <- lapply(MP_internal_res, function(i)which(grepl(paste0("^",i), colnames(x)))) %>%
             unlist() %>%
             unique()
    if (length(index) > 0) x <- x[-index]
    return(x)
}

MP_internal_res <- c("Observe", "Chao1", "ACE", "Shannon", 
                     "Simpson", "Pielou", 'PC', 'PCo', 
                     'CA', 'NMDS', 'RDA', 'CCA', "PAE", "NRI", 
                     "NTI", "PD", 'IAC', "HAED", "EAED")
