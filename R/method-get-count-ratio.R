#' @title calculate the count or relative abundance of replicate element with a speficify column
#' 
#' @description
#' Caculate the count or relative abundance of replicate element with a speficify columns
#' 
#' @param data dataframe; a dataframe contained one character column and others is numeric,
#' if featurelist is NULL. Or a numeirc dataframe, if featurelist is non't NULL, all columns 
#' should be numeric.
#' @param featurelist dataframe; a dataframe contained one chatacter column, default is NULL.
#' @param ... additional parameters.
#' @return mean of data.frame by featurelist
#' @export 
#' @author Shuangbin Xu
#' @examples
#' \dontrun{
#' otudafile <- system.file("extdata", "otu_tax_table.txt", 
#'                       package="MicrobiotaProcess")
#' samplefile <- system.file("extdata", 
#'                  "sample_info.txt", package="MicrobiotaProcess")
#' otuda <- read.table(otudafile, sep="\t", header=TRUE, 
#'                     row.names=1, check.names=FALSE, 
#'                     skip=1, comment.char="")
#' sampleda <- read.table(samplefile, 
#'             sep="\t", header=TRUE, row.names=1)
#' taxdf <- otuda[!sapply(otuda, is.numeric)]
#' taxdf <- split_str_to_list(taxdf)
#' otuda <- otuda[sapply(otuda, is.numeric)]
#' phycount <- get_count(otuda, taxdf[,2,drop=FALSE])
#' phyratios <- get_ratio(otuda, taxdf[,2,drop=FALSE])
#' }
get_count <- function(data,
                      featurelist, ...){ 
    dots <- list(...)
    na_rm <- isTRUE(dots$na.rm)
    if (missing(featurelist) || is.null(featurelist)){
        is_num <- vapply(data, is.numeric, logical(1))
        group_cols <- which(!is_num)
        if (length(group_cols) != 1L) {
            numcolwise <- getFromNamespace("numcolwise", "plyr")
            group <- names(data[, !is_num, drop = FALSE])
            out <- data.frame(ddply(data, group, numcolwise(sum), ...),
                              check.names = FALSE, stringsAsFactors = FALSE)
            rownames(out) <- as.vector(out[[group]])
            out[[group]] <- NULL
            return(out)
        }
        grp_vec <- as.character(data[[group_cols[1L]]])
        num_mat <- as.matrix(data[, is_num, drop = FALSE])
    } else {
        rn_data <- rownames(data)
        rn_feat <- rownames(featurelist)
        common_rn <- intersect(rn_data, rn_feat)
        if (length(common_rn) != nrow(data) || !identical(rn_data, rn_feat)) {
            ## Preserve exact base::merge(by = 0) row matching & sorted order when rownames differ
            common_rn <- sort(common_rn)
            d_sub <- data[match(common_rn, rn_data), , drop = FALSE]
            f_sub <- featurelist[match(common_rn, rn_feat), , drop = FALSE]
        } else {
            d_sub <- data
            f_sub <- featurelist
        }
        is_num <- vapply(d_sub, is.numeric, logical(1))
        num_mat <- as.matrix(d_sub[, is_num, drop = FALSE])
        grp_vec <- as.character(f_sub[[1L]])
    }
    summed <- rowsum(num_mat, group = grp_vec, reorder = TRUE, na.rm = na_rm)
    out <- data.frame(summed, check.names = FALSE, stringsAsFactors = FALSE)
    return(out)
}


#' @rdname get_count
#' @export
get_ratio <- function(data, featurelist, ...){
    data <- get_count(data=data, featurelist=featurelist, ...)
    data <- data.frame(prop.table(as.matrix(data),2), check.names=FALSE)
    return(data)
}
