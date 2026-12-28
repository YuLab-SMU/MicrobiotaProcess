#' @title get the data of specified taxonomy
#' @param obj phyloseq, phyloseq class or data.frame
#' the shape of data.frame (nrow sample * column feature
#' taxa_are_rows set FALSE, nrow feature * ncol sample, 
#' taxa_are_rows set TRUE).
#' @param taxa_are_rows logical, if the column of data.frame
#' are features, it should be set FALSE.
#' @param taxda data.frame, the classifies of feature contained 
#' in obj(data.frame).
#' @param taxlevel character, the column names of taxda that you want to get.
#' when the input is phyloseq class, you can use 1 to 7.
#' @param sampleda data.frame, the sample information.
#' @param type character, the type of datasets, default is "species", 
#' if the dataset is not about species, such as dataset of kegg function, 
#' you should set it to "others". 
#' @param ..., additional parameters.
#' @return phyloseq class contained tax data.frame and sample information.
#' @author Shuangbin Xu
#' @export
#' @rdname get_taxadf
#' @examples
#' \dontrun{
#' library(ggplot2)
#' data(test_otu_data)
#' test_otu_data %<>% as.phyloseq()
#' phytax <- get_taxadf(test_otu_data, taxlevel=2)
#' phytax
#' head(phyloseq::otu_table(phytax))
#' phybar <- ggbartax(phytax) + 
#'          xlab(NULL) + ylab("relative abundance (%)")
#' }
setGeneric("get_taxadf", function(obj, ...)standardGeneric("get_taxadf"))

#' @aliases get_taxadf,phyloseq
#' @rdname get_taxadf
#' @export
setMethod("get_taxadf", "phyloseq", function(obj, taxlevel=2, type="species",...){
    if (is.null(obj@tax_table)){
    	stop("The tax table is empty!")
    }else{
        taxdf <- obj@tax_table
        
        if (!"fillNAtax" %in% names(attributes(taxdf))){
            taxdf <- fillNAtax(taxdf, type)
        }
    }
    otuda <- checkotu(obj)
    sampleda <- get_sample(obj)
    taxanames <- colnames(obj@tax_table)
    if (inherits(taxlevel, 'numeric')){taxlevel <- taxanames[taxlevel]}
    if (inherits(taxlevel, 'character')){
        if (!taxlevel %in% taxanames){
            stop("the taxlevel should be among the values of rank_names(phyloseq)")
        }else{
            taxlevel <- taxanames[match(taxlevel, taxanames)]
        }
    }
    taxdf <- get_taxadf(obj=otuda, 
                        taxda=taxdf, 
                        taxlevel=taxlevel,
                        sampleda=sampleda,
                        taxa_are_rows=FALSE,
                        type=type, 
                        ...)
    return(taxdf)
})

#' @aliases get_taxadf,data.frame
#' @rdname get_taxadf
#' @export 
setMethod("get_taxadf", "data.frame", 
          function(obj, taxda, 
                   taxa_are_rows,
                   taxlevel,
                   sampleda=NULL, 
                   type="species", ...){
    if (!taxa_are_rows){
        obj <- data.frame(t(obj), check.names=FALSE)
    }
    if(!is.null(sampleda) && !inherits(sampleda, "sample_data")){
        sampleda <- phyloseq::sample_data(sampleda)
    }
    if (!"fillNAtax" %in% names(attributes(taxda))){
        taxda <- fillNAtax(taxda, type=type)
    }
    if (inherits(taxlevel, "numeric")){taxlevel <- colnames(taxda)[taxlevel]}
    tmptax <- taxda[, match(taxlevel, colnames(taxda)), drop=FALSE]
    tmptaxda <- taxda[, seq(from=1, to=match(taxlevel, colnames(taxda))), drop=FALSE]
    tmptaxda <- tmptaxda[!duplicated(tmptaxda),,drop=FALSE]
    rownames(tmptaxda) <- as.vector(tmptaxda[, match(taxlevel, colnames(tmptaxda))])
    taxdf <- phyloseq::otu_table(get_count(data=obj, 
                                 featurelist=tmptax), 
                       taxa_are_rows=TRUE)
    taxdf <- phyloseq::phyloseq(taxdf, sampleda, phyloseq::tax_table(as.matrix(tmptaxda)))
    attr(taxdf@tax_table, "fillNAtax") <- TRUE
    return(taxdf)
})


#' Calculate the (relative) abundance of each taxonomy class for each sample or group.
#' @rdname mp_cal_abundance-methods
#' @param .data MPSE or tbl_mpse object
#' @param .abundance the name of otu abundance to be calculated
#' @param .group the name of group to be calculated.
#' @param relative logical whether calculate the relative abundance.
#' @param action character, "add" joins the new information to the taxatree and 
#' otutree if they exists (default). In addition, All taxonomy class will be added 
#' the taxatree, and OTU (tip) information will be added to the otutree."only" return 
#' a non-redundant tibble with the just new information. "get" return 'taxatree' slot
#' which is a treedata object.
#' @param force logical whether calculate the relative abundance forcibly when the abundance 
#' is not be rarefied, default is FALSE.
#' @param ... additional parameters.
#' @return update object or tibble according the 'action'
#' @seealso [mp_plot_abundance()] and [mp_extract_abundance()]
#' @importFrom data.table setDT
#' @author Shuangbin Xu
#' @export
#' @examples
#' data(mouse.time.mpse)
#' mouse.time.mpse %<>%
#'   mp_rrarefy() 
#' mouse.time.mpse
#' mouse.time.mpse %<>%
#'   mp_cal_abundance(.abundance=RareAbundance, action="add") %>% 
#'   mp_cal_abundance(.abundance=RareAbundance, .group=time, action="add") 
#' mouse.time.mpse
#' library(ggplot2)
#' f <- mouse.time.mpse %>%
#'      mp_plot_abundance(
#'         .abundance=RelRareAbundanceBySample,
#'         .group = time,
#'         taxa.class = "Phylum",
#'         topn = 20,
#'         geom = "heatmap",
#'         feature.dist = "bray",
#'         feature.hclust = "average"
#'      ) %>%
#'      set_scale_theme(
#'         x = scale_fill_manual(values=c("orange", "deepskyblue")),
#'         aes_var = time
#'      )
#' f
#' p1 <- mouse.time.mpse %>% 
#'       mp_plot_abundance(.abundance=RelRareAbundanceBySample, 
#'                         .group=time, taxa.class="Phylum", 
#'                         topn=20, order.by.feature = "p__Firmicutes",
#'                         width = 4/5
#'                         )
#' p2 <- mouse.time.mpse %>% 
#'       mp_plot_abundance(.abundance = RareAbundance, 
#'                         .group = time, 
#'                         taxa.class = Phylum, 
#'                         topn = 20, 
#'                         relative = FALSE, 
#'                         force = TRUE,
#'                         order.by.feature = TRUE
#'                         )
#' p1 / p2
#' # Or you can also extract the result and visulize it with ggplot2 and ggplot2-extension
#' \dontrun{
#' tbl <- mouse.time.mpse %>%
#'        mp_extract_abundance(taxa.class="Class", topn=10)
#' tbl
#' library(ggplot2)
#' library(ggalluvial)
#' library(dplyr)
#' tbl %<>%
#'   tidyr::unnest(cols=RareAbundanceBySample) 
#' tbl
#' p <- ggplot(data=tbl,
#'             mapping=aes(x=Sample, 
#'                         y=RelRareAbundanceBySample, 
#'                         alluvium=label,
#'                         fill=label)
#'      ) + 
#'      geom_flow(stat="alluvium", lode.guidance = "frontback", color = "darkgray") +
#'      geom_stratum(stat="alluvium") +
#'      labs(x=NULL, y="Relative Abundance (%)") +
#'      scale_fill_brewer(name="Class", type = "qual", palette = "Paired") +
#'      facet_grid(cols=vars(time), scales="free_x", space="free") +
#'      theme(axis.text.x=element_text(angle=-45, hjust=0))
#' p
#' }
setGeneric("mp_cal_abundance", 
           function(.data, 
                    .abundance = NULL, 
                    .group = NULL, 
                    relative = TRUE, 
                    action = "add",
                    force = FALSE, 
                    ...){
    standardGeneric("mp_cal_abundance")
})

.rowsum_preserve_na <- function(mat, grp_vec) {
    grp_chr <- as.character(grp_vec)
    na_sentinel <- "\x01__MP_NA_SENTINEL__"
    has_na <- anyNA(grp_chr)
    if (has_na) {
        grp_chr[is.na(grp_chr)] <- na_sentinel
    }
    agg <- rowsum(mat, group = grp_chr, reorder = FALSE, na.rm = TRUE)
    lbls <- rownames(agg)
    if (has_na) {
        lbls[lbls == na_sentinel] <- NA_character_
        rownames(agg) <- NULL
    }
    list(matrix = agg, labels = lbls)
}

.cal_abundance_from_matrix <- function(mat, tax_map_df, sampleda_aligned, abun_nm, byID2, relative) {
    sample_ids <- colnames(mat)
    m_len <- length(sample_ids)
    col_tot <- colSums(mat, na.rm = TRUE)
    safe_col_denom <- ifelse(col_tot > 0, col_tot, 1)

    otu_rel_mat <- NULL
    if (is.null(byID2) && isTRUE(relative)) {
        otu_rel_mat <- sweep(mat, 2L, safe_col_denom, "/") * 100
        if (any(col_tot == 0)) {
            otu_rel_mat[, col_tot == 0] <- 0
        }
    }

    tax_cols <- colnames(tax_map_df)
    da_list <- vector("list", length(tax_cols))

    if (is.null(byID2)) {
        newabun <- abun_nm
        bygroup <- paste0(abun_nm, "BySample")
        newRelabun <- paste0("Rel", abun_nm, "BySample")
        sampledat <- tibble::as_tibble(remove_MP_internal_res(x = sampleda_aligned))
        extra_sample_cols <- as.list(sampledat[setdiff(colnames(sampledat), "Sample")])

        for (idx_r in seq_along(tax_cols)) {
            r_nm <- tax_cols[idx_r]
            f_vec <- as.character(tax_map_df[[r_nm]])
            if (idx_r == 1L && !anyNA(f_vec) && !anyDuplicated(f_vec)) {
                rank_abun <- mat
                feat_labels <- f_vec
                rank_rel <- otu_rel_mat
            } else {
                rs_obj <- .rowsum_preserve_na(mat, f_vec)
                rank_abun <- rs_obj$matrix
                feat_labels <- rs_obj$labels
                if (isTRUE(relative)) {
                    rank_rel <- sweep(rank_abun, 2L, safe_col_denom, "/") * 100
                    if (any(col_tot == 0)) {
                        rank_rel[, col_tot == 0] <- 0
                    }
                } else {
                    rank_rel <- NULL
                }
            }

            n_feat <- nrow(rank_abun)
            nested_col <- if (isTRUE(relative)) {
                lapply(seq_len(n_feat), function(k) {
                    cols_k <- c(
                        list(Sample = sample_ids),
                        stats::setNames(
                            list(as.numeric(rank_abun[k, ]), as.numeric(rank_rel[k, ])),
                            c(newabun, newRelabun)
                        ),
                        extra_sample_cols
                    )
                    tibble::new_tibble(cols_k, nrow = m_len)
                })
            } else {
                lapply(seq_len(n_feat), function(k) {
                    cols_k <- c(
                        list(Sample = sample_ids),
                        stats::setNames(list(as.numeric(rank_abun[k, ])), newabun),
                        extra_sample_cols
                    )
                    tibble::new_tibble(cols_k, nrow = m_len)
                })
            }
            da_list[[idx_r]] <- tibble::tibble(
                OTU = feat_labels,
                !!rlang::sym(bygroup) := nested_col
            )
        }
    } else {
        grp_suffix <- paste0(byID2, collapse = "And")
        newabun <- paste0(abun_nm, "By", grp_suffix)
        bygroup <- newabun
        newRelabun <- paste0("Rel", abun_nm, "By", grp_suffix)

        grp_df <- tibble::as_tibble(sampleda_aligned[, byID2, drop = FALSE])
        key_parts <- lapply(grp_df, function(col) {
            chr <- as.character(col)
            ifelse(is.na(col), "\x01__MP_NA__", paste0("V:", chr))
        })
        comp_key <- if (length(key_parts) == 1L) {
            key_parts[[1L]]
        } else {
            do.call(paste, c(key_parts, list(sep = "\x02")))
        }
        u_keys <- unique(comp_key)
        grp_code <- match(comp_key, u_keys)
        grp_unique <- grp_df[!duplicated(grp_code), , drop = FALSE]
        g_len <- nrow(grp_unique)
        grp_cols_list <- as.list(grp_unique)
        grp_counts <- as.numeric(tabulate(grp_code, nbins = g_len))
        grp_tot <- as.numeric(rowsum(col_tot, group = grp_code, reorder = TRUE, na.rm = TRUE))
        safe_grp_denom <- ifelse(grp_tot > 0, grp_tot, 1)

        for (idx_r in seq_along(tax_cols)) {
            r_nm <- tax_cols[idx_r]
            f_vec <- as.character(tax_map_df[[r_nm]])
            if (idx_r == 1L && !anyNA(f_vec) && !anyDuplicated(f_vec)) {
                rank_abun <- mat
                feat_labels <- f_vec
            } else {
                rs_obj <- .rowsum_preserve_na(mat, f_vec)
                rank_abun <- rs_obj$matrix
                feat_labels <- rs_obj$labels
            }
            n_feat <- nrow(rank_abun)
            grp_sum_t <- rowsum(t(rank_abun), group = grp_code, reorder = TRUE, na.rm = TRUE)
            grp_sum_mat <- matrix(t(grp_sum_t), nrow = n_feat, ncol = g_len)

            if (isTRUE(relative)) {
                grp_rel_mat <- sweep(grp_sum_mat, 2L, safe_grp_denom, "/") * 100
                if (any(grp_tot == 0)) {
                    grp_rel_mat[, grp_tot == 0] <- 0
                }
                nested_col <- lapply(seq_len(n_feat), function(k) {
                    cols_k <- c(
                        grp_cols_list,
                        stats::setNames(
                            list(as.numeric(grp_sum_mat[k, ]), as.numeric(grp_rel_mat[k, ])),
                            c(newabun, newRelabun)
                        )
                    )
                    tibble::new_tibble(cols_k, nrow = g_len)
                })
            } else {
                grp_mean_mat <- sweep(grp_sum_mat, 2L, grp_counts, "/")
                nested_col <- lapply(seq_len(n_feat), function(k) {
                    cols_k <- c(
                        grp_cols_list,
                        stats::setNames(list(as.numeric(grp_mean_mat[k, ])), newabun)
                    )
                    tibble::new_tibble(cols_k, nrow = g_len)
                })
            }
            da_list[[idx_r]] <- tibble::tibble(
                OTU = feat_labels,
                !!rlang::sym(bygroup) := nested_col
            )
        }
    }

    list(da_list = da_list, otu_rel_mat = otu_rel_mat)
}

#' @rdname mp_cal_abundance-methods
#' @aliases mp_cal_abundance,MPSE 
#' @importFrom dplyr across
#' @exportMethod mp_cal_abundance
setMethod("mp_cal_abundance", signature(.data="MPSE"), 
          function(.data, 
                   .abundance = NULL, 
                   .group = NULL, 
                   relative = TRUE, 
                   action = "add", 
                   force = FALSE,
                   ...){

    action %<>% match.arg(c("add", "get", "only"))
          
    .abundance <- rlang::enquo(.abundance)
    .group <- rlang::enquo(.group)

    if (rlang::quo_is_null(.abundance)){
        .abundance <- as.symbol("RareAbundance")
    }    

    if (!valid_rare(.data, .abundance=.abundance) && !force){
        trash <- try(silent = TRUE,
                     expr = {
                         .data <- mp_rrarefy(.data = .data, ...)
                     }
                 )
        if (inherits(trash, "try-error")){
            stop_wrap("The 'Abundance' column cannot be rarefied, please check whether it is integer (count).
                       Or you can set 'force=TRUE' to calculate the (relative) abundance without rarefaction.
                      ")
        }

        message_wrap("The rarefied abundance of species might not be provided. Rarefaction of all
                      observations is performed automatically using 'Abundance' column. If you still 
                      want to calculate the (relative) 'abundance' with the specified '.abundance',
                      you can set 'force=TRUE'. ")
        .abundance <- as.symbol("RareAbundance")
    }
    abun_nm <- rlang::as_name(.abundance)
    assaysvar <- .data %>% SummarizedExperiment::assayNames()
    xx <- SummarizedExperiment::assays(.data)@listData
    mat <- as.matrix(xx[[abun_nm]])
    storage.mode(mat) <- "double"

    sampleda <- .data %>% mp_extract_sample()
    sampleda_aligned <- sampleda[match(colnames(mat), sampleda$Sample), , drop = FALSE]

    if (!is.null(.data@taxatree)){
        taxada <- .data %>% mp_extract_taxonomy()
        tax_map_df <- taxada[match(rownames(mat), taxada$OTU), , drop = FALSE]
        tax_map_df$OTU <- rownames(mat)
    }else{
        tax_map_df <- data.frame(OTU = rownames(mat), stringsAsFactors = FALSE)
    }

    byID2 <- if (rlang::quo_is_null(.group)) NULL else quo.vect_to_str.vect(.group)

    if (is.null(byID2) || all(byID2 %in% colnames(sampleda_aligned))) {
        fast_res <- .cal_abundance_from_matrix(
            mat = mat,
            tax_map_df = tax_map_df,
            sampleda_aligned = sampleda_aligned,
            abun_nm = abun_nm,
            byID2 = byID2,
            relative = relative
        )
        da1 <- fast_res$da_list
        otu_rel_mat <- fast_res$otu_rel_mat
    } else {
        ## Fallback when .group references an OTU rowData column rather than sample metadata
        da <- tibble::as_tibble(mat, rownames = "OTU") %>%
              tidyr::pivot_longer(!as.symbol("OTU"), names_to = "Sample", values_to = abun_nm) %>%
              dplyr::left_join(sampleda, by = "Sample", suffix = c("", ".y"))
        otumeta <- SummarizedExperiment::rowData(.data) %>%
                   avoid_conflict_names() %>%
                   tibble::as_tibble(rownames = "OTU")
        if (ncol(otumeta) > 1L) {
            da %<>% dplyr::left_join(otumeta, by = "OTU", suffix = c("", ".y"))
        }
        if (ncol(tax_map_df) > 1L) {
            da %<>% dplyr::left_join(tax_map_df, by = "OTU", suffix = c("", ".y"))
        }
        da1 <- lapply(
            rlang::syms(colnames(tax_map_df)),
            .internal_cal_feature_abun,
            da = da,
            .abundance = .abundance,
            byID = .group,
            relative = relative,
            sampleda = NULL
        )
        otu_rel_mat <- NULL
    }

    if (rlang::quo_is_null(.group) && relative){
        newRelabun <- paste0("Rel", abun_nm, "BySample")
        otuRelabun <- as.data.frame(otu_rel_mat, check.names = FALSE)
        xx[[newRelabun]] <- otuRelabun
        SummarizedExperiment::assays(.data, withDimnames = FALSE) <- xx
    }
    
    da1 %<>% 
         dplyr::bind_rows() %>%
         rename(label="OTU")

    if (!is.null(.data@taxatree)){
        extranm <- intersect(colnames(da1), c(colnames(.data@taxatree@data), colnames(.data@taxatree@extraInfo)))
        if (length(extranm) > 0L) {
            .data@taxatree %<>% tidytree::select(-dplyr::all_of(extranm), keep.td=TRUE)
        }
        .data@taxatree %<>% treeio::full_join(da1, by="label")
    }else{
        .data %<>% left_join(da1, by=c("OTU"="label"))
    }
    otutree <- .data %>% mp_extract_tree(type="otutree") %>% suppressMessages()
    if (!is.null(otutree)){
        da1_otu <- da1 %>% dplyr::filter(!!as.symbol("label") %in% otutree@phylo$tip.label)
        extranm <- intersect(colnames(da1_otu), c(colnames(otutree@data), colnames(otutree@extraInfo)))
        if (length(extranm) > 0L) {
            otutree <- otutree %>% tidytree::select(-dplyr::all_of(extranm), keep.td=TRUE)
        }
        otutree(.data) <- otutree %>% treeio::full_join(da1_otu, by="label")
    }
    
    if (action=="add"){
        return(.data)
    }else if (action=="get"){
        if (is.null(.data@taxatree)){
            message("The taxatree of the MPSE object is empty!")
        }
        return(.data@taxatree)
    }else if (action=="only"){
       if (is.null(.data@taxatree)){
           da1 %<>% 
               tidyr::unnest() %>% 
               suppressWarnings()
           
           if (ncol(sampleda)>1){
               sampleda %<>% dplyr::select(dplyr::all_of(c("Sample", setdiff(colnames(sampleda), colnames(da1)))))
               da1 %<>% dplyr::left_join(sampleda, by="Sample", suffix=c("", ".y")) %>% dplyr::distinct()
           }
       }else{
           da1 <- .data@taxatree %>% 
                   as_tibble() %>%
                   dplyr::select(-c("parent", "node", "nodeDepth")) %>%
                   dplyr::filter(.data$nodeClass != "Root")
       }
       return(da1)
    }
    
})

.internal_cal_feature_abun <- function(feature, da, .abundance, byID, relative, sampleda){
    byID2 <- quo.vect_to_str.vect(byID)
    if (length(byID2) > 1){
        Totalnm <- paste0("TotalNumsBy", paste0(byID2, collapse="And"))
    }else{
        Totalnm <- paste0("TotalNumsBy", rlang::as_name(byID2))
    }
    if(length(byID2)==1 && byID2=="Sample"){
        newabun <- rlang::as_name(.abundance)
        bygroup <- paste0(newabun, "BySample")
    }else{
        newabun <- paste0(rlang::as_name(.abundance), "By", paste0(byID2, collapse="And"))
        bygroup <- newabun
    }

    if ((length(byID2) > 1 || !'Sample' %in% byID2) && !relative){
       da %<>% dplyr::group_by(!!as.symbol("Sample"), !!feature) %>%
           dplyr::mutate(across(!!.abundance, sum, .names=Totalnm))  %>%
           dplyr::group_by(!!byID, !!feature) %>% 
           dplyr::mutate(across(!!as.symbol(Totalnm), mean, .names=newabun))
    }else{
       da %<>% dplyr::group_by(across(!!byID)) %>%
           dplyr::mutate(across(!!.abundance, sum, .names=Totalnm)) %>%
           dplyr::group_by(!!feature, .add = TRUE) %>%
           dplyr::mutate(across(!!.abundance, sum, .names=newabun))
    }

    if (relative){
        newRelabun <- paste0(c("Rel", rlang::as_name(.abundance), "By", paste0(byID2, collapse="And")), collapse="")
        da %<>%
            dplyr::mutate(across(!!as.symbol(newabun), ~ .x/!!as.symbol(Totalnm) * 100, .names=newRelabun)) %>%
            select(!!feature, !!byID, !!as.symbol(newabun), !!as.symbol(newRelabun))
    }else{
        da %<>% select(!!feature, !!byID, !!as.symbol(newabun)) 
    }
    da %<>% dplyr::ungroup() %>% dplyr::distinct() %>% dplyr::rename(OTU=1)

    if (!is.null(sampleda) && ncol(sampleda)>1){
        da <- da %>% dplyr::left_join(sampleda, by="Sample", suffix=c("", ".y"))
    }

    da %<>% as_tibble() %>% tidyr::nest(!!bygroup:=colnames(.)[ colnames(.) !="OTU"])
    return(da)
}

.internal_mp_cal_abundance <- function(.data, .abundance=NULL, .group=NULL, relative=TRUE, action="add", force=FALSE, ...){

    action %<>% match.arg(c("add", "get", "only"))

    .abundance <- rlang::enquo(.abundance)
    .group <- rlang::enquo(.group)
    
    if (rlang::quo_is_null(.abundance)){
        .abundance <- as.symbol("RareAbundance")
    }

    if (!valid_rare(.data, .abundance=.abundance) && !force){
        trash <- try(silent = TRUE,
                     expr = {
                         .data <- mp_rrarefy(.data = .data, ...)
                     }
                 )
        if (inherits(trash, "try-error")){
            stop_wrap("The 'Abundance' column cannot be rarefied, please check whether it is integer (count).
                       Or you can set 'force=TRUE' to calculate the (relative) abundance without rarefaction.
                      ")
        }

        message_wrap("The rarefied abundance of species might not be provided. Rarefaction of all
                      observations is performed automatically using 'Abundance' column. If you still
                      want to calculate the (relative) 'abundance' with the specified '.abundance',
                      you can set 'force=TRUE'. ")
        .abundance <- as.symbol("RareAbundance")        
    }

    abun_nm <- rlang::as_name(.abundance)
    assaysvar <- .data %>% attr("assaysvar")
    taxavar <- .data %>% attr("taxavar")
    sampleda <- .data %>% mp_extract_sample()
    tax_cols <- if (!is.null(taxavar)) c("OTU", taxavar) else "OTU"
    byID2 <- if (rlang::quo_is_null(.group)) NULL else quo.vect_to_str.vect(.group)

    otu_col <- as.character(.data[["OTU"]])
    smp_col <- as.character(.data[["Sample"]])
    u_otu <- unique(otu_col)
    u_smp <- unique(smp_col)
    n_otu <- length(u_otu)
    n_smp <- length(u_smp)
    otu_idx <- match(otu_col, u_otu)
    smp_idx <- match(smp_col, u_smp)
    linear_idx <- otu_idx + (smp_idx - 1L) * n_otu
    is_complete_grid <- (nrow(.data) == n_otu * n_smp) && !anyDuplicated(linear_idx)

    if (is_complete_grid && (is.null(byID2) || all(byID2 %in% colnames(sampleda)))) {
        mat <- matrix(0, nrow = n_otu, ncol = n_smp, dimnames = list(u_otu, u_smp))
        mat[linear_idx] <- as.numeric(.data[[abun_nm]])
        first_otu_rows <- match(u_otu, otu_col)
        tax_map_df <- as.data.frame(.data[first_otu_rows, tax_cols, drop = FALSE], stringsAsFactors = FALSE)
        sampleda_aligned <- sampleda[match(u_smp, sampleda$Sample), , drop = FALSE]

        fast_res <- .cal_abundance_from_matrix(
            mat = mat,
            tax_map_df = tax_map_df,
            sampleda_aligned = sampleda_aligned,
            abun_nm = abun_nm,
            byID2 = byID2,
            relative = relative
        )
        da1 <- fast_res$da_list
        otu_rel_mat <- fast_res$otu_rel_mat

        if (rlang::quo_is_null(.group) && relative){
            newRelabun <- paste0("Rel", abun_nm, "BySample")
            othernm <- setdiff(colnames(.data), c("OTU", "Sample", assaysvar, newRelabun))
            new_assaysvar <- unique(c(assaysvar, newRelabun))
            rel_col <- as.numeric(otu_rel_mat[linear_idx])
            orig_d <- .data
            target_cls <- if (inherits(orig_d, "grouped_df_mpse")) "grouped_df_mpse" else "tbl_mpse"
            .data[[newRelabun]] <- rel_col
            .data <- add_attr.tbl_mpse(x1 = .data, x2 = orig_d, class = target_cls)
            attr(.data, "assaysvar") <- new_assaysvar
            .data <- .data %>% select(dplyr::all_of(c("OTU", "Sample", new_assaysvar, othernm)))
            attr(.data, "assaysvar") <- new_assaysvar
        }
    } else {
        dat <- tibble::as_tibble(.data)
        if (!rlang::quo_is_null(.group)){
            da1 <- lapply(
                rlang::syms(tax_cols),
                .internal_cal_feature_abun,
                da = dat,
                .abundance = .abundance,
                byID = .group,
                relative = relative,
                sampleda = NULL
            )
        }else{
            sampledat <- remove_MP_internal_res(x=sampleda)
            da1 <- lapply(
                rlang::syms(tax_cols),
                .internal_cal_feature_abun,
                da = dat,
                .abundance = .abundance,
                byID = as.symbol("Sample"),
                relative = relative,
                sampleda = sampledat
            )
        }
        if (rlang::quo_is_null(.group) && relative){
            newRelabun <- paste0("Rel", abun_nm, "BySample")
            dx1 <- da1[[1]] %>% 
                   tidyr::unnest(cols=dplyr::all_of(paste0(abun_nm,"BySample"))) %>% 
                   select(dplyr::all_of(c("OTU", "Sample", newRelabun)))
            othernm <- colnames(.data)[!colnames(.data) %in% c("OTU", "Sample", assaysvar)]
            new_assaysvar <- unique(c(assaysvar, newRelabun))
            attr(.data, "assaysvar") <- new_assaysvar
            .data %<>% 
                  left_join(dx1, by=c("OTU", "Sample"), suffix=c("", ".y")) %>%
                  select(dplyr::all_of(c("OTU", "Sample", new_assaysvar, othernm)))
        }
    }
    
    da1 %<>%
         dplyr::bind_rows() %>%
         drop_class("tbl_mpse") %>%
         dplyr::rename(label="OTU")

    taxatree <- .data %>% attr("taxatree")

    if (!is.null(taxatree)){
        extranm <- intersect(colnames(da1), c(colnames(taxatree@data), colnames(taxatree@extraInfo)))
        if (length(extranm) > 0L) {
            taxatree <- taxatree %>% tidytree::select(-dplyr::all_of(extranm), keep.td=TRUE)
        }
        attr(.data, "taxatree") <- taxatree %>% treeio::full_join(da1, by="label")
    }else{
        .data %<>% left_join(da1, by=c("OTU"="label"))
    }
    
    otutree <- .data %>% attr("otutree")

    if (!is.null(otutree)){
        dat2 <- da1 %>% dplyr::filter(!!as.symbol("label") %in% otutree@phylo$tip.label)
        extranm <- intersect(colnames(da1), c(colnames(otutree@data), colnames(otutree@extraInfo)))
        if (length(extranm) > 0L) {
            otutree <- otutree %>% tidytree::select(-dplyr::all_of(extranm), keep.td=TRUE)
        }
        attr(.data, "otutree") <- otutree %>% treeio::full_join(dat2, by="label")
    }
    
    if (action=="get"){
        if (is.null(taxatree)){
            message("The taxatree of the object is empty")
        }

        return(attr(.data, "taxatree"))

    }else if (action=="add"){
        return(.data)
    }else if(action=="only"){
        if (is.null(taxatree)){
            da1 %<>%
                  tidyr::unnest() %>%
                  suppressWarnings() 

            samplevar <- .data %>% attr("samplevar")

            if (length(samplevar)>1){
                sampleda <- .data %>% 
                            ungroup() %>% 
                            select(dplyr::all_of(c("Sample", setdiff(samplevar, colnames(da1)))))
                da1 %<>% dplyr::left_join(sampleda, by="Sample", suffix=c("", ".y"))
            }
        }else{
            da1 <- .data %>% 
                   attr("taxatree") %>% 
                   as_tibble %>%
                   dplyr::select(-c("parent", "node", "nodeDepth")) %>%
                   dplyr::filter(.data$nodeClass != "Root")
        }
        return(da1)
    }
}

#' @rdname mp_cal_abundance-methods
#' @aliases mp_cal_abundance,tbl_mpse
#' @exportMethod mp_cal_abundance
setMethod("mp_cal_abundance", signature(.data = "tbl_mpse"), .internal_mp_cal_abundance)

#' @rdname mp_cal_abundance-methods
#' @aliases mp_cal_abundance,grouped_df_mpse
#' @exportMethod mp_cal_abundance
setMethod("mp_cal_abundance", signature(.data = "grouped_df_mpse"), .internal_mp_cal_abundance)
