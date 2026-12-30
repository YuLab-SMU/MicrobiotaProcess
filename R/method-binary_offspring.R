#' Calculating the balance score of internal nodes (clade) according to the geometric.mean/mean/median abundance of their binary children tips.
#'
#' @rdname mp_balance_clade-methods
#' @param .data MPSE object which must contain otutree slot, required
#' @param .abundance the column names of abundance.
#' @param force logical whether calculate the (relative) abundance forcibly when the abundance
#' is not be rarefied, default is FALSE.
#' @param relative logical whether calculate the relative abundance.
#' @param balance_fun function the method to calculate the (relative) abundance of internal nodes
#' according to their children tips, default is 'geometric.mean', other options are 'mean' and 'median'.
#' @param pseudonum numeric add a pseudo numeric to avoid the error of division in calculation, default 
#' is 0.001 .
#' @param action character, "add" joins the new information to the otutree slot if it exists (default).
#' In addition, "only" return a non-redundant tibble with the just new information. "get" return a new 'MPSE' 
#' object, and the 'OTU' column is the internal nodes and 'Abundance' column is the balance scores.
#' @param ... additional parameters, meaningless now.
#' @return a object according to 'action' argument.
#' @export
#' @references Morton JT, Sanders J, Quinn RA, McDonald D, Gonzalez A, Vázquez-Baeza Y, 
#' Navas-Molina JA, Song SJ, Metcalf JL, Hyde ER, Lladser M, Dorrestein PC, 
#' Knight R. 2017. Balance trees reveal microbial niche differentiation. 
#' mSystems 2:e00162-16. https://doi.org/10.1128/mSystems.00162-16.
#'
#' Justin D Silverman, Alex D Washburne, Sayan Mukherjee, Lawrence A David. 
#' A phylogenetic transform enhances analysis of compositional microbiota data. 
#' eLife 2017;6:e21887. https://doi.org/10.7554/eLife.21887.001.
#'
#' @examples
#' \dontrun{
#'   suppressPackageStartupMessages(library(curatedMetagenomicData))
#'   xx <- curatedMetagenomicData('ZellerG_2014.relative_abundance', dryrun=F)
#'   xx[[1]] %>% as.mpse -> mpse
#'   mpse.balance.clade <- mpse %>%
#'     mp_balance_clade(
#'       .abundance = Abundance,
#'       force = TRUE,
#'       relative = FALSE,
#'       action = 'get',
#'       pseudonum = .01
#'     )
#'   mpse.balance.clade 
#'
#'   # Performing the Euclidean distance or PCA.
#'
#'   mpse.balance.clade %>%
#'     mp_cal_dist(.abundance = Abundance, distmethod = 'euclidean') %>%
#'     mp_plot_dist(.distmethod = 'euclidean', .group = disease, group.test = T)
#'
#'   mpse.balance.clade %>%
#'     mp_adonis(.abundance = Abundance, .formula=~disease, distmethod = 'euclidean', permutation = 9999)
#' 
#'   mpse.balance.clade %>%
#'     mp_cal_pca(.abundance = Abundance) %>% 
#'     mp_plot_ord(.group = disease)
#'
#'   # Detecting the signal balance nodes.
#'   mpse.balance.clade %>% mp_diff_analysis(
#'       .abundance = Abundance,
#'       force = TRUE,
#'       relative = FALSE,
#'       .group = disease,
#'       fc.method = 'compare_mean'
#'   )
#' }
setGeneric("mp_balance_clade",
           function(.data, 
                    .abundance = NULL, 
                    force = FALSE, 
                    relative = TRUE, 
                    balance_fun = c('geometric.mean', 'mean', 'median'), 
                    pseudonum = .001, 
                    action='get', ...)
               standardGeneric("mp_balance_clade")
)

.is_strict_rooted_binary <- function(tr) {
    if (!inherits(tr, "phylo") || !ape::is.binary(tr)) {
        return(FALSE)
    }
    inodes <- unique(tr$edge[, 1L])
    degs <- tabulate(tr$edge[, 1L])[inodes]
    all(degs == 2L)
}

.normalize_binary_phylo <- function(tr) {
    if (ape::has.singles(tr)) {
        tr <- ape::collapse.singles(tr)
    }
    inodes <- unique(tr$edge[, 1L])
    if (!ape::is.rooted(tr) && any(tabulate(tr$edge[, 1L])[inodes] > 2L)) {
        tr <- ape::root(tr, outgroup = tr$tip.label[1L], resolve.root = TRUE)
    }
    if (!.is_strict_rooted_binary(tr)) {
        tr <- ape::multi2di(tr)
    }
    if (ape::has.singles(tr)) {
        tr <- ape::collapse.singles(tr)
    }
    inodes <- unique(tr$edge[, 1L])
    if (!.is_strict_rooted_binary(tr) && any(tabulate(tr$edge[, 1L])[inodes] > 2L)) {
        tr <- ape::multi2di(ape::root(tr, outgroup = tr$tip.label[1L], resolve.root = TRUE))
    }
    tr
}

.balance_clade <- function(.data,
                           .abundance = NULL,
                           force = FALSE, 
                           relative = TRUE, 
                           balance_fun = c('geometric.mean', 'mean', 'median'), 
                           pseudonum = .001, action = 'get', ...){
    balance_fun %<>% match.arg(c('geometric.mean', 'mean', 'median'))
    otu.tree <- .data %>% mp_extract_otutree() %>% suppressMessages()
    if (is.null(otu.tree)){
        warning_wrap("The object did not contain otutree slot.")
        return (NULL)
    }
    if (!.is_strict_rooted_binary(otu.tree@phylo)){
        warning_wrap("The otutree is not a binary tree, it would be converted to 
                     binary tree using multi2di of ape automatically!")
        otu.tree@phylo <- .normalize_binary_phylo(otu.tree@phylo)
        if (!.is_strict_rooted_binary(otu.tree@phylo)){
            stop_wrap('The multi2di can not convert the otutree to a binary tree automatically, 
                      please convert it to binary tree manually !')
        }
        max_nd <- max(otu.tree@phylo$edge)
        if (nrow(otu.tree@data) > 0L && "node" %in% colnames(otu.tree@data)) {
            otu.tree@data <- otu.tree@data[otu.tree@data$node <= max_nd, , drop = FALSE]
        }
        if (nrow(otu.tree@extraInfo) > 0L && "node" %in% colnames(otu.tree@extraInfo)) {
            otu.tree@extraInfo <- otu.tree@extraInfo[otu.tree@extraInfo$node <= max_nd, , drop = FALSE]
        }
    }
    action %<>% match.arg(c("add", "get", "only"))

    .abundance <- rlang::enquo(.abundance)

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
                       Or you can set 'force=TRUE' to calculate the balance of clade without rarefaction.
                      ")
        }

        message_wrap("The rarefied abundance of species might not be provided. Rarefaction of all
                      observations is performed automatically using 'Abundance' column. If you still
                      want to calculate the balance of clade with the specified '.abundance', you can 
                      set 'force=TRUE'. ")
        .abundance <- as.symbol("RareAbundance")
    }
    da <- as.matrix(.data %>% mp_extract_assays(.abundance = !!.abundance))
    storage.mode(da) <- "double"
    if (relative){
        col_tot <- colSums(da, na.rm = TRUE)
        da <- sweep(da, 2L, ifelse(col_tot > 0, col_tot, 1), "/") * 100
        .abundance <- as.symbol(paste0("Rel", rlang::as_name(.abundance), 'BySample'))
    }
    if (any(da < 0, na.rm = TRUE)){
        stop_wrap('The ', rlang::as_name(.abundance), ' can not contain negative value.')
    }
    da <- da + pseudonum
    
    nl <- otu.tree@phylo$node.label
    if (is.null(nl)){
        otu.tree@phylo <- ape::makeNodeLabel(otu.tree@phylo)
    } else {
        bad_nl <- is.na(nl) | !nzchar(nl)
        if (any(bad_nl)) {
            nl[bad_nl] <- paste0("Node", which(bad_nl))
        }
        if (anyDuplicated(nl)) {
            nl <- make.unique(nl, sep = "_")
        }
        otu.tree@phylo$node.label <- nl
    }
    sample.da <- .data %>% mp_extract_sample() %>% remove_MP_internal_res()
    index.name <- paste0('BalanceBy', rlang::as_name(.abundance))
    inodes <- as.integer(.nodeId(otu.tree, type = 'internal'))

    b_struct <- .build_binary_postorder_struct(otu.tree@phylo, inodes)
    inode.balance <- .internal_balance_fast(x = da, b_struct = b_struct, fun = balance_fun)
    node2offspring <- .balance_offspring_node_fast(b_struct)

    if (action == 'get'){
        node2label <- otu.tree %>% dplyr::select(dplyr::all_of(c("node", "label")), keep.td=FALSE)
        node2name <- seq_len(otu.tree@phylo$Nnode) + length(otu.tree@phylo$tip.label)
        names(node2name) <- otu.tree@phylo$node.label
        node2name <- node2name[match(as.integer(colnames(inode.balance)), node2name)]
        colnames(inode.balance) <- names(node2name)
        mpse <- MPSE(assays=list(Abundance=t(inode.balance)), colData=sample.da %>% tibble::column_to_rownames(var='Sample'))
        mpse %<>% dplyr::left_join(node2label %>% 
                                   left_join(node2offspring, by='node'), 
                                   by=c('OTU'='label'))
        message_wrap('The new MPSE object (internal nodes as features) will be created.')
        return(mpse)
    }

    sample_names <- rownames(inode.balance)
    s_aligned <- tibble::as_tibble(sample.da[match(sample_names, sample.da$Sample), , drop = FALSE])
    extra_s_cols <- as.list(s_aligned[setdiff(colnames(s_aligned), "Sample")])
    n_smp <- length(sample_names)
    bal_un <- unname(inode.balance)
    proto_bal_cols <- c(
        list(Sample = sample_names),
        stats::setNames(list(numeric(n_smp)), index.name),
        extra_s_cols
    )
    proto_bal_tbl <- tibble::new_tibble(proto_bal_cols, nrow = n_smp)
    nested_bal <- lapply(seq_len(ncol(bal_un)), function(k) {
        tk <- proto_bal_tbl
        tk[[2L]] <- bal_un[, k]
        tk
    })
    inode.balance <- tibble::tibble(
        node = as.integer(colnames(inode.balance)),
        !!rlang::sym(index.name) := nested_bal
    )

    if (action == 'only'){
        da_out <- otu.tree %>% 
              dplyr::filter(!.data$isTip, keep.td = FALSE) %>%
              select('node', 'label') %>%
              dplyr::left_join(inode.balance, by='node') %>%
              dplyr::left_join(node2offspring, by='node')
        return (da_out)
    }

    if (index.name %in% treeio::get.fields(otu.tree)){
        otu.tree %<>% dplyr::select(- index.name, keep.td = TRUE)
    }
    otu.tree %<>% left_join(inode.balance, by='node') %>% left_join(node2offspring, by='node')

    if (action == 'add'){
        if (inherits(.data, 'MPSE')){
            otutree(.data) <- otu.tree
        }else{
            attr(.data, 'otutree') <- otu.tree
        }
        return(.data)
    } 
}

#' @rdname mp_balance_clade-methods
#' @aliases mp_balance_clade,MPSE
#' @exportMethod mp_balance_clade
setMethod("mp_balance_clade", signature(.data = "MPSE"), .balance_clade)

#' @rdname mp_balance_clade-methods
#' @aliases mp_balance_clade,tbl_mpse
#' @exportMethod mp_balance_clade
setMethod("mp_balance_clade", signature(.data = 'tbl_mpse'), .balance_clade)

#' @rdname mp_balance_clade-methods
#' @aliases mp_balance_clade,grouped_df_mpse
#' @exportMethod mp_balance_clade
setMethod("mp_balance_clade", signature(.data = 'grouped_df_mpse'), .balance_clade)

##' extract the binary offspring of the specified internal nodes
##' @param .data phylo or treedata object
##' @param .node the internal nodes
##' @param type the type of binary offspring, options are 'tips' (default),
##' 'all', 'internal'.
##' @param ... additional parameter, meaningless now.
##' @export
extract_binary_offspring <- function(.data, .node, type = 'tips', ...){
    UseMethod('extract_binary_offspring')
}

##' @method extract_binary_offspring phylo
##' @export
extract_binary_offspring.phylo <- function(.data, .node, type = 'tips', ...){
    res <- lapply(.node,
                  function(i).internal_extract_binary(.data = .data, .node = i, type = type)
           ) %>%
           stats::setNames(.node)
    return(res)
}

##' @method extract_binary_offspring treedata
##' @export
extract_binary_offspring.treedata <- function(.data, .node, type = 'tips', ...) {
    extract_binary_offspring(
         .data = as.phylo(.data),
         .node,
         type = type,
         ...)
}

.internal_extract_binary <- function(.data, .node, type = 'tips'){
    child.nodes <- treeio::child(.data = .data, .node = .node)
    res <- lapply(child.nodes, function(i)treeio::offspring(.data, .node = i, tiponly = TRUE, type=type)) %>%
        suppressMessages() %>%
        stats::setNames(child.nodes)

    index <- lapply(res, length)==0
    res[index] <- as.numeric(names(res[index]))
    return(res)
}

geometric.mean <- function(x, pseudonum = 0, na.rm = TRUE, nozero=FALSE){
    if (all(x == 0)){
        return(0)
    }
    if (nozero){
        y <- exp(mean(log(x[x>0]), na.rm = na.rm))
    }else{
        y <- exp(mean(log(x + pseudonum), na.rm = na.rm)) - pseudonum
    }
    return(y)
}

## O(N) single-pass postorder dynamic programming for binary descendant tip sets & additive aggregations
.build_binary_postorder_struct <- function(tree, inodes) {
    n_tip <- length(tree$tip.label)
    max_node <- max(tree$edge)
    edge_p <- tree$edge[, 1L]
    edge_c <- tree$edge[, 2L]

    children_of <- vector("list", max_node)
    split_ch <- split(edge_c, edge_p)
    children_of[as.integer(names(split_ch))] <- split_ch

    desc_tips <- vector("list", max_node)
    node_cnt <- integer(max_node)
    for (t_id in seq_len(n_tip)) {
        desc_tips[[t_id]] <- t_id
        node_cnt[t_id] <- 1L
    }
    post_idx <- ape::reorder.phylo(tree, order = "postorder", index.only = TRUE)
    post_parents <- unique(edge_p[post_idx])
    for (p_id in post_parents) {
        ch <- children_of[[p_id]]
        c1 <- ch[1L]
        c2 <- ch[2L]
        desc_tips[[p_id]] <- c(desc_tips[[c1]], desc_tips[[c2]])
        node_cnt[p_id] <- node_cnt[c1] + node_cnt[c2]
    }

    k_len <- length(inodes)
    down_tips <- vector("list", k_len)
    up_tips <- vector("list", k_len)
    ch1_vec <- integer(k_len)
    ch2_vec <- integer(k_len)
    weights <- numeric(k_len)

    for (k in seq_len(k_len)) {
        nd <- inodes[k]
        ch <- children_of[[nd]]
        ch1 <- ch[1L]
        ch2 <- ch[2L]
        ch1_vec[k] <- ch1
        ch2_vec[k] <- ch2
        down_tips[[k]] <- desc_tips[[ch1]]
        up_tips[[k]] <- desc_tips[[ch2]]
        n1 <- node_cnt[ch1]
        n2 <- node_cnt[ch2]
        weights[k] <- sqrt((n1 * n2) / (n1 + n2))
    }

    list(
        tip_labels = tree$tip.label,
        n_tip = n_tip,
        max_node = max_node,
        children_of = children_of,
        post_parents = post_parents,
        node_cnt = node_cnt,
        inodes = inodes,
        ch1 = ch1_vec,
        ch2 = ch2_vec,
        down_tips = down_tips,
        up_tips = up_tips,
        weights = weights
    )
}

.balance_offspring_node_fast <- function(b_struct) {
    tip_labels <- b_struct$tip_labels
    inodes <- b_struct$inodes
    ch1 <- b_struct$ch1
    ch2 <- b_struct$ch2
    down_tips <- b_struct$down_tips
    up_tips <- b_struct$up_tips
    k_len <- length(inodes)

    proto_off <- tibble::new_tibble(
        list(
            Clade = c("down", "up"),
            Children = c(0L, 0L),
            offspringTiplabel = list(character(0), character(0)),
            pseudolabel = c("", "")
        ),
        nrow = 2L
    )
    offspring_list <- vector("list", k_len)
    for (k in seq_len(k_len)) {
        nd <- inodes[k]
        lbl_down <- tip_labels[down_tips[[k]]]
        lbl_up <- tip_labels[up_tips[[k]]]
        pseudo <- paste0(
            nd, ":",
            paste0(lbl_down, collapse = ";"), "/",
            paste0(lbl_up, collapse = ";")
        )
        tk <- proto_off
        tk[[2L]] <- c(ch1[k], ch2[k])
        tk[[3L]] <- list(lbl_down, lbl_up)
        tk[[4L]] <- c(pseudo, pseudo)
        offspring_list[[k]] <- tk
    }
    tibble::tibble(
        node = as.integer(inodes),
        Balance_offspring = offspring_list
    )
}

.internal_balance_fast <- function(x, b_struct, fun) {
    tip_labels <- b_struct$tip_labels
    inodes <- b_struct$inodes
    down_tips <- b_struct$down_tips
    up_tips <- b_struct$up_tips
    weights <- b_struct$weights
    ch1 <- b_struct$ch1
    ch2 <- b_struct$ch2
    node_cnt <- b_struct$node_cnt

    x <- x[match(tip_labels, rownames(x)), , drop = FALSE]
    smp_names <- colnames(x)
    x_un <- unname(x)
    n_tip <- nrow(x_un)
    n_smp <- ncol(x_un)
    n_in <- length(inodes)

    has_nonpos_or_na <- anyNA(x_un) || any(x_un <= 0)

    if ((fun == "geometric.mean" || fun == "mean") && !has_nonpos_or_na) {
        ## True O(N * S) bottom-up postorder dynamic programming across any tree topology
        node_sum <- matrix(0, nrow = b_struct$max_node, ncol = n_smp)
        node_sum[seq_len(n_tip), ] <- if (fun == "geometric.mean") log(x_un) else x_un
        children_of <- b_struct$children_of
        for (p_id in b_struct$post_parents) {
            ch <- children_of[[p_id]]
            node_sum[p_id, ] <- node_sum[ch[1L], ] + node_sum[ch[2L], ]
        }
        mean_down <- node_sum[ch1, , drop = FALSE] / node_cnt[ch1]
        mean_up <- node_sum[ch2, , drop = FALSE] / node_cnt[ch2]
        if (fun == "geometric.mean") {
            res <- t((mean_down - mean_up) * weights)
        } else {
            res <- t(log(mean_down / mean_up) * weights)
        }
    } else if (fun == "median" && !has_nonpos_or_na) {
        col_med <- function(mat_sub) {
            nr <- nrow(mat_sub)
            if (nr == 1L) return(mat_sub[1L, ])
            if (nr == 2L) return(0.5 * (mat_sub[1L, ] + mat_sub[2L, ]))
            apply(mat_sub, 2L, stats::median)
        }
        res <- matrix(0, nrow = n_smp, ncol = n_in)
        for (k in seq_len(n_in)) {
            md_down <- col_med(x_un[down_tips[[k]], , drop = FALSE])
            md_up <- col_med(x_un[up_tips[[k]], , drop = FALSE])
            res[, k] <- weights[k] * log(md_down / md_up)
        }
    } else {
        ## Exact fallback when pseudonum == 0 leaves zeros or NAs in x
        bal_fn <- switch(
            fun,
            mean = .balance_mean,
            median = .balance_median,
            geometric.mean = .balance_geometric.mean
        )
        res <- matrix(0, nrow = n_smp, ncol = n_in)
        for (k in seq_len(n_in)) {
            idx_d <- down_tips[[k]]
            idx_u <- up_tips[[k]]
            for (s in seq_len(n_smp)) {
                signed_v <- c(x_un[idx_d, s], -x_un[idx_u, s])
                res[s, k] <- bal_fn(signed_v, na.rm = TRUE)
            }
        }
    }

    rownames(res) <- smp_names
    colnames(res) <- as.character(inodes)
    res
}

.balance_offspring_node <- function(x, inode, tree){
    b_struct <- .build_binary_postorder_struct(as.phylo(tree), as.integer(inode))
    .balance_offspring_node_fast(b_struct)
}

.convert_balance_tip2ancestors <- function(tree, inode){
    b_struct <- .build_binary_postorder_struct(tree, as.integer(inode))
    n_tip <- length(b_struct$tip_labels)
    n_in <- length(b_struct$inodes)
    out <- matrix(NA_real_, nrow = n_tip, ncol = n_in,
                  dimnames = list(b_struct$tip_labels, as.character(b_struct$inodes)))
    for (k in seq_len(n_in)) {
        out[b_struct$down_tips[[k]], k] <- 1
        out[b_struct$up_tips[[k]], k] <- -1
    }
    out
}

.internal_balance <- function(x, tip2ances, fun){
    x <- x[match(rownames(tip2ances), rownames(x)), ,drop=FALSE]
    res <- lapply(seq_len(ncol(x)), function(i){
       res <- x[, i] * tip2ances
       res <- switch(fun,
            mean = apply(res, 2, .balance_mean, na.rm = TRUE),
            median = apply(res, 2, .balance_median, na.rm = TRUE),
            geometric.mean = apply(res, 2, .balance_geometric.mean, na.rm = TRUE)
          )
       }
    ) %>%
    do.call('rbind', .)
    rownames(res) <- colnames(x)
    return(res)
}

.balance_mean <- function(x, pseudonum = 0, na.rm = TRUE){
    if (na.rm) x <- x[!is.na(x)]
    weights <- .weight.subtree(x)
    weights * log(mean(x[x > 0]) / mean(abs(x[x<0])))
}

.balance_median <- function(x, pseudonum = 0, na.rm = TRUE){
    if (na.rm) x <- x[!is.na(x)]
    weights <- .weight.subtree(x)
    weights * log(median(x[x > 0]) / median(abs(x[x<0])))
}

.balance_geometric.mean <- function(x, pseudonum = 0, na.rm = TRUE){
    if (na.rm) x <- x[!is.na(x)]
    weights <- .weight.subtree(x)
    weights * log(geometric.mean(x[x > 0])  / geometric.mean(abs(x[x<0])))
}

.weight.subtree <- function(x){
    i <- sum(x>0)
    j <- sum(x<0)
    sqrt((i * j) / (i + j))
}
