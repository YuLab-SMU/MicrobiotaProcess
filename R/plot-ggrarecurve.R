#' @title Rarefaction alpha index
#' @param obj phyloseq, phyloseq class or data.frame
#' shape of data.frame (nrow sample * ncol feature ( + factor)). 
#' @param shadow logical, whether merge samples with group (factorNames) and
#' display the ribbon of group, default is TRUE.
#' @param linesize integer, default is 0.5. 
#' @param chunks integer, the number of subsample in a sample,
#'  default is 400.
#' @param sampleda data.frame, (nrow sample * ncol factor)
#' @param factorNames character, default is missing.
#' @param facetnrow integer, the nrow of facet, default is 1.
#' @param factorLevels list, the levels of the factors, default is NULL,
#' if you want to order the levels of factor, you can set this.
#' @param indexNames character, default is "Observe",
#' only for "Observe", "Chao1", "ACE".
#' @param se logical, default is FALSE.
#' @param method character, default is lm. 
#' @param formula formula, default is `y ~ log(x)`
#' @param ... additional parameters, 
#' see also \code{\link{ggplot2}{ggplot}}.
#' @return figure of rarefaction curves
#' @author Shuangbin Xu
#' @export
#' @examples
#' \dontrun{
#' data(test_otu_data)
#' test_otu_data %<>% as.phyloseq()
#' library(ggplot2)
#' prare <- ggrarecurve(test_otu_data,
#'                indexNames=c("Observe","Chao1","ACE"),
#'                shadow=FALSE,
#'                factorNames="group"
#'          ) +
#'          theme(legend.spacing.y=unit(0.02,"cm"),
#'                legend.text=element_text(size=6))
#' }
ggrarecurve <- function(obj, ...){
    UseMethod("ggrarecurve")
}

#' @method ggrarecurve phyloseq
#' @rdname ggrarecurve
#' @export
ggrarecurve.phyloseq <- function(obj, chunks=400, factorLevels=NULL, ...){
    #otuda <- checkotu(obj)
    #sampleda <- data.frame(get_sample(obj),check.names=FALSE)
    obj <- get_rarecurve(obj, chunks=chunks, factorLevels=factorLevels)
    p <- ggrarecurve.rarecurve(obj=obj, ...)
    return(p)	
}
#' @method ggrarecurve data.frame
#' @rdname ggrarecurve
#' @export
ggrarecurve.data.frame <- function(obj, sampleda, factorLevels, chunks=400, ...){
    obj <- get_rarecurve(obj=obj, 
                         sampleda=sampleda, 
                         chunks=chunks, 
                         factorLevels=factorLevels)
    p <- ggrarecurve.rarecurve(obj=obj, ...)
    return(p)
}

#' @method ggrarecurve rarecurve
#' @importFrom ggplot2 ggplot geom_ribbon aes geom_smooth facet_wrap scale_y_continuous
#' @rdname ggrarecurve
#' @export
ggrarecurve.rarecurve <- function(obj,
    indexNames="Observe", 
    linesize=0.5, 
    facetnrow=1,
    shadow=TRUE, 
    factorNames, 
    se=FALSE,
    method="lm", 
    formula=y ~ log(x), ...){
    obj <- obj$data 
    mapping <- aes(x = .data[["readsNums"]], y = .data[["value"]], color = .data[["sample"]])
    if (!missing(factorNames)){
        fnm <- factorNames[1L]
        if (shadow){
            obj <- summarySE(obj, measurevar="value", groupvars=c(factorNames, "readsNums", "Alpha"), na.rm=TRUE)
            obj$up <- obj$value - obj$sd
            obj$down <- obj$value + obj$sd
            mapping <- modifyList(
                mapping,
                aes(
                    group = .data[[fnm]],
                    color = .data[[fnm]],
                    fill = .data[[fnm]],
                    ymin = .data[["up"]],
                    ymax = .data[["down"]]
                )
            )
        }else{
            mapping <- modifyList(mapping, aes(group = .data[["sample"]], color = .data[[fnm]]))
        }
    }
    if (!is.null(indexNames)){
        obj <- obj %>% dplyr::filter(.data$Alpha %in% indexNames)
    }
    p <- ggplot(data=obj, mapping=mapping)
    if (!missing(factorNames) && shadow){
        p <- p + geom_ribbon(alpha=0.3, color=NA, show.legend=FALSE)
    }    
    message("The color has been set automatically, you can reset it manually by adding scale_color_manual(values=yourcolors)")
    p <- p + geom_smooth(se=se, method = method, linewidth=linesize, formula = formula, ...)+
         scale_y_continuous(limits=c(0,NA), oob=scales::squish) +
         facet_wrap(~ Alpha, scales="free", nrow=facetnrow) +
         ylab("alpha metric")+xlab("number of reads")
    return(p)
}

#' @title mapping data of ggrarecurve
#' @description
#' generating the data of ggrarecurve.
#' @param data data.frame,(nrow sample * ncol taxonomy 
#' (feature) or and factor)
#' @param chunks integer, the number of subsample in a sample,
#' default is 400.
#' @param sampleda data.frame, (nrow sample * ncol factor)
#' @param factorLevels list, the levels of the factors, default is NULL,
#' if you want to order the levels of factor, you can set this.
#' @param plotda boolean, default is TRUE, whether build the data.frame for
#' `geom_bar` of `ggplot2`.
#' @return data.frame for ggrarecurve.
#' @author Shuangbin Xu
#' @importFrom dplyr bind_rows
#' @importFrom magrittr %>%
#' @keywords internal
#' @noRd
stat_rare <- function(data, 
    chunks=400, 
    sampleda,
    factorLevels,
    plotda=TRUE){
    tmpfeature <- colnames(data)[vapply(data,is.numeric,logical(1))]
    tmpfactor <- colnames(data)[!vapply(data,is.numeric,logical(1))]
    dat <- data[ , match(tmpfeature, colnames(data)), drop=FALSE]
    out <- apply(dat, 1, samplealpha, chunks=chunks) %>% 
    	bind_rows(,.id="sample")
    if (plotda){
    	if (!missing(sampleda)){
    		sampleda$sample <- rownames(sampleda)
    		out <- merge(out, sampleda)
            out <- out %>% 
                   tidyr::pivot_longer(!c(colnames(sampleda), "readsNums"),
                                       names_to = "Alpha"
                   )
    	}
    	if (missing(sampleda) && length(tmpfactor) > 0){
    		tmpsample <- data[, tmpfactor, drop=FALSE]
    		tmpsample$sample <- rownames(tmpsample)
    		out <- merge(out, tmpsample)
            out <- out %>%
                   tidyr::pivot_longer(!c("sample", "readsNums", tmpfactor),
                                       names_to = "Alpha"
                   )
    	}
    	if (missing(sampleda)&&length(tmpfactor) == 0){
            out <- out %>%
                   tidyr::pivot_longer(!c("sample", "readsNums"),
                                       names_to = "Alpha"
                   )
    	}		
    }else{
    	if (!missing(sampleda)){
    		sampleda$sample <- rownames(sampleda)
    		out <- merge(out, sampleda)
    	}
    	if (missing(sampleda) && length(tmpfactor) >0){
    		tmpsample <- data[,tmpfactor,drop=FALSE]
    		tmpsample$sample <- rownames(tmpsample)
    		out <- merge(out, tmpsample)
    	}
    }
    if (!missing(factorLevels)){
    	out <- setfactorlevels(out, factorLevels)
    }
    return(out)
}

#' @keywords internal
samplealpha <- function(data, chunks=200, seed=123){
    vec <- as.numeric(data)
    pos <- vec[!is.na(vec) & vec > 0]
    sdepth <- sum(pos)
    is_int_counts <- identical(all.equal(pos, round(pos)), TRUE)
    if (length(pos) == 0L || sdepth <= 0) {
        if (is_int_counts) {
            return(data.frame(Observe = 0, Chao1 = 0, ACE = 0, Shannon = 0, Simpson = 0, Pielou = 0, readsNums = 0))
        }
        return(data.frame(Observe = 0, Shannon = 0, Simpson = 0, Pielou = 0, readsNums = 0))
    }
    step <- trunc(sdepth/chunks)
    if (step == 0){
        warning_wrap("The total counts of some samples is less than chunks = ", chunks, "!")
        step <- 2
    }
    n <- seq(0, sdepth, by=step)[-1]
    n <- c(n, sdepth)
    m_steps <- length(n)

    if (!is_int_counts) {
        out <- lapply(n, function(x){
            tmp <- withr::with_seed(seed, get_alphaindex(vec, mindepth=x))
            tmp$readsNums <- x
            tmp
        })
        out <- do.call("rbind", c(out, make.row.names=FALSE))
        out[is.na(out)] <- 0
        return(out)
    }

    ## Fast deterministic path for single-OTU samples (#117)
    if (length(pos) == 1L) {
        return(data.frame(
            Observe = rep(1, m_steps),
            Chao1 = rep(1, m_steps),
            ACE = rep(0, m_steps),
            Shannon = rep(0, m_steps),
            Simpson = rep(0, m_steps),
            Pielou = rep(0, m_steps),
            readsNums = n
        ))
    }

    ## Bit-identical RNG draw per depth step followed by single vectorized matrix pass
    int_pos <- as.integer(round(pos))
    row_mat <- matrix(int_pos, nrow = 1L)
    R <- matrix(0L, nrow = m_steps, ncol = length(int_pos))
    for (idx in seq_len(m_steps)) {
        d_m <- n[idx]
        if (d_m >= sdepth) {
            R[idx, ] <- int_pos
        } else {
            R[idx, ] <- as.integer(withr::with_seed(seed, vegan::rrarefy(row_mat, d_m)))
        }
    }

    P <- R / n
    logP <- log(P)
    logP[R <= 0L] <- 0
    Shannon <- -rowSums(P * logP)
    Simpson <- 1 - rowSums(P * P)
    Observe <- as.numeric(rowSums(R > 0L))
    Pielou <- ifelse(Observe > 1, Shannon / log(Observe), 0)

    spn <- vegan::estimateR(R)
    if (is.null(dim(spn))) {
        Chao1 <- unname(spn[2L])
        ACE <- unname(spn[4L])
    } else {
        Chao1 <- as.numeric(spn[2L, ])
        ACE <- as.numeric(spn[4L, ])
    }

    out <- data.frame(
        Observe = Observe,
        Chao1 = Chao1,
        ACE = ACE,
        Shannon = Shannon,
        Simpson = Simpson,
        Pielou = Pielou,
        readsNums = n
    )
    out[is.na(out)] <- 0
    return(out)
}

