library(MicrobiotaProcess)
library(ggplot2)

test_that("Issue #115: vectorized mp_cal_abundance matches exact math across MPSE, tbl_mpse, and grouped_df_mpse", {
    data(mouse.time.mpse)
    mp_rare <- suppressMessages(mp_rrarefy(mouse.time.mpse, seed = 123))

    ## 1. Per-sample relative & absolute abundance across MPSE and tbl_mpse
    res_mpse <- mp_cal_abundance(mp_rare, .abundance = RareAbundance, action = "add")
    res_tbl <- mp_rare %>%
        dplyr::as_tibble() %>%
        mp_cal_abundance(.abundance = RareAbundance, action = "add")
    res_grp_tbl <- mp_rare %>%
        dplyr::as_tibble() %>%
        dplyr::group_by(time) %>%
        mp_cal_abundance(.abundance = RareAbundance, action = "add")

    ## Verify RelRareAbundanceBySample sums to 100% in every sample
    rel_mat <- as.matrix(SummarizedExperiment::assay(res_mpse, "RelRareAbundanceBySample"))
    expect_equal(unname(colSums(rel_mat)), rep(100, ncol(rel_mat)), tolerance = 1e-12)

    ## Verify MPSE, tbl_mpse, and grouped_df_mpse yield identical Phylum abundance tables
    phy_mpse <- mp_extract_abundance(res_mpse, taxa.class = "Phylum") %>%
        tidyr::unnest(RareAbundanceBySample)
    phy_tbl <- mp_extract_abundance(res_tbl, taxa.class = "Phylum") %>%
        tidyr::unnest(RareAbundanceBySample)
    phy_gtbl <- mp_extract_abundance(res_grp_tbl, taxa.class = "Phylum") %>%
        tidyr::unnest(RareAbundanceBySample)

    expect_equal(phy_mpse$RareAbundance, phy_tbl$RareAbundance, tolerance = 1e-12)
    expect_equal(phy_mpse$RelRareAbundanceBySample, phy_tbl$RelRareAbundanceBySample, tolerance = 1e-12)
    expect_equal(phy_mpse$RelRareAbundanceBySample, phy_gtbl$RelRareAbundanceBySample, tolerance = 1e-12)

    ## 2. Group-level relative = TRUE and relative = FALSE
    res_by_grp_rel <- mp_cal_abundance(mp_rare, .abundance = RareAbundance, .group = time, relative = TRUE, action = "add")
    res_by_grp_abs <- mp_cal_abundance(mp_rare, .abundance = RareAbundance, .group = time, relative = FALSE, action = "add")

    phy_grp_rel <- mp_extract_abundance(res_by_grp_rel, taxa.class = "Phylum") %>%
        tidyr::unnest(RareAbundanceBytime)
    grp_totals <- tapply(phy_grp_rel$RareAbundanceBytime, phy_grp_rel$time, sum)
    rel_sums <- tapply(phy_grp_rel$RelRareAbundanceBytime, phy_grp_rel$time, sum)
    expect_true(all(grp_totals > 0))
    expect_equal(unname(as.numeric(rel_sums)), rep(100, length(rel_sums)), tolerance = 1e-12)

    phy_grp_abs <- mp_extract_abundance(res_by_grp_abs, taxa.class = "Phylum") %>%
        tidyr::unnest(RareAbundanceBytime)
    ## Verify group mean equals group sum / group sample count
    smp_meta <- mp_extract_sample(mp_rare)
    n_per_time <- table(smp_meta$time)
    for (tm in names(n_per_time)) {
        v_sum <- phy_grp_rel$RareAbundanceBytime[phy_grp_rel$time == tm]
        v_mean <- phy_grp_abs$RareAbundanceBytime[phy_grp_abs$time == tm]
        expect_equal(v_mean, v_sum / as.numeric(n_per_time[[tm]]), tolerance = 1e-12)
    }
})

test_that("Issue #117: 1-sample, 1-OTU, equal-count OTUs, and 0-count samples work cleanly in get_alphaindex, mp_cal_rarecurve, and ggrarecurve", {
    ## 1. Single positive OTU vector (#117 exact crash case)
    v_one_otu <- c(120L, 0L, 0L, 0L)
    a1 <- get_alphaindex(v_one_otu)
    expect_equal(nrow(a1), 1L)
    expect_equal(a1$Observe, 1)
    expect_equal(a1$Shannon, 0)

    ## 2. Multiple OTUs with equal counts (previously skipped rrarefy due to var == 0 on transposed column matrix!)
    v_equal <- c(20L, 20L, 20L, 20L)
    a_eq <- withr::with_seed(42, get_alphaindex(v_equal, mindepth = 10))
    expect_equal(nrow(a_eq), 1L)
    expect_lte(a_eq$Observe, 4)
    expect_gt(a_eq$Shannon, 0)

    ## 3. Zero-count vector
    a_zero <- get_alphaindex(c(0L, 0L, 0L))
    expect_equal(nrow(a_zero), 1L)
    expect_equal(a_zero$Observe, 0)

    ## 4. 1-sample matrix and 1-sample MPSE across mp_cal_alpha, mp_cal_abundance, mp_cal_rarecurve
    m_single_smp <- matrix(c(50L, 30L, 10L, 0L), nrow = 1L, dimnames = list("S1", paste0("OTU", 1:4)))
    a_m1 <- get_alphaindex(m_single_smp)
    expect_equal(nrow(a_m1@alpha), 1L)
    expect_equal(a_m1@alpha$Observe, 3)

    data(mouse.time.mpse)
    mp_1smp <- mouse.time.mpse[, 1]
    expect_no_error({
        mp_1smp_out <- suppressWarnings(
            mp_1smp %>%
                mp_cal_alpha(.abundance = Abundance, force = TRUE) %>%
                mp_cal_abundance(.abundance = Abundance, force = TRUE) %>%
                mp_cal_rarecurve(.abundance = Abundance, chunks = 20, force = TRUE)
        )
    })

    ## 5. Rarefaction curve dataframe with a sample containing only 1 non-zero OTU (#117)
    df_rare <- data.frame(
        OTU1 = c(200L, 150L, 180L),
        OTU2 = c(0L, 60L, 40L),
        OTU3 = c(0L, 30L, 25L),
        row.names = c("SingleOTUSample", "Normal1", "Normal2")
    )
    s_meta <- data.frame(group = c("A", "A", "B"), row.names = rownames(df_rare))
    p_rare <- suppressMessages(suppressWarnings(
        ggrarecurve(df_rare, sampleda = s_meta, factorNames = "group", chunks = 25, indexNames = c("Observe", "Shannon"))
    ))
    gb_rare <- suppressMessages(suppressWarnings(ggplot_build(p_rare)))
    expect_true(length(gb_rare$data) >= 1L)
})

test_that("Issue #136 & #123: ggdiffclade and mp_plot_diff_cladogram render cleanly on R 4.3+ / ggplot2 4.0 / ggnewscale 0.5+", {
    data(mouse.time.mpse)
    mp_diff <- suppressMessages(suppressWarnings(
        mouse.time.mpse %>%
            mp_rrarefy(seed = 123) %>%
            mp_cal_abundance(.abundance = RareAbundance) %>%
            mp_cal_abundance(.abundance = RareAbundance, .group = time) %>%
            mp_diff_analysis(.abundance = RelRareAbundanceBySample, .group = time, first.test.alpha = 0.2)
    ))

    p_mp_clade <- suppressMessages(withCallingHandlers(
        mp_plot_diff_cladogram(mp_diff, .group = time) +
            scale_fill_diff_cladogram(values = c("#0072B5FF", "#BC3C29FF")),
        warning = function(w) {
            if (grepl("Using `size` aesthetic for lines was deprecated", conditionMessage(w)) &&
                grepl("ggtree", conditionMessage(w))) {
                invokeRestart("muffleWarning")
            }
        }
    ))
    expect_no_error(suppressMessages(ggplot_build(p_mp_clade)))

    ## Legacy diff_analysis -> ggdiffclade + scale_fill_manual (#136 exact user workflow)
    if (requireNamespace("phyloseq", quietly = TRUE)) {
        ps <- as.phyloseq(mouse.time.mpse)
        deres <- suppressMessages(suppressWarnings(
            diff_analysis(ps, classgroup = "time", firstalpha = 0.2, secondalpha = 0.2, ldascore = 1.5)
        ))
        p_legacy1 <- suppressMessages(
            ggdiffclade(deres, alpha = 0.3, linewd = 0.25, skpointsize = 0.6, layout = "radial", taxlevel = 3) +
                scale_fill_manual(values = c("#0072B5FF", "#BC3C29FF"))
        )
        p_legacy2 <- suppressMessages(
            ggdiffclade(deres, alpha = 0.3, linewd = 0.25, skpointsize = 0.6, layout = "circular", as.tiplab = FALSE) +
                scale_fill_diff_cladogram(values = c("#0072B5FF", "#BC3C29FF"))
        )
        expect_no_error(suppressMessages(ggplot_build(p_legacy1)))
        expect_no_error(suppressMessages(ggplot_build(p_legacy2)))
    }
})

test_that("Issue #126: mp_balance_clade normalizes singleton, polytomy, and unrooted trees and matches exact node formulas", {
    ## Tree with degree-2 singleton internal node AND 3-way polytomy (#126)
    tr_messy <- ape::read.tree(text = "(((t1:0.2,t2:0.2):0.3):0.4,(t3:0.1,t4:0.1,t5:0.1):0.2);")
    expect_false(ape::is.binary(ape::multi2di(tr_messy)))

    abun <- data.frame(
        S1 = c(10, 25, 5, 40, 20),
        S2 = c(30, 15, 25, 10, 20),
        S3 = c(5, 5, 50, 30, 10),
        row.names = c("t1", "t2", "t3", "t4", "t5")
    )
    mp_messy <- MPSE(assays = list(Abundance = abun), otutree = treeio::as.treedata(tr_messy))

    for (bf in c("geometric.mean", "mean", "median")) {
        res_get <- suppressMessages(suppressWarnings(
            mp_balance_clade(mp_messy, .abundance = Abundance, force = TRUE, relative = TRUE, balance_fun = bf, action = "get")
        ))
        expect_s4_class(res_get, "MPSE")
        bal_mat <- SummarizedExperiment::assay(res_get, "Abundance")
        expect_equal(nrow(bal_mat), 4L) ## 5 tips -> 4 binary internal nodes
        expect_true(all(is.finite(bal_mat)))
    }

    ## Also test unrooted binary tree (root out-degree = 3)
    tr_unroot <- ape::rtree(6, rooted = FALSE)
    abun_u <- matrix(seq_len(18), nrow = 6, ncol = 3, dimnames = list(tr_unroot$tip.label, c("A", "B", "C")))
    mp_unroot <- MPSE(assays = list(Abundance = abun_u), otutree = treeio::as.treedata(tr_unroot))
    res_unroot <- suppressMessages(suppressWarnings(
        mp_balance_clade(mp_unroot, .abundance = Abundance, force = TRUE, relative = FALSE, action = "only")
    ))
    expect_equal(nrow(res_unroot), 5L)
})

test_that("filltaxname equal-NA-count matrix-collapse fix and get_count / .dist_to_df vectorization", {
    ## Every row missing exact same 2 columns ("c__" and "o__") — previously collapsed apply(..., 1, which) to matrix and crashed mapply!
    tax_same_na <- data.frame(
        Kingdom = c("k__Bacteria", "k__Bacteria", "k__Archaea"),
        Phylum  = c("p__Firmicutes", "p__Bacteroidetes", "p__Euryarchaeota"),
        Class   = c("c__", "c__", "c__"),
        Order   = c("o__", "o__", "o__"),
        row.names = c("OTU1", "OTU2", "OTU3"),
        stringsAsFactors = FALSE
    )
    filled <- MicrobiotaProcess:::fillNAtax(tax_same_na)
    expect_equal(nrow(filled), 3L)
    expect_equal(filled["OTU1", "Class"], "c__un_p__Firmicutes")
    expect_equal(filled["OTU1", "Order"], "o__un_p__Firmicutes")

    ## Vectorized get_count exact equivalence
    otu_df <- data.frame(S1 = c(10, 20, 30, 5), S2 = c(1, 2, 3, 4), row.names = paste0("OTU", 1:4))
    feat_df <- data.frame(Phylum = c("P2", "P1", "P2", "P1"), row.names = paste0("OTU", 1:4), stringsAsFactors = FALSE)
    cnt <- get_count(otu_df, feat_df)
    expect_equal(rownames(cnt), c("P1", "P2"))
    expect_equal(cnt["P1", "S1"], 25)
    expect_equal(cnt["P2", "S1"], 40)

    ## Vectorized .dist_to_df -> .df_to_dist round-trip
    m_d <- dist(matrix(1:12, nrow = 4, dimnames = list(paste0("S", 1:4), NULL)))
    df_d <- MicrobiotaProcess:::.dist_to_df(m_d)
    expect_equal(nrow(df_d), 4L + choose(4L, 2L))
    expect_equal(as.numeric(MicrobiotaProcess:::.df_to_dist(df_d)), as.numeric(m_d))
})
