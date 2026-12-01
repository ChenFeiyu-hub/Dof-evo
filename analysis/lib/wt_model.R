# A separate WT-only model defines discovery; full E1 is used only for evaluation.
shrink_estimates <- function(beta, se, valid, cfg) {
  ok <- valid & is.finite(beta) & is.finite(se) & se > 0
  ans <- rep(NA_real_, length(beta))
  if (any(ok)) {
    fit <- ashr::ash(beta[ok], se[ok], mixcompdist = cfg$reference$ashr$mixcompdist,
                     method = cfg$reference$ashr$method)
    ans[ok] <- ashr::get_pm(fit)
  }
  ans
}
direct_effect <- function(dds, v, meta, cfg) {
  r <- as.data.frame(DESeq2::results(dds, contrast = unname(v), independentFiltering = FALSE,
                                    alpha = cfg$statistics$alpha))
  cells <- levels(meta$cell)
  sums <- vapply(cells, function(cc) rowSums(DESeq2::counts(dds)[, meta$cell == cc, drop = FALSE]),
                 numeric(nrow(dds)))
  zero <- rowSums(sums[, v != 0, drop = FALSE]) == 0
  r$all_active_cells_zero <- zero
  r$shrunk_lfc <- shrink_estimates(r$log2FoldChange, r$lfcSE, !zero & is.finite(r$pvalue), cfg)
  data.frame(gene = rownames(r), r, row.names = NULL)
}
fit_wt_reference <- function(raw, cfg, transform = TRUE) {
  meta <- raw$meta[raw$meta$genotype == cfg$mfuzz$control, , drop = FALSE]
  meta$cell <- droplevels(meta$cell)
  counts <- raw$counts[, meta$sample, drop = FALSE]
  keep <- rowSums(counts >= cfg$reference$min_count) >= cfg$reference$min_samples
  check(sum(keep) >= 20L, "Too few WT-only count-eligible genes.")
  dds <- DESeq2::DESeqDataSetFromMatrix(counts[keep, , drop = FALSE], meta, design = ~ 0 + cell)
  dds <- DESeq2::DESeq(dds, betaPrior = FALSE, fitType = cfg$statistics$fit_type,
                       minReplicatesForReplace = Inf, parallel = FALSE, quiet = TRUE)
  x <- cell_design(meta)
  timefit <- DESeq2::nbinomLRT(dds, full = x, reduced = matrix(1, nrow(meta), 1),
                              quiet = TRUE)
  tr <- as.data.frame(DESeq2::results(timefit, independentFiltering = FALSE))
  norm <- DESeq2::counts(dds, normalized = TRUE)
  means <- vapply(cfg$hours, function(h) rowMeans(norm[, meta$hour == h, drop = FALSE]),
                  numeric(nrow(norm)))
  support <- vapply(cfg$hours, function(h) rowSums(norm[, meta$hour == h, drop = FALSE] >=
                                                   cfg$reference$repeat_min),
                    numeric(nrow(norm)))
  colnames(means) <- colnames(support) <- as.character(cfg$hours)
  pairs <- combn(seq_along(cfg$hours), 2)
  pp <- lapply(seq_len(ncol(pairs)), function(j) {
    a <- pairs[1,j]; b <- pairs[2,j]; v <- numeric(ncol(x)); v[b] <- 1; v[a] <- -1
    cbind(from = cfg$hours[a], to = cfg$hours[b], direct_effect(dds, v, meta, cfg))
  })
  pair <- bind(pp)
  amplitude_matrix <- matrix(pair$shrunk_lfc, nrow = nrow(dds))
  amp <- apply(abs(amplitude_matrix),1,function(z)if(any(is.finite(z)))max(z,na.rm=TRUE)else NA_real_)
  win <- bind(lapply(names(cfg$statistics$windows), function(w) {
    hs <- cfg$statistics$windows[[w]]; v <- numeric(ncol(x))
    v[match(hs, cfg$hours)] <- 1 / length(hs); v[1] <- v[1] - 1
    cbind(window = w, direct_effect(dds, v, meta, cfg))
  }))
  win$q_family <- bh(win$pvalue)
  audit <- data.frame(gene = rownames(dds), max_mean = apply(means, 1, max),
    p_TIME = tr$pvalue, q_TIME = bh(tr$pvalue), max_pair_shrunk_lfc = amp,
    n_valid_pairs = rowSums(is.finite(amplitude_matrix)))
  eligible <- function(mean_min, alpha, amplitude, guard = TRUE)
    rowSums(means >= mean_min & (!guard | support >= cfg$reference$repeat_n)) > 0 &
      significant(audit$q_TIME, alpha) & is.finite(amp) & amp >= amplitude
  p <- cfg$reference
  audit$expression_support <- rowSums(means >= p$mean_min & support >= p$repeat_n) > 0
  audit$retained <- eligible(p$mean_min, p$alpha, p$amplitude)
  audit$reason <- vapply(seq_len(nrow(audit)), function(i) {
    reasons <- c(if (!audit$expression_support[i]) "expression_support",
                 if (!significant(audit$q_TIME[i], p$alpha)) "TIME",
                 if (!is.finite(amp[i]) || amp[i] < p$amplitude) "amplitude")
    if (!length(reasons)) "selected" else paste(reasons, collapse = ";")
  }, character(1))
  all_audit <- merge(data.frame(gene = rownames(counts), count_eligible = keep), audit, by = "gene", all.x = TRUE)
  all_audit$retained[!all_audit$count_eligible] <- FALSE
  all_audit$reason[!all_audit$count_eligible] <- "WT_count_filter"
  grid <- data.frame(id = c("primary", "mean_50", "mean_200", "q_005", "lfc_08", "lfc_15", "no_repeat_guard"),
    mean_min = c(p$mean_min,50,200,p$mean_min,p$mean_min,p$mean_min,p$mean_min),
    alpha = c(p$alpha,p$alpha,p$alpha,.05,p$alpha,p$alpha,p$alpha),
    amplitude = c(p$amplitude,p$amplitude,p$amplitude,p$amplitude,.8,1.5,p$amplitude),
    guard = c(rep(TRUE,6), FALSE))
  selected <- audit$gene[audit$retained]
  selections <- lapply(seq_len(nrow(grid)), function(i)
    audit$gene[eligible(grid$mean_min[i],grid$alpha[i],grid$amplitude[i],grid$guard[i])])
  grid$n_selected <- lengths(selections)
  grid$jaccard_primary <- vapply(selections,function(s) length(intersect(s,selected))/max(1,length(union(s,selected))),numeric(1))
  vst <- if (transform) SummarizedExperiment::assay(DESeq2::varianceStabilizingTransformation(
    dds, blind = FALSE, fitType = cfg$statistics$fit_type)) else NULL
  list(dds = dds, meta = meta, design = x, normalized = norm, vst = vst, means = means,
       support = support, audit = all_audit, selected = selected, pair = pair, windows = win,
       sensitivity = grid, sensitivity_members = bind(lapply(seq_along(selections),function(i)
         data.frame(configuration = rep(grid$id[i],length(selections[[i]])),gene = selections[[i]]))))
}
stage_reference <- function(ctx) {
  require_stage(ctx,"inputs"); need(c("DESeq2","ashr"))
  raw <- readRDS(out(ctx,"inputs","E1_unfiltered.rds"))
  r <- fit_wt_reference(raw,ctx$cfg)
  save_rds(r,out(ctx,"reference","state.rds"))
  objects <- list(selection_audit=r$audit, pairwise_effects=r$pair, window_effects=r$windows,
    threshold_sensitivity=r$sensitivity, sensitivity_members=r$sensitivity_members,
    normalized_means=matrix_table(r$means), repeat_support=matrix_table(r$support),
    vst=matrix_table(r$vst))
  for(n in names(objects))write_tsv(objects[[n]],out(ctx,"reference",paste0(n,".tsv.gz")))
  list.files(out(ctx,"reference"),full.names=TRUE)
}
