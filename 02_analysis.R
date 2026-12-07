################################################################################
# 02_analysis.R
#
# Transcriptomic benchmarking of exhausted CD8+ T cell models against
# human tumor-infiltrating lymphocytes
#
# "Models of CD8+ T cell exhaustion and their
# relevance to human cancer"
#
# Datasets (12 total):
#   Mouse chronic infection:
#     Hudson et al., Immunity 2019 — LCMV clone 13, CD101+Tim3+ Tex, day 45
#     Yousif et al., JCI Insight 2025 — P14 Dysf_D19, day 19
#   Mouse transplantable tumors:
#     Miller et al., Nat Immunol 2019 — B16 melanoma, Slamf6- terminal Tex
#     Prokhnevska et al., Immunity 2023 — TRAMPC1 prostate, Tim3+ Tex
#     Pauken et al., JEM 2021 — MC38 colon (pseudobulk from scRNA-seq)
#   Mouse autochthonous tumor:
#     Philip et al., Nature 2017 — autochthonous liver, day 60
#   In vitro:
#     Wu et al., Sci Immunol 2023 — mouse chronic stimulation, day 7 100k
#     Saadey et al., Nat Immunol 2023 — human chronic TCR stimulation
#   Human tumors:
#     McCord et al., Science Immunology 2026 — HNSCC TILs
#     Sudmeier et al., Cell Rep Med 2022 — brain metastases TILs
#     Jansen et al., Nature 2019 — kidney cancer TILs
#     Jansen et al., Nature 2019 — bladder cancer TILs
#
# Outputs:
#   figures/  — all plots (PDF)
#   export/   — all tables (TSV)
#
# Prerequisites:
#   Run 01_pseudobulk_pauken.R once to generate data/Pauken_JEM/pseudobulk_mc38.txt
#
# R packages required:
#   babelgene, ggplot2, ggrepel, reshape2, fgsea, msigdbr, cowplot, readxl, ggtext, patchwork
################################################################################

library(babelgene)
library(ggplot2)
library(ggrepel)
library(reshape2)
library(fgsea)
library(msigdbr)
library(cowplot)
library(readxl)
library(ggtext)
library(patchwork)

dir.create("figures",      showWarnings = FALSE)
dir.create("export",       showWarnings = FALSE)
dir.create("export/gsea",  showWarnings = FALSE)

################################################################################
# SECTION 1: Helper functions
################################################################################

# ── Ortholog mapping ──────────────────────────────────────────────────────────

build_mouse_to_human_map <- function(mouse_ids, min_support = 3) {
  # Filter Excel date artifacts (e.g., "1-Mar") that crash babelgene
  mouse_ids <- mouse_ids[!grepl(
    "^\\d+-(Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)$",
    mouse_ids, ignore.case = TRUE)]

  # Split by ID type — babelgene requires homogeneous input
  is_ensembl <- grepl("^ENSMUSG", mouse_ids)
  is_entrez  <- grepl("^\\d+$", mouse_ids)
  is_symbol  <- !is_ensembl & !is_entrez

  run_orthologs <- function(genes) {
    if (length(genes) == 0) return(NULL)
    orthologs(genes = genes, species = "mouse", human = FALSE,
              min_support = min_support, top = TRUE)
  }

  orth <- rbind(run_orthologs(mouse_ids[is_symbol]),
                run_orthologs(mouse_ids[is_ensembl]),
                run_orthologs(as.integer(mouse_ids[is_entrez])))

  dedup <- function(m) {
    m <- m[!is.na(m) & !is.na(names(m))]
    m[!duplicated(m)]
  }

  map <- c(dedup(setNames(orth$human_symbol, orth$symbol)),
           dedup(setNames(orth$human_symbol, orth$ensembl)),
           dedup(setNames(orth$human_symbol, as.character(orth$entrez))))
  map[!duplicated(names(map))]
}

harmonize_to_human <- function(expr, ortho_map) {
  expr <- expr[names(expr) %in% names(ortho_map)]
  names(expr) <- ortho_map[names(expr)]
  expr
}

# ── Rank-rank analysis ────────────────────────────────────────────────────────

compute_rank_df <- function(expr1, expr2, name1, name2) {
  shared <- intersect(names(expr1), names(expr2))
  g1 <- expr1[shared]; g2 <- expr2[shared]
  keep <- (g1 > 0) | (g2 > 0)
  g1 <- g1[keep]; g2 <- g2[keep]
  r1 <- rank(-g1, ties.method = "average")
  r2 <- rank(-g2, ties.method = "average")
  data.frame(gene = names(g1), expr1 = unname(g1), expr2 = unname(g2),
             rank1 = unname(r1), rank2 = unname(r2),
             delta = unname(r1 - r2),
             dataset1 = name1, dataset2 = name2,
             stringsAsFactors = FALSE)
}

compute_spearman <- function(rank_df) {
  ct <- cor.test(rank_df$rank1, rank_df$rank2, method = "spearman", exact = FALSE)
  data.frame(dataset1 = rank_df$dataset1[1], dataset2 = rank_df$dataset2[1],
             rho = unname(ct$estimate), p.value = ct$p.value,
             n_genes = nrow(rank_df), stringsAsFactors = FALSE)
}

# ── Group comparison (rank shift) ─────────────────────────────────────────────

compare_groups <- function(group_a, group_b, label_a, label_b) {
  all_ds <- c(group_a, group_b)
  genes  <- Reduce(intersect, lapply(all_ds, names))
  cat(sprintf("  Common genes (%s vs %s): %d\n", label_a, label_b, length(genes)))

  rmat <- sapply(all_ds, function(expr) rank(-expr[genes], ties.method = "average"))
  rownames(rmat) <- genes

  a_cols <- seq_along(group_a)
  b_cols <- length(group_a) + seq_along(group_b)

  median_a <- apply(rmat[, a_cols, drop = FALSE], 1, median)
  median_b <- apply(rmat[, b_cols, drop = FALSE], 1, median)
  delta    <- median_a - median_b   # positive = higher in group B

  consistency <- sapply(genes, function(g) {
    ra <- rmat[g, a_cols]; rb <- rmat[g, b_cols]
    pairs <- expand.grid(a = ra, b = rb)
    if (delta[g] > 0) mean(pairs$a > pairs$b) else mean(pairs$b > pairs$a)
  })

  df <- data.frame(gene = genes, median_a = median_a, median_b = median_b,
                   delta = delta, consistency = consistency,
                   stringsAsFactors = FALSE)
  df <- df[order(-abs(df$delta)), ]
  attr(df, "label_a") <- label_a
  attr(df, "label_b") <- label_b
  attr(df, "rank_mat") <- rmat
  attr(df, "group_a_names") <- names(group_a)
  attr(df, "group_b_names") <- names(group_b)
  df
}

write_comparison <- function(df, filename) {
  out <- df[, c("gene", "median_a", "median_b", "delta", "consistency")]
  colnames(out)[2:3] <- c(attr(df, "label_a"), attr(df, "label_b"))
  write.table(out, filename, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("Saved %s\n", filename))
}

# ── GSEA ──────────────────────────────────────────────────────────────────────

# NOTE: fgsea uses random permutations to estimate p-values. Results (pval,
# padj) will differ slightly between runs unless a seed is set beforehand with
# set.seed(). NES values and pathway directions are stable across runs; only
# the p-values are stochastic. The significance calls (padj < 0.05) are
# generally reproducible for strong pathways but may vary for marginal ones.


run_gsea <- function(df, gene_set_list, label = "") {
  stats <- sort(setNames(df$delta, df$gene), decreasing = TRUE)
  res   <- fgsea(pathways = gene_set_list, stats = stats,
                 minSize = 15, maxSize = 500)
  res[order(res$pval), ]
}

write_gsea <- function(res, filename) {
  out <- as.data.frame(res[order(res$pval), ])
  out$leadingEdge <- sapply(out$leadingEdge, paste, collapse = ", ")
  write.table(out, filename, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("Saved %s\n", filename))
}

################################################################################
# SECTION 2: Load datasets
################################################################################

load_hudson <- function(path = "data/Hudson_Immunity/Hudson_d45.txt") {
  raw      <- read.delim(path, check.names = FALSE)
  tex_cols <- grep("^CD101\\+Tim3\\+$", colnames(raw))
  stopifnot(length(tex_cols) == 3)
  expr <- rowMeans(raw[, tex_cols, drop = FALSE])
  names(expr) <- raw[["Gene name"]]
  expr <- tapply(expr, names(expr), mean)
  expr[nchar(names(expr)) > 0]
}

load_yousif <- function(path = "data/Yousif_JCIinsight/GSE304671_RNAseq_P14_DESEQ2_NormalizedCount.txt") {
  raw  <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  expr <- rowMeans(raw[, c("Dysf_D19_r1", "Dysf_D19_r2")])
  names(expr) <- raw[["Gene Symbol"]]
  expr <- expr[!is.na(names(expr)) & names(expr) != ""]
  expr[expr > 0]
}

load_miller <- function(path_expr     = "data/Miller_NI/GSE123235_normalizedCount_cleaned_merged.txt",
                        path_metadata = "data/Miller_NI/miller_metadata.txt") {
  mat  <- read.table(path_expr, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
  meta <- read.table(path_metadata, header = TRUE, sep = "\t")
  idx  <- intersect(grep("isotype", meta$Treatment), grep("Slamf6-", meta$Treatment))
  idx  <- intersect(idx, grep("SIINFEKL", meta$Treatment))   # tetramer+
  expr <- rowMeans(mat[, meta$Sample[idx], drop = FALSE])
  names(expr) <- rownames(mat)
  expr <- tapply(expr, names(expr), mean)
  expr[nchar(names(expr)) > 0]
}

load_prokhnevska <- function(path = "data/Prokhnevska_Immunity/GSE216731_Prokhnevska_MouseRNA_Counts.csv") {
  raw      <- read.csv(path, row.names = 1)
  colnames(raw) <- gsub("\u00ef", "i", colnames(raw))
  tim3_cols <- grep("^TRAMPTIM3", colnames(raw), value = TRUE)
  stopifnot(length(tim3_cols) >= 1)
  expr <- rowMeans(raw[, tim3_cols, drop = FALSE])
  expr[expr > 0]
}

load_philip <- function(paths = c("data/Philip_Nature/GSM2365791_RNA_L60_1_normalizedCounts.txt",
                                  "data/Philip_Nature/GSM2365792_RNA_L60_2_normalizedCounts.txt")) {
  mats   <- lapply(paths, function(f) {
    x <- read.delim(f, header = FALSE)
    colnames(x) <- c("entrez", "count")
    x
  })
  merged <- Reduce(function(a, b) merge(a, b, by = "entrez", all = TRUE), mats)
  expr   <- rowMeans(merged[, -1, drop = FALSE], na.rm = TRUE)
  names(expr) <- as.character(merged$entrez)
  expr[expr > 0]
}

load_pauken <- function(path = "data/Pauken_JEM/pseudobulk_mc38.txt") {
  pb <- read.table(path, sep = "\t", header = TRUE)
  setNames(pb$mean_expr, pb$gene)
}

load_wu <- function(path_expr     = "data/Wu_SI/GSE211014_JWu_RNA_normcounts.txt",
                    path_metadata = "data/Wu_SI/wu_metadata.txt") {
  dat  <- read.table(path_expr, header = TRUE, check.names = FALSE)
  meta <- read.table(path_metadata, header = TRUE)
  meta$name_clean <- gsub("-", ".", meta$name)
  meta <- meta[meta$name_clean %in% colnames(dat), ]
  tex_cols <- meta$name_clean[meta$type == "100k_tex_d7"]
  dat <- dat[!duplicated(dat$geneSymbol), ]
  rownames(dat) <- dat$geneSymbol
  expr <- rowMeans(dat[, tex_cols, drop = FALSE])
  expr <- tapply(expr, names(expr), mean)
  expr[nchar(names(expr)) > 0]
}

load_saadey <- function(path_expr     = "data/Saadey_NI/GSE217072_RNAseq_DESEQ2_NormalizedExpression.txt",
                        path_metadata = "data/Saadey_NI/saadey_metadata.txt") {
  dat  <- read.table(path_expr, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
  meta <- read.table(path_metadata, header = TRUE, sep = "\t")
  meta$Sample <- gsub("Navie", "Naive", meta$Sample, ignore.case = TRUE)
  meta$Sample <- gsub("^resub-", "", meta$Sample, ignore.case = TRUE)
  meta$Sample <- gsub("^(High|Low|resubLow)-", "", meta$Sample)
  chronic_samples <- meta$Sample[meta$Treatment == "Chronic TCR"]
  expr <- rowMeans(dat[, chronic_samples, drop = FALSE])
  expr <- tapply(expr, names(expr), mean)
  expr[nchar(names(expr)) > 0]
}

load_mccord <- function(path = "data/McCord_SI/pseudobulk.txt") {
  pb   <- read.table(path, sep = "\t", header = TRUE, row.names = 1)
  expr <- pb$exh
  names(expr) <- rownames(pb)
  expr[!grepl("^ENSG", names(expr))]
}

load_sudmeier <- function(path = "data/Sudmeier_CRM/pseudobulk_brainmets_full.txt") {
  pb <- read.delim(path)
  setNames(pb$til_mean, pb$gene)
}

load_jansen_kidney <- function(path = "data/Jansen_Nature/GSE140430_counts.csv") {
  dat     <- read.csv(path)
  ef_cols <- grep("^K_Ef_", colnames(dat), value = TRUE)
  expr    <- rowMeans(dat[, ef_cols, drop = FALSE])
  names(expr) <- dat$Name
  expr <- tapply(expr, names(expr), mean)
  expr <- expr[nchar(names(expr)) > 0]
  expr[expr > 0]
}

load_jansen_bladder <- function(path = "data/Jansen_Nature/GSE140430_bladder_counts.csv") {
  dat     <- read.csv(path)
  ef_cols <- grep("^Ef_", colnames(dat), value = TRUE)
  expr    <- rowMeans(dat[, ef_cols, drop = FALSE])
  names(expr) <- dat$Name
  expr <- tapply(expr, names(expr), mean)
  expr <- expr[nchar(names(expr)) > 0]
  expr[expr > 0]
}

# ── Load all datasets ─────────────────────────────────────────────────────────

cat("Loading datasets...\n")
hudson_mouse   <- load_hudson()
yousif_mouse   <- load_yousif()
miller_mouse   <- load_miller()
prok_mouse     <- load_prokhnevska()
philip_mouse   <- load_philip()
pauken_mouse   <- load_pauken()
wu_mouse       <- load_wu()
saadey_human   <- load_saadey()
mccord_human   <- load_mccord()
sudmeier_human <- load_sudmeier()
jansen_kidney  <- load_jansen_kidney()
jansen_bladder <- load_jansen_bladder()

cat(sprintf("Hudson (LCMV):          %d mouse genes\n", length(hudson_mouse)))
cat(sprintf("Yousif (P14 Dysf D19):  %d mouse genes\n", length(yousif_mouse)))
cat(sprintf("Miller (B16):           %d mouse genes\n", length(miller_mouse)))
cat(sprintf("Prokhnevska (TRAMPC1):  %d mouse genes (Ensembl IDs)\n", length(prok_mouse)))
cat(sprintf("Philip (Liver):         %d mouse genes (Entrez IDs)\n", length(philip_mouse)))
cat(sprintf("Pauken (MC38):          %d mouse genes\n", length(pauken_mouse)))
cat(sprintf("Wu (Mouse in vitro):    %d mouse genes\n", length(wu_mouse)))
cat(sprintf("Saadey (Human in vitro):%d human genes\n", length(saadey_human)))
cat(sprintf("McCord (HNSCC):         %d human genes\n", length(mccord_human)))
cat(sprintf("Sudmeier (Brain mets):  %d human genes\n", length(sudmeier_human)))
cat(sprintf("Jansen (Kidney):        %d human genes\n", length(jansen_kidney)))
cat(sprintf("Jansen (Bladder):       %d human genes\n", length(jansen_bladder)))

# ── Ortholog mapping ──────────────────────────────────────────────────────────

cat("\nBuilding ortholog map...\n")
all_mouse_ids <- Reduce(union, list(
  names(hudson_mouse), names(yousif_mouse), names(miller_mouse),
  names(prok_mouse), names(wu_mouse), names(philip_mouse), names(pauken_mouse)
))
ortho_map <- build_mouse_to_human_map(all_mouse_ids)
cat(sprintf("Ortholog map: %d mouse -> human mappings\n", length(ortho_map)))

hudson_human  <- harmonize_to_human(hudson_mouse,  ortho_map)
yousif_human  <- harmonize_to_human(yousif_mouse,  ortho_map)
miller_human  <- harmonize_to_human(miller_mouse,  ortho_map)
prok_human    <- harmonize_to_human(prok_mouse,    ortho_map)
philip_human  <- harmonize_to_human(philip_mouse,  ortho_map)
pauken_human  <- harmonize_to_human(pauken_mouse,  ortho_map)
wu_human      <- harmonize_to_human(wu_mouse,      ortho_map)

cat(sprintf("Hudson after mapping:   %d human genes\n", length(hudson_human)))
cat(sprintf("Yousif after mapping:   %d human genes\n", length(yousif_human)))
cat(sprintf("Miller after mapping:   %d human genes\n", length(miller_human)))
cat(sprintf("Prokhnevska after map:  %d human genes\n", length(prok_human)))
cat(sprintf("Philip after mapping:   %d human genes\n", length(philip_human)))
cat(sprintf("Pauken after mapping:   %d human genes\n", length(pauken_human)))
cat(sprintf("Wu after mapping:       %d human genes\n", length(wu_human)))

################################################################################
# SECTION 3: Pairwise Spearman correlations (Fig 2b-d)
################################################################################

cat("\n=== Pairwise Spearman correlations ===\n")

# Dataset ordering: in vitro → Yousif → mouse in vivo → human
desired_order <- c(
  "Human in vitro",
  "Mouse in vitro",
  "Yousif (P14 Dysf D19)",
  "LCMV",
  "B16 melanoma",
  "TRAMPC1 prostate",
  "Autochthonous liver",
  "MC38 colon",
  "Human HNSCC",
  "Human brain metastases",
  "Human kidney cancer",
  "Human bladder cancer"
)

datasets <- list(
  "Human in vitro"         = saadey_human,
  "Mouse in vitro"         = wu_human,
  "Yousif (P14 Dysf D19)" = yousif_human,
  "LCMV"                   = hudson_human,
  "B16 melanoma"           = miller_human,
  "TRAMPC1 prostate"       = prok_human,
  "Autochthonous liver"    = philip_human,
  "MC38 colon"             = pauken_human,
  "Human HNSCC"            = mccord_human,
  "Human brain metastases" = sudmeier_human,
  "Human kidney cancer"    = jansen_kidney,
  "Human bladder cancer"   = jansen_bladder
)

pairs     <- combn(names(datasets), 2, simplify = FALSE)
rank_dfs  <- lapply(pairs, function(p) compute_rank_df(datasets[[p[1]]], datasets[[p[2]]], p[1], p[2]))
names(rank_dfs) <- sapply(pairs, paste, collapse = " vs ")
cor_table <- do.call(rbind, lapply(rank_dfs, compute_spearman))

# Build symmetric matrix
cor_full <- expand.grid(dataset1 = names(datasets), dataset2 = names(datasets),
                        stringsAsFactors = FALSE)
cor_full <- merge(cor_full, cor_table[, c("dataset1","dataset2","rho")],
                  by = c("dataset1","dataset2"), all.x = TRUE)
for (i in seq_len(nrow(cor_table))) {
  row <- cor_table[i, ]
  idx <- cor_full$dataset1 == row$dataset2 & cor_full$dataset2 == row$dataset1
  cor_full$rho[idx] <- row$rho
}
cor_full$rho[cor_full$dataset1 == cor_full$dataset2] <- 1

cor_full$dataset1 <- factor(cor_full$dataset1, levels = desired_order)
cor_full$dataset2 <- factor(cor_full$dataset2, levels = rev(desired_order))

# Display labels for correlation heatmap
cor_display <- setNames(desired_order, desired_order)
cor_display["Yousif (P14 Dysf D19)"] <- "Mouse in vitro (+TGF\u03b2)"
cor_display["LCMV"]                   <- "LCMV clone 13"

# Heatmap
p_heatmap <- ggplot(cor_full, aes(dataset1, dataset2, fill = rho)) +
  geom_tile(color = "black") +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 3) +
  scale_fill_gradient(low = "white", high = "firebrick3", limits = c(0, 1),
                      name = expression(Spearman~rho)) +
  scale_x_discrete(labels = cor_display) +
  scale_y_discrete(labels = cor_display) +
  coord_fixed(1) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank()) +
  labs(x = "", y = "")

ggsave("figures/correlation_heatmap.pdf", p_heatmap, height = 7.5, width = 8.5)
cat("Saved figures/correlation_heatmap.pdf\n")

# Correlation with human datasets (Fig 2c-d)
human_datasets   <- c("Human HNSCC", "Human brain metastases",
                      "Human kidney cancer", "Human bladder cancer")
nonhuman_datasets <- setdiff(desired_order, human_datasets)

human_cor <- cor_full[as.character(cor_full$dataset1) %in% nonhuman_datasets &
                      as.character(cor_full$dataset2) %in% human_datasets, ]

human_cor$model_type <- ifelse(
  as.character(human_cor$dataset1) %in% c("Mouse in vitro", "Human in vitro",
                                           "Yousif (P14 Dysf D19)"),
  "In vitro / Yousif",
  ifelse(as.character(human_cor$dataset1) == "LCMV", "Chronic infection",
         "Mouse tumor"))

p_human_cor <- ggplot(human_cor, aes(dataset1, rho)) +
  geom_point(aes(color = as.character(dataset2), shape = as.character(dataset2)), size = 3) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.5,
               color = "black", linewidth = 0.4) +
  scale_color_brewer(palette = "Set1", name = "Human dataset") +
  scale_shape_discrete(name = "Human dataset") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "", y = expression(Spearman~rho~"vs. human"))

ggsave("figures/correlation_with_human.pdf", p_human_cor, height = 5, width = 8)
cat("Saved figures/correlation_with_human.pdf\n")

# Group mean rho values (human-human, human-mouse, mouse-mouse)
cor_chr <- cor_full
cor_chr$dataset1 <- as.character(cor_chr$dataset1)
cor_chr$dataset2 <- as.character(cor_chr$dataset2)
invitro_ds <- c("Mouse in vitro", "Human in vitro", "Yousif (P14 Dysf D19)")
invivo_ds  <- setdiff(names(datasets), invitro_ds)
is_human_fn <- function(d) d %in% human_datasets

cor_invivo <- cor_chr[cor_chr$dataset1 %in% invivo_ds &
                      cor_chr$dataset2 %in% invivo_ds &
                      cor_chr$dataset1 != cor_chr$dataset2, ]
cor_invivo$type1 <- ifelse(is_human_fn(cor_invivo$dataset1), "human", "mouse")
cor_invivo$type2 <- ifelse(is_human_fn(cor_invivo$dataset2), "human", "mouse")
cor_invivo$pair_type <- paste(pmin(cor_invivo$type1, cor_invivo$type2),
                              pmax(cor_invivo$type1, cor_invivo$type2), sep = "-")
cor_invivo$key <- apply(cor_invivo[, c("dataset1","dataset2")], 1,
                        function(x) paste(sort(x), collapse = "||"))
cor_invivo <- cor_invivo[!duplicated(cor_invivo$key), ]

group_means <- aggregate(rho ~ pair_type, data = cor_invivo, FUN = mean)
group_means$n <- as.integer(table(cor_invivo$pair_type)[group_means$pair_type])
cat("\nMean pairwise Spearman rho (in vivo only):\n")
print(group_means)

write.table(cor_chr[cor_chr$dataset1 != cor_chr$dataset2, ],
            "export/pairwise_correlations.txt",
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("Saved export/pairwise_correlations.txt\n")

################################################################################
# SECTION 4: Publication rank-rank plots (Fig 3a-d)
################################################################################

# Gene categories for coloring (custom_rank_plots style)
gene_cats <- list(
  "Core exhaustion TFs"   = c("TOX", "NR4A1", "NR4A2", "IRF4"),
  "Inhibitory receptors"  = c("PDCD1", "LAG3", "TIGIT", "CTLA4"),
  "Effector molecules"    = c("GZMA", "GZMB", "PRF1", "IFNG"),
  "Cell cycle"            = c("TOP2A", "MKI67"),
  "Cytokine signaling"    = c("OASL", "IFITM1", "TGFB1")
)

cat_colors <- c(
  "Core exhaustion TFs"  = "#E63946",
  "Inhibitory receptors" = "#264653",
  "Effector molecules"   = "#FCBF49",
  "Cell cycle"           = "#8338EC",
  "Cytokine signaling"   = "#3A86FF",
  "other"                = "grey80"
)

gene_to_cat <- setNames(rep(names(gene_cats), sapply(gene_cats, length)),
                        unlist(gene_cats))

plot_rank_rank_pub <- function(rank_df, filename) {
  rank_df$category <- ifelse(rank_df$gene %in% names(gene_to_cat),
                             gene_to_cat[rank_df$gene], "other")
  rank_df$category <- factor(rank_df$category,
                             levels = c(names(gene_cats), "other"))
  rank_df$label <- ifelse(rank_df$gene %in% names(gene_to_cat), rank_df$gene, NA)

  max_rank <- max(c(rank_df$rank1, rank_df$rank2))
  rho <- cor(rank_df$rank1, rank_df$rank2, method = "spearman")

  p <- ggplot() +
    geom_point(data = subset(rank_df, category == "other"),
               aes(rank1, rank2), color = "grey80", alpha = 0.2, size = 0.5) +
    geom_point(data = subset(rank_df, category != "other"),
               aes(rank1, rank2, color = category), size = 2.5, alpha = 0.8) +
    geom_text_repel(data = subset(rank_df, !is.na(label)),
                    aes(rank1, rank2, label = label, color = category),
                    size = 3.5, fontface = "italic",
                    max.overlaps = 50, segment.size = 0.3, segment.color = "grey50",
                    show.legend = FALSE) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
    annotate("text", x = max_rank * 0.95, y = max_rank * 0.05,
             label = sprintf("rho == %.2f", rho), parse = TRUE,
             hjust = 1, size = 4.5) +
    scale_x_reverse(limits = c(max_rank, 1)) +
    scale_y_reverse(limits = c(max_rank, 1)) +
    scale_color_manual(values = cat_colors, name = "Category", drop = TRUE,
                       guide = guide_legend(override.aes = list(size = 3))) +
    coord_fixed(ratio = 1) +
    theme_bw(base_size = 10) +
    theme(legend.position = "right",
          legend.text = element_text(size = 7),
          legend.key.size = unit(0.35, "cm")) +
    labs(x = paste0(rank_df$dataset1[1], " (rank)"),
         y = paste0(rank_df$dataset2[1], " (rank)"))

  ggsave(filename, p, height = 3.5, width = 5)
  cat(sprintf("Saved %s\n", filename))
}

# Helper to swap axes
flip_axes <- function(df) {
  tmp <- df$rank1; df$rank1 <- df$rank2; df$rank2 <- tmp
  tmp <- df$expr1; df$expr1 <- df$expr2; df$expr2 <- tmp
  tmp <- df$dataset1; df$dataset1 <- df$dataset2; df$dataset2 <- tmp
  df$delta <- -df$delta
  df
}

# Fig 3a: Human-human (HNSCC vs Brain mets)
plot_rank_rank_pub(
  flip_axes(rank_dfs[["Human HNSCC vs Human brain metastases"]]),
  "figures/fig3a_hnscc_vs_brainmets.pdf"
)

# Fig 3b: B16 vs HNSCC
plot_rank_rank_pub(
  rank_dfs[["B16 melanoma vs Human HNSCC"]],
  "figures/fig3b_b16_vs_hnscc.pdf"
)

# Fig 3c: LCMV vs HNSCC
plot_rank_rank_pub(
  rank_dfs[["LCMV vs Human HNSCC"]],
  "figures/fig3c_lcmv_vs_hnscc.pdf"
)

# Fig 3d: Mouse in vitro vs Human in vitro
plot_rank_rank_pub(
  flip_axes(rank_dfs[["Human in vitro vs Mouse in vitro"]]),
  "figures/fig3d_mouse_invitro_vs_human_invitro.pdf"
)

################################################################################
# SECTION 5: Gene set definitions for GSEA
################################################################################

cat("\nLoading MSigDB gene sets...\n")
hallmark_sets <- msigdbr(species = "Homo sapiens", category = "H")
hallmark_list <- split(hallmark_sets$gene_symbol, hallmark_sets$gs_name)

gobp_sets <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP")
gobp_list <- split(gobp_sets$gene_symbol, gobp_sets$gs_name)

################################################################################
# SECTION 6: Group comparisons and rank shifts
################################################################################

# Model groups
# mouse_invivo: the five primary in-vivo mouse models (excludes Yousif, which
# is an in-vitro +TGFβ system treated as a separate comparison).
mouse_invivo <- list(
  "LCMV"                = hudson_human,
  "B16 melanoma"        = miller_human,
  "TRAMPC1 prostate"    = prok_human,
  "Autochthonous liver" = philip_human,
  "MC38 colon"          = pauken_human
)

mouse_tumor <- list(
  "B16 melanoma"        = miller_human,
  "TRAMPC1 prostate"    = prok_human,
  "Autochthonous liver" = philip_human,
  "MC38 colon"          = pauken_human
)

# mouse_chronic: in-vivo chronic-infection and autochthonous tumor models only.
# Yousif is excluded here; it is treated separately as mouse in vitro (+TGFβ).
mouse_chronic <- list(
  "LCMV"                = hudson_human,
  "Autochthonous liver" = philip_human
)

mouse_transplant <- list(
  "B16 melanoma"     = miller_human,
  "TRAMPC1 prostate" = prok_human,
  "MC38 colon"       = pauken_human
)

# In vitro: mouse + human only (Yousif is a separate comparison)
in_vitro <- list(
  "Mouse in vitro" = wu_human,
  "Human in vitro" = saadey_human
)

human_tumor <- list(
  "Human HNSCC"            = mccord_human,
  "Human brain metastases" = sudmeier_human,
  "Human kidney cancer"    = jansen_kidney,
  "Human bladder cancer"   = jansen_bladder
)

lcmv_only    <- list("LCMV" = hudson_human)
yousif_only  <- list("Yousif (P14 Dysf D19)" = yousif_human)

# Set random seed for reproducibility of fgsea permutation p-values.
# NES values are deterministic; only p-values are stochastic. This seed was
# chosen arbitrarily for reproducibility — it does not match a specific prior
# run (the original analysis seed is unknown).
set.seed(42)

cat("\n=== Running group comparisons ===\n")

# 1. Mouse in vivo vs. human tumors
cat("\n--- Mouse in vivo vs. Human tumor ---\n")
diff_mouse_human <- compare_groups(mouse_invivo, human_tumor,
                                   "Mouse in vivo", "Human tumor")
gsea_mh_H  <- run_gsea(diff_mouse_human, hallmark_list)
gsea_mh_BP <- run_gsea(diff_mouse_human, gobp_list)
write_comparison(diff_mouse_human, "export/mouse_vs_human_rank_shifts.txt")
write_gsea(gsea_mh_H,  "export/gsea/gsea_mouse_vs_human_hallmark.txt")
write_gsea(gsea_mh_BP, "export/gsea/gsea_mouse_vs_human_gobp.txt")

# 2. Mouse tumor vs. human tumors
cat("\n--- Mouse tumor vs. Human tumor ---\n")
diff_tumor <- compare_groups(mouse_tumor, human_tumor,
                             "Mouse tumor", "Human tumor")
gsea_tumor_H  <- run_gsea(diff_tumor, hallmark_list)
gsea_tumor_BP <- run_gsea(diff_tumor, gobp_list)
write_comparison(diff_tumor, "export/mouse_tumor_vs_human_rank_shifts.txt")
write_gsea(gsea_tumor_H,  "export/gsea/gsea_mouse_tumor_vs_human_hallmark.txt")
write_gsea(gsea_tumor_BP, "export/gsea/gsea_mouse_tumor_vs_human_gobp.txt")

# 3. In vitro (mouse + human) vs. human tumors
cat("\n--- In vitro vs. Human tumor ---\n")
diff_invitro <- compare_groups(in_vitro, human_tumor,
                               "In vitro", "Human tumor")
gsea_iv_H  <- run_gsea(diff_invitro, hallmark_list)
gsea_iv_BP <- run_gsea(diff_invitro, gobp_list)
write_comparison(diff_invitro, "export/invitro_vs_human_rank_shifts.txt")
write_gsea(gsea_iv_H,  "export/gsea/gsea_invitro_vs_human_hallmark.txt")
write_gsea(gsea_iv_BP, "export/gsea/gsea_invitro_vs_human_gobp.txt")

# 4. LCMV vs. human tumors
cat("\n--- LCMV vs. Human tumor ---\n")
diff_lcmv_human <- compare_groups(lcmv_only, human_tumor,
                                  "LCMV", "Human tumor")
gsea_lh_H  <- run_gsea(diff_lcmv_human, hallmark_list)
gsea_lh_BP <- run_gsea(diff_lcmv_human, gobp_list)
write_comparison(diff_lcmv_human, "export/lcmv_vs_human_rank_shifts.txt")
write_gsea(gsea_lh_H,  "export/gsea/gsea_lcmv_vs_human_hallmark.txt")
write_gsea(gsea_lh_BP, "export/gsea/gsea_lcmv_vs_human_gobp.txt")

# 5. Transplantable vs. chronic
cat("\n--- Transplantable vs. Chronic ---\n")
diff_tc <- compare_groups(mouse_transplant, mouse_chronic,
                          "Transplantable", "Chronic")
gsea_tc_H  <- run_gsea(diff_tc, hallmark_list)
gsea_tc_BP <- run_gsea(diff_tc, gobp_list)
write_comparison(diff_tc, "export/transplant_vs_chronic_rank_shifts.txt")
write_gsea(gsea_tc_H,  "export/gsea/gsea_transplant_vs_chronic_hallmark.txt")
write_gsea(gsea_tc_BP, "export/gsea/gsea_transplant_vs_chronic_gobp.txt")

# 6. Yousif vs. human tumors
cat("\n--- Yousif vs. Human tumor ---\n")
diff_yousif_human <- compare_groups(yousif_only, human_tumor,
                                    "Yousif (P14 Dysf D19)", "Human tumor")
gsea_yh_H  <- run_gsea(diff_yousif_human, hallmark_list)
gsea_yh_BP <- run_gsea(diff_yousif_human, gobp_list)
write_comparison(diff_yousif_human, "export/yousif_vs_human_rank_shifts.txt")
write_gsea(gsea_yh_H,  "export/gsea/gsea_yousif_vs_human_hallmark.txt")
write_gsea(gsea_yh_BP, "export/gsea/gsea_yousif_vs_human_gobp.txt")

# 7. Individual models vs. human tumors (for NES bar plots)
cat("\n--- Individual models vs. Human tumor ---\n")
individual_models <- list(
  "Mouse in vitro"         = list("Mouse in vitro" = wu_human),
  "Human in vitro"         = list("Human in vitro" = saadey_human),
  "Yousif (P14 Dysf D19)" = list("Yousif (P14 Dysf D19)" = yousif_human),
  "B16 melanoma"           = list("B16 melanoma" = miller_human),
  "MC38 colon"             = list("MC38 colon" = pauken_human),
  "TRAMPC1 prostate"       = list("TRAMPC1 prostate" = prok_human),
  "Autochthonous liver"    = list("Autochthonous liver" = philip_human),
  "LCMV"                   = list("LCMV" = hudson_human)
)

for (mod_name in names(individual_models)) {
  cat(sprintf("  %s vs Human tumor\n", mod_name))
  diff_ind <- compare_groups(individual_models[[mod_name]], human_tumor,
                             mod_name, "Human tumor")
  clean <- tolower(gsub("[^A-Za-z0-9]", "_", mod_name))
  gsea_h  <- run_gsea(diff_ind, hallmark_list)
  gsea_bp <- run_gsea(diff_ind, gobp_list)
  write_gsea(gsea_h,  sprintf("export/gsea/gsea_%s_vs_human_hallmark.txt", clean))
  write_gsea(gsea_bp, sprintf("export/gsea/gsea_%s_vs_human_gobp.txt", clean))
}

################################################################################
# SECTION 7: NES bubble plot — Fig 4b
################################################################################

cat("\nGenerating NES bubble plot (Fig 4b)...\n")

read_gsea_file <- function(path) read.delim(path, stringsAsFactors = FALSE)

# Three grouped comparisons: in vitro, mouse tumor, LCMV
gsea_bubble <- list(
  "In vitro\nvs. human"    = read_gsea_file("export/gsea/gsea_invitro_vs_human_hallmark.txt"),
  "Mouse tumor\nvs. human" = read_gsea_file("export/gsea/gsea_mouse_tumor_vs_human_hallmark.txt"),
  "LCMV\nvs. human"        = read_gsea_file("export/gsea/gsea_lcmv_vs_human_hallmark.txt")
)
gobp_bubble <- list(
  "In vitro\nvs. human"    = read_gsea_file("export/gsea/gsea_invitro_vs_human_gobp.txt"),
  "Mouse tumor\nvs. human" = read_gsea_file("export/gsea/gsea_mouse_tumor_vs_human_gobp.txt"),
  "LCMV\nvs. human"        = read_gsea_file("export/gsea/gsea_lcmv_vs_human_gobp.txt")
)

merged_bubble <- lapply(names(gsea_bubble), function(nm) rbind(gsea_bubble[[nm]], gobp_bubble[[nm]]))
names(merged_bubble) <- names(gsea_bubble)

pw_groups <- list(
  "Hallmark" = c(
    "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "HALLMARK_INTERFERON_ALPHA_RESPONSE",
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "HALLMARK_TGF_BETA_SIGNALING",
    "HALLMARK_APOPTOSIS",
    "HALLMARK_HYPOXIA",
    "HALLMARK_GLYCOLYSIS",
    "HALLMARK_OXIDATIVE_PHOSPHORYLATION"
  ),
  "GO:BP" = c(
    "GOBP_MITOTIC_DNA_REPLICATION",
    "GOBP_CELL_CYCLE_DNA_REPLICATION",
    "GOBP_P38MAPK_CASCADE",
    "GOBP_RESPONSE_TO_TRANSFORMING_GROWTH_FACTOR_BETA",
    "GOBP_TRANSFORMING_GROWTH_FACTOR_BETA_RECEPTOR_SIGNALING_PATHWAY",
    "GOBP_RESPONSE_TO_TOPOLOGICALLY_INCORRECT_PROTEIN",
    "GOBP_INTERFERON_BETA_PRODUCTION",
    "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION",
    "GOBP_T_CELL_DIFFERENTIATION",
    "GOBP_POSITIVE_REGULATION_OF_LEUKOCYTE_CELL_CELL_ADHESION",
    "GOBP_NEGATIVE_REGULATION_OF_LEUKOCYTE_CELL_CELL_ADHESION",
    "GOBP_LOCOMOTION"
  )
)

pw_nice <- c(
  "INTERFERON_GAMMA_RESPONSE"        = "IFN\u03b3 response",
  "INTERFERON_ALPHA_RESPONSE"        = "IFN\u03b1 response",
  "TNFA_SIGNALING_VIA_NFKB"         = "TNF\u03b1 signaling via NF-\u03baB",
  "TGF_BETA_SIGNALING"              = "TGF\u03b2 signaling",
  "APOPTOSIS"                        = "Apoptosis",
  "HYPOXIA"                          = "Hypoxia",
  "GLYCOLYSIS"                       = "Glycolysis",
  "OXIDATIVE_PHOSPHORYLATION"        = "Oxidative phosphorylation",
  "MITOTIC_DNA_REPLICATION"          = "Mitotic DNA replication",
  "CELL_CYCLE_DNA_REPLICATION"       = "Cell cycle DNA replication",
  "P38MAPK_CASCADE"                  = "p38 MAPK cascade",
  "RESPONSE_TO_TRANSFORMING_GROWTH_FACTOR_BETA" = "Response to TGF\u03b2",
  "TRANSFORMING_GROWTH_FACTOR_BETA_RECEPTOR_SIGNALING_PATHWAY" = "TGF\u03b2 receptor\nsignaling pathway",
  "RESPONSE_TO_TOPOLOGICALLY_INCORRECT_PROTEIN" = "Response to topologically\nincorrect protein",
  "INTERFERON_BETA_PRODUCTION"       = "IFN\u03b2 production",
  "ANTIGEN_PROCESSING_AND_PRESENTATION" = "Antigen processing\nand presentation",
  "T_CELL_DIFFERENTIATION"           = "T cell differentiation",
  "POSITIVE_REGULATION_OF_LEUKOCYTE_CELL_CELL_ADHESION" = "Positive regulation of\nleukocyte cell-cell adhesion",
  "NEGATIVE_REGULATION_OF_LEUKOCYTE_CELL_CELL_ADHESION" = "Negative regulation of\nleukocyte cell-cell adhesion",
  "LOCOMOTION"                       = "Locomotion"
)

pws       <- unlist(pw_groups, use.names = FALSE)
pw_labels_raw  <- gsub("^HALLMARK_|^GOBP_", "", pws)
pw_labels_nice <- ifelse(pw_labels_raw %in% names(pw_nice), pw_nice[pw_labels_raw], pw_labels_raw)
pw_category    <- rep(names(pw_groups), sapply(pw_groups, length))
pw_cat_lookup  <- setNames(pw_category, pw_labels_nice)

bubble_data <- do.call(rbind, lapply(names(merged_bubble), function(comp) {
  df <- merged_bubble[[comp]]
  do.call(rbind, lapply(seq_along(pws), function(i) {
    row <- df[df$pathway == pws[i], ]
    padj_val <- if (nrow(row) > 0) row$padj[1] else NA
    data.frame(pathway = pw_labels_nice[i], comparison = comp,
               NES = if (nrow(row) > 0) row$NES[1] else NA,
               padj = padj_val,
               neg_log_padj = if (!is.na(padj_val)) -log10(pmax(padj_val, 1e-30)) else 0,
               stringsAsFactors = FALSE)
  }))
}))

bubble_data$pathway    <- factor(bubble_data$pathway, levels = rev(pw_labels_nice))
bubble_data$comparison <- factor(bubble_data$comparison, levels = names(merged_bubble))
bubble_data$sig        <- !is.na(bubble_data$padj) & bubble_data$padj < 0.05
bubble_data$collection <- pw_cat_lookup[as.character(bubble_data$pathway)]
bubble_data$collection <- factor(bubble_data$collection, levels = c("Hallmark", "GO:BP"))

p_bubble <- ggplot(bubble_data, aes(comparison, pathway)) +
  geom_point(data = subset(bubble_data, !is.na(NES)),
             aes(color = NES, size = neg_log_padj), shape = 16) +
  geom_point(data = subset(bubble_data, sig),
             aes(size = neg_log_padj),
             shape = 21, fill = NA, color = "black", stroke = 0.8) +
  facet_grid(collection ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_color_gradient2(low = "#589DF2", mid = "white", high = "#D94F3B",
                        midpoint = 0, limits = c(-2, 2), name = "NES",
                        oob = scales::squish) +
  scale_size_continuous(range = c(2, 10), name = expression(-log[10](padj)),
                        breaks = c(2, 5, 10)) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        axis.text.y = element_text(size = 9),
        panel.grid.major = element_line(color = "grey92"),
        strip.text.y.left = element_text(angle = 0, face = "bold"),
        strip.placement = "outside",
        panel.spacing = unit(0.8, "lines")) +
  labs(x = "", y = "")

ggsave("figures/fig4b_nes_bubble_plot.pdf", p_bubble, height = 9, width = 6)
cat("Saved figures/fig4b_nes_bubble_plot.pdf\n")

################################################################################
# SECTION 8: Pathway count bar plots — Fig 4a
################################################################################

cat("\nGenerating pathway count bar plots (Fig 4a)...\n")

count_sig <- function(gsea_list, threshold = 0.05) {
  do.call(rbind, lapply(names(gsea_list), function(nm) {
    df  <- gsea_list[[nm]]
    sig <- df[df$padj < threshold, ]
    data.frame(model = nm,
               direction = c("Enriched in model", "Enriched in human"),
               count = c(sum(sig$NES < 0), sum(sig$NES > 0)),
               stringsAsFactors = FALSE)
  }))
}

# Individual models vs. human tumor
ind_files_bar <- c(
  "mouse_in_vitro"        = "Mouse in vitro",
  "human_in_vitro"        = "Human in vitro",
  "yousif__p14_dysf_d19_" = "Mouse in vitro (+TGF\u03b2)",
  "b16_melanoma"          = "B16 melanoma",
  "mc38_colon"            = "MC38 colon",
  "trampc1_prostate"      = "TRAMPC1 prostate",
  "autochthonous_liver"   = "Autochthonous liver",
  "lcmv"                  = "LCMV"
)

ind_h_bar <- setNames(
  lapply(names(ind_files_bar), function(f)
    read_gsea_file(sprintf("export/gsea/gsea_%s_vs_human_hallmark.txt", f))),
  unname(ind_files_bar))

ind_bp_bar <- setNames(
  lapply(names(ind_files_bar), function(f)
    read_gsea_file(sprintf("export/gsea/gsea_%s_vs_human_gobp.txt", f))),
  unname(ind_files_bar))

bar_h  <- count_sig(ind_h_bar);  bar_h$collection  <- "Hallmark genesets"
bar_bp <- count_sig(ind_bp_bar); bar_bp$collection <- "GO/BP genesets"
bar_data <- rbind(bar_h, bar_bp)

# Sort by total Hallmark count (ascending)
hallmark_totals <- tapply(bar_h$count, bar_h$model, sum)
model_order_bar <- names(sort(hallmark_totals))

bar_data$model      <- factor(bar_data$model,      levels = model_order_bar)
bar_data$direction  <- factor(bar_data$direction,  levels = c("Enriched in model", "Enriched in human"))
bar_data$collection <- factor(bar_data$collection, levels = c("Hallmark genesets", "GO/BP genesets"))

p_bar <- ggplot(bar_data, aes(model, count, fill = direction)) +
  geom_col(position = "stack", width = 0.7) +
  facet_wrap(~ collection, scales = "free_y") +
  scale_fill_manual(values = c("Enriched in model" = "#FAB066",
                               "Enriched in human" = "#589DF2"), name = "") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(face = "bold"),
        legend.position = "top") +
  labs(x = "", y = "Number of significant pathways\n(padj < 0.05)")

ggsave("figures/fig4a_pathway_count_bar.pdf", p_bar, height = 5, width = 8)
cat("Saved figures/fig4a_pathway_count_bar.pdf\n")

write.table(bar_data, "export/pathway_counts_grouped.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)

################################################################################
# SECTION 9: NES bar plots — Fig 4c
################################################################################

cat("\nGenerating NES bar plots (Fig 4c)...\n")

ind_models <- c("Mouse in vitro", "Human in vitro",
                "B16 melanoma", "MC38 colon", "TRAMPC1 prostate",
                "Autochthonous liver", "LCMV")
ind_files  <- c("mouse_in_vitro", "human_in_vitro",
                "b16_melanoma", "mc38_colon", "trampc1_prostate",
                "autochthonous_liver", "lcmv")

ind_gsea <- lapply(ind_files, function(f) {
  read_gsea_file(sprintf("export/gsea/gsea_%s_vs_human_hallmark.txt", f))
})
names(ind_gsea) <- ind_models

focus_pws <- c("HALLMARK_E2F_TARGETS",
               "HALLMARK_HYPOXIA",
               "HALLMARK_INTERFERON_ALPHA_RESPONSE",
               "HALLMARK_INTERFERON_GAMMA_RESPONSE")
focus_nice <- c("HALLMARK_E2F_TARGETS"                = "E2F targets",
                "HALLMARK_HYPOXIA"                    = "Hypoxia",
                "HALLMARK_INTERFERON_ALPHA_RESPONSE"  = "IFN\u03b1 response",
                "HALLMARK_INTERFERON_GAMMA_RESPONSE"  = "IFN\u03b3 response")

nes_data <- do.call(rbind, lapply(focus_pws, function(pw) {
  do.call(rbind, lapply(ind_models, function(mod) {
    row <- ind_gsea[[mod]][ind_gsea[[mod]]$pathway == pw, ]
    data.frame(pathway = focus_nice[pw], model = mod,
               NES  = if (nrow(row) > 0) row$NES[1] else NA,
               padj = if (nrow(row) > 0) row$padj[1] else NA,
               stringsAsFactors = FALSE)
  }))
}))

nes_data$model_type <- ifelse(nes_data$model == "Mouse in vitro", "Mouse in vitro",
                       ifelse(nes_data$model == "Human in vitro", "Human in vitro",
                              "Mouse in vivo"))
nes_data$model   <- factor(nes_data$model, levels = ind_models)
nes_data$pathway <- factor(nes_data$pathway, levels = focus_nice)
nes_data$padj_label <- ifelse(is.na(nes_data$padj), "",
                       ifelse(nes_data$padj < 0.001, sprintf("%.0e", nes_data$padj),
                       sprintf("%.2f", nes_data$padj)))

p_nes <- ggplot(nes_data, aes(model, NES, fill = model_type)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linewidth = 0.5) +
  geom_text(aes(label = padj_label, y = NES + sign(NES) * 0.12),
            size = 2.5, vjust = 0.5) +
  facet_wrap(~ pathway, nrow = 2) +
  scale_fill_manual(values = c("Mouse in vivo"  = "#FAB066",
                               "Mouse in vitro" = "#F4D4A5",
                               "Human in vitro" = "#A8C8F0"),
                    name = "") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        strip.text = element_text(face = "bold", size = 10)) +
  labs(x = "", y = "NES (vs. human tumor)")

ggsave("figures/fig4c_nes_bars.pdf", p_nes, height = 7, width = 9)
cat("Saved figures/fig4c_nes_bars.pdf\n")

write.table(nes_data[, c("pathway","model","model_type","NES","padj")],
            "export/nes_by_model.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)

################################################################################
# SECTION 10: Gene signature heatmap — Fig 3e
################################################################################

cat("\nGenerating gene signature heatmap (Fig 3e)...\n")

sig_cats <- list(
  "Inhibitory receptors" = c(
    "CD200R1", "CTLA4", "ENTPD1", "HAVCR2", "PDCD1", "TIGIT", "CD160"
  ),
  "Costimulatory receptors" = c(
    "CD226", "CD28", "ICOS", "TNFRSF9", "TRAT1", "TNFRSF18"
  ),
  "Transcription factors" = c(
    "NR4A1", "NR4A2", "TBX21", "TOX", "IRF8", "TOX2"
  ),
  "Stem/memory-like features" = c(
    "IL7R", "KLF2", "LEF1", "TCF7"
  ),
  "Effector molecules" = c(
    "GZMA", "GZMB", "GZMH", "GZMM", "PRF1", "SERPINB1"
  ),
  "Chemokines/receptors" = c(
    "CCL3", "CCL4", "CXCR4", "CLEC2D", "CX3CR1", "CXCL13"
  ),
  "Tissue residency" = c(
    "CD69", "ITGAE", "RUNX3", "CXCR6", "LAYN", "VCAM1"
  ),
  "Interferon signaling" = c(
    "IFITM1", "ISG15", "OASL", "SLFN5", "OAS2"
  ),
  "Other (higher in mouse)" = c(
    "CST3", "LGALS3BP", "ABCB9", "TSPAN13", "SLC25A4"
  ),
  "Other (higher in human)" = c(
    "GSTK1", "MT2A", "STOM", "ALOX5AP", "CD46", "SPOCK2", "TYMP"
  )
)

sig_cats_left  <- sig_cats[1:5]
sig_cats_right <- sig_cats[6:10]

heatmap_ds_order <- desired_order
all_heatmap_ds   <- datasets

# Display label: Yousif → Mouse in vitro (+TGFβ) on x-axis
heatmap_x_labels <- setNames(heatmap_ds_order, heatmap_ds_order)
heatmap_x_labels["Yousif (P14 Dysf D19)"] <- "Mouse in vitro (+TGF\u03b2)"

all_sig_genes <- unique(unlist(sig_cats))
TOP_N <- 10000

sig_pct_mat <- sapply(all_heatmap_ds, function(expr) {
  r   <- rank(-expr, ties.method = "average")
  pct <- r / TOP_N * 100
  out <- rep(NA_real_, length(all_sig_genes))
  names(out) <- all_sig_genes
  found <- intersect(all_sig_genes, names(pct))
  out[found] <- pct[found]
  out
})
rownames(sig_pct_mat) <- all_sig_genes

sig_present <- all_sig_genes[rowSums(!is.na(sig_pct_mat)) > 0]
cat(sprintf("Signature genes found in at least one dataset: %d / %d\n",
            length(sig_present), length(all_sig_genes)))

make_sig_long <- function(cats) {
  do.call(rbind, lapply(names(cats), function(cat_name) {
    genes <- intersect(cats[[cat_name]], sig_present)
    do.call(rbind, lapply(genes, function(g) {
      data.frame(gene = g, category = cat_name, dataset = heatmap_ds_order,
                 pct_rank = sig_pct_mat[g, heatmap_ds_order],
                 stringsAsFactors = FALSE)
    }))
  }))
}

make_heatmap_panel <- function(cats, legend_pos = "none") {
  sl    <- make_sig_long(cats)
  g_ord <- unlist(cats); g_ord <- g_ord[g_ord %in% sig_present]
  sl$dataset  <- factor(sl$dataset,  levels = heatmap_ds_order)
  sl$gene     <- factor(sl$gene,     levels = rev(g_ord))
  sl$category <- factor(sl$category, levels = names(cats))
  sl$pct_plot <- pmin(sl$pct_rank, 100)

  ggplot(sl, aes(dataset, gene)) +
    geom_tile(data = subset(sl, is.na(pct_rank)),
              fill = "grey70", color = "black", linewidth = 0.3) +
    geom_tile(data = subset(sl, !is.na(pct_rank)),
              aes(fill = pct_plot), color = "black", linewidth = 0.3) +
    facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_fill_gradient2(
      low = "firebrick3", mid = "white", high = "steelblue",
      midpoint = 50, limits = c(0, 100),
      breaks = c(0, 25, 50, 75, 100),
      labels = c("0\n(high)", "25", "50", "75", "100+\n(low)"),
      name = "Gene expression\npercentile rank",
      na.value = "grey70"
    ) +
    scale_x_discrete(labels = heatmap_x_labels) +
    theme_minimal(base_size = 9) +
    theme(
      axis.text.x     = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y     = element_text(face = "italic", size = 9),
      strip.text.y.left = element_text(angle = 0, face = "bold", size = 8, hjust = 1),
      strip.placement = "outside",
      panel.spacing   = unit(0.15, "lines"),
      legend.key.height = unit(1.2, "cm"),
      legend.position = legend_pos
    ) +
    labs(x = "", y = "")
}

p_left  <- make_heatmap_panel(sig_cats_left,  legend_pos = "none")
p_right <- make_heatmap_panel(sig_cats_right, legend_pos = "right")

n_left  <- length(unlist(sig_cats_left)[unlist(sig_cats_left) %in% sig_present])
n_right <- length(unlist(sig_cats_right)[unlist(sig_cats_right) %in% sig_present])
tile_h  <- 0.21
fig_h   <- tile_h * max(n_left, n_right) + length(sig_cats_left) * 0.25 + 2.5
fig_w   <- tile_h * length(heatmap_ds_order) * 2 + 7.0

p_combined <- cowplot::plot_grid(p_left, p_right, nrow = 1,
                                  rel_widths = c(n_left, n_right + 6))

ggsave("figures/fig3e_signature_heatmap.pdf", p_combined,
       height = fig_h, width = fig_w)
cat(sprintf("Saved figures/fig3e_signature_heatmap.pdf\n"))

# Export
sig_export <- as.data.frame(sig_pct_mat[sig_present, , drop = FALSE])
sig_export$gene <- sig_present
sig_export$category <- sapply(sig_export$gene, function(g)
  names(sig_cats)[sapply(sig_cats, function(s) g %in% s)][1])
sig_export <- sig_export[, c("gene", "category", heatmap_ds_order)]
write.table(sig_export, "export/signature_percentile_ranks.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("Saved export/signature_percentile_ranks.txt\n")

################################################################################
# SECTION 11: Supplementary Table — comprehensive rank + shift table
################################################################################

cat("\nBuilding supplementary rank table...\n")

all_ds_supp <- datasets   # all 12 datasets

all_genes <- Reduce(union, lapply(all_ds_supp, names))
cat(sprintf("Supplementary table: %d genes (union) across %d datasets\n",
            length(all_genes), length(all_ds_supp)))

# Individual dataset ranks
master_ranks <- sapply(all_ds_supp, function(expr) {
  r   <- rank(-expr, ties.method = "average")
  out <- rep(NA_real_, length(all_genes))
  names(out) <- all_genes
  out[names(r)] <- r
  out
})

supp <- as.data.frame(master_ranks)
supp$gene <- all_genes

# Add delta and consistency for key group comparisons
# Re-derive from the comparison objects already computed
add_shifts <- function(supp, diff_obj, prefix) {
  d <- diff_obj[, c("gene", "delta", "consistency")]
  colnames(d)[2:3] <- paste0(prefix, c("_delta", "_consistency"))
  merge(supp, d, by = "gene", all.x = TRUE)
}

supp <- add_shifts(supp, diff_mouse_human,  "mouse_vs_human")
supp <- add_shifts(supp, diff_tumor,        "mouse_tumor_vs_human")
supp <- add_shifts(supp, diff_invitro,      "invitro_vs_human")
supp <- add_shifts(supp, diff_lcmv_human,   "lcmv_vs_human")
supp <- add_shifts(supp, diff_tc,           "transplant_vs_chronic")
supp <- add_shifts(supp, diff_yousif_human, "yousif_vs_human")

# Count datasets each gene is present in
supp$n_datasets <- rowSums(!is.na(master_ranks[rownames(master_ranks) %in% supp$gene |
                              all_genes %in% supp$gene, ]))
# Simpler approach since gene order may differ:
supp$n_datasets <- rowSums(!is.na(supp[, desired_order]))

# Column order: gene, individual dataset ranks, then shift columns
shift_cols <- grep("_delta|_consistency", colnames(supp), value = TRUE)
supp <- supp[, c("gene", desired_order, shift_cols, "n_datasets")]
supp <- supp[order(supp$mouse_vs_human_delta, na.last = TRUE), ]

write.table(supp, "export/supplementary_rank_table.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("Saved export/supplementary_rank_table.txt\n")

################################################################################
# SECTION 12: Park exhaustion signature GSEA — Fig 2e
################################################################################

#Park et al. small intestine TR-Tex and TRM vs Arm spleen circulating memory (Tmem + Teff); up genes only
#Status: Shared = up in both TR-Tex and TRM (tissue residency), TR_Tex = up in TR-Tex only (exhaustion beyond residency)
#TRM-only genes are not used
#the same 12 datasets as the Fig 2d correlation matrix, in the same row order
#each dataset is one population, so the ranking is expression level, not a fold change
#positive NES is signature genes toward the top of that dataset's expression ranking
#signature genes tend to be well expressed in any CD8 T cell, so NES can be positive everywhere; compare between datasets

#ranks of the 12 datasets from section 11 (rank 1 = highest, NA = not measured)
park_ranks <- master_ranks[, desired_order]

#genes measured in all 12 and expressed in human Tex
#expressed = in the top 10,000 of at least 3 of the 4 human tumors; a signature gene human Tex don't express says nothing about the human state
human_tumors <- c("Human HNSCC", "Human brain metastases", "Human kidney cancer", "Human bladder cancer")
human_expressed <- rowSums(park_ranks[, human_tumors] <= 10000, na.rm = TRUE)
table(human_expressed) #
park_genes <- rownames(park_ranks)[rowSums(!is.na(park_ranks)) == 12 & human_expressed >= 3]
length(park_genes) # 6680

#re-rank within park_genes so every dataset is ranked over the same genes; percentile, 100 = highest expression
park_pct <- apply(park_ranks[park_genes, ], 2, rank)
park_pct <- 100 - 100 * park_pct / length(park_genes)

#Park signatures, mouse to human with the same babelgene settings as build_mouse_to_human_map()
park_up <- read_excel("data/other_signatures/Park_supplement.xlsx", sheet = "UP_TRM_or_TR_TEX_vs_TCIRCM", skip = 1)
table(park_up$Status) #559 Shared, 204 TR_Tex, 614 TRM
park_orthologs <- orthologs(genes = unique(park_up$Gene), species = "mouse", human = FALSE,
                            min_support = 3, top = TRUE)
park_orthologs <- park_orthologs[!duplicated(park_orthologs$symbol), ] #a few mouse genes have tied top hits, keep the first
rownames(park_orthologs) <- park_orthologs$symbol
park_up$human <- park_orthologs[park_up$Gene, "human_symbol"]
table(is.na(park_up$human)) #108 not mapped

trtex_only_up <- unique(subset(park_up, Status == "TR_Tex")$human)
shared_up <- unique(subset(park_up, Status == "Shared")$human)
park_sets <- list("Park TR-Tex only" = intersect(trtex_only_up, park_genes),
                  "Park shared" = intersect(shared_up, park_genes))
length(park_sets[["Park TR-Tex only"]]) # 123
length(park_sets[["Park shared"]]) # 392

#stat = percentile - 50, so the most highly expressed genes are at the top
#padj is across the 2 Park signatures within a dataset
saadey_stats <- sort(park_pct[, "Human in vitro"] - 50, decreasing = TRUE)
set.seed(42)
saadey_gsea <- as.data.frame(fgsea(pathways = park_sets, stats = saadey_stats, minSize = 15, maxSize = 500))
saadey_gsea$dataset <- "Human in vitro"
saadey_gsea[, c("pathway", "NES", "padj")]

wu_stats <- sort(park_pct[, "Mouse in vitro"] - 50, decreasing = TRUE)
set.seed(42)
wu_gsea <- as.data.frame(fgsea(pathways = park_sets, stats = wu_stats, minSize = 15, maxSize = 500))
wu_gsea$dataset <- "Mouse in vitro"
wu_gsea[, c("pathway", "NES", "padj")]

yousif_stats <- sort(park_pct[, "Yousif (P14 Dysf D19)"] - 50, decreasing = TRUE)
set.seed(42)
yousif_gsea <- as.data.frame(fgsea(pathways = park_sets, stats = yousif_stats, minSize = 15, maxSize = 500))
yousif_gsea$dataset <- "Yousif (P14 Dysf D19)"
yousif_gsea[, c("pathway", "NES", "padj")]

hudson_stats <- sort(park_pct[, "LCMV"] - 50, decreasing = TRUE)
set.seed(42)
hudson_gsea <- as.data.frame(fgsea(pathways = park_sets, stats = hudson_stats, minSize = 15, maxSize = 500))
hudson_gsea$dataset <- "LCMV"
hudson_gsea[, c("pathway", "NES", "padj")]

miller_stats <- sort(park_pct[, "B16 melanoma"] - 50, decreasing = TRUE)
set.seed(42)
miller_gsea <- as.data.frame(fgsea(pathways = park_sets, stats = miller_stats, minSize = 15, maxSize = 500))
miller_gsea$dataset <- "B16 melanoma"
miller_gsea[, c("pathway", "NES", "padj")]

prok_stats <- sort(park_pct[, "TRAMPC1 prostate"] - 50, decreasing = TRUE)
set.seed(42)
prok_gsea <- as.data.frame(fgsea(pathways = park_sets, stats = prok_stats, minSize = 15, maxSize = 500))
prok_gsea$dataset <- "TRAMPC1 prostate"
prok_gsea[, c("pathway", "NES", "padj")]

philip_stats <- sort(park_pct[, "Autochthonous liver"] - 50, decreasing = TRUE)
set.seed(42)
philip_gsea <- as.data.frame(fgsea(pathways = park_sets, stats = philip_stats, minSize = 15, maxSize = 500))
philip_gsea$dataset <- "Autochthonous liver"
philip_gsea[, c("pathway", "NES", "padj")]

pauken_stats <- sort(park_pct[, "MC38 colon"] - 50, decreasing = TRUE)
set.seed(42)
pauken_gsea <- as.data.frame(fgsea(pathways = park_sets, stats = pauken_stats, minSize = 15, maxSize = 500))
pauken_gsea$dataset <- "MC38 colon"
pauken_gsea[, c("pathway", "NES", "padj")]

mccord_stats <- sort(park_pct[, "Human HNSCC"] - 50, decreasing = TRUE)
set.seed(42)
mccord_gsea <- as.data.frame(fgsea(pathways = park_sets, stats = mccord_stats, minSize = 15, maxSize = 500))
mccord_gsea$dataset <- "Human HNSCC"
mccord_gsea[, c("pathway", "NES", "padj")]

sudmeier_stats <- sort(park_pct[, "Human brain metastases"] - 50, decreasing = TRUE)
set.seed(42)
sudmeier_gsea <- as.data.frame(fgsea(pathways = park_sets, stats = sudmeier_stats, minSize = 15, maxSize = 500))
sudmeier_gsea$dataset <- "Human brain metastases"
sudmeier_gsea[, c("pathway", "NES", "padj")]

jansen_kidney_stats <- sort(park_pct[, "Human kidney cancer"] - 50, decreasing = TRUE)
set.seed(42)
jansen_kidney_gsea <- as.data.frame(fgsea(pathways = park_sets, stats = jansen_kidney_stats, minSize = 15, maxSize = 500))
jansen_kidney_gsea$dataset <- "Human kidney cancer"
jansen_kidney_gsea[, c("pathway", "NES", "padj")]

jansen_bladder_stats <- sort(park_pct[, "Human bladder cancer"] - 50, decreasing = TRUE)
set.seed(42)
jansen_bladder_gsea <- as.data.frame(fgsea(pathways = park_sets, stats = jansen_bladder_stats, minSize = 15, maxSize = 500))
jansen_bladder_gsea$dataset <- "Human bladder cancer"
jansen_bladder_gsea[, c("pathway", "NES", "padj")]

park_gsea <- rbind(saadey_gsea, wu_gsea, yousif_gsea, hudson_gsea, miller_gsea, prok_gsea, philip_gsea,
                   pauken_gsea, mccord_gsea, sudmeier_gsea, jansen_kidney_gsea, jansen_bladder_gsea)
dim(park_gsea)[1] #24, 12 datasets x 2 signatures

#leadingEdge is a list, flatten it for write.table
for(i in 1:dim(park_gsea)[1]) {
  park_gsea$leadingEdge[i] <- paste(park_gsea$leadingEdge[[i]], collapse = ", ")
}
park_gsea$leadingEdge <- unlist(park_gsea$leadingEdge)
write.table(park_gsea[, c("dataset", "pathway", "NES", "pval", "padj", "size", "leadingEdge")],
            file = "export/park_signature_gsea.txt", sep = "\t", quote = FALSE, row.names = FALSE)

#NES heatmap, vertical to sit beside Fig 2d; * padj < 0.05, ** < 0.01, *** < 0.001
for_park_plot <- park_gsea[, c("dataset", "pathway", "NES", "padj")]
for_park_plot$stars <- rep("", dim(for_park_plot)[1])
for_park_plot[for_park_plot$padj < 0.05, "stars"] <- "*"
for_park_plot[for_park_plot$padj < 0.01, "stars"] <- "**"
for_park_plot[for_park_plot$padj < 0.001, "stars"] <- "***"

#top to bottom: Fig 2d row order
for_park_plot$dataset <- factor(for_park_plot$dataset, levels = rev(desired_order))
for_park_plot$pathway <- factor(for_park_plot$pathway, levels = c("Park TR-Tex only", "Park shared"))

#labels as in Fig 2d
park_dataset_labels <- c("Human in vitro" = "Human *in vitro*",
                         "Mouse in vitro" = "Mouse *in vitro*", "Yousif (P14 Dysf D19)" = "Mouse *in vitro* (+TGFβ)",
                         "LCMV" = "LCMV clone 13", "B16 melanoma" = "B16 melanoma", "TRAMPC1 prostate" = "TRAMPC1 prostate",
                         "Autochthonous liver" = "Autochthonous liver", "MC38 colon" = "MC38 colon",
                         "Human HNSCC" = "Human HNSCC", "Human brain metastases" = "Human brain metastases",
                         "Human kidney cancer" = "Human kidney cancer", "Human bladder cancer" = "Human bladder cancer")

#Fig 2d tiles are 0.25 in (18 pt) on the figure artboard, so the panel is fixed at 2 x 0.25 by 12 x 0.25 in
#placed at 100% in Illustrator, the rows line up with the heatmap
#7 pt labels, 6 pt numbers
park_nes_plot <- ggplot(for_park_plot, aes(x = pathway, y = dataset, fill = NES)) +
  geom_tile(color = "black") +
  geom_text(aes(label = paste0(sprintf("%.2f", NES), "\n", stars)), size = 6 / .pt, lineheight = 0.8) +
  scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick3", midpoint = 0) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(labels = park_dataset_labels, expand = c(0, 0)) +
  theme_cowplot() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
        axis.text.y = element_markdown(size = 7),
        axis.line = element_blank(),
        legend.title = element_text(size = 7),
        legend.text = element_text(size = 7)) +
  labs(x = "", y = "") +
  plot_layout(widths = unit(0.5, "in"), heights = unit(3, "in"))
park_nes_plot
ggsave("figures/fig2e_park_nes.pdf", plot = park_nes_plot, height = 4.5, width = 3.5)

#copy for figure assembly: no row labels and no legend
park_nes_plot_no_labels <- park_nes_plot & theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
                                                 legend.position = "none")
park_nes_plot_no_labels
ggsave("figures/fig2e_park_nes_no_labels.pdf", plot = park_nes_plot_no_labels, height = 4.5, width = 2)

################################################################################
# SECTION 13: Session info
################################################################################

cat("\n=== Session Info ===\n")
sessionInfo()
