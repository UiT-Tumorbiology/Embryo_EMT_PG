# Tabula Sapiens v2: independent PG and GAG clustering
# Figures S2A-F and S3A-L. Run 1a, 1b and 1c first.
# HPA cluster assignments are reference annotations, not clustering inputs.
# PG: 3 gene clusters; GAG: 5 gene clusters; both: 4 cell-type clusters.

library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(ggplot2)
library(grid)

# 1. Input ---------------------------------------------------------------------
gene_file <- "Proteoglycans_GAGs_List.xlsx"
input_dir <- "TS_v2_Pseudobulk"
results_dir <- "Adult_Clustering_Results"
alias_file <- "TS_v2_HPA_CellType_Aliases.csv" # optional curated PG crosswalk
cpm_file <- file.path(input_dir, "TS_v2_Broad_CellType_CPM.qs2")

if (file.exists(cpm_file)) {
  cpm <- as.matrix(qs2::qs_read(cpm_file))
} else {
  cpm <- read.csv(file.path(input_dir, "TS_v2_Broad_CellType_CPM.csv"), check.names = FALSE) %>%
    tibble::column_to_rownames("Gene_ID") %>% as.matrix()
}
meta <- read.csv(file.path(input_dir, "TS_v2_Broad_CellType_Metadata.csv"), check.names = FALSE)
if (!"Germ_Layer" %in% names(meta)) meta$Germ_Layer <- meta$Germ_Layer_Broad
stopifnot(!anyDuplicated(meta$Broad_Cell_Type), all(colnames(cpm) %in% meta$Broad_Cell_Type),
          !anyDuplicated(rownames(cpm)), !anyDuplicated(colnames(cpm)), all(is.finite(cpm)), all(cpm >= 0))
meta <- meta[match(colnames(cpm), meta$Broad_Cell_Type), , drop = FALSE]
meta$Germ_Layer <- trimws(as.character(meta$Germ_Layer))
meta$Germ_Layer[is.na(meta$Germ_Layer) | !nzchar(meta$Germ_Layer)] <- "Unassigned"

# Retain the corrected origins for the four verified broad cell-type labels.
corrections <- c("Glandular and luminal cells" = "Varies", "Salivary duct cells" = "Ectoderm",
                 "Serous glandular cells" = "Varies", "Ionocytes" = "Varies")
i <- match(names(corrections), meta$Broad_Cell_Type)
stopifnot(!anyNA(i))
meta$Germ_Layer[i] <- unname(corrections)

pg <- as.data.frame(readxl::read_xlsx(gene_file, sheet = "Proteoglycans"))
gag <- as.data.frame(readxl::read_xlsx(gene_file, sheet = "GAG"))
pg$Gene <- trimws(as.character(pg$Gene))
gag$Gene <- trimws(as.character(gag$Gene))
emt_tf <- c("SNAI1", "SNAI2", "ZEB1", "ZEB2", "TWIST1", "TWIST2")
targets <- unique(c(pg$Gene, gag$Gene, emt_tf))

# Map Ensembl IDs; sum features with the same symbol at CPM scale.
ens <- sub("\\..*$", "", rownames(cpm))
is_ens <- grepl("^ENSG[0-9]+$", ens)
symbol <- rownames(cpm)
if (any(is_ens)) {
  mapped <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = unique(ens[is_ens]),
                                  keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
  symbol[is_ens] <- unname(mapped[ens[is_ens]])
}
idx <- which(!is.na(symbol) & symbol %in% targets)
cpm_target <- rowsum(cpm[idx, , drop = FALSE], group = symbol[idx], reorder = FALSE)
log_target <- log2(1 + cpm_target)

cluster_levels <- paste0("Cluster ", 1:4)
cluster_colors <- setNames(c("#1F4E8C", "#F22233", "#39B54A", "#E69F00"), cluster_levels)
origin_cols <- c(Ectoderm = "#66C2A5", Endoderm = "#1F78B4", Mesoderm = "#F22233",
                 Trophoblast = "purple3", Varies = "orange3", Unassigned = "grey70")
key <- function(x) tolower(trimws(as.character(x)))
legend_style <- list(title_gp = gpar(fontsize = 8, fontface = "bold"), labels_gp = gpar(fontsize = 8))

# 2. Independent PG/GAG analyses ------------------------------------------------
run_clustering <- function(genes, group, n_gene_clusters) {
  is_pg <- group == "PG"
  output_dir <- file.path(results_dir, paste0("TS_v2_", group))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Retain the original curated gene order; exclude invariant profiles from clustering.
  genes$Gene <- trimws(as.character(genes$Gene))
  genes <- genes[!is.na(genes$Gene) & nzchar(genes$Gene) & !duplicated(genes$Gene), , drop = FALSE]
  expr <- log_target[intersect(genes$Gene, rownames(log_target)), , drop = FALSE]
  keep_rows <- apply(expr, 1, sd) > 0
  keep_cols <- apply(expr, 2, sd) > 0
  expr <- expr[keep_rows, keep_cols, drop = FALSE]
  local_meta <- meta[match(colnames(expr), meta$Broad_Cell_Type), , drop = FALSE]
  write.csv(data.frame(Gene = genes$Gene, Available = genes$Gene %in% rownames(log_target),
                       Clustered = genes$Gene %in% rownames(expr)),
            file.path(output_dir, "Gene_Availability.csv"), row.names = FALSE)

  # Internal cluster validation: preserve original clValid method and range.
  for (axis in c("CellType", "Genes")) {
    x <- if (axis == "CellType") t(expr) else expr
    cv <- clValid::clValid(x, clMethods = "hierarchical", nClust = 2:10,
                          validation = "internal", method = "ward", metric = "correlation")
    stem <- file.path(output_dir, paste0("TS_v2_Cluster_Validation_", axis))
    pdf(paste0(stem, ".pdf"), width = 4.5, height = 3)
    plot(cv, legend = FALSE)
    dev.off()
    write.csv(as.data.frame(clValid::measures(cv)), paste0(stem, ".csv"))
  }

  row_hc <- hclust(as.dist(1 - cor(t(expr), method = "pearson")), method = "ward.D2")
  col_hc <- hclust(as.dist(1 - cor(expr, method = "pearson")), method = "ward.D2")
  row_dend <- dendsort::dendsort(as.dendrogram(row_hc), isRevers = TRUE, type = "average")
  col_dend <- dendsort::dendsort(as.dendrogram(col_hc), type = "average")
  q <- unique(as.numeric(quantile(expr, probs = seq(0, 1, length.out = 11))))
  heat_fun <- circlize::colorRamp2(q, colorRampPalette(rev(RColorBrewer::brewer.pal(9, "RdYlBu")))(length(q)))

  # Reference clusters from the independently generated HPA workbooks.
  hpa_path <- file.path(results_dir, paste0("HPA_", group), paste0("HPA_", group, "_Cluster_Assignments.xlsx"))
  hpa_cells <- readxl::read_xlsx(hpa_path, sheet = paste(group, "Cells"))
  hpa_genes <- readxl::read_xlsx(hpa_path, sheet = paste(group, "Genes"))

  map <- data.frame(Broad_Cell_Type = colnames(expr))
  cell_idx <- match(key(map$Broad_Cell_Type), key(hpa_cells$Broad_Cell_Type))
  map$HPA_Cell_Type <- hpa_cells$Broad_Cell_Type[cell_idx]
  map$Mapping_Method <- ifelse(is.na(cell_idx), "Unmatched", "Exact name")
  if (is_pg && file.exists(alias_file)) {
    aliases <- read.csv(alias_file, stringsAsFactors = FALSE)
    stopifnot(!anyDuplicated(aliases$Broad_Cell_Type),
              all(aliases$Broad_Cell_Type %in% map$Broad_Cell_Type),
              all(aliases$HPA_Cell_Type %in% hpa_cells$Broad_Cell_Type))
    j <- match(aliases$Broad_Cell_Type, map$Broad_Cell_Type)
    map$HPA_Cell_Type[j] <- aliases$HPA_Cell_Type
    map$Mapping_Method[j] <- "Curated alias"
  }
  map$HPA_Cluster <- hpa_cells$Cluster[match(map$HPA_Cell_Type, hpa_cells$Broad_Cell_Type)]
  missing_label <- if (is_pg) "Unmatched" else "Not found"
  map$HPA_Cluster[is.na(map$HPA_Cluster)] <- missing_label
  gene_idx <- if (is_pg) match(rownames(expr), hpa_genes$Gene) else match(key(rownames(expr)), key(hpa_genes$Gene))
  hpa_gene_cluster <- hpa_genes$Cluster[gene_idx]
  hpa_gene_cluster[is.na(hpa_gene_cluster)] <- missing_label

  # Heatmap annotations: keep original PG and GAG colours and ordering.
  tf_vals <- matrix(NA_real_, nrow = length(emt_tf), ncol = ncol(expr),
                    dimnames = list(emt_tf, colnames(expr)))
  present_tf <- intersect(emt_tf, rownames(log_target))
  tf_vals[present_tf, ] <- log_target[present_tf, colnames(expr), drop = FALSE]
  ann1 <- as.data.frame(t(tf_vals))
  hpa_label <- if (is_pg) "HPA Cluster" else "HPA Cell Cluster"
  hpa_colors <- c(cluster_colors, setNames("grey80", missing_label))
  anno <- c(setNames(list(map$HPA_Cluster), hpa_label), as.list(ann1[emt_tf]),
            list("Germ Layer" = local_meta$Germ_Layer))
  anno_cols <- c(setNames(list(hpa_colors), hpa_label),
                 setNames(rep(list(heat_fun), 6), emt_tf), list("Germ Layer" = origin_cols))
  ha <- do.call(HeatmapAnnotation, c(anno, list(
    col = anno_cols, simple_anno_size = unit(0.50, "cm"), annotation_name_side = "right",
    border = TRUE, annotation_name_gp = gpar(fontsize = 8, fontface = "bold"),
    show_legend = setNames(c(TRUE, rep(FALSE, 6), TRUE), names(anno)),
    annotation_legend_param = setNames(rep(list(legend_style), 8), names(anno))
  )))

  gene_ann <- genes[match(rownames(expr), genes$Gene), , drop = FALSE]
  gene_colors <- c(c("Cluster A" = "#1F4E8C", "Cluster B" = "#F22233", "Cluster C" = "#39B54A",
                     "Cluster D" = "#E69F00", "Cluster E" = "#984EA3")[sort(unique(hpa_genes$Cluster))],
                   setNames("grey80", missing_label))
  if (is_pg) {
    chain <- trimws(as.character(gene_ann$Chain))
    chain[is.na(chain) | !nzchar(chain)] <- "NA"
    row_anno <- list("GAG Chain" = chain, "HPA Gene Cluster" = factor(hpa_gene_cluster, levels = names(gene_colors)))
    group_cols <- c(CS = "orange3", KS = "#F22233", "CS/DS" = "#1F78B4",
                    "CS/KS" = "purple3", "CS/HS" = "#66C2A5", "NA" = "grey70")
  } else {
    module <- toupper(trimws(as.character(gene_ann$Module)))
    module[module == "LINKER"] <- "Linker"
    module[is.na(module) | !nzchar(module)] <- "NA"
    row_anno <- list(Groups = module, "HPA Gene Cluster" = hpa_gene_cluster)
    group_cols <- c(Linker = "sienna1", "CS/DS" = "#1F78B4", HS = "red", "NA" = "grey70")
  }
  extra <- setdiff(unique(row_anno[[1]]), names(group_cols))
  if (length(extra)) group_cols <- c(group_cols, setNames(rep("grey50", length(extra)), extra))
  row_cols <- setNames(list(group_cols, gene_colors), names(row_anno))
  row_legends <- setNames(rep(list(legend_style), 2), names(row_anno))
  if (!is_pg) row_legends$Groups <- list(title = "Biosynthetic Groups")
  row_ha <- do.call(rowAnnotation, c(row_anno, list(col = row_cols,
    simple_anno_size = unit(0.50, "cm"), border = TRUE,
    annotation_name_gp = gpar(fontsize = 8, fontface = "bold"),
    annotation_legend_param = row_legends)))

  # Preserve the original dendrogram reordering: PG = TRUE; GAG = FALSE.
  ht <- Heatmap(expr, col = heat_fun, cluster_columns = col_dend, cluster_rows = row_dend,
    name = if (is_pg) "Expression Values" else "log2(1+CPM)", show_heatmap_legend = TRUE,
    top_annotation = ha, right_annotation = row_ha, show_column_names = FALSE, show_row_names = TRUE,
    row_title_gp = gpar(fontsize = 8), column_title_gp = gpar(fontsize = 8),
    height = unit(13, "cm"), width = unit(13, "cm"), column_dend_reorder = is_pg, row_dend_reorder = is_pg,
    show_row_dend = TRUE, border = TRUE, column_dend_height = unit(2, "cm"), column_names_rot = 90,
    row_names_gp = gpar(fontsize = 9), column_names_gp = gpar(fontsize = 8),
    heatmap_legend_param = list(title = "Log2(1+CPM)", legend_height = unit(3, "cm"),
                              title_gp = gpar(fontsize = 9, fontface = "bold"), labels_gp = gpar(fontsize = 8)),
    row_split = n_gene_clusters, column_split = 4, row_title = LETTERS[seq_len(n_gene_clusters)],
    column_title = as.character(1:4), column_gap = unit(3, "mm"), row_gap = unit(3, "mm"))
  heatmap_file <- if (is_pg) "TS_v2_Proteoglycan_Heatmap.pdf" else "TS_v2_GAG_Heatmap.pdf"
  pdf(file.path(output_dir, heatmap_file), width = 20, height = 18)
  ht_drawn <- draw(ht, merge_legend = FALSE, padding = unit(c(2, 2, 2, 2), "mm"))
  dev.off()

  # Cluster assignments from the displayed heatmap slices.
  cols <- lapply(column_order(ht_drawn), function(i) colnames(expr)[i])
  rows <- lapply(row_order(ht_drawn), function(i) rownames(expr)[i])
  col_assign <- setNames(rep(cluster_levels, lengths(cols)), unlist(cols, use.names = FALSE))
  row_assign <- setNames(rep(paste0("Cluster ", LETTERS[seq_along(rows)]), lengths(rows)), unlist(rows, use.names = FALSE))
  immune_cells <- c("B-cells", "dendritic cells", "granulocytes", "Langerhans cells", "Macrophages",
                    "Mast cells", "Microglial cells", "monocytes", "NK-cells", "Other lymphoid cells",
                    "Other myeloid cells", "Plasma cells", "T-cells")
  cluster_df <- local_meta %>% select(Broad_Cell_Type, Germ_Layer) %>%
    mutate(Cluster = unname(col_assign[Broad_Cell_Type]),
           Immune_Status = ifelse(Broad_Cell_Type %in% immune_cells, "Immune", "Non-immune")) %>%
    left_join(map, by = "Broad_Cell_Type") %>% arrange(Cluster, Broad_Cell_Type)
  gene_cluster_df <- data.frame(Gene = rownames(expr), Cluster = unname(row_assign[rownames(expr)]),
                                HPA_Gene_Cluster = hpa_gene_cluster)
  if (!is_pg) {
    names(gene_cluster_df)[3] <- "HPA_Cluster"
    gene_cluster_df$Module <- module
    gene_cluster_df$Subgroup <- as.character(gene_ann$Subgroup)
  }
  gene_cluster_df <- arrange(gene_cluster_df, Cluster, Gene)
  sheets <- setNames(list(cluster_df, gene_cluster_df), paste(group, c("Cells", "Genes")))
  if (!is_pg) {
    comparison <- full_join(
      transmute(hpa_cells, Match_ID = key(Broad_Cell_Type), HPA_Cell_Type = Broad_Cell_Type, HPA_Cluster = Cluster),
      transmute(cluster_df, Match_ID = key(Broad_Cell_Type), TS_v2_Cell_Type = Broad_Cell_Type, TS_v2_Cluster = Cluster),
      by = "Match_ID") %>% arrange(Match_ID) %>% select(-Match_ID) %>%
      mutate(across(everything(), ~ replace_na(as.character(.x), "Not found")))
    sheets[["Cell Type Comparison"]] <- comparison
    write.csv(comparison, file.path(output_dir, "HPA_TS_v2_GAG_CellType_Comparison.csv"), row.names = FALSE)
  }
  writexl::write_xlsx(sheets, file.path(output_dir, paste0("TS_v2_", group, "_Cluster_Assignments.xlsx")))
  write.csv(map, file.path(output_dir, "CellType_HPA_Mapping.csv"), row.names = FALSE)

  # Raw CPM for Supplementary Table S1, retaining unavailable genes as NA.
  raw_cpm <- matrix(NA_real_, nrow = nrow(genes), ncol = ncol(cpm_target),
                    dimnames = list(genes$Gene, colnames(cpm_target)))
  present <- intersect(genes$Gene, rownames(cpm_target))
  raw_cpm[present, ] <- cpm_target[present, , drop = FALSE]
  write.csv(data.frame(Gene = genes$Gene, Cluster = unname(row_assign[genes$Gene]), raw_cpm, check.names = FALSE),
            file.path(output_dir, paste0("TS_v2_", group, "_Raw_CPM.csv")), row.names = FALSE, na = "")
  qs2::qs_save(expr, file.path(output_dir, paste0("TS_v2_", group, "_Heatmap_Log2_1pCPM.qs2")))
  qs2::qs_save(tf_vals, file.path(output_dir, "TS_v2_EMT_TF_Log2_1pCPM.qs2"))

  # HPA–TS correspondence: counts for each independently derived cluster.
  matched <- filter(cluster_df, HPA_Cluster %in% cluster_levels)
  cell_tab <- table(HPA = factor(matched$HPA_Cluster, levels = cluster_levels),
                    TS_v2 = factor(matched$Cluster, levels = cluster_levels))
  write.csv(as.data.frame.matrix(cell_tab), file.path(output_dir, "HPA_vs_TS_Cluster_Counts.csv"))
  hpa_gene <- setNames(hpa_genes$Cluster, hpa_genes$Gene)
  common <- intersect(names(hpa_gene), names(row_assign))
  gene_tab <- table(HPA = factor(hpa_gene[common], levels = unique(sort(hpa_gene))),
                    TS_v2 = factor(row_assign[common], levels = unique(sort(row_assign))))
  write.csv(as.data.frame.matrix(gene_tab), file.path(output_dir, "HPA_TS_Gene_Cluster_Contingency.csv"))
  total <- as.numeric(table(factor(hpa_gene, levels = rownames(gene_tab))))
  best <- apply(gene_tab, 1, max)
  write.csv(data.frame(HPA_Cluster = rownames(gene_tab),
    Best_TS_Cluster = apply(gene_tab, 1, function(x) if (sum(x)) paste(colnames(gene_tab)[x == max(x)], collapse = "; ") else NA_character_),
    HPA_Total = total, Shared_Genes = rowSums(gene_tab), Shared_In_Best_Cluster = best,
    Percent_of_HPA = 100 * best / total, Percent_of_Shared = 100 * best / rowSums(gene_tab)),
    file.path(output_dir, "HPA_TS_Gene_Cluster_Concordance.csv"), row.names = FALSE)

  # Immune distribution and dominant-cluster overlap using exact shared cell names.
  immune_summary <- function(d) d %>% group_by(Cluster) %>%
    summarise(Total = n(), Immune = sum(Immune_Status == "Immune"), .groups = "drop")
  hpa_immune <- immune_summary(hpa_cells)
  ts_immune <- immune_summary(cluster_df)
  write.csv(bind_rows(mutate(hpa_immune, Dataset = "HPA"), mutate(ts_immune, Dataset = "TS v2")),
            file.path(output_dir, "Immune_Cluster_Comparison.csv"), row.names = FALSE)
  overlap <- inner_join(select(hpa_cells, Broad_Cell_Type, Cluster, Immune_Status),
                        select(cluster_df, Broad_Cell_Type, Cluster, Immune_Status),
                        by = "Broad_Cell_Type", suffix = c("_HPA", "_TS"))
  hpa_dom <- hpa_immune$Cluster[hpa_immune$Immune == max(hpa_immune$Immune)]
  ts_dom <- ts_immune$Cluster[ts_immune$Immune == max(ts_immune$Immune)]
  if (length(hpa_dom) == 1L && length(ts_dom) == 1L) {
    overlap <- mutate(overlap, In_HPA_Dominant = Cluster_HPA == hpa_dom,
                      In_TS_Dominant = Cluster_TS == ts_dom)
    # Descriptive overlap: the Fisher p-value is exploratory (post-clustering selection).
    summarize_overlap <- function(d, scope) {
      a <- d$In_HPA_Dominant; b <- d$In_TS_Dominant
      t <- table(factor(a, levels = c(FALSE, TRUE)), factor(b, levels = c(FALSE, TRUE)))
      p <- if (all(rowSums(t) > 0) && all(colSums(t) > 0)) fisher.test(t, alternative = "greater")$p.value else NA_real_
      data.frame(Scope = scope, HPA_Cluster = hpa_dom, TS_v2_Cluster = ts_dom,
        Shared_Universe = nrow(d), HPA_In_Cluster = sum(a), TS_v2_In_Cluster = sum(b),
        Shared_In_Both = sum(a & b), HPA_Only = sum(a & !b), TS_v2_Only = sum(!a & b),
        Neither = sum(!a & !b), Jaccard = if (any(a | b)) sum(a & b)/sum(a | b) else NA_real_,
        Exploratory_Fisher_P = p)
    }
    write.csv(bind_rows(summarize_overlap(overlap, "All shared cell types"),
      summarize_overlap(filter(overlap, Immune_Status_HPA == "Immune", Immune_Status_TS == "Immune"),
                        "Shared immune cell types")),
      file.path(output_dir, "Cluster_Overlap_Statistics.csv"), row.names = FALSE)
  }
  write.csv(overlap, file.path(output_dir, "Shared_CellType_Overlap.csv"), row.names = FALSE)

  # Germ layer vs cluster: Fisher's exact test (only assigned germ layers).
  cluster_test <- filter(cluster_df, Germ_Layer %in% c("Endoderm", "Mesoderm", "Ectoderm")) %>%
    mutate(Cluster = factor(Cluster, levels = cluster_levels),
           Germ_Layer = factor(Germ_Layer, levels = c("Endoderm", "Mesoderm", "Ectoderm")))
  tab <- table(cluster_test$Germ_Layer, cluster_test$Cluster)
  stopifnot(sum(tab) == 85L)
  fish <- fisher.test(tab[rowSums(tab) > 0, colSums(tab) > 0, drop = FALSE], workspace = 2e8)
  write.csv(as.data.frame.matrix(tab), file.path(output_dir, "Cluster_GermLayer_Counts.csv"))
  writeLines(capture.output(fish), file.path(output_dir, "Fisher_GermLayer_Association.txt"))
  p_tile <- ggplot(setNames(as.data.frame(tab), c("Germ_Layer", "Cluster", "N")),
                   aes(Cluster, Germ_Layer, fill = N)) +
    geom_tile(color = "white", linewidth = 1) + geom_text(aes(label = N), size = 5) +
    scale_fill_distiller(palette = "RdYlBu", direction = -1) +
    labs(x = NULL, y = NULL, fill = "Cell types",
         title = paste0("Germ layer × ", group, " cluster (Fisher p = ", signif(fish$p.value, 3), ")")) +
    theme_minimal(base_size = 11) + theme(panel.grid = element_blank(), axis.text = element_text(color = "black"))
  if (is_pg) p_tile <- p_tile + scale_x_discrete(position = "top", drop = FALSE)
  ggsave(file.path(output_dir, "TS_v2_GermLayer_Cluster_Tile.pdf"), p_tile,
         width = if (is_pg) 6 else 7, height = 4.5)

  # EMT TF expression: retain pairwise pooled-SD t-tests and BH adjustment.
  tf_long <- as.data.frame(t(tf_vals)) %>% tibble::rownames_to_column("Broad_Cell_Type") %>%
    left_join(select(cluster_df, Broad_Cell_Type, Cluster), by = "Broad_Cell_Type") %>%
    pivot_longer(all_of(emt_tf), names_to = "Gene", values_to = "Expression") %>% filter(is.finite(Expression)) %>%
    mutate(Cluster = factor(Cluster, levels = cluster_levels),
           Gene = factor(Gene, levels = c("SNAI1", "SNAI2", "TWIST1", "TWIST2", "ZEB1", "ZEB2")))
  pw <- tf_long %>% group_by(Gene) %>% rstatix::pairwise_t_test(Expression ~ Cluster, p.adjust.method = "BH", pool.sd = TRUE) %>%
    rstatix::add_significance("p.adj")
  write.csv(pw, file.path(output_dir, "TS_v2_EMT_TF_Pairwise_Statistics.csv"), row.names = FALSE)
  pw_sig <- pw %>% filter(!is.na(p.adj) & p.adj < 0.05) %>%
    left_join(tf_long %>% group_by(Gene) %>% summarise(ymax = max(Expression), yrange = diff(range(Expression)), .groups = "drop"), by = "Gene") %>%
    group_by(Gene) %>% arrange(p.adj, .by_group = TRUE) %>%
    mutate(y.position = ymax + row_number() * 0.14 * pmax(yrange, 1)) %>% ungroup()
  p_tf <- ggplot(tf_long, aes(Cluster, Expression, fill = Cluster)) +
    geom_boxplot(width = 0.70, linewidth = 0.85, color = "black", outlier.shape = NA) +
    scale_fill_manual(values = cluster_colors) + facet_wrap(~Gene, nrow = 2, ncol = 3, scales = "free_y") +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.1))) + labs(x = NULL, y = "log2(1+CPM)") +
    theme_classic(base_size = 11) + theme(legend.position = "none", strip.background = element_blank(),
    strip.text = element_text(size = 12, face = "bold"), axis.line = element_line(color = "black", linewidth = 1),
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"), panel.spacing = unit(0.18, "cm"))
  if (nrow(pw_sig)) p_tf <- p_tf + ggpubr::stat_pvalue_manual(pw_sig, label = "p.adj.signif",
    xmin = "group1", xmax = "group2", y.position = "y.position", tip.length = 0.025,
    bracket.size = 0.5, size = 4.5, hide.ns = TRUE, inherit.aes = FALSE)
  ggsave(file.path(output_dir, "TS_v2_EMT_TF_Boxplots.pdf"), p_tf,
         width = if (is_pg) 12 else 9, height = if (is_pg) 8 else 7,
         device = if (!is_pg && capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf)
}

run_clustering(pg, "PG", 3L)
run_clustering(gag, "GAG", 5L)
writeLines(capture.output(sessionInfo()), file.path(results_dir, "TS_v2_SessionInfo.txt"))
