# HPA proteoglycan core protein clustering — Figure 1A-C and Figure S1A-F
# HPA v23 nTPM; Pearson distance, Ward.D2; labels follow displayed heatmap order.
# Run from the directory containing the curated gene list and annotated HPA CSV.
# Output cluster assignments are used by 1d_TSv2_Clustering_and_Validation.R.

library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(ggplot2)
library(grid)

# 1. Input and expression matrix ------------------------------------------------
gene_file <- "Proteoglycans_GAGs_List.xlsx"
hpa_file <- "rna_single_cell_type_germ_layer.csv"
output_dir <- file.path("Adult_Clustering_Results", "HPA_PG")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

genes <- as.data.frame(readxl::read_xlsx(gene_file, sheet = "Proteoglycans"))
stopifnot(all(c("Gene", "Chain") %in% names(genes)))
emt_tf <- c("SNAI1", "SNAI2", "ZEB1", "ZEB2", "TWIST1", "TWIST2")
n_gene_clusters <- 3L
cluster_levels <- paste0("Cluster ", 1:4)
cluster_colors <- setNames(c("#1F4E8C", "#F22233", "#39B54A", "#E69F00"), cluster_levels)

raw <- data.table::fread(hpa_file, select = c("Gene name", "Cell type", "nTPM", "origin"))
meta <- raw %>% distinct(`Cell type`, origin) %>%
  rename(Broad_Cell_Type = `Cell type`, Germ_Layer = origin) %>% as.data.frame()

# Correct the HPA annotations without altering expression or cell membership.
corrections <- c("Glandular and luminal cells" = "Varies", "Salivary duct cells" = "Ectoderm",
                 "Serous glandular cells" = "Varies", "Ionocytes" = "Varies")
i <- match(tolower(names(corrections)), tolower(trimws(meta$Broad_Cell_Type)))
stopifnot(!anyNA(i), !anyDuplicated(meta$Broad_Cell_Type))
meta$Germ_Layer <- trimws(as.character(meta$Germ_Layer))
meta$Germ_Layer[i] <- unname(corrections)
meta$Germ_Layer[is.na(meta$Germ_Layer) | !nzchar(meta$Germ_Layer)] <- "Unassigned"
write.csv(meta, file.path(output_dir, "Corrected_CellType_Metadata.csv"), row.names = FALSE)

# Preserve the original matrix ordering before hierarchical clustering.
long <- raw %>% filter(`Gene name` %in% c(genes$Gene, emt_tf)) %>%
  select(`Gene name`, `Cell type`, nTPM) %>% arrange(`Cell type`, `Gene name`)
stopifnot(!anyDuplicated(as.data.frame(long)[c("Gene name", "Cell type")]),
          all(is.finite(long$nTPM)), all(long$nTPM >= 0), !anyDuplicated(genes$Gene))
wide <- long %>% pivot_wider(names_from = `Cell type`, values_from = nTPM) %>%
  as.data.frame() %>% tibble::column_to_rownames("Gene name")
ntpm <- as.matrix(wide[, meta$Broad_Cell_Type, drop = FALSE])
log_target <- log2(1 + ntpm)
expr <- log_target[rownames(log_target) %in% genes$Gene, , drop = FALSE]
stopifnot(nrow(expr) == 42L, ncol(expr) == 81L, all(emt_tf %in% rownames(log_target)),
          all(is.finite(log_target)), all(apply(expr, 1, sd) > 0), all(apply(expr, 2, sd) > 0))

# 2. Internal validation and hierarchical clustering -----------------------------
for (axis in c("CellType", "Genes")) {
  x <- if (axis == "CellType") t(expr) else expr
  cv <- clValid::clValid(x, clMethods = "hierarchical", nClust = 2:10,
                        validation = "internal", method = "ward", metric = "correlation")
  pdf(file.path(output_dir, paste0("HPA_Cluster_Validation_", axis, ".pdf")), width = 4.5, height = 3)
  plot(cv, legend = FALSE)
  dev.off()
  write.csv(as.data.frame(clValid::measures(cv)),
            file.path(output_dir, paste0("HPA_Cluster_Validation_", axis, ".csv")))
}

row_hc <- hclust(as.dist(1 - cor(t(expr), method = "pearson")), method = "ward.D2")
col_hc <- hclust(as.dist(1 - cor(expr, method = "pearson")), method = "ward.D2")
row_dend <- dendsort::dendsort(as.dendrogram(row_hc), isRevers = TRUE, type = "average")
col_dend <- dendsort::dendsort(as.dendrogram(col_hc), type = "average")
q <- unique(as.numeric(quantile(expr, probs = seq(0, 1, length.out = 11))))
heat_fun <- circlize::colorRamp2(q, colorRampPalette(rev(RColorBrewer::brewer.pal(9, "RdYlBu")))(length(q)))

# 3. Heatmap annotations ---------------------------------------------------------
tf_vals <- log_target[emt_tf, colnames(expr), drop = FALSE]
ann1 <- as.data.frame(t(tf_vals))
origin_cols <- c(Ectoderm = "#66C2A5", Endoderm = "#1F78B4", Mesoderm = "#F22233",
                 Trophoblast = "purple3", Varies = "orange3", Unassigned = "grey70")
ha <- HeatmapAnnotation(
  SNAI1 = ann1$SNAI1, SNAI2 = ann1$SNAI2, ZEB1 = ann1$ZEB1, ZEB2 = ann1$ZEB2,
  TWIST1 = ann1$TWIST1, TWIST2 = ann1$TWIST2, "Germ Layer" = meta$Germ_Layer,
  col = c(setNames(rep(list(heat_fun), 6), emt_tf), list("Germ Layer" = origin_cols)),
  simple_anno_size = unit(0.50, "cm"), annotation_name_side = "right", border = TRUE,
  annotation_name_gp = gpar(fontsize = 8, fontface = "bold"),
  show_legend = c(setNames(rep(FALSE, 6), emt_tf), "Germ Layer" = TRUE),
  annotation_legend_param = setNames(rep(list(list(
    title_gp = gpar(fontsize = 8, fontface = "bold"), labels_gp = gpar(fontsize = 8))), 7),
    c(emt_tf, "Germ Layer"))
)
gene_ann <- genes[match(rownames(expr), genes$Gene), , drop = FALSE]
chain <- trimws(as.character(gene_ann$Chain))
chain[is.na(chain) | !nzchar(chain)] <- "NA"
chain_cols <- c(CS = "orange3", KS = "#F22233", "CS/DS" = "#1F78B4",
                "CS/KS" = "purple3", "CS/HS" = "#66C2A5", "NA" = "grey70")
extra <- setdiff(unique(chain), names(chain_cols))
if (length(extra)) chain_cols <- c(chain_cols, setNames(rep("grey50", length(extra)), extra))
row_ha <- rowAnnotation("GAG Chain" = chain, col = list("GAG Chain" = chain_cols),
  simple_anno_size = unit(0.50, "cm"), border = TRUE,
  annotation_name_gp = gpar(fontsize = 8, fontface = "bold"),
  show_legend = TRUE, annotation_legend_param = list("GAG Chain" = list(
    title_gp = gpar(fontsize = 8, fontface = "bold"), labels_gp = gpar(fontsize = 8))))

ht <- Heatmap(
  expr, col = heat_fun, cluster_columns = col_dend, cluster_rows = row_dend,
  name = "Expression Values", show_heatmap_legend = TRUE, top_annotation = ha, right_annotation = row_ha,
  show_column_names = FALSE, show_row_names = TRUE, row_title_gp = gpar(fontsize = 8),
  column_title_gp = gpar(fontsize = 8), height = unit(13, "cm"), width = unit(13, "cm"),
  column_dend_reorder = TRUE, row_dend_reorder = TRUE, show_row_dend = TRUE, border = TRUE,
  column_dend_height = unit(2, "cm"), column_names_rot = 90,
  row_names_gp = gpar(fontsize = 9), column_names_gp = gpar(fontsize = 8),
  heatmap_legend_param = list(title = "Log2(1+nTPM)", legend_height = unit(3, "cm"),
                            title_gp = gpar(fontsize = 9, fontface = "bold"), labels_gp = gpar(fontsize = 8)),
  row_split = n_gene_clusters, column_split = 4,
  row_title = LETTERS[seq_len(n_gene_clusters)], column_title = as.character(1:4),
  column_gap = unit(3, "mm"), row_gap = unit(3, "mm")
)
pdf(file.path(output_dir, "HPA_Proteoglycan_Heatmap.pdf"), width = 20, height = 18)
ht_drawn <- draw(ht, merge_legend = FALSE, padding = unit(c(2, 2, 2, 2), "mm"))
dev.off()

# 4. Cluster assignments and expression outputs ----------------------------------
cols <- lapply(column_order(ht_drawn), function(i) colnames(expr)[i])
rows <- lapply(row_order(ht_drawn), function(i) rownames(expr)[i])
col_assign <- setNames(rep(cluster_levels, lengths(cols)), unlist(cols, use.names = FALSE))
row_assign <- setNames(rep(paste0("Cluster ", LETTERS[seq_along(rows)]), lengths(rows)), unlist(rows, use.names = FALSE))
immune_cells <- c("B-cells", "dendritic cells", "granulocytes", "Hofbauer cells", "Kupffer cells",
                  "Langerhans cells", "Macrophages", "Microglial cells", "monocytes",
                  "NK-cells", "Plasma cells", "T-cells")
cluster_df <- meta %>% mutate(Cluster = unname(col_assign[Broad_Cell_Type]),
                             Immune_Status = ifelse(Broad_Cell_Type %in% immune_cells, "Immune", "Non-immune")) %>%
  select(Broad_Cell_Type, Cluster, Germ_Layer, Immune_Status) %>% arrange(Cluster, Broad_Cell_Type)
gene_cluster_df <- data.frame(Gene = rownames(expr), Cluster = unname(row_assign[rownames(expr)])) %>% arrange(Cluster, Gene)
writexl::write_xlsx(list("PG Cells" = cluster_df, "PG Genes" = gene_cluster_df),
                    file.path(output_dir, "HPA_PG_Cluster_Assignments.xlsx"))

# Retain the existing downstream input formats; raw nTPM is exported separately for Table S1.
legacy_genes <- gene_ann
legacy_genes$GeneID <- rownames(expr)
legacy_genes$Category <- "Proteoglycan"
legacy_genes$`Heatmap Cluster` <- unname(row_assign[rownames(expr)])
legacy_cells <- data.frame(`Cell Type` = colnames(expr), origin = meta$Germ_Layer,
                           `Heatmap Cluster` = unname(col_assign[colnames(expr)]), check.names = FALSE)
write.csv2(legacy_genes, file.path(output_dir, "WARD_HPA_Proteo_Gene_Order.csv"), row.names = FALSE)
write.csv2(legacy_cells, file.path(output_dir, "WARD_HPA_Proteo_Celltype_Order.csv"), row.names = FALSE)
writexl::write_xlsx(cbind(legacy_genes, as.data.frame(expr)), file.path(output_dir, "Proteoglycans_in_adult_tissue.xlsx"))
write.csv(data.frame(Gene = rownames(expr), Cluster = unname(row_assign[rownames(expr)]),
                     ntpm[rownames(expr), colnames(expr), drop = FALSE], check.names = FALSE),
          file.path(output_dir, "HPA_PG_Raw_nTPM.csv"), row.names = FALSE)
qs2::qs_save(expr, file.path(output_dir, "HPA_PG_Heatmap_Log2_1pnTPM.qs2"))
qs2::qs_save(tf_vals, file.path(output_dir, "HPA_EMT_TF_Log2_1pnTPM.qs2"))

# 5. Germ layer vs cell-type cluster (Fisher's exact test) -------------------------
cluster_test <- cluster_df %>% filter(Germ_Layer %in% c("Endoderm", "Mesoderm", "Ectoderm")) %>%
  mutate(Cluster = factor(Cluster, levels = cluster_levels),
         Germ_Layer = factor(Germ_Layer, levels = c("Endoderm", "Mesoderm", "Ectoderm")))
tab <- table(cluster_test$Germ_Layer, cluster_test$Cluster)
stopifnot(sum(tab) == 74L)
test_tab <- tab[rowSums(tab) > 0, colSums(tab) > 0, drop = FALSE]
fish <- fisher.test(test_tab, workspace = 2e7, simulate.p.value = FALSE)
write.csv(as.data.frame.matrix(tab), file.path(output_dir, "Cluster_GermLayer_Counts.csv"))
writeLines(capture.output(fish), file.path(output_dir, "Fisher_GermLayer_Association.txt"))
tile_df <- setNames(as.data.frame(tab), c("Germ_Layer", "Cluster", "N"))
p_tile <- ggplot(tile_df, aes(Cluster, Germ_Layer, fill = N)) +
  geom_tile(color = "white", linewidth = 1) + geom_text(aes(label = N), size = 5) +
  scale_fill_distiller(palette = "RdYlBu", direction = -1) +
  labs(x = NULL, y = NULL, fill = "Cell types",
       title = paste0("Germ layer × PG cluster (Fisher p = ", signif(fish$p.value, 3), ")")) +
  theme_minimal(base_size = 11) + scale_x_discrete(position = "top", drop = FALSE) +
  theme(panel.grid = element_blank(), axis.text = element_text(color = "black"))
ggsave(file.path(output_dir, "HPA_GermLayer_Cluster_Tile.pdf"), p_tile, width = 6, height = 4.5)

# 6. EMT TF expression across clusters (pairwise t-tests, BH-adjusted per TF) ------
tf_long <- as.data.frame(t(tf_vals)) %>% tibble::rownames_to_column("Broad_Cell_Type") %>%
  left_join(select(cluster_df, Broad_Cell_Type, Cluster), by = "Broad_Cell_Type") %>%
  pivot_longer(all_of(emt_tf), names_to = "Gene", values_to = "Expression") %>%
  mutate(Cluster = factor(Cluster, levels = cluster_levels),
         Gene = factor(Gene, levels = c("SNAI1", "SNAI2", "TWIST1", "TWIST2", "ZEB1", "ZEB2")))
pw <- tf_long %>% group_by(Gene) %>%
  rstatix::pairwise_t_test(Expression ~ Cluster, p.adjust.method = "BH", pool.sd = TRUE) %>%
  rstatix::add_significance("p.adj")
write.csv(pw, file.path(output_dir, "HPA_EMT_TF_Pairwise_Statistics.csv"), row.names = FALSE)
pw_sig <- pw %>% filter(!is.na(p.adj) & p.adj < 0.05) %>%
  left_join(tf_long %>% group_by(Gene) %>%
    summarise(ymax = max(Expression), yrange = diff(range(Expression)), .groups = "drop"), by = "Gene") %>%
  group_by(Gene) %>% arrange(p.adj, .by_group = TRUE) %>%
  mutate(y.position = ymax + row_number() * 0.14 * pmax(yrange, 1)) %>% ungroup()

p_tf <- ggplot(tf_long, aes(Cluster, Expression, fill = Cluster)) +
  geom_boxplot(width = 0.70, linewidth = 0.85, color = "black", outlier.shape = NA) +
  scale_fill_manual(values = cluster_colors) + facet_wrap(~Gene, nrow = 2, ncol = 3, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.1))) +
  labs(x = NULL, y = "log2(1+nTPM)") + theme_classic(base_size = 11) +
  theme(legend.position = "none", strip.background = element_blank(),
        strip.text = element_text(size = 12, face = "bold"),
        axis.line = element_line(color = "black", linewidth = 1),
        axis.text.x = element_text(angle = 45, hjust = 1, color = "black"), panel.spacing = unit(0.18, "cm"))
if (nrow(pw_sig) > 0) {
  p_tf <- p_tf + ggpubr::stat_pvalue_manual(pw_sig, label = "p.adj.signif", xmin = "group1", xmax = "group2",
    y.position = "y.position", tip.length = 0.025, bracket.size = 0.5, size = 4.5, hide.ns = TRUE, inherit.aes = FALSE)
}
ggsave(file.path(output_dir, "HPA_EMT_TF_Boxplots.pdf"), p_tf, width = 12, height = 8)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "SessionInfo.txt"))
