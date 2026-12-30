# ==============================================================================
# Tabula Sapiens v2: cell-type harmonization and pseudobulk expression analysis
# ==============================================================================
# Project: Embryo_EMT_PG
#
# Purpose:
#   1. Select nine TS v2 donors not included in Tabula Sapiens v1.
#   2. Harmonize tissue-specific cell types using curated annotations.
#   3. Assign germ-layer origins to broad cell types.
#   4. Aggregate RNA counts by donor and broad cell type.
#   5. Filter low-expression genes, normalize by TMM and calculate CPM.
#   6. Calculate median CPM across available donors for each broad cell type.
#
# Required inputs:
#   Cell_type_harmonization.xlsx  Curated tissue/cell-type mapping (first sheet).
#   Either:
#     TS_v2_All.rds               Original Seurat object with raw RNA counts.
#   Or:
#     TS_v2_Raw_Counts.mtx.gz      Sparse Matrix Market matrix: genes x cells.
#     TS_v2_Genes.tsv.gz           One column, Gene_ID (original matrix row names).
#     TS_v2_Cell_Metadata.tsv.gz   Cell_ID, donor_id, cell_type, tissue,
#                                 tissue_general; rows in count-matrix column order.
#
# The compressed matrix and TSVs can be exported from the RDS by this script.
# The mapping workbook uses the original study's curated annotations; both its
# published column headings and the internal analysis names are supported.
#
# Required R packages:
#   Seurat, Matrix, dplyr (>= 1.1.1), readxl, tibble, writexl, edgeR,
#   matrixStats, qs2. Use an edgeR version providing Seurat2PB().
#
# Usage from the repository root (edit paths below, or supply arguments):
#   Rscript "1. Adult tissue expression analysis/1d_TSv2_Data_Processing.R"
#   Rscript "1. Adult tissue expression analysis/1d_TSv2_Data_Processing.R" \
#     "data/TS_v2_All.rds" "data/Cell_type_harmonization.xlsx" "results"
#   Rscript "1. Adult tissue expression analysis/1d_TSv2_Data_Processing.R" \
#     "data/TS_v2_Raw_Counts.mtx.gz" "data/TS_v2_Genes.tsv.gz" \
#     "data/TS_v2_Cell_Metadata.tsv.gz" "data/Cell_type_harmonization.xlsx" "results"
#
# When run with no arguments, the three sparse files are preferred if all exist;
# otherwise the RDS is used. In RStudio, edit Section 0 and run the script.
# ==============================================================================

# 0. Configuration and dependencies ---------------------------------------------

input_mode <- "auto"  # "auto", "rds", or "sparse"
seurat_file <- "TS_v2_All.rds"
counts_file <- "TS_v2_Raw_Counts.mtx.gz"
genes_file <- "TS_v2_Genes.tsv.gz"
metadata_file <- "TS_v2_Cell_Metadata.tsv.gz"
mapping_file <- "Cell_type_harmonization.xlsx"
output_dir <- "."

# Optional checkpoint of the large, harmonized Seurat object. The analysis
# proceeds directly in memory, so this checkpoint is not needed for this script.
save_mapped_seurat <- FALSE

# Export the selected nine donors' single-cell counts and metadata when starting
# from an RDS. Set FALSE if only pseudobulk results are required.
# Matrix Market export requires temporary disk space for an uncompressed matrix.
export_single_cell <- TRUE

# Fail rather than silently exclude cells with missing broad cell-type mappings.
# Set TRUE only if exclusions are intentional and documented.
allow_unmapped_cells <- FALSE

if (!interactive()) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) == 3L) {
    input_mode <- "rds"
    seurat_file <- args[1L]
    mapping_file <- args[2L]
    output_dir <- args[3L]
  } else if (length(args) == 5L) {
    input_mode <- "sparse"
    counts_file <- args[1L]
    genes_file <- args[2L]
    metadata_file <- args[3L]
    mapping_file <- args[4L]
    output_dir <- args[5L]
  } else if (length(args) != 0L) {
    stop("Use no arguments, 3 RDS-mode arguments, or 5 sparse-mode arguments (see header).")
  }
}

required_packages <- c(
  "Seurat", "Matrix", "dplyr", "readxl", "tibble", "writexl",
  "edgeR", "matrixStats", "qs2"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install the required packages: ", paste(missing_packages, collapse = ", "))
}
if (utils::packageVersion("dplyr") < "1.1.1") {
  stop("dplyr >= 1.1.1 is required for the many-to-one mapping join.")
}
if (!"Seurat2PB" %in% getNamespaceExports("edgeR")) {
  stop("Install an edgeR version providing edgeR::Seurat2PB().")
}

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
})

input_mode <- match.arg(input_mode, c("auto", "rds", "sparse"))
if (input_mode == "auto") {
  input_mode <- if (all(file.exists(c(counts_file, genes_file, metadata_file)))) {
    "sparse"
  } else {
    "rds"
  }
}
input_files <- if (input_mode == "rds") seurat_file else c(counts_file, genes_file, metadata_file)
if (any(!file.exists(input_files))) {
  stop("Missing input file(s): ", paste(input_files[!file.exists(input_files)], collapse = ", "))
}
if (!file.exists(mapping_file)) stop("Cell-type mapping file not found: ", mapping_file)

pb_dir <- file.path(output_dir, "TS_v2_Pseudobulk")
dir.create(pb_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(pb_dir)) stop("Could not create output directory: ", pb_dir)

check_columns <- function(x, required, label) {
  missing <- setdiff(required, colnames(x))
  if (length(missing)) {
    stop(label, " is missing required columns: ", paste(missing, collapse = ", "))
  }
}

check_expected <- function(observed, expected, label) {
  if (observed != expected) {
    warning(label, ": observed ", observed, "; expected ", expected,
            " in the manuscript dataset.", call. = FALSE)
  }
}

# Compressed TSV helpers (also accept uncompressed TSV input).
read_tsv <- function(path) {
  utils::read.delim(path, header = TRUE, sep = "\t", check.names = FALSE,
                    colClasses = "character", stringsAsFactors = FALSE)
}

write_tsv_gz <- function(x, path) {
  con <- gzfile(path, open = "wt")
  on.exit(close(con), add = TRUE)
  utils::write.table(x, con, sep = "\t", quote = TRUE, row.names = FALSE,
                     na = "NA", qmethod = "double")
}

# Use Matrix Market without converting the sparse single-cell matrix to dense.
# Compress the temporary file in bounded chunks to avoid excessive memory use.
write_mtx_gz <- function(x, path) {
  temporary <- tempfile(pattern = "TS_v2_", tmpdir = dirname(path), fileext = ".mtx")
  on.exit(unlink(temporary), add = TRUE)
  Matrix::writeMM(x, temporary)
  input <- file(temporary, open = "rb")
  on.exit(close(input), add = TRUE, after = FALSE)
  output <- gzfile(path, open = "wb")
  on.exit(close(output), add = TRUE, after = FALSE)
  repeat {
    chunk <- readBin(input, what = "raw", n = 8L * 1024L * 1024L)
    if (!length(chunk)) break
    writeBin(chunk, output)
  }
  invisible(path)
}

read_mtx <- function(path) {
  con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con), add = TRUE)
  methods::as(Matrix::readMM(con), "CsparseMatrix")
}

# 1. Load TS v2 and select the nine independent donors ---------------------------

donor_ids <- c(
  "TSP17", "TSP19", "TSP20", "TSP21", "TSP25",
  "TSP26", "TSP27", "TSP28", "TSP30"
)

required_metadata <- c("donor_id", "cell_type", "tissue", "tissue_general")

if (input_mode == "rds") {
  seurat <- readRDS(seurat_file)
  stopifnot(inherits(seurat, "Seurat"))
} else {
  gene_table <- read_tsv(genes_file)
  cell_metadata <- read_tsv(metadata_file)
  check_columns(gene_table, "Gene_ID", "Gene table")
  check_columns(cell_metadata, c("Cell_ID", required_metadata), "Cell metadata")

  raw_counts <- read_mtx(counts_file)
  if (nrow(raw_counts) != nrow(gene_table) || ncol(raw_counts) != nrow(cell_metadata)) {
    stop("Matrix dimensions do not match gene and cell metadata files.")
  }

  gene_ids <- gene_table$Gene_ID
  cell_ids <- cell_metadata$Cell_ID
  if (anyNA(gene_ids) || anyNA(cell_ids) ||
      any(!nzchar(gene_ids)) || any(!nzchar(cell_ids)) ||
      anyDuplicated(gene_ids) || anyDuplicated(cell_ids)) {
    stop("Gene and cell identifiers must be non-missing, non-empty and unique.")
  }

  if (!"x" %in% methods::slotNames(raw_counts)) {
    stop("The sparse matrix must contain numeric RNA counts, not a pattern matrix.")
  }
  # Validate in blocks to avoid materializing a vector as large as all nonzeros.
  if (length(raw_counts@x)) {
    for (first in seq.int(1, length(raw_counts@x), by = 1000000L)) {
      last <- min(first + 999999L, length(raw_counts@x))
      block <- raw_counts@x[first:last]
      if (any(!is.finite(block)) || any(block < 0) || any(block != floor(block))) {
        stop("The sparse matrix must contain non-negative integer RNA counts.")
      }
    }
  }

  dimnames(raw_counts) <- list(gene_ids, cell_ids)

  # Reconstruct only the minimal RNA object needed by edgeR::Seurat2PB().
  # Restrict metadata to original annotations; harmonization is repeated below.
  input_meta <- as.data.frame(cell_metadata[, required_metadata, drop = FALSE])
  rownames(input_meta) <- cell_ids
  seurat <- Seurat::CreateSeuratObject(
    counts = raw_counts, assay = "RNA", meta.data = input_meta,
    min.cells = 0, min.features = 0
  )
  if (!identical(rownames(seurat), gene_ids) || !identical(colnames(seurat), cell_ids)) {
    stop("Seurat altered the feature or cell identifiers; check the exported input files.")
  }
  rm(raw_counts, cell_metadata, gene_table, input_meta)
  invisible(gc())
}

check_columns(seurat@meta.data, required_metadata, "Seurat metadata")

if (!"RNA" %in% Assays(seurat)) {
  stop("The input Seurat object must contain the RNA assay with raw counts.")
}
DefaultAssay(seurat) <- "RNA"

missing_donors <- setdiff(donor_ids, as.character(seurat$donor_id))
if (length(missing_donors)) {
  stop("Requested donors missing from the input: ", paste(missing_donors, collapse = ", "))
}

seurat <- subset(seurat, subset = donor_id %in% donor_ids)

for (nm in required_metadata) {
  seurat[[nm]] <- as.character(seurat@meta.data[[nm]])
}

stopifnot(setequal(unique(seurat$donor_id), donor_ids))
message("Selected ", ncol(seurat), " cells from ", length(donor_ids), " donors.")
check_expected(ncol(seurat), 549027L, "Selected cell count")
print(table(seurat$donor_id))

# Inventory of the original cell-type annotations used for manual curation.
ts_inventory <- seurat@meta.data %>%
  group_by(tissue_general, tissue, cell_type) %>%
  summarise(
    N_cells = n(),
    N_donors = n_distinct(donor_id),
    .groups = "drop"
  ) %>%
  arrange(tissue_general, cell_type)

ts_celltypes <- seurat@meta.data %>%
  group_by(cell_type) %>%
  summarise(
    N_cells = n(),
    N_donors = n_distinct(donor_id),
    N_tissues = n_distinct(tissue_general),
    .groups = "drop"
  ) %>%
  arrange(cell_type)

writexl::write_xlsx(
  list(CellTypes = ts_celltypes, Tissue_CellTypes = ts_inventory),
  file.path(output_dir, "TabulaSapiens_v2_GermLayer_Curation.xlsx")
)

# 2. Harmonize tissue-specific cell-type annotations -----------------------------

mapping <- readxl::read_xlsx(mapping_file, sheet = 1, col_types = "text")

# Translate the headings in the supplied Cell_type_harmonization.xlsx workbook.
# Also accept the internal column names used by the original mapping script.
mapping_aliases <- c(
  "Tissue_General (from TS)" = "Tissue_TS",
  "Tissue (from TS)" = "tissue",
  "Cell Type (from TS)" = "Cell_Type_TS",
  "Broad Cell Type (to harmonize with HPA)" = "Broad_Cell_Type",
  "Germ Layer" = "Proposed_Germ_Layer",
  "HPA Origin" = "HPA_Origin"
)
for (old in names(mapping_aliases)) {
  new <- unname(mapping_aliases[old])
  if (old %in% names(mapping)) {
    if (new %in% names(mapping)) {
      stop("Ambiguous mapping workbook: both ", old, " and ", new, " exist.")
    }
    names(mapping)[names(mapping) == old] <- new
  }
}

check_columns(
  mapping,
  c("Tissue_TS", "tissue", "Cell_Type_TS", "Broad_Cell_Type",
    "HPA_Origin", "Proposed_Germ_Layer"),
  "Cell-type mapping"
)

# Corrections from HPA_GermLayer_Annotation_Corrections.csv.
# All four exact broad cell types have been verified in the curated TS v2 workbook.
# The provided workbook already contains these corrected HPA origins. Applying
# the same correction to older versions makes this workflow reproducible.
# Do not alter similarly named but distinct types (e.g. "Salivary ionocytes").
corrections <- c(
  "Glandular and luminal cells" = "Varies",
  "Salivary duct cells" = "Ectoderm",
  "Serous glandular cells" = "Varies",
  "Ionocytes" = "Varies"
)

correction_idx <- which(mapping$Broad_Cell_Type %in% names(corrections))
if (!setequal(unique(mapping$Broad_Cell_Type[correction_idx]), names(corrections))) {
  stop("The mapping workbook does not contain all four verified HPA correction targets.")
}
expected_origins <- unname(corrections[mapping$Broad_Cell_Type[correction_idx]])
observed_origins <- mapping$HPA_Origin[correction_idx]
unexpected <- !is.na(observed_origins) &
  !(observed_origins == "Endoderm" | observed_origins == expected_origins)
if (any(unexpected)) {
  stop("Unexpected HPA origins for correction targets; review the mapping workbook.")
}

correction_audit <- data.frame(
  Broad_Cell_Type = mapping$Broad_Cell_Type[correction_idx],
  HPA_Origin_Input = observed_origins,
  HPA_Origin_Final = expected_origins
) %>% distinct()

mapping$HPA_Origin[correction_idx] <- expected_origins
write.csv(
  correction_audit,
  file.path(pb_dir, "TS_v2_HPA_Annotation_Corrections.csv"),
  row.names = FALSE
)

# Retain the curated HPA origin where available; otherwise use the proposed origin.
mapping_use <- mapping %>%
  mutate(Germ_Layer = coalesce(HPA_Origin, Proposed_Germ_Layer)) %>%
  select(Tissue_TS, tissue, Cell_Type_TS, Broad_Cell_Type, Germ_Layer) %>%
  distinct()

# Each tissue-specific TS cell type must have one harmonized annotation.
mapping_keys <- c("Tissue_TS", "tissue", "Cell_Type_TS")
if (anyDuplicated(mapping_use[mapping_keys])) {
  stop("Conflicting entries in the mapping for the same tissue/cell-type combination.")
}

meta <- seurat@meta.data %>%
  select(all_of(required_metadata)) %>%
  tibble::rownames_to_column("Cell_ID") %>%
  left_join(
    mapping_use,
    by = c(
      "tissue_general" = "Tissue_TS",
      "tissue" = "tissue",
      "cell_type" = "Cell_Type_TS"
    ),
    relationship = "many-to-one"
  )

# Preserve Seurat cell order after joining the annotations.
meta <- meta[match(colnames(seurat), meta$Cell_ID), , drop = FALSE]
stopifnot(identical(meta$Cell_ID, colnames(seurat)))

seurat$Broad_Cell_Type <- meta$Broad_Cell_Type
seurat$Germ_Layer <- meta$Germ_Layer

# Report unmapped cell types before pseudobulk aggregation.
unmapped <- is.na(meta$Broad_Cell_Type) | !nzchar(trimws(meta$Broad_Cell_Type))
unmapped_summary <- meta[unmapped, , drop = FALSE] %>%
  count(tissue_general, tissue, cell_type, name = "N_cells", sort = TRUE)

write.csv(
  unmapped_summary,
  file.path(pb_dir, "TS_v2_Unmapped_Cell_Types.csv"),
  row.names = FALSE
)

if (any(unmapped)) {
  message(sum(unmapped), " cells have no usable broad cell-type assignment.")
  if (!allow_unmapped_cells) {
    stop("Check TS_v2_Unmapped_Cell_Types.csv and complete the curated mapping.")
  }
  warning("Excluding unmapped cells as explicitly configured.", call. = FALSE)
  seurat <- subset(seurat, cells = meta$Cell_ID[!unmapped])
}

# 3. Assign germ-layer origin to broad cell types --------------------------------

# Apply the final broad-origin reconciliation rules from the original workflow:
#   No known origin                         -> Unassigned
#   Exactly one observed origin             -> retain that origin
#   Multiple origins, all Unassigned/Varies  -> Unassigned
#   Other conflicting combinations          -> Varies

origin_check <- seurat@meta.data %>%
  filter(!is.na(Broad_Cell_Type)) %>%
  distinct(Broad_Cell_Type, Germ_Layer) %>%
  count(Broad_Cell_Type, name = "N_origins") %>%
  filter(N_origins > 1L)

print(origin_check)

broad_origin <- seurat@meta.data %>%
  filter(!is.na(Broad_Cell_Type)) %>%
  group_by(Broad_Cell_Type) %>%
  summarise(
    Germ_Layer_Broad = {
      x <- unique(na.omit(as.character(Germ_Layer)))
      if (length(x) == 0L) {
        "Unassigned"
      } else if (length(x) == 1L) {
        x
      } else if (all(x %in% c("Unassigned", "Varies"))) {
        "Unassigned"
      } else {
        "Varies"
      }
    },
    .groups = "drop"
  )

stopifnot(!anyDuplicated(broad_origin$Broad_Cell_Type))
seurat$Germ_Layer_Broad <- broad_origin$Germ_Layer_Broad[
  match(seurat$Broad_Cell_Type, broad_origin$Broad_Cell_Type)
]

stopifnot(!anyNA(seurat$Broad_Cell_Type), !anyNA(seurat$Germ_Layer_Broad))

message("Harmonized broad cell types: ", nrow(broad_origin))
print(count(broad_origin, Germ_Layer_Broad))

check_expected(nrow(broad_origin), 99L, "Harmonized broad cell-type count")
check_expected(
  sum(broad_origin$Germ_Layer_Broad %in% c("Ectoderm", "Endoderm", "Mesoderm")),
  85L, "Broad cell types assigned to one of the three germ layers"
)

# Record cell counts and donor representation for each pseudobulk group.
donor_celltype_inventory <- seurat@meta.data %>%
  count(donor_id, Broad_Cell_Type, Germ_Layer_Broad, name = "N_cells")

write.csv(
  donor_celltype_inventory,
  file.path(pb_dir, "TS_v2_Donor_CellType_Inventory.csv"),
  row.names = FALSE
)
write.csv(
  origin_check,
  file.path(pb_dir, "TS_v2_Broad_CellType_Origin_Conflicts.csv"),
  row.names = FALSE
)

qs2::qs_save(seurat@meta.data, file.path(output_dir, "TS_V2_All_Metadata.qs2"))

if (save_mapped_seurat) {
  qs2::qs_save(seurat, file.path(output_dir, "TS_v2_All.qs2"))
}

# Optional portable single-cell inputs for the Zenodo record.
# Save the selected donors, before gene filtering, with all genes and raw counts.
# Cell metadata rows and gene IDs must remain in exact matrix order.
if (input_mode == "rds" && export_single_cell) {
  zenodo_dir <- file.path(output_dir, "TS_v2_SingleCell_Export")
  dir.create(zenodo_dir, recursive = TRUE, showWarnings = FALSE)
  counts_export <- Seurat::GetAssayData(seurat, assay = "RNA", layer = "counts")
  export_meta <- seurat@meta.data[
    colnames(counts_export),
    c(required_metadata, "Broad_Cell_Type", "Germ_Layer", "Germ_Layer_Broad"),
    drop = FALSE
  ]
  stopifnot(identical(rownames(export_meta), colnames(counts_export)))
  export_meta <- tibble::rownames_to_column(export_meta, "Cell_ID")
  write_mtx_gz(counts_export, file.path(zenodo_dir, "TS_v2_Raw_Counts.mtx.gz"))
  write_tsv_gz(
    data.frame(Gene_ID = rownames(counts_export)),
    file.path(zenodo_dir, "TS_v2_Genes.tsv.gz")
  )
  write_tsv_gz(export_meta, file.path(zenodo_dir, "TS_v2_Cell_Metadata.tsv.gz"))
  rm(counts_export, export_meta)
  invisible(gc())
}

# 4. Aggregate RNA counts by donor and broad cell type ---------------------------

pb <- edgeR::Seurat2PB(
  object = seurat,
  sample = "donor_id",
  cluster = "Broad_Cell_Type"
)

# Retain the unfiltered DGEList for reproducibility.
qs2::qs_save(pb, file.path(output_dir, "TS_V2_PB_Unfiltered.qs2"))

# Portable, unfiltered pseudobulk data: all genes and observed donor/type groups.
# Metadata row order matches count-matrix column order.
stopifnot(identical(rownames(pb$samples), colnames(pb$counts)))
raw_pb_table <- data.frame(
  Gene_ID = rownames(pb$counts), pb$counts, check.names = FALSE
)
write_tsv_gz(raw_pb_table, file.path(pb_dir, "TS_v2_Pseudobulk_Raw_Counts.tsv.gz"))
rm(raw_pb_table)

pb_metadata <- tibble::rownames_to_column(
  as.data.frame(pb$samples), "Sample_ID"
)
write.csv(
  pb_metadata,
  file.path(pb_dir, "TS_v2_Pseudobulk_Metadata.csv"),
  row.names = FALSE
)

# Use cell-type groups when applying the original low-expression filter.
group <- factor(pb$samples$cluster)
keep <- edgeR::filterByExpr(pb, group = group)

message("Retained ", sum(keep), " of ", length(keep), " genes after filterByExpr().")
if (!any(keep)) stop("No genes passed the expression filter.")

pb <- pb[keep, , keep.lib.sizes = FALSE]

# 5. TMM normalization and donor-level CPM --------------------------------------

pb <- edgeR::calcNormFactors(pb, method = "TMM")

CPM <- edgeR::cpm(pb, log = FALSE, normalized.lib.sizes = TRUE)
logCPM <- log2(1 + CPM)

# 6. Median CPM across donors for each broad cell type ---------------------------

# Each available donor contributes one pseudobulk expression profile per broad
# cell type. A type represented by one donor retains that donor's CPM profile.
celltype <- as.character(pb$samples$cluster)
celltype_order <- unique(celltype)

stopifnot(length(celltype) == ncol(CPM), !anyNA(celltype))

CPM_celltype <- vapply(
  celltype_order,
  function(ct) {
    idx <- which(celltype == ct)
    if (length(idx) == 1L) {
      CPM[, idx]
    } else {
      matrixStats::rowMedians(CPM[, idx, drop = FALSE])
    }
  },
  numeric(nrow(CPM))
)

# Ensure the matrix retains its dimensions even for degenerate input.
CPM_celltype <- matrix(
  CPM_celltype,
  nrow = nrow(CPM),
  ncol = length(celltype_order),
  dimnames = list(rownames(CPM), celltype_order)
)

# Apply log transformation AFTER median aggregation, as in the original analysis.
logCPM_celltype <- log2(1 + CPM_celltype)

# 7. Match broad cell-type metadata to expression matrix -------------------------

celltype_metadata <- broad_origin %>%
  rename(Germ_Layer = Germ_Layer_Broad) %>%
  filter(Broad_Cell_Type %in% colnames(CPM_celltype)) %>%
  arrange(match(Broad_Cell_Type, colnames(CPM_celltype)))

stopifnot(
  !anyDuplicated(celltype_metadata$Broad_Cell_Type),
  identical(celltype_metadata$Broad_Cell_Type, colnames(CPM_celltype)),
  setequal(celltype_metadata$Broad_Cell_Type, broad_origin$Broad_Cell_Type)
)

# 8. Save processed expression objects and metadata -----------------------------

qs2::qs_save(pb, file.path(pb_dir, "TS_v2_Pseudobulk_DGEList.qs2"))
qs2::qs_save(CPM, file.path(pb_dir, "TS_v2_Donor_CellType_CPM.qs2"))
qs2::qs_save(logCPM, file.path(pb_dir, "TS_v2_Donor_CellType_Log2_1pCPM.qs2"))
qs2::qs_save(CPM_celltype, file.path(pb_dir, "TS_v2_Broad_CellType_CPM.qs2"))
qs2::qs_save(logCPM_celltype, file.path(pb_dir, "TS_v2_Broad_CellType_Log2_1pCPM.qs2"))

write.csv(
  celltype_metadata,
  file.path(pb_dir, "TS_v2_Broad_CellType_Metadata.csv"),
  row.names = FALSE
)

# Portable final broad-cell-type CPM matrix (same values as the qs2 output).
write.csv(
  data.frame(Gene_ID = rownames(CPM_celltype), CPM_celltype, check.names = FALSE),
  file.path(pb_dir, "TS_v2_Broad_CellType_CPM.csv"),
  row.names = FALSE
)

# Record the R and package versions used for the analysis.
writeLines(capture.output(sessionInfo()), file.path(pb_dir, "sessionInfo.txt"))

message(
  "Completed TS v2 processing: ", nrow(CPM_celltype), " genes x ",
  ncol(CPM_celltype), " broad cell types."
)
message("Results saved in: ", normalizePath(pb_dir))
