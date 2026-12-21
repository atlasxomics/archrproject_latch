# Regenerate only the motif deviation objects of a finished project.
#
# Rebuilds the per-run motif Seurat objects, their h5ad conversions, and the
# combined motif Seurat object from a saved ArchRProject, using the fixed
# getDeviation_ArchR (chromVAR z-scores, no log2(x + 1), NA kept as NaN).
# Motifs, cells, metadata, and images are taken from the previous outputs.
# Saved impute weights are reused when available, otherwise recomputed.
#
# Usage:
#   Rscript motif_fix.R <archrproject_dir> <old_seurat_dir> <umap_csv> \
#     <project_name>

library("ArchR")
library("Matrix")
library("Seurat")
library("stringr")

source("/root/getDeviation_ArchR.R")
source("/root/wf/convert.R")
source("/root/wf/utils.R")

set.seed(42)

args <- commandArgs(trailingOnly = TRUE)
archrproj_path <- args[1]
old_seurat_dir <- args[2]
umap_csv <- args[3]
project_name <- args[4]

addArchRThreads(threads = 8)

proj <- loadArchRProject(archrproj_path, showLogo = FALSE)

# Previous motif Seurat objects ------------------------------------------------
old_paths <- sort(list.files(
  old_seurat_dir, pattern = "_SeuratObjMotif\\.rds$", full.names = TRUE
))
if (length(old_paths) == 0) {
  stop("No *_SeuratObjMotif.rds files found in ", old_seurat_dir)
}
old_objs <- lapply(old_paths, readRDS)
old_features <- rownames(old_objs[[1]])
for (obj in old_objs) {
  if (!identical(rownames(obj), old_features)) {
    stop("Previous motif Seurat objects do not share the same motifs.")
  }
}
if (any(grepl("^no-motif-deviation-features", old_features))) {
  stop("Previous run produced no motif deviation features; nothing to fix.")
}
message("Previous objects: ", length(old_objs), " runs, ",
        length(old_features), " motifs.")

# Map Seurat feature names (underscores replaced by dashes) back to ArchR
# MotifMatrix feature names.
feature_df <- .getFeatureDF(head(getArrowFiles(proj), 2), "MotifMatrix")
z_names <- as.character(feature_df$name[as.character(feature_df$seqnames) == "z"])
seurat_style <- gsub("_", "-", z_names)
archr_names <- vapply(old_features, function(f) {
  hit <- z_names[seurat_style == f]
  if (length(hit) != 1) {
    stop("Cannot map motif '", f, "' to a unique MotifMatrix feature (",
         length(hit), " matches).")
  }
  hit
}, character(1))

# Saved weights can contain absolute paths from the previous task container.
# Reuse relocated files when uniquely identifiable within this project.
impute_weights <- getImputeWeights(proj)
if (!is.null(impute_weights)) {
  project_files <- list.files(archrproj_path, recursive = TRUE, full.names = TRUE)
  for (i in seq_along(impute_weights$Weights)) {
    path <- impute_weights$Weights[[i]]
    if (is.character(path) && length(path) == 1L && !file.exists(path)) {
      hits <- project_files[basename(project_files) == basename(path)]
      if (length(hits) == 1L) {
        impute_weights$Weights[[i]] <- hits[[1]]
        message("Relocated impute weight file: ", hits[[1]])
      }
    }
  }
}
missing_weights <- is.null(impute_weights) ||
  length(impute_weights$Weights) == 0L ||
  any(vapply(impute_weights$Weights, function(x) {
    is.character(x) && (length(x) != 1L || !all(file.exists(x)))
  }, logical(1)))
if (missing_weights) {
  warning("Saved impute weights are unavailable; recomputing with ",
          "addImputeWeights(). Results may differ from the original weights.")
  proj <- addImputeWeights(proj)
  impute_weights <- getImputeWeights(proj)
}

# Fixed deviation matrix (same steps as the fixed archr_objs.R) --------------
dev_score <- getDeviation_ArchR(
  ArchRProj = proj,
  name = paste0("z:", unname(archr_names)),
  imputeWeights = impute_weights
)
motif_cell_names <- rownames(getCellColData(proj))

dev_score2 <- dev_score[
  !is.infinite(rowSums(dev_score, na.rm = TRUE)), , drop = FALSE
]
colnames(dev_score2) <- motif_cell_names
all_zero <- names(which(rowSums(dev_score2 != 0, na.rm = TRUE) == 0))
dev_score2 <- dev_score2[
  which(!rownames(dev_score2) %in% c(all_zero)), , drop = FALSE
]
message("Motifs kept after filtering: ", nrow(dev_score2), " of ",
        length(archr_names))
message("NA/NaN deviations: ", sum(is.na(as.matrix(dev_score2))))

dev_score3 <- Matrix(as.matrix(dev_score2), sparse = TRUE)

# Rebuild per-run motif Seurat objects ---------------------------------------
rebuild_motif_object <- function(old, matrix) {
  run_id <- unique(old$Sample)
  if (length(run_id) != 1) stop("Expected one Sample per motif object.")

  cols <- which(sub("#.*$", "", colnames(matrix)) == run_id)
  mat <- matrix[, cols, drop = FALSE]
  colnames(mat) <- sub("-.*$", "", sub("^[^#]*#", "", colnames(mat)))
  if (anyDuplicated(colnames(mat)) || !setequal(colnames(mat), colnames(old))) {
    stop("Cells in the ArchRProject do not match the previous motif object ",
         "for run ", run_id)
  }
  mat <- mat[, colnames(old), drop = FALSE]

  meta <- old@meta.data
  drop_cols <- grepl("^(nCount|nFeature)_", colnames(meta)) |
    colnames(meta) == "orig.ident"
  meta <- meta[, !drop_cols, drop = FALSE]

  object <- Seurat::CreateSeuratObject(
    counts = Seurat::CreateAssayObject(counts = mat),
    assay = "Spatial",
    meta.data = meta
  )
  if (length(old@images) > 0) {
    image <- old@images[[1]][Seurat::Cells(object)]
    Seurat::DefaultAssay(object = image) <- "Spatial"
    object[[names(old@images)[1]]] <- image
  }
  object
}

seurat_objs <- list()
for (i in seq_along(old_objs)) {
  obj <- rebuild_motif_object(old_objs[[i]], dev_score3)
  run_id <- unique(obj$Sample)
  saveRDS(obj, file = paste0(run_id, "_SeuratObjMotif.rds"))
  seurat_objs[[i]] <- obj
}
rm(old_objs)
gc()

all_m <- list()
for (i in seq_along(seurat_objs)) {
  all_m[[i]] <- Seurat::RenameCells(
    seurat_objs[[i]],
    new.names = paste0(
      unique(seurat_objs[[i]]@meta.data$Sample),
      "#",
      colnames(seurat_objs[[i]]),
      "-1"
    )
  )
}

# Combined motif Seurat object (as in archr_objs.R) ---------------------------
UMAPHarmony <- read.csv(umap_csv, row.names = 1, check.names = FALSE)
samples <- find_samples_name(all_m)
spatial <- lapply(all_m, function(x) {
  df <- as.data.frame(x@images[[1]]@coordinates[, c(5, 4)])
  colnames(df) <- paste0("Spatial_", 1:2)
  df$Spatial_2 <- -df$Spatial_2
  df
})
combined_m <- combine_objs(all_m, UMAPHarmony, samples, spatial, project_name)
saveRDS(combined_m, "combined_m.rds", compress = FALSE)

# Convert Seurat to h5ad -------------------------------------------------------
for (obj in all_m) {
  seurat_to_h5ad(obj, TRUE, paste0(unique(obj$Sample), "_m"))
}

message("Motif objects regenerated.")
