library("ArchR")
library("BSgenome")
library("BSgenome.Hsapiens.UCSC.hg38")
library("BSgenome.Mmusculus.UCSC.mm10")
library("BSgenome.Mmusculus.UCSC.mm39")
library("BSgenome.Rnorvegicus.ATX.rn8")
library("BSgenome.Rnorvegicus.UCSC.rn6")
library("ComplexHeatmap")
library("chromVARmotifs")
library("circlize")
library("data.table")
library("dplyr")
library("GenomicRanges")
library("gridExtra")
library("harmony")
library("plyr")
library("qdap")
library("readr")
library("Seurat")
library("seqLogo")
library("tidyverse")
library("TxDb.Mmusculus.UCSC.mm39.knownGene")
library("org.Mm.eg.db")

source("/root/getDeviation_ArchR.R")
source("/root/wf/convert.R")
source("/root/wf/utils.R")
source("/root/wf/gene_score_chunks.R")


# globals ---------------------------------------------------------------------
set.seed(42)

args <- commandArgs(trailingOnly = TRUE)
print(args)

project_name <- args[1]
genome <- args[2]
tile_size <- as.integer(args[3])
min_tss <- as.numeric(args[4])
min_frags <- as.integer(args[5])
lsi_iterations <- as.integer(args[6])
lsi_resolution <- as.numeric(args[7])
lsi_varfeatures <- as.integer(args[8])
clustering_resolution <- as.numeric(args[9])
max_dims <- as.integer(args[10])
umap_mindist <- as.numeric(args[11])
num_threads <- as.integer(args[12])
min_cells_cluster <- as.integer(args[13])
max_clusters <- as.integer(args[14])
include_y_chromosome <- tolower(args[15]) == "true"
disable_harmony <- tolower(args[16]) == "true"
exclude_chromosomes <- if (include_y_chromosome) "chrM" else c("chrM", "chrY")
print(paste("Number of threads:", num_threads))
print(paste("Include Y chromosome:", include_y_chromosome))

runs <- strsplit(args[17:length(args)], ",")
runs

inputs <- c()
for (run in runs) {
  inputs[run[1]] <- run[3]
}
inputs

out_dir <- paste0(project_name, "_ArchRProject")
output_root <- file.path("/root", project_name)
figures_dir <- file.path(output_root, "figures")
dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)

# save input metrics in csv
metrics <- as.list(args[1:16])
names(metrics) <- c(
  "project_name",
  "genome",
  "tile_size",
  "minimum_tss",
  "minimum_fragments",
  "lsi_iterations",
  "lsi_resolution",
  "lsi_varFeatures",
  "clustering_resolution",
  "max_dims",
  "umap_minimum_distance",
  "number_threads",
  "min_cells_cluster",
  "max_clusters",
  "include_y_chromosome",
  "disable_harmony"
)
write.csv(metrics, file = "input_parameters.csv", row.names = FALSE)


# create archr project --------------------------------------------------------

addArchRThreads(threads = 50)

if (genome %in% c("hg38", "mm10")) {

  addArchRGenome(genome)
  arrow_files <- createArrowFiles(
    inputFiles = inputs,
    sampleNames = names(inputs),
    minTSS = min_tss,
    minFrags = min_frags,
    maxFrags = 1e+07,
    excludeChr = exclude_chromosomes,
    addTileMat = TRUE,
    addGeneScoreMat = TRUE,
    offsetPlus = 0,
    offsetMinus = 0,
    TileMatParams = list(tileSize = tile_size)
  )

  proj <- ArchRProject(
    ArrowFiles = arrow_files,
    outputDirectory = out_dir
  )
} else if (genome == "mm39") {

  annotations <- create_mm39_annotations()
  geneAnnotation <- annotations$geneAnnotation
  genomeAnnotation <- annotations$genomeAnnotation

  arrow_files <- createArrowFiles(
    inputFiles = inputs,
    geneAnnotation = geneAnnotation,
    genomeAnnotation = genomeAnnotation,
    sampleNames = names(inputs),
    minTSS = min_tss,
    minFrags = min_frags,
    maxFrags = 1e+07,
    excludeChr = exclude_chromosomes,
    addTileMat = TRUE,
    addGeneScoreMat = TRUE,
    offsetPlus = 0,
    offsetMinus = 0,
    TileMatParams = list(tileSize = tile_size)
  )

  proj <- ArchRProject(
    ArrowFiles = arrow_files,
    outputDirectory = out_dir,
    geneAnnotation = geneAnnotation,
    genomeAnnotation = genomeAnnotation
  )
} else if (genome == "rnor6") {

  load(
    "/root/custom_ArchR_genomes_and_annotations/rn6/rn6_liftoff_mm10NcbiRefSeq_ArchR_annotations.rda"
  )
  arrow_files <- createArrowFiles(
    inputFiles = inputs,
    geneAnnotation = geneAnnotation,
    genomeAnnotation = genomeAnnotation,
    sampleNames = names(inputs),
    minTSS = min_tss,
    minFrags = min_frags,
    maxFrags = 1e+07,
    excludeChr = exclude_chromosomes,
    addTileMat = TRUE,
    addGeneScoreMat = TRUE,
    offsetPlus = 0,
    offsetMinus = 0,
    TileMatParams = list(tileSize = tile_size)
  )

  proj <- ArchRProject(
    ArrowFiles = arrow_files,
    outputDirectory = out_dir,
    geneAnnotation = geneAnnotation,
    genomeAnnotation = genomeAnnotation
  )
} else if (genome == "rn8") {

  load(
    "/root/custom_ArchR_genomes_and_annotations/rn8/rn8_ensembl116_ArchR_annotations.rda"
  )
  arrow_files <- createArrowFiles(
    inputFiles = inputs,
    geneAnnotation = geneAnnotation,
    genomeAnnotation = genomeAnnotation,
    sampleNames = names(inputs),
    minTSS = min_tss,
    minFrags = min_frags,
    maxFrags = 1e+07,
    excludeChr = exclude_chromosomes,
    addTileMat = TRUE,
    addGeneScoreMat = TRUE,
    offsetPlus = 0,
    offsetMinus = 0,
    TileMatParams = list(tileSize = tile_size)
  )

  proj <- ArchRProject(
    ArrowFiles = arrow_files,
    outputDirectory = out_dir,
    geneAnnotation = geneAnnotation,
    genomeAnnotation = genomeAnnotation
  )
} else {
  stop(
    "Genome not one of 'hg38', 'mm10', 'mm39', 'rnor6', 'rn8'; please supply a supported genome."
  )
}

# Add an additional Conditions column
for (run in runs) {
  proj$Condition[proj$Sample == run[1]] <- run[4]
  proj$SampleName[proj$Sample == run[1]] <- run[2]
}

# Filter on-tissue
all_ontissue <- c()
for (run in runs) {
  positions <- read.csv(run[5], header = FALSE)
  positions$V1 <- paste0(run[1], "#", positions$V1, "-1")
  on_tissue <- positions$V1 [which(positions$V2 == 1)]
  all_ontissue <- c(all_ontissue, on_tissue)
}

proj <- proj[proj$cellNames %in% all_ontissue]

submitted_samples <- vapply(runs, function(run) run[[1]], character(1))
if (anyDuplicated(submitted_samples)) {
  duplicated_samples <- unique(submitted_samples[duplicated(submitted_samples)])
  stop(
    "Run IDs must be unique. Duplicated run ID(s): ",
    paste(duplicated_samples, collapse = ", "),
    "."
  )
}

sample_counts <- table(as.character(proj$Sample))
print("++++ Retained cells per sample ++++")
print(sample_counts)

missing_samples <- setdiff(submitted_samples, names(sample_counts))
if (length(missing_samples) > 0) {
  stop(
    "Cannot continue because one or more submitted runs are absent from the ",
    "filtered ArchR project. Missing run(s): ",
    paste(missing_samples, collapse = ", "),
    ". Verify that every fragment file was aligned to the selected ",
    "genome assembly (", genome, ") and inspect the createArrowFiles log and ",
    "on-tissue barcode inputs for the missing run(s)."
  )
}

saveArchRProject(
  ArchRProj = proj, outputDirectory = paste0(project_name, "_ArchRProject")
)

# dimension reduction and clustering ------------------------------------------

proj <- addIterativeLSI(
  ArchRProj = proj,
  useMatrix = "TileMatrix",
  name = "IterativeLSI",
  iterations = lsi_iterations,
  clusterParams = list(
    resolution = c(lsi_resolution),
    sampleCells = 10000,
    n.start = 10
  ),
  varFeatures = lsi_varfeatures,
  dimsToUse = 1:max_dims,
  force = TRUE
)

if (length(sample_counts) > 1 && !disable_harmony) {
  proj <- addHarmony(
    ArchRProj = proj,
    reducedDims = "IterativeLSI",
    name = "Harmony",
    groupBy = "Sample",
    force = TRUE
  )
  name <- "Harmony"
} else {
  message("Skipping Harmony: ", if (disable_harmony) "disabled by parameter" else "single run")
  name <- "IterativeLSI"
}

proj <- ArchR::addClusters(
  input = proj,
  reducedDims = name,
  method = "Seurat",
  name = "Clusters",
  resolution = c(clustering_resolution),
  nOutlier = min_cells_cluster,
  maxClusters = max_clusters,
  force = TRUE
)
print(table(proj$Clusters))

proj <- ArchR::addUMAP(
  ArchRProj = proj,
  reducedDims = name,
  name = "UMAP",
  nNeighbors = 30,
  minDist = umap_mindist,
  metric = "cosine",
  force = TRUE
)

proj <- addImputeWeights(proj)

saveArchRProject(
  ArchRProj = proj, outputDirectory = paste0(project_name, "_ArchRProject")
)

conds <- strsplit(proj$Condition, split = "\\s|-")

fun1 <- function(lst, n) {
  sapply(lst, `[`, n)
}

for (i in seq_along(conds[[1]])) {
  proj <- addCellColData(
    proj,
    data = fun1(conds, i),
    name = paste0("condition_", i),
    cells = proj$cellNames,
    force = TRUE
  )
}
treatment <- names(getCellColData(proj))[
  grep("condition_", names(getCellColData(proj)))
]

print("++++ What treatments are in this project? ++++")
treatment

umap_plots <- c()
for (name in c("Clusters", "Sample")) {
  umap <- plot_umap(proj, name) # from utils
  umap_plots[[name]] <- umap
}

for (i in seq_along(treatment)) {
  umap <- plot_umap(proj, treatment[i]) # from utils
  umap_plots[[treatment[i]]] <- umap
}

save_paginated_batches(
  items = unname(umap_plots),
  output_stem = file.path(figures_dir, "umap_plots"),
  renderer = function(batch) {
    gridExtra::grid.arrange(grobs = batch, ncol = 2)
  },
  items_per_page = 4,
  width = 14,
  height = 12
)

# create seurat objects -------------------------------------------------------

# create metadata object for Seurat object
metadata <- getCellColData(ArchRProj = proj)
rownames(metadata) <- str_split_fixed(
  str_split_fixed(
    row.names(metadata),
    "#",
    2)[, 2],
  "-",
  2
)[, 1]
metadata["logn_nFrags"] <- log(metadata$nFrags)

# Read one chromosome at a time and impute bounded feature blocks across
# all cells, preserving the project's global imputation neighborhoods.
chunk_root <- tempfile(pattern = "gene_score_chunks_")
run_chunk_dirs <- write_gene_score_chunks(proj, runs, chunk_root)

print("++++ creating seurat objs ++++")

seurat_objs <- c()
for (run in runs) {
  chunk_files <- sort(list.files(
    run_chunk_dirs[[run[1]]],
    pattern = "^chunk_[0-9]+\\.rds$",
    full.names = TRUE
  ))
  if (length(chunk_files) == 0) {
    stop("No persisted gene chunks found for run: ", run[1])
  }
  run_chunks <- lapply(chunk_files, readRDS)
  matrix <- do.call(rbind, run_chunks)
  rm(run_chunks)

  obj <- build_atlas_seurat_object(
    run_id = run[1],
    matrix = matrix,
    metadata = metadata,
    spatial_path = run[6]
  )

  saveRDS(obj, file = paste0(run[1], "_SeuratObj.rds"))
  seurat_objs <- c(seurat_objs, obj)
  rm(matrix, obj)
  unlink(run_chunk_dirs[[run[1]]], recursive = TRUE)
  gc(verbose = FALSE)
}
unlink(chunk_root, recursive = TRUE)

print("++++ creating spatial plots ++++")

spatial_cluster_plots <- list()
for (i in seq_along(seurat_objs)) {
  plot <- plot_spatial(seurat_objs[[i]], unique(seurat_objs[[i]]$Sample))
  spatial_cluster_plots[[i]] <- plot
}

save_paginated_batches(
  items = spatial_cluster_plots,
  output_stem = file.path(figures_dir, "spatial_plots"),
  renderer = function(batch) {
    print(CombinePlots(batch, legend = "bottom"))
  },
  items_per_page = 4,
  width = 14,
  height = 12
)

print("++++ creating qc plots ++++")

# feature plot from utils
metrics <- c("TSSEnrichment", "nFrags", "logn_nFrags")
all_qc_plots <- list()
for (i in seq_along(metrics)) {
  spatial_qc_plots <- list()
  for (j in seq_along(seurat_objs)) {
    plot <- plot_feature(
      seurat_objs[[j]], metrics[i], unique(seurat_objs[[j]]$Sample)
    )
    spatial_qc_plots[[j]] <- plot
  }
  all_qc_plots[[i]] <- spatial_qc_plots
}

print("These are the available SeuratObjects:")
seurat_objs

all <-  list()
for (i in seq_along(seurat_objs)) {
  all[[i]] <- seurat_objs[[i]]
  all[[i]] <- RenameCells(
    all[[i]],
    new.names = paste0(
      unique(all[[i]]@meta.data$Sample),
      "#",
      colnames(all[[i]]),
      "-1"
    )
  )
}

qc_pages <- list()
for (i in seq_along(metrics)) {
  plot_batches <- split(
    all_qc_plots[[i]],
    ceiling(seq_along(all_qc_plots[[i]]) / 6)
  )
  for (plot_batch in plot_batches) {
    qc_pages <- c(qc_pages, list(plot_batch))
  }
}
save_paginated_batches(
  items = qc_pages,
  output_stem = file.path(figures_dir, "qc_plots"),
  renderer = function(batch) {
    gridExtra::grid.arrange(grobs = batch[[1]], ncol = 2)
  },
  items_per_page = 1,
  width = 14,
  height = 16
)

# save ArchR object
saveArchRProject(
  ArchRProj = proj, outputDirectory = paste0(project_name, "_ArchRProject")
)

############-------------Identifying Marker Genes------------##################
gene_ranking_cutoff <- "FDR <= 1 & Log2FC >= -Inf"

# per cluster

markersGS <- getMarkerFeatures(
  ArchRProj = proj,
  useMatrix = "GeneScoreMatrix",
  groupBy = "Clusters",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "ttest"
)

marker_list <- getMarkers(markersGS, cutOff = gene_ranking_cutoff)
marker_pvals <- tryCatch(
  SummarizedExperiment::assay(markersGS, "Pval"),
  error = function(e) NULL
)

if (!is.null(marker_pvals)) {
  marker_names <- SummarizedExperiment::rowData(markersGS)$name
  marker_groups <- names(marker_list)
  if (is.null(marker_groups)) {
    marker_groups <- seq_along(marker_list)
  }

  for (group in marker_groups) {
    marker_group <- marker_list[[group]]
    if (nrow(marker_group) == 0) {
      marker_list[[group]]$Pval <- numeric(0)
      next
    }

    pval_col <- if (is.character(group)) {
      match(group, colnames(marker_pvals))
    } else {
      as.integer(group)
    }

    if (is.na(pval_col)) {
      next
    }

    marker_ids <- if ("name" %in% colnames(marker_group)) {
      marker_group$name
    } else {
      rownames(marker_group)
    }
    marker_idx <- match(marker_ids, marker_names)
    marker_list[[group]]$Pval <- marker_pvals[marker_idx, pval_col]
  }
}
write.csv(
  marker_list,
  file = "ranked_genes_per_cluster.csv",
  row.names = FALSE
)

for (rd in names(proj@reducedDims)){
  if (rd == "Harmony") {
    proj <- addImputeWeights(proj, reducedDims = "Harmony")
  } else {
    proj <- addImputeWeights(proj)
  }
}
# save for shiny

heatmapGS <- plotMarkerHeatmap(
  seMarker = markersGS,
  cutOff = "Pval <= 0.05 & Log2FC >= 0.10",
  log2Norm = TRUE,
  scaleTo = 10^4,
  scaleRows = TRUE,
  plotLog2FC = FALSE,
  returnMatrix = TRUE,
  transpose = FALSE
)

write.csv(heatmapGS, "genes_per_cluster_hm.csv")

######################### Plot marker genes ###################################

heatmaps <- list()

# recompute for heatmap plot
gene_cutoff <- "Pval <= 0.05 & Log2FC >= 0.1"
heatmap_gs_plotting <- plotMarkerHeatmap(
  seMarker = markersGS,
  cutOff = gene_cutoff,
  log2Norm = TRUE,
  scaleTo = 10^4,
  scaleRows = TRUE,
  plotLog2FC = FALSE,
  transpose = TRUE
)
# save for plotting with peaks and motifs
gene_hm <- ComplexHeatmap::draw(
  heatmap_gs_plotting,
  heatmap_legend_side = "bot",
  annotation_legend_side = "bot",
  column_title = paste0("Marker genes (", gene_cutoff, ")"),
  column_title_gp = gpar(fontsize = 12)
)
heatmaps[[1]] <- gene_hm

##############################################################################

# per sample

######-----------Identifying Marker Genes-------------#######

if (length(unique(proj$Sample)) > 1) {

  markersGS <- getMarkerFeatures(
    ArchRProj = proj,
    useMatrix = "GeneScoreMatrix",
    groupBy = "Sample",
    bias = c("TSSEnrichment", "log10(nFrags)"),
    testMethod = "ttest",
  )

  marker_list <- getMarkers(markersGS, cutOff = gene_ranking_cutoff)
  marker_pvals <- tryCatch(
    SummarizedExperiment::assay(markersGS, "Pval"),
    error = function(e) NULL
  )

  if (!is.null(marker_pvals)) {
    marker_names <- SummarizedExperiment::rowData(markersGS)$name
    marker_groups <- names(marker_list)
    if (is.null(marker_groups)) {
      marker_groups <- seq_along(marker_list)
    }

    for (group in marker_groups) {
      marker_group <- marker_list[[group]]
      if (nrow(marker_group) == 0) {
        marker_list[[group]]$Pval <- numeric(0)
        next
      }

      pval_col <- if (is.character(group)) {
        match(group, colnames(marker_pvals))
      } else {
        as.integer(group)
      }

      if (is.na(pval_col)) {
        next
      }

      marker_ids <- if ("name" %in% colnames(marker_group)) {
        marker_group$name
      } else {
        rownames(marker_group)
      }
      marker_idx <- match(marker_ids, marker_names)
      marker_list[[group]]$Pval <- marker_pvals[marker_idx, pval_col]
    }
  }
  write.csv(
    marker_list,
    file = "ranked_genes_per_sample.csv",
    row.names = FALSE
  )
  for (rd in names(proj@reducedDims)) {
    if (rd == "Harmony") {
      proj <- addImputeWeights(proj, reducedDims = "Harmony")
    } else {
      proj <- addImputeWeights(proj)
    }
  }
  # save for shiny
  heatmapGS <- plotMarkerHeatmap(
    seMarker = markersGS,
    cutOff = "Pval <= 0.05 & Log2FC >= 0.10",
    plotLog2FC = TRUE,
    transpose = FALSE,
    returnMatrix = TRUE
  )
  write.csv(heatmapGS, "genes_per_sample_hm.csv")

} else {
  heatmapGS <- "There are not enough samples to be compared with!"
}

# per treatment
######---------------------Identifying Marker Genes----------------------######
if (length(unique(proj$Condition)) > 1) {

  for (i in seq_along(treatment)) {

    markersGS <- getMarkerFeatures(
      ArchRProj = proj,
      useMatrix = "GeneScoreMatrix",
      groupBy = treatment[i],
      bias = c("TSSEnrichment", "log10(nFrags)"),
      testMethod = "ttest",
    )

    marker_list <- getMarkers(markersGS, cutOff = gene_ranking_cutoff)
    marker_pvals <- tryCatch(
      SummarizedExperiment::assay(markersGS, "Pval"),
      error = function(e) NULL
    )

    if (!is.null(marker_pvals)) {
      marker_names <- SummarizedExperiment::rowData(markersGS)$name
      marker_groups <- names(marker_list)
      if (is.null(marker_groups)) {
        marker_groups <- seq_along(marker_list)
      }

      for (group in marker_groups) {
        marker_group <- marker_list[[group]]
        if (nrow(marker_group) == 0) {
          marker_list[[group]]$Pval <- numeric(0)
          next
        }

        pval_col <- if (is.character(group)) {
          match(group, colnames(marker_pvals))
        } else {
          as.integer(group)
        }

        if (is.na(pval_col)) {
          next
        }

        marker_ids <- if ("name" %in% colnames(marker_group)) {
          marker_group$name
        } else {
          rownames(marker_group)
        }
        marker_idx <- match(marker_ids, marker_names)
        marker_list[[group]]$Pval <- marker_pvals[marker_idx, pval_col]
      }
    }
    write.csv(
      marker_list,
      file = paste0("ranked_genes_per_condition_", i, ".csv"),
      row.names = FALSE
    )

    for (rd in names(proj@reducedDims)) {
      if (rd == "Harmony") {
        proj <- addImputeWeights(proj, reducedDims = "Harmony")
      } else {
        proj <- addImputeWeights(proj)
      }
    }

    # save for shiny
    heatmapGS <- plotMarkerHeatmap(
      seMarker = markersGS,
      cutOff = "Pval <= 0.05 & Log2FC >= 0.10",
      plotLog2FC = TRUE,
      transpose = FALSE,
      returnMatrix = TRUE
    )
    write.csv(heatmapGS, paste0("genes_per_condition_", i, "_hm.csv"))
  }
} else {
  heatmapGS <- "There are not enough Conditions to be compared with!"
}

# Volcano plots for genes
if (length(unique(proj$Condition)) > 1) {
  empty_gene <- find_empty_gene_features(proj)
  for (j in seq_along(treatment)) {

    ncells <- length(proj$cellNames)
    markerList <- getMarkerFeatures(
      ArchRProj = proj,
      useMatrix = "GeneScoreMatrix",
      groupBy = treatment[j],
      bias = c("TSSEnrichment", "log10(nFrags)"),
      maxCells = ncells,
      normBy = "none",
      testMethod = "ttest"
    )

    req_DF <- as.data.frame(getCellColData(proj))
    df1 <- table(req_DF$Clusters, req_DF[, treatment[j]])
    distr <- as.data.frame.matrix(round(prop.table(as.matrix(df1), 1), 2))

    lst <- list()
    for (i in 1:nrow(distr)) {
      row <- distr[i, ]
      if (
        sum(unname(unlist(row)) >= 0.90) == 1
      ) {
        lst[[i]] <- rownames(row)
      }
    }
    not_req_list <- unlist(lst)

    req_clusters <- unique(proj$Clusters)
    req_clusters <- req_clusters[
      order(as.numeric(gsub("C", "", req_clusters)))
    ]
    req_clusters <- req_clusters[which(!req_clusters %in% not_req_list)]
    markerList_C <- list()

    for (cluster in req_clusters) {

      idxSample <- BiocGenerics::which(proj$Clusters == cluster)
      cellsSample <- proj$cellNames[idxSample]
      proj_cluster <- proj[cellsSample, ]
      cluster_ncells <- length(proj_cluster$cellNames)

      # per each cluster separately
      cluster_markers <- safe_get_marker_features(
        ArchRProj = proj_cluster,
        useMatrix = "GeneScoreMatrix",
        groupBy = treatment[j],
        bias = c("TSSEnrichment", "log10(nFrags)"),
        maxCells = cluster_ncells,
        normBy = "none",
        testMethod = "ttest",
        context = paste0(
          "gene marker analysis for ", treatment[j], " in cluster ", cluster
        )
      )
      if (!is.null(cluster_markers)) {
        markerList_C[[cluster]] <- cluster_markers
      }
    }
    req_clusters <- names(markerList_C)

    markerList_df1 <- assay(markerList, "Log2FC")
    markerList_df2 <- assay(markerList, "Pval")
    markerList_df3 <- assay(markerList, "FDR")

    conditions <- sort(unique(proj@cellColData[treatment[j]][, 1]))
    markerList_df <- list()

    for (cond in conditions){
      markerList_df[[cond]] <- DataFrame(
        markerList_df1[, cond],
        markerList_df2[, cond],
        markerList_df3[, cond]
      )
      markerList_df[[cond]] <- as.data.frame(markerList_df[[cond]])
      markerList_df[[cond]]$genes <- rowData(markerList)$name
      markerList_df[[cond]]$cluster <- rep(
        "All", length(rownames(markerList_df[[cond]]))
      )
      colnames(markerList_df[[cond]]) <- c(
        "Log2FC", "p_val", "p_val_adj", "gene", "cluster"
      )
    }

    # per cluster
    markerList_df1_C <- list()
    markerList_df2_C <- list()
    markerList_df3_C <- list()
    markerList_df_C <- list()

    for (i in seq_along(req_clusters)) {

      cluster <- req_clusters[i]
      markerList_df1_C[[i]] <- assay(markerList_C[[i]], "Log2FC")
      markerList_df2_C[[i]] <- assay(markerList_C[[i]], "Pval")
      markerList_df3_C[[i]] <- assay(markerList_C[[i]], "FDR")

      # Preserve all condition names for the subsequent Map/rbind merge.
      # A cluster can lack a condition even when the full project contains it.
      markerList_df_C[[i]] <- lapply(
        markerList_df, function(x) x[0, , drop = FALSE]
      )
      available_conditions <- Reduce(intersect, list(
        colnames(markerList_df1_C[[i]]),
        colnames(markerList_df2_C[[i]]),
        colnames(markerList_df3_C[[i]])
      ))
      missing_conditions <- setdiff(conditions, available_conditions)
      if (length(missing_conditions) > 0) {
        message("Skipping unavailable marker comparisons for ", treatment[j],
                " in cluster ", cluster, ": ",
                paste(missing_conditions, collapse = ", "))
      }

      for (cond in intersect(conditions, available_conditions)) {

        markerList_df_C[[i]][[cond]] <- DataFrame(
          markerList_df1_C[[i]][, cond],
          markerList_df2_C[[i]][, cond],
          markerList_df3_C[[i]][, cond]
        )

        markerList_df_C[[i]][[cond]] <- as.data.frame(
          markerList_df_C[[i]][[cond]]
        )
        markerList_df_C[[i]][[cond]]$genes <- rowData(markerList_C[[i]])$name
        markerList_df_C[[i]][[cond]]$cluster <- rep(
          cluster, dim(markerList_df_C[[i]][[cond]])[1]
        )
        colnames(markerList_df_C[[i]][[cond]]) <- c(
          "Log2FC", "p_val", "p_val_adj", "gene", "cluster"
        )
      }
    }

    if (length(markerList_df_C) > 0) {
      names(markerList_df_C) <- req_clusters
      markersGS_merged_df <- do.call(Map, c(f = rbind, markerList_df_C))
    } else {
      markersGS_merged_df <- lapply(
        markerList_df,
        function(marker_df) marker_df[0, , drop = FALSE]
      )
    }

    # also data frame for all clusters together needs to be added
    for (cond in conditions) {
      others <- paste(
        colnames(markerList)[cond != (colnames(markerList))], collapse = "|"
      )
      markersGS_merged_df[[cond]] <- rbind(
        markerList_df[[cond]], markersGS_merged_df[[cond]]
      )

      # remove empty genes
      markersGS_merged_df[[cond]] <- markersGS_merged_df[[cond]][which(
        !markersGS_merged_df[[cond]]$gene %in% empty_gene
      ), ]

      # remove na values
      markersGS_merged_df[[cond]] <- na.omit(markersGS_merged_df[[cond]])

      # remove FDR equal to 0
      markersGS_merged_df[[cond]] <- markersGS_merged_df[[cond]][
        which(!markersGS_merged_df[[cond]]$p_val_adj == 0),
      ]

      # make logfc limiation between 1 and -1
      markersGS_merged_df[[cond]] <- markersGS_merged_df[[cond]][
        which(abs(markersGS_merged_df[[cond]]$Log2FC) < 1.2),
      ]

      markersGS_merged_df[[cond]]$Significance <- ifelse(
        markersGS_merged_df[[cond]]$p_val < 10^-2,
        ifelse(
          markersGS_merged_df[[cond]]$Log2FC > 0.0,
          cond,
          others
        ),
        "Not siginficant"
      )

      de <- list()
      de[[cond]] <- markersGS_merged_df[[cond]]

      write.table(
        de[[cond]],
        paste0(
          "volcanoMarkers_genes_",
          j,
          "_",
          cond,
          ".csv"
        ),
        sep = ",",
        quote = FALSE,
        row.names = FALSE
      )

      print(
        paste0(
          "writing volcanoMarkers_genes_", j, "_", cond, ".csv is done!"
        )
      )

      features <- unique(de[[cond]]$cluster)
      volcano_plots <- list()
      for (i in seq_along(features)) {
        volcano_plots[[i]] <- scvolcano(
          de[[cond]], cond, others, features[[i]], fc_col = "Log2FC"
        )
      }

      pdf(file.path(figures_dir, paste0("volcano_plots_", cond, ".pdf")))
      for (plot in volcano_plots) {
        print(plot)
      }
      dev.off()
    }
  }

} else {
  de <- "There are not enough conditions to be compared with!"
}

UMAPHarmony <- getEmbedding(
  ArchRProj = proj, embedding = "UMAP", returnDF = TRUE
)
write.csv(UMAPHarmony, "UMAPHarmony.csv")

saveArchRProject(
  ArchRProj = proj, outputDirectory = paste0(project_name, "_ArchRProject")
)

# sometimes we get outofMemory error; number of threads here:
addArchRThreads(threads = num_threads)

# peak calling with MACS2 for clusters-----------------------------------------

proj <- addGroupCoverages(
  ArchRProj = proj,
  groupBy = "Clusters",
  maxCells = 1500,
  force = TRUE
)

# get genome size
if (genome == "hg38") {
  genome_size <- 3.3e+09
} else if (genome == "mm10") {
  genome_size <- 3.0e+09
} else if (genome == "mm39") {
  genome_size <- 2.7e+09
} else if (genome == "rnor6") {
  genome_size <- 2.9e+09
} else if (genome == "rn8") {
  genome_size <- 2.8e+09
} else {
  stop(
    "No genome size configured for genome: ", genome
  )
}

pathToMacs2 <- findMacs2()
proj <- addReproduciblePeakSet(
  ArchRProj = proj,
  groupBy = "Clusters",
  pathToMacs2 = pathToMacs2,
  genomeSize = genome_size,
  maxPeaks = 300000,
  force = TRUE
)
proj <- addPeakMatrix(proj, force = TRUE)
export_peak_beds_by_group(proj, "cluster", output_root)

# save run data in medians.csv
metadata <- getCellColData(ArchRProj = proj)
tss <- aggregate(
  metadata@listData$TSSEnrichment,
  by = list(metadata@listData$Sample),
  FUN = median
)
nfrags <- aggregate(
  metadata@listData$nFrags,
  by = list(metadata@listData$Sample),
  FUN = median
)
conditions <- aggregate(
  metadata@listData$Condition,
  by = list(metadata@listData$Sample),
  FUN = max
)
frip <- aggregate(
  metadata@listData$FRIP,
  by = list(metadata@listData$Sample),
  FUN = median
)
frip$x <- round(frip$x, 4)
list_dfs <- list(tss, nfrags, frip, conditions)
merged_df <- Reduce(
  function(x, y) merge(x, y, by = "Group.1", all = TRUE), list_dfs
)
names(merged_df) <- c(
  "run_id", "median_TSS", "median_fragments", "median_FRIP", "condition"
)
write.csv(merged_df, file = "medians.csv", row.names = FALSE)

# Motif enrichment (Deviation)

proj <- add_motif_annotations(proj, genome) # from utils

saveArchRProject(
  ArchRProj = proj, outputDirectory = paste0(project_name, "_ArchRProject")
)

######################### get marker peaks, save ##############################

normalize_marker_table <- function(marker_table) {
  if (is.null(marker_table)) {
    return(data.frame(stringsAsFactors = FALSE))
  }

  if (is.data.frame(marker_table) || methods::is(marker_table, "DataFrame")) {
    return(as.data.frame(marker_table))
  }

  if (is.list(marker_table)) {
    marker_table <- Filter(Negate(is.null), marker_table)
    if (length(marker_table) == 0) {
      return(data.frame(stringsAsFactors = FALSE))
    }

    marker_table <- Map(function(group_name, x) {
      x_df <- tryCatch(
        as.data.frame(x),
        error = function(e) NULL
      )
      if (is.null(x_df) || !isTRUE(nrow(x_df) > 0)) {
        return(NULL)
      }
      x_df$group <- group_name
      x_df
    }, names(marker_table), marker_table)

    marker_table <- Filter(Negate(is.null), marker_table)
    if (length(marker_table) == 0) {
      return(data.frame(stringsAsFactors = FALSE))
    }

    return(do.call(rbind, marker_table))
  }

  tryCatch(
    as.data.frame(marker_table),
    error = function(e) data.frame(stringsAsFactors = FALSE)
  )
}

peak_data <- data.frame(proj@peakSet@ranges, proj@peakSet@elementMetadata)

# clusters
markers_peaks_c <- getMarkerFeatures(
  ArchRProj = proj,
  useMatrix = "PeakMatrix",
  groupBy = "Clusters",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  k = 100,
  testMethod = "wilcoxon"
)

peak_marker_list_c <- getMarkers(
  markers_peaks_c, cutOff = "Pval <= 0.05 & Log2FC >= 0.1"
)
peak_marker_list_c <- normalize_marker_table(peak_marker_list_c)
has_markers_c <- isTRUE(nrow(peak_marker_list_c) > 0) &&
  all(c("start", "end") %in% colnames(peak_marker_list_c))
write.csv(
  peak_marker_list_c,
  file = "marker_peaks_per_cluster.csv",
  row.names = FALSE
)

total_peaks_c <- if (!has_markers_c) {
  data.frame(stringsAsFactors = FALSE)
} else {
  merge(peak_data, peak_marker_list_c, by = c("start", "end"))
}
write.csv(
  total_peaks_c, file = "complete_peak_list_cluster.csv", row.names = FALSE
)

# samples
markers_peaks_s <- getMarkerFeatures(
  ArchRProj = proj,
  useMatrix = "PeakMatrix",
  groupBy = "Sample",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  k = 100,
  testMethod = "wilcoxon"
)

peak_marker_list_s <- getMarkers(
  markers_peaks_s, cutOff = "Pval <= 0.05 & Log2FC >= 0.1"
)
peak_marker_list_s <- normalize_marker_table(peak_marker_list_s)
has_markers_s <- isTRUE(nrow(peak_marker_list_s) > 0) &&
  all(c("start", "end") %in% colnames(peak_marker_list_s))

write.csv(
  peak_marker_list_s,
  file = "marker_peaks_per_sample.csv",
  row.names = FALSE
)

total_peaks_s <- if (!has_markers_s) {
  data.frame(stringsAsFactors = FALSE)
} else {
  merge(peak_data, peak_marker_list_s, by = c("start", "end"))
}
write.csv(
  total_peaks_s, file = "complete_peak_list_sample.csv", row.names = FALSE
)

# treatment
if (length(unique(proj$Condition)) > 1) {
  for (i in seq_along(treatment)) {

    marker_peaks_t <- getMarkerFeatures(
      ArchRProj = proj,
      useMatrix = "PeakMatrix",
      groupBy = treatment[i],
      bias = c("TSSEnrichment", "log10(nFrags)"),
      k = 100,
      testMethod = "wilcoxon"
    )

    peak_marker_list_t <- getMarkers(
      marker_peaks_t, cutOff = "Pval <= 0.05 & Log2FC >= 0.1"
    )
    peak_marker_list_t <- normalize_marker_table(peak_marker_list_t)
    has_markers_t <- isTRUE(nrow(peak_marker_list_t) > 0) &&
      all(c("start", "end") %in% colnames(peak_marker_list_t))
    write.csv(
      peak_marker_list_t,
      file = paste0("marker_peaks_per_condition-", i, ".csv"),
      row.names = FALSE
    )

    total_peaks_t <- if (!has_markers_t) {
      data.frame(stringsAsFactors = FALSE)
    } else {
      merge(
        peak_data, peak_marker_list_t, by = c("start", "end")
      )
    }
    write.csv(
      total_peaks_t,
      file = paste0("complete_peak_list_condition-", i, ".csv"),
      row.names = FALSE
    )
  }
}

peak_cutoff <- "Pval <= 0.05 & Log2FC >= 0.1"
if (!has_markers_c) {
  message(
    "Skipping peak heatmap plot because no cluster marker peaks passed ",
    peak_cutoff,
    "."
  )
} else {
  heatmap_peaks <- plotMarkerHeatmap(
    seMarker = markers_peaks_c,
    cutOff = peak_cutoff,
    transpose = TRUE
  )

  peak_hm <- ComplexHeatmap::draw(
    heatmap_peaks,
    heatmap_legend_side = "bot",
    annotation_legend_side = "bot",
    column_title = paste0("Marker peaks (", peak_cutoff, ")"),
    column_title_gp = gpar(fontsize = 12)
  )

  heatmaps[[2]] <- peak_hm
}

motifs_cutoff <- "Pval <= 0.05 & Log2FC >= 0.1"
enriched_motifs_c <- get_enriched_motifs(
  proj = proj,
  marker_peaks = markers_peaks_c,
  cutoff = motifs_cutoff
)

write.csv(enriched_motifs_c$enrich_df, file = "enrichedMotifs_cluster.csv")
write.csv(enriched_motifs_c$heatmap_em, "motif_per_cluster_hm.csv")
if (!isTRUE(enriched_motifs_c$has_enrichment)) {
  message("No enrichments found; wrote empty motif_per_cluster_hm.csv.")
}

if (isTRUE(enriched_motifs_c$has_enrichment)) {
  heatmap_plot <- plotEnrichHeatmap(
    enriched_motifs_c$enrich_motifs,
    transpose = TRUE,
    n = 50,
    cutOff = 2
  )

  heatmap_motifs <- ComplexHeatmap::draw(
    heatmap_plot,
    heatmap_legend_side = "bottom",
    column_title = paste0("Marker motifs (", motifs_cutoff, ")"),
    column_title_gp = gpar(fontsize = 12)
  )

  heatmaps[[3]] <- heatmap_motifs
} else {
  message("Skipping motif heatmap plot: no enrichments found.")
}

print("+++++++++++creating heatmap plots++++++++++++++")

pdf(file.path(figures_dir, "heatmaps_all.pdf"))
for (i in seq_along(heatmaps)) {
  print(heatmaps[[i]])
}
dev.off()

###############################################################################

######################## Add Motifs Matrix and Projections ####################

proj <- addBgdPeaks(proj, force = TRUE)
proj <- addDeviationsMatrix(
  ArchRProj = proj,
  peakAnnotation = "Motif",
  force = TRUE
)
markersMotifs <- getMarkerFeatures(
  ArchRProj = proj,
  useMatrix = "MotifMatrix",
  groupBy = "Clusters",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon",
  useSeqnames = "z"
)

# create deviation score
markerMotifsList <- getMarkers(
  markersMotifs, cutOff = "FDR < 0.9 & MeanDiff >= 0"
)
print(paste0(
  "Number of marker motifs: ", length(markerMotifsList)
))

motifs <- list()
for (i in seq_len(length(markerMotifsList))) {
  if (length(markerMotifsList[[i]]$name) > 1) {
    motifs <- c(motifs, markerMotifsList[[i]]$name)
  }
}

motif_cell_names <- rownames(getCellColData(proj))
dev_score <- NULL

if (length(motifs) > 1) {
  print("Creating deviation score for motifs...")
  motifs <- unlist(motifs)
  motifs <- paste0("z:", motifs)
  motifs <- unique(motifs)

  proj <- addImputeWeights(proj)

  dev_score <- getDeviation_ArchR(
    ArchRProj = proj,
    name = motifs,
    imputeWeights = getImputeWeights(proj)
  )

  # Keep undefined deviations as NA (written as NaN); never coerce them to
  # 0, which the sparse conversion below would drop as structural zeros.
}

if (is.null(dev_score)) {
  message("No marker motifs available for deviation scoring.")
  dev_score <- matrix(
    numeric(0),
    nrow = 0,
    ncol = length(motif_cell_names),
    dimnames = list(character(0), motif_cell_names)
  )
}

dev_score2 <- dev_score[
  !is.infinite(rowSums(dev_score, na.rm = TRUE)), , drop = FALSE
]
colnames(dev_score2) <- motif_cell_names
print(paste0(
  "Number of motifs not infinite: ", nrow(dev_score2)
))

# remove motifs with no non-zero deviation in any cell
all_zero <- names(which(rowSums(dev_score2 != 0, na.rm = TRUE) == 0))
dev_score2 <- dev_score2[
  which(!rownames(dev_score2) %in% c(all_zero)),
  ,
  drop = FALSE
]
print(paste0(
  "Number of motifs after removing 0 deviations: ", nrow(dev_score2)
))

if (nrow(dev_score2) == 0) {
  message(
    "No motif deviation features remain after filtering; adding a zero-valued ",
    "placeholder feature for downstream Seurat and h5ad conversion."
  )
  dev_score2 <- matrix(
    0,
    nrow = 2,
    ncol = length(motif_cell_names),
    dimnames = list(
      c(
        "no-motif-deviation-features-1",
        "no-motif-deviation-features-2"
      ),
      motif_cell_names
    )
  )
}

# convert to dgCmatrix; NA/NaN entries are stored explicitly, not dropped
dev_score3 <- Matrix(as.matrix(dev_score2), sparse = TRUE)

# create metadata object for Seurat object
metadata <- getCellColData(ArchRProj = proj)
rownames(metadata) <- str_split_fixed(
  str_split_fixed(row.names(metadata), "#", 2)[, 2],
  "-",
  2
)[, 1]
metadata["logn_nFrags"] <- log(metadata$nFrags)

# create motif seurat objects -------------

seurat_objs <- c()

for (run in runs) {

  obj <- build_atlas_seurat_object(
    run_id = run[1],
    matrix = dev_score3,
    metadata = metadata,
    spatial_path = run[6]
  )

  saveRDS(obj, file = paste0(run[1], "_SeuratObjMotif.rds"))
  seurat_objs <- c(seurat_objs, obj)
}

print("These are the available seurat_objMotifs.")
seurat_objs

all_m <-  list()
for (i in seq_along(seurat_objs)) {
  all_m[[i]] <- seurat_objs[[i]]

  all_m[[i]] <- Seurat::RenameCells(
    all_m[[i]],
    new.names = paste0(
      unique(all_m[[i]]@meta.data$Sample),
      "#",
      colnames(all_m[[i]]),
      "-1"
    )
  )
}

# peak calling with MACS2 for Sample -------------------------------------------

if (length(unique(proj$Sample)) > 1) {

  proj <- addGroupCoverages(
    ArchRProj = proj,
    groupBy = "Sample",
    maxCells = 1500,
    force = TRUE
  )

  proj <- addReproduciblePeakSet(
    ArchRProj = proj,
    groupBy = "Sample",
    pathToMacs2 = pathToMacs2,
    genomeSize = genome_size,
    maxPeaks = 300000,
    force = TRUE
  )
  proj <- addPeakMatrix(proj, force = TRUE)
  export_peak_beds_by_group(proj, "sample", output_root)

  proj <- add_motif_annotations(proj, genome) # from utils

  saveArchRProject(
    ArchRProj = proj, outputDirectory = paste0(project_name, "_ArchRProject")
  )

  markersPeaks <- getMarkerFeatures(
    ArchRProj = proj,
    useMatrix = "PeakMatrix",
    groupBy = "Sample",
    bias = c("TSSEnrichment", "log10(nFrags)"),
    k = 100,
    testMethod = "wilcoxon"
  )
  enriched_motifs_s <- get_enriched_motifs(
    proj = proj,
    marker_peaks = markersPeaks,
    cutoff = "Pval <= 0.05 & Log2FC >= 0.1"
  )

  write.csv(enriched_motifs_s$enrich_df, file = "enrichedMotifs_sample.csv")
  write.csv(enriched_motifs_s$heatmap_em, "motif_per_sample_hm.csv")
  if (!isTRUE(enriched_motifs_s$has_enrichment)) {
    message("No enrichments found; wrote empty motif_per_sample_hm.csv.")
  }

  nSamples <- length(unique(proj$Sample))

} else {
  enrichMotifs <- "There are not enough samples to be compared with!"
  heatmapEM <- "There are not enough samples to be compared with!"
}

# peak calling with MACS2 for treatment ---------------------------------------
if (length(unique(proj$Condition)) > 1) {
  for (i in seq_along(treatment)) {

    proj <- addGroupCoverages(
      ArchRProj = proj,
      groupBy = treatment[i],
      maxCells = 1500,
      force = TRUE
    )

    proj <- addReproduciblePeakSet(
      ArchRProj = proj,
      groupBy = treatment[i],
      pathToMacs2 = pathToMacs2,
      genomeSize = genome_size,
      maxPeaks = 300000,
      force = TRUE
    )
    proj <- addPeakMatrix(proj, force = TRUE)
    condition_group_label <- if (length(treatment) == 1) {
      "condition"
    } else {
      paste0("condition_", i)
    }
    export_peak_beds_by_group(proj, condition_group_label, output_root)

    proj <- add_motif_annotations(proj, genome) # from utils

    # save ArchR object
    saveArchRProject(
      ArchRProj = proj, outputDirectory = paste0(project_name, "_ArchRProject")
    )
  }

  for (i in seq_along(treatment)) {

    markersPeaks <- getMarkerFeatures(
      ArchRProj = proj,
      useMatrix = "PeakMatrix",
      groupBy = treatment[i],
      bias = c("TSSEnrichment", "log10(nFrags)"),
      k = 100,
      testMethod = "wilcoxon"
    )

    enriched_motifs_t <- get_enriched_motifs(
      proj = proj,
      marker_peaks = markersPeaks,
      cutoff = "Pval <= 0.05 & Log2FC >= 0.1"
    )

    write.csv(
      enriched_motifs_t$enrich_df,
      file = paste0("enrichedMotifs_condition_", i, ".csv")
    )
    write.csv(
      enriched_motifs_t$heatmap_em,
      paste0("motif_per_condition_", i, "_hm.csv")
    )
    if (!isTRUE(enriched_motifs_t$has_enrichment)) {
      message(
        "No enrichments found; wrote empty ",
        paste0("motif_per_condition_", i, "_hm.csv"),
        "."
      )
    }
  }
} else {
  enrichMotifs <- "There are not enough conditions to be compared with!"
  heatmapEM <- "There are not enough conditions to be compared with!"
}

# Volcano plots for motifs -----------------------------------------------------
if (length(unique(proj$Condition)) > 1) {
  for (j in seq_along(treatment)) {

    ncells <- length(proj$cellNames)

    # all clusters together
    markersMotifs <- getMarkerFeatures(
      ArchRProj = proj,
      useMatrix = "MotifMatrix",
      groupBy = treatment[j],
      bias = c("TSSEnrichment", "log10(nFrags)"),
      testMethod = "wilcoxon",
      useSeqnames = "z",
      maxCells = 5000,
      normBy = "none"
    )

    req_DF <- as.data.frame(getCellColData(proj))
    df1 <- table(req_DF$Clusters, req_DF[, treatment[j]])
    distr <- as.data.frame.matrix(round(prop.table(as.matrix(df1), 1), 2))
    lst <- list()

    for (i in 1:nrow(distr)) {
      row <- distr[i, ]
      if (
        sum(unname(unlist(row)) >= 0.90) == 1) {
        rownames(row) -> lst[[i]]
      }
    }
    not_req_list <- unlist(lst)

    req_clusters <- unique(proj$Clusters)
    req_clusters <- req_clusters[order(as.numeric(gsub("C", "", req_clusters)))]
    req_clusters <- req_clusters[which(!req_clusters %in% not_req_list)]

    markersMotifs_C <- list()

    for (cluster in req_clusters) {

      idxSample <- BiocGenerics::which(proj$Clusters == cluster)

      cellsSample <- proj$cellNames[idxSample]
      proj_cluster <- proj[cellsSample, ]
      cluster_ncells <- length(proj_cluster$cellNames)

      # per each cluster separately
      cluster_markers <- safe_get_marker_features(
        ArchRProj = proj_cluster,
        useMatrix = "MotifMatrix",
        groupBy = treatment[j],
        bias = c("TSSEnrichment", "log10(nFrags)"),
        maxCells = cluster_ncells,
        normBy = "none",
        testMethod = "wilcoxon",
        context = paste0(
          "motif marker analysis for ", treatment[j], " in cluster ", cluster
        )
      )
      if (!is.null(cluster_markers)) {
        markersMotifs_C[[cluster]] <- cluster_markers
      }
    }
    req_clusters <- names(markersMotifs_C)
    dev_score <- getDeviation_ArchR(
      ArchRProj = proj,
      name = motifs,
      imputeWeights = getImputeWeights(proj)
    )
    empty_motif_idx <- which(rowSums(dev_score != 0, na.rm = TRUE) == 0)
    empty_motif <- rownames(dev_score)[empty_motif_idx] 

    markersMotifs_df1 <- assay(markersMotifs, "MeanDiff")
    markersMotifs_df2 <- assay(markersMotifs, "Pval")
    markersMotifs_df3 <- assay(markersMotifs, "FDR")

    conditions <- sort(unique(proj@cellColData[treatment[j]][, 1]))
    markersMotifs_df <- list()

    for (cond in conditions) {

      markersMotifs_df[[cond]] <- DataFrame(
        markersMotifs_df1[[cond]],
        markersMotifs_df2[[cond]],
        markersMotifs_df3[[cond]]
      )
      markersMotifs_df[[cond]] <- as.data.frame(markersMotifs_df[[cond]])
      markersMotifs_df[[cond]]$genes <- rowData(markersMotifs)$name
      markersMotifs_df[[cond]]$cluster <- rep(
        "All",
        length(rownames(markersMotifs_df[[cond]]))
      )
      colnames(markersMotifs_df[[cond]]) <- c(
        "MeanDiff", "p_val", "p_val_adj", "gene", "cluster"
      )
    }

    # percluster
    markersMotifs_df1_C <- list()
    markersMotifs_df2_C <- list()
    markersMotifs_df3_C <- list()
    markersMotifs_df_C <- list()

    for (i in seq_along(req_clusters)) {

      cluster <- req_clusters[i]

      markersMotifs_df1_C[[i]] <- assay(markersMotifs_C[[i]], "MeanDiff")
      markersMotifs_df2_C[[i]] <- assay(markersMotifs_C[[i]], "Pval")
      markersMotifs_df3_C[[i]] <- assay(markersMotifs_C[[i]], "FDR")

      # Preserve all condition names for the subsequent Map/rbind merge.
      # A cluster can lack a condition even when the full project contains it.
      markersMotifs_df_C[[i]] <- lapply(
        markersMotifs_df, function(x) x[0, , drop = FALSE]
      )
      available_conditions <- Reduce(intersect, list(
        colnames(markersMotifs_df1_C[[i]]),
        colnames(markersMotifs_df2_C[[i]]),
        colnames(markersMotifs_df3_C[[i]])
      ))
      missing_conditions <- setdiff(conditions, available_conditions)
      if (length(missing_conditions) > 0) {
        message("Skipping unavailable marker comparisons for ", treatment[j],
                " in cluster ", cluster, ": ",
                paste(missing_conditions, collapse = ", "))
      }

      for (cond in intersect(conditions, available_conditions)){

        markersMotifs_df_C[[i]][[cond]] <- DataFrame(
          markersMotifs_df1_C[[i]][, cond],
          markersMotifs_df2_C[[i]][, cond],
          markersMotifs_df3_C[[i]][, cond]
        )
        markersMotifs_df_C[[i]][[cond]] <- as.data.frame(
          markersMotifs_df_C[[i]][[cond]]
        )
        markersMotifs_df_C[[i]][[cond]]$genes <- rowData(
          markersMotifs_C[[i]]
        )$name
        markersMotifs_df_C[[i]][[cond]]$cluster <- rep(
          cluster, dim(markersMotifs_df_C[[i]][[cond]])[1]
        )
        colnames(markersMotifs_df_C[[i]][[cond]]) <- c(
          "MeanDiff", "p_val", "p_val_adj", "gene", "cluster"
        )
      }
    }
    if (length(markersMotifs_df_C) > 0) {
      names(markersMotifs_df_C) <- req_clusters
      markersMotifs_merged_df <- do.call(Map, c(f = rbind, markersMotifs_df_C))
    } else {
      markersMotifs_merged_df <- lapply(
        markersMotifs_df,
        function(marker_df) marker_df[0, , drop = FALSE]
      )
    }

    # also data frame for all clusters together needs to be added
    for (cond in conditions) {
      others <- paste(
        colnames(markersMotifs)[cond != (colnames(markersMotifs))],
        collapse = "|"
      )

      markersMotifs_merged_df[[cond]] <- rbind(
        markersMotifs_df[[cond]], markersMotifs_merged_df[[cond]]
      )

      # remove empty genes
      markersMotifs_merged_df[[cond]] <- markersMotifs_merged_df[[cond]][
        which(!markersMotifs_merged_df[[cond]]$gene %in% empty_motif),
      ]

      # remove na values
      markersMotifs_merged_df[[cond]] <- na.omit(
        markersMotifs_merged_df[[cond]]
      )

      # remove FDR equal to 0
      markersMotifs_merged_df[[cond]] <- markersMotifs_merged_df[[cond]][
        which(!markersMotifs_merged_df[[cond]]$p_val_ad == 0),
      ]

      # make logfc limiation between 1 and -1
      markersMotifs_merged_df[[cond]] <- markersMotifs_merged_df[[cond]][
        which(abs(markersMotifs_merged_df[[cond]]$MeanDiff) < 1.2),
      ]

      markersMotifs_merged_df[[cond]]$Significance <- ifelse(
        markersMotifs_merged_df[[cond]]$p_val < 10^-2,
        ifelse(
          markersMotifs_merged_df[[cond]]$MeanDiff > 0.0,
          cond,
          others
        ),
        "Not siginficant"
      )
      de <- list()
      de[[cond]] <- markersMotifs_merged_df[[cond]]

      write.table(
        de[[cond]],
        paste0("volcanoMarkers_motifs_", j, "_", cond, ".csv"),
        sep = ",",
        quote = FALSE,
        row.names = FALSE
      )
      print(
        paste0(
          "writing volcanoMarkers_motifs_", j, "_", cond, ".csv is done!"
        )
      )

      features_m <- unique(de[[cond]]$cluster)
      volcano_plots_m <- list()
      for (i in seq_along(features_m)) {
        volcano_plots_m[[i]] <- scvolcano(
          de[[cond]], cond, others, features_m[[i]], fc_col = "MeanDiff"
        )
      }

      pdf(file.path(figures_dir, paste0("volcano_plots_motifs_", j, "_", cond, ".pdf")))
      for (plot in volcano_plots_m) {
        print(plot)
      }
      dev.off()
    }
  }
} else {
  de <- "There are not enough conditions to be compared with!"
}

################-------------- save bigwig files -------- ######################

req_conditions <- c("Clusters", "Sample", treatment)

for (i in req_conditions) {
  bws <- getGroupBW(
    ArchRProj = proj,
    groupBy = i,
    normMethod = "ReadsInTSS",
    tileSize = 100,
    maxCells = 1000,
    ceiling = 4,
    verbose = TRUE,
    threads = getArchRThreads(),
    logFile = createLogFile("getGroupBW")
  )
}

saveArchRProject(
  ArchRProj = proj, outputDirectory = paste0(project_name, "_ArchRProject")
)

#################------------- Motif Logo ---------------#######################

PWMs <- getPeakAnnotation(proj, "Motif")$motifs

PWMatrixToProbMatrix <- function(x) {
  if (class(x) != "PWMatrix") stop("x must be a TFBSTools::PWMatrix object")
  (exp(as(x, "matrix"))) * TFBSTools::bg(x) / sum(TFBSTools::bg(x))
}

ProbMatrices <- lapply(PWMs, PWMatrixToProbMatrix)
lapply(ProbMatrices, colSums) %>% range

PWMatrixToProbMatrix <- function(x) {
  if (class(x) != "PWMatrix") stop("x must be a TFBSTools::PWMatrix object")
  m <- (exp(as(x, "matrix"))) * TFBSTools::bg(x) / sum(TFBSTools::bg(x))
  m <- t(t(m) / colSums(m))
  m
}

ProbMatrices <- lapply(PWMs, PWMatrixToProbMatrix)
lapply(ProbMatrices, colSums) %>% range

saveRDS(ProbMatrices, "seqlogo.rds")

##############------------- Combined SeuratObjs ---------------################

samples <- find_samples_name(all)

# extract image coordinates as -(imagecols) | imagerow
spatial <- lapply(all, function(x) {
  df <- as.data.frame(x@images[[1]]@coordinates[, c(5, 4)])
  colnames(df) <- paste0("Spatial_", 1:2)
  df$Spatial_2 <- -df$Spatial_2
  df
})
spatial_all <- do.call(rbind, spatial)
write.csv(spatial_all, "spatial.csv")

combined <- combine_objs(all, UMAPHarmony, samples, spatial, project_name)
combined_m <- combine_objs(
  all_m, UMAPHarmony, samples, spatial, project_name, motif_scores = TRUE
)

saveRDS(combined, "combined.rds", compress = FALSE)
saveRDS(combined_m, "combined_m.rds", compress = FALSE)

# Convert Seurat to h5ad and save ----
for (obj in all) {
  seurat_to_h5ad(obj, TRUE, paste0(unique(obj$Sample), "_g"))  # from seurat.R
}

# Convert Seurat to h5ad and save ----
for (obj in all_m) {
  seurat_to_h5ad(obj, TRUE, paste0(unique(obj$Sample), "_m"))  # from seurat.R
}
