library("ArchR")
library("BPCells")
library("dplyr")
library("ggplot2")
library("ggrepel")
library("harmony")
library("patchwork")
library("purrr")
library("Seurat")
library("SeuratDisk")

safe_get_marker_features <- function(..., context = "marker features") {
  tryCatch(
    ArchR::getMarkerFeatures(...),
    error = function(e) {
      message(
        "Skipping ", context,
        " because ArchR could not construct background matches: ",
        e$message
      )
      return(NULL)
    }
  )
}

find_func <- function(tempdir, pattern) {
  list.files(
    path = tempdir,     # replace tempdir with the directory you want
    pattern = pattern,  # has "test", followed by 0 or more characters,
    full.names = TRUE,  # then ".csv", and then nothing else ($)
    recursive = TRUE    # include the directory in the result
  )
}

build_atlas_seurat_object <- function(
  run_id,
  matrix,
  metadata,
  spatial_path
) {
  # Prepare and combine gene matrix, metadata, and image for seurat object
  # for runs within a project.

  image <- Seurat::Read10X_Image(
    image.dir = spatial_path,
    filter.matrix = TRUE
  )
  metadata <- metadata[metadata$Sample == run_id, ]

  if (nrow(matrix) == 0) {
    stop(
      "Cannot create Seurat object for run ",
      run_id,
      ": feature matrix has zero rows."
    )
  }

  matching_cols <- which(sub("#.*$", "", colnames(matrix)) == run_id)
  if (length(matching_cols) == 0) {
    stop(
      "Cannot create Seurat object for run ",
      run_id,
      ": feature matrix has no matching cells."
    )
  }

  matrix <- matrix[, matching_cols, drop = FALSE]
  matrix_cells <- sub("-.*$", "", sub("^[^#]*#", "", colnames(matrix)))
  metadata_cells <- rownames(metadata)
  if (anyDuplicated(matrix_cells) || anyDuplicated(metadata_cells) ||
      !setequal(matrix_cells, metadata_cells)) {
    stop("Matrix cells do not match metadata for run: ", run_id)
  }
  matrix <- matrix[, match(metadata_cells, matrix_cells), drop = FALSE]
  colnames(matrix) <- metadata_cells
  matrix <- Seurat::CreateAssayObject(matrix)

  object <- Seurat::CreateSeuratObject(
    counts = matrix,
    assay  = "Spatial",
    meta.data = as.data.frame(metadata)
  )
  image <- image[Seurat::Cells(x = object)]
  Seurat::DefaultAssay(object = image) <- "Spatial"
  object[["slice1"]] <- image
  return(object)
}

save_paginated_batches <- function(
  items,
  output_stem,
  renderer,
  items_per_page = 1,
  width = 12,
  height = 12,
  res = 200
) {
  if (length(items) == 0) {
    return(invisible(character(0)))
  }

  open_png_device <- function(output_path) {
    if (requireNamespace("ragg", quietly = TRUE)) {
      ragg::agg_png(
        filename = output_path,
        width = width,
        height = height,
        units = "in",
        res = res,
        background = "white"
      )
      return(invisible(NULL))
    }

    if (capabilities("cairo")) {
      grDevices::png(
        filename = output_path,
        width = width,
        height = height,
        units = "in",
        res = res,
        type = "cairo",
        bg = "white"
      )
      return(invisible(NULL))
    }

    stop(
      "No headless PNG device is available. Install the 'ragg' package ",
      "or use an R build with Cairo support."
    )
  }

  paths <- c()
  batches <- split(items, ceiling(seq_along(items) / items_per_page))

  for (i in seq_along(batches)) {
    output_path <- sprintf("%s_%03d.png", output_stem, i)
    open_png_device(output_path)
    renderer(batches[[i]])
    grDevices::dev.off()
    paths <- c(paths, output_path)
  }

  invisible(paths)
}

save_paginated_plots <- function(
  plots,
  output_stem,
  width = 10,
  height = 8,
  res = 200
) {
  save_paginated_batches(
    items = plots,
    output_stem = output_stem,
    renderer = function(batch) {
      for (plot in batch) {
        print(plot)
      }
    },
    items_per_page = 1,
    width = width,
    height = height,
    res = res
  )
}

plot_feature <- function(seurat_obj, feature, name) {
  # Wrapper of Seurat's SpatialFeaturePlot with specific aesthetics

  Seurat::SpatialFeaturePlot(
    object = seurat_obj,
    features = feature,
    alpha = c(0.2, 1),
    pt.size.factor = 1,
    crop = FALSE
  ) +
    ggtitle(name) +
    theme(
      legend.position = "right",
      plot.title = element_text(size = 15, hjust = 0.5),
      text = element_text(size = 10)
    )
}

plot_spatial <- function(seurat_object, name) {
  # Wrapper of Seurat's SpatialDimPlot with specific aesthetics

  clusters <- sort(unique(seurat_object$Clusters))
  colors <- ArchR::ArchRPalettes$stallion2[seq_len(length(clusters))]
  names(colors) <- clusters
  Seurat::SpatialDimPlot(
    seurat_object,
    group.by = "Clusters",
    pt.size.factor = 1,
    image.alpha = 0,
    crop = FALSE,
    cols = colors,
    stroke = 0
    ) +
      ggtitle(name) +
      theme(
        plot.title = element_text(size = 15),
        text = element_text(size = 10),
        legend.position = "bottom"
      )
}

plot_geneset <- function(seurat_obj, marker_genes, name, title) {
  #' Return a Seurat SpatialFeaturePlot of the average expression score for a
  #' set of genes.

  seurat_obj <- Seurat::AddModuleScore(
    object = seurat_obj,
    features = marker_genes,
    name = name
  )
  plot <- Seurat::SpatialFeaturePlot(
    object = seurat_obj,
    pt = 1,
    features = paste0(name, 1),
    crop = FALSE
  ) +
    ggtitle(title) +
    theme(plot.title = element_text(hjust = 0.5))
}

plot_umap <- function(archrproj, name) {
  p <- ArchR::plotEmbedding(
    ArchRProj = archrproj,
    colorBy = "cellColData",
    name = name,
    embedding = "UMAP"
  )
  return(p)
}

sctheme <- function(base_size = 24, XYval = TRUE, Xang = 0, XjusH = 0.5) {
  oupTheme <- theme(
    text = element_text(size = base_size, family = "Helvetica"),
    panel.background = element_rect(fill = "white", colour = NA),
    axis.line = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black", size = base_size / 20),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(size = base_size),
    axis.text.x = element_text(angle = Xang, hjust = XjusH),
    legend.position = "bottom",
    legend.key = element_rect(colour = NA, fill = NA),
  )
  if (!XYval) {
    oupTheme <- oupTheme + theme(
      axis.text.x = element_blank(), axis.ticks.x = element_blank(),
      axis.text.y = element_blank(), axis.ticks.y = element_blank())
  }
  return(oupTheme)
}

scvolcano <- function(
  inpMarkers, condition1, condition2, feature = "All", fc_col = "Log2FC"
) {

  # Subset by cluster
  ggData <- inpMarkers[inpMarkers$cluster == feature, ]
  minfdr <- 0.09
  minfdr1 <- 10^-(1 / 6 * (-log10(min(ggData$p_val_adj))))

  # Add Significance column
  ggData$Significance <- ifelse(
    ggData$p_val_adj < minfdr,
    ifelse(
      ggData[[fc_col]] > 0.0,
      condition1,
      condition2
    ),
    "Not siginficant"
  )

  ggData$Significance <- factor(
    ggData$Significance,
    levels = c(condition1, condition2, "Not siginficant")
  )

  # Avoid log10(0)
  ggData[ggData$p_val_adj < 1e-300, "p_val_adj"] <- 1e-300
  ggData$log10fdr <- -log10(ggData$p_val_adj)

  # Make volcano plot
  ggOut <- ggplot(ggData, aes(x = .data[[fc_col]], y = log10fdr)) +
    geom_point() +
    sctheme() +
    ylab("-log10(FDR)") +
    geom_point(aes(color = Significance)) +
    scale_color_manual(values = c("#F8766D", "#619CFF", "gray")) +
    geom_text_repel(
      data = subset(ggData, p_val_adj < minfdr1), aes(label = gene)
    ) +
    ggtitle(paste("Markers:", feature)) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 20),
      legend.text = element_text(size = 15),
      legend.title = element_text(size = 18)
    )

  return(ggOut)
}

add_motif_annotations <- function(proj, genome) {
  motif_set <- list(
    "hg38" = "cisbp",
    "mm10" = "cisbp",
    "mm39" = "cisbp",
    "rnor6" = "encode",
    "rn8" = "encode"
  )

  if (is.null(motif_set[[genome]])) {
    stop("No motif annotation settings configured for genome: ", genome)
  }

  species <- NULL
  if (genome == "mm39") {
    species <- "Mus musculus"
  } else if (genome %in% c("rnor6", "rn8")) {
    species <- ArchR::getGenome(ArchRProj = proj)
  }

  proj <- ArchR::addMotifAnnotations(
    ArchRProj = proj,
    motifSet = motif_set[[genome]],
    name = "Motif",
    force = TRUE,
    species = species
  )
  return(proj)
}

create_mm39_annotations <- function() {
  genomeAnnotation <- ArchR::createGenomeAnnotation(
    genome = BSgenome.Mmusculus.UCSC.mm39::BSgenome.Mmusculus.UCSC.mm39
  )
  geneAnnotation <- ArchR::createGeneAnnotation(
    TxDb = TxDb.Mmusculus.UCSC.mm39.knownGene::TxDb.Mmusculus.UCSC.mm39.knownGene,
    OrgDb = org.Mm.eg.db::org.Mm.eg.db
  )

  return(list(
    geneAnnotation = geneAnnotation,
    genomeAnnotation = genomeAnnotation
  ))
}

extract_nth_ele <- function(lst, n = 1) {
  # Extract nth element for each item in a list; return as a vector.
  sapply(lst, `[`, n)
}

get_enriched_motifs <- function(proj, marker_peaks, cutoff) {

  empty_enrich_df <- data.frame(
    group_name = character(0),
    stringsAsFactors = FALSE
  )
  empty_heatmap_df <- data.frame(
    feature = character(0),
    value = numeric(0),
    stringsAsFactors = FALSE
  )

  enrich_motifs <- tryCatch(
    ArchR::peakAnnoEnrichment(
      seMarker = marker_peaks,
      ArchRProj = proj,
      peakAnnotation = "Motif",
      cutOff = cutoff
    ),
    error = function(e) {
      message(
        "peakAnnoEnrichment failed for cutoff ",
        cutoff,
        "; returning empty motif enrichment tables. ",
        e$message
      )
      return(NULL)
    }
  )

  if (is.null(enrich_motifs)) {
    return(list(
      enrich_df = empty_enrich_df,
      enrich_motifs = NULL,
      heatmap_em = empty_heatmap_df,
      has_enrichment = FALSE
    ))
  }

  enrich_df <- tryCatch(
    data.frame(enrich_motifs@assays@data),
    error = function(e) {
      message(
        "Could not extract motif enrichment assay data; returning empty table. ",
        e$message
      )
      empty_enrich_df
    }
  )

  motif_lst <- unique(rownames(enrich_motifs))
  if (length(motif_lst) > 0) {
    split_string <- strsplit(motif_lst, split = "\\(")

    req_motifs <- gsub("_", "-", extract_nth_ele(split_string))
    req_motifs <- gsub(" ", "", req_motifs)

    rownames(enrich_motifs) <- req_motifs
  }

  heatmap_em <- tryCatch(
    ArchR::plotEnrichHeatmap(
      enrich_motifs,
      n = 50,
      transpose = FALSE,
      returnMatrix = TRUE,
      cutOff = 2
    ),
    error = function(e) {
      if (grepl("No enrichments found", e$message, fixed = TRUE)) {
        message(
          "No motif enrichments found for cutoff ",
          cutoff,
          "; returning empty motif heatmap table."
        )
        return(empty_heatmap_df)
      }
      message(
        "plotEnrichHeatmap failed; returning empty motif heatmap table. ",
        e$message
      )
      return(empty_heatmap_df)
    }
  )

  has_enrichment <- !is.null(heatmap_em) &&
    nrow(heatmap_em) > 0 &&
    ncol(heatmap_em) > 0

  if (has_enrichment) {
    motif_lst <- unique(rownames(heatmap_em))
    split_string <- strsplit(motif_lst, split = "\\(")

    req_motifs <- gsub("_", "-", extract_nth_ele(split_string))
    req_motifs <- gsub(" ", "", req_motifs)

    rownames(heatmap_em) <- req_motifs
    heatmap_em <- as.data.frame(heatmap_em)
  }

  return(list(
    enrich_df = enrich_df,
    enrich_motifs = enrich_motifs,
    heatmap_em = heatmap_em,
    has_enrichment = has_enrichment
  ))
}

addclust <- function(archrproj, resolution, reduceddims_name, min_cells) {
  #' Ensure all clusters >= min_cells; if less than min_cells, decrease
  #' clustering resolution by 0.1 and repeat clustering until resoultion = 0.
  #'  Return an ArhcRProject.

  cluster_df <- as.data.frame(table(archrproj$Clusters))

  while (min(cluster_df$Freq) <= min_cells && resolution > 0) {

    # Update the value in each step
    resolution <- resolution - 0.1
    print(paste("Changing the resolution to", resolution))

    archrproj <- ArchR::addClusters(
      input = archrproj,
      reducedDims = reduceddims_name,
      method = "Seurat",
      name = "Clusters",
      resolution = resolution,
      force = TRUE
    )

    cluster_df <- as.data.frame(table(archrproj$Clusters))

    print(paste("With resolution equal to", resolution))
    print(cluster_df)
  }
  return(archrproj)
}

find_samples_name <- function(seurat_lst) {
  # Extract list of sample names from list of SeuratObjs.
  sapply(
    seq_along(seurat_lst), function(i) {
      unique(seurat_lst[[i]]@meta.data$Sample)
    }
  )
}

combine_objs <- function(
  seurat_lst, umap_embedding, samples, spatial, project_name,
  motif_scores = FALSE
) {

  # ----------- Filter SeuratObjs  -----------
  # Remove cell with NA counts from each SeuratObj
  filtered <- seurat_lst
  if (!motif_scores) {
    to_remove <- lapply(seurat_lst, function(x) {
      names(which(colSums(is.na(x@assays[[1]]@counts)) > 0))
    })
    filtered <- mapply(
      function(x, y) x[, !colnames(x) %in% y],
      seurat_lst,
      to_remove,
      SIMPLIFY = FALSE
    )

  }

  # ----------- Prepare coordinates -----------
  # Make combinations of spatial coordinates, return as matrix; if n=1, simply
  # return df as matix.
  spatial_all <- lapply(seq_along(spatial), function(i) {
    tmp <- dplyr::bind_rows(spatial[-i])
    tmp$Spatial_1 <- 0
    tmp$Spatial_2 <- 0
    as.matrix(rbind(spatial[[i]], tmp))
  })

  # ----------- Prepare Metadata -----------
  # remove assay-specific suffixes in obj meta.data (nCount_Spatial -> nCount)
  filtered <- lapply(filtered, function(x) {
    colnames(x@meta.data) <- gsub(
      paste0("_", Seurat::Assays(x)),
      "",
      colnames(x@meta.data)
    )
    x
  })

  # get the list of metadata from seurat objects
  list_of_metadata <- lapply(filtered, function(x) {
    x@meta.data
  })

  # combine meta data
  meta.data <- do.call("rbind", list_of_metadata)
  write.csv(meta.data, "req_meta_data.csv", row.names = TRUE)

  # ----------- Create Combined SeuratObj -----------

  ncells  <- as.double(sum(sapply(filtered, ncol)))
  nfeats <- as.double(nrow(seurat_lst[[1]]))
  matrix_size <- ncells * nfeats
  has_variable_feature_input <- TRUE

  if (matrix_size < 2^31 - 1) {

    print("Feature matrix less than 2^31 -1...")

    counts_mats <- lapply(filtered, function(x) {
      mat <- x@assays[[1]]@counts
      if (!inherits(mat, "sparseMatrix")) {
        mat <- Matrix::Matrix(as.matrix(mat), sparse = TRUE)
      }
      colnames(mat) <- Seurat::Cells(x)
      mat
    })

    features <- Reduce(union, lapply(counts_mats, rownames))
    counts_mats <- lapply(counts_mats, function(mat) {
      missing_features <- setdiff(features, rownames(mat))
      if (length(missing_features) > 0) {
        missing_mat <- Matrix::Matrix(
          0,
          nrow = length(missing_features),
          ncol = ncol(mat),
          sparse = TRUE,
          dimnames = list(missing_features, colnames(mat))
        )
        mat <- rbind(mat, missing_mat)
      }
      mat[features, , drop = FALSE]
    })

    combined_mat <- do.call(cbind, counts_mats)
    has_variable_feature_input <- nrow(combined_mat) > 1 &&
      isTRUE(Matrix::nnzero(combined_mat) > 0)

    combined <- Seurat::CreateSeuratObject(
      counts = combined_mat,
      assay = "scATAC",
      meta.data = meta.data
    )

  } else {

    print("Feature matrix greater than 2^31 -1; using BPCells...")

    # Use BPCells to handle large matrices
    # Convert SeuratObjs to BPCells files
    bp_root <- file.path(project_name, "seurat_objects")
    dir.create(bp_root, recursive = TRUE, showWarnings = FALSE)
    counts_mat <- c()
    for (i in seq_along(filtered)) {

      path <- file.path(bp_root, paste0(samples[[i]], "_BP"))

      BPCells::write_matrix_dir(
        mat = filtered[[i]]@assays[["Spatial"]]@counts,
        dir = path,
        overwrite = TRUE
      )
      counts_mat[[i]] <- BPCells::open_matrix_dir(dir = path)
    }

    # Create combiend SeuratObject
    combined <- CreateSeuratObject(
      counts = counts_mat,
      assay = "scATAC",
      meta.data = meta.data
    )

    combined <- SeuratObject::JoinLayers(combined)
  }

  # Motif deviations are signed z-scores with meaningful missing values.
  # Preserve them in the data layer without count-based transformations.
  if (motif_scores) {
    combined <- Seurat::SetAssayData(
      combined, slot = "data",
      new.data = Seurat::GetAssayData(combined, slot = "counts")
    )
  } else {
    # Normalize and calculate variable features
    combined <- Seurat::NormalizeData(
      combined, normalization.method = "LogNormalize", scale.factor = 10000
    )

    if (has_variable_feature_input) {
      combined <- Seurat::FindVariableFeatures(
        combined, selection.method = "vst", nfeatures = 2000, slot = "counts"
      )
    } else {
      message(
        "Skipping variable feature selection: combined matrix has too few ",
        "non-zero features."
      )
      Seurat::VariableFeatures(combined) <- rownames(combined)
    }

  }

  # Make clusters factors
  combined@meta.data$Clusters <- factor(
    combined@meta.data$Clusters,
    levels = c(paste0("C", seq_along(unique(combined@meta.data$Clusters))))
  )

  # Add spatial coordinates as embeddings
  # Remove cells that remain in coordinates but not in combined (had NA counts)
  include <- intersect(Seurat::Cells(combined), rownames(spatial_all[[1]]))
  combined <- subset(combined, cells = include)

  # Add embeddings to combined
  for (i in seq_along(samples)) {
    spatial_all[[i]] <- spatial_all[[i]][colnames(combined), ]
    combined[[samples[i]]] <- Seurat::CreateDimReducObject(
      embeddings = spatial_all[[i]],
      key = samples[i],
      assay = Seurat::DefaultAssay(combined)
    )
  }

  # Add UMAP calculated previously to as a reduction
  combined[["UMAP"]] <- Seurat::CreateDimReducObject(
    embeddings = as.matrix(umap_embedding),
    key = "UMAP",
    assay = Seurat::DefaultAssay(combined)
  )

  # Remove unused metadata columns
  combined@meta.data$nCount_scATAC <- NULL
  combined@meta.data$nCount <- NULL
  combined@meta.data$nFeature_scATAC <- NULL
  combined@meta.data$nFeature <- NULL

  return(combined)
}

safe_bed_name <- function(x) {
  gsub("[^[:alnum:]_.-]", "_", as.character(x))
}

export_peak_beds_by_group <- function(proj, group_label, output_root) {
  peaks <- proj@peakSet
  grp <- names(peaks)

  if (is.null(grp) || length(grp) != length(peaks)) {
    grp <- rep("Union", length(peaks))
  } else {
    grp <- sub(":.*$", "", grp)
    grp[is.na(grp) | grp == ""] <- "Union"

    # If names only encode genomic coordinates (e.g. chr1:...), fall back to Union.
    if (all(grp == as.character(GenomicRanges::seqnames(peaks)))) {
      grp <- rep("Union", length(peaks))
    }
  }

  group_dir <- file.path(output_root, paste0(group_label, "_peak_beds"))
  dir.create(group_dir, recursive = TRUE, showWarnings = FALSE)

  for (g in sort(unique(grp))) {
    peaks_g <- peaks[grp == g]
    if (length(peaks_g) == 0) next

    out_bed <- file.path(group_dir, paste0(safe_bed_name(g), ".peaks.bed"))
    rtracklayer::export(peaks_g, con = out_bed, format = "BED")
  }

  message(
    "Exported peak BED files for group '", group_label, "' to ",
    group_dir
  )
}
