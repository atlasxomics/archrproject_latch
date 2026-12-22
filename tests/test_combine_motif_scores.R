# Run from the repository root with Rscript --vanilla.
library(Seurat)
library(Matrix)
for (expr in parse("wf/utils.R")) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      identical(expr[[2]], as.name("combine_objs"))) eval(expr)
}
make_object <- function(sample) {
  mat <- matrix(c(NA, -2, NaN, 3), nrow = 2,
                dimnames = list(c("motif1", "motif2"), paste0(sample, 1:2)))
  CreateSeuratObject(CreateAssayObject(counts = mat), assay = "Spatial",
                     meta.data = data.frame(Clusters = c("C1", "C1"),
                                            row.names = colnames(mat)))
}
objects <- lapply(c("A", "B"), make_object)
spatial <- lapply(objects, function(x) {
  data.frame(Spatial_1 = 1:2, Spatial_2 = 3:4, row.names = colnames(x))
})
expected <- do.call(cbind, lapply(objects, function(x) GetAssayData(x, slot = "counts")))
umap <- matrix(seq_len(16), ncol = 2)[1:4, ]
rownames(umap) <- colnames(expected)
colnames(umap) <- c("UMAP_1", "UMAP_2")
# combine_objs writes a metadata CSV; isolate it from the workspace.
work <- tempfile(); dir.create(work)
old <- setwd(work)
result <- combine_objs(objects, umap, c("A", "B"), spatial, "test", motif_scores = TRUE)
setwd(old)
unlink(work, recursive = TRUE)
stopifnot(identical(colnames(result), colnames(expected)),
          isTRUE(all.equal(as.matrix(GetAssayData(result, slot = "counts")), as.matrix(expected))),
          isTRUE(all.equal(as.matrix(GetAssayData(result, slot = "data")), as.matrix(expected))))
cat("Motif combination preserves all cells, signed scores, and missing values\n")
