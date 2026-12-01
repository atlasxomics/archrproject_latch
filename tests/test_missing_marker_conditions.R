# Exercise the actual export loops with lightweight assay stand-ins.
source_text <- readLines("wf/archr_objs.R")
assay <- function(x, name) x[[name]]
rowData <- function(x) data.frame(name = c("gene1", "gene2"))
DataFrame <- function(...) data.frame(...)
conditions <- c("RGS19KO_1", "RGS19KO_2", "WT")
treatment <- "Treatment"
j <- 1
req_clusters <- c("C1", "C2")
make_result <- function(groups, metric) {
  m <- as.data.frame(matrix(seq_len(2 * length(groups)), nrow = 2))
  names(m) <- groups
  setNames(list(m, m, m), c(metric, "Pval", "FDR"))
}
for (base in c("markerList", "markersMotifs")) {
  metric <- if (base == "markerList") "Log2FC" else "MeanDiff"
  template <- data.frame(value = c(1, 2), p_val = c(.1, .2),
                         p_val_adj = c(.2, .3), gene = c("gene1", "gene2"),
                         cluster = "All")
  names(template)[1] <- metric
  assign(paste0(base, "_df"), setNames(rep(list(template), 3), conditions))
  assign(paste0(base, "_C"), list(
    C1 = make_result(c("WT", "RGS19KO_1"), metric),
    C2 = make_result(c("RGS19KO_2", "WT"), metric)
  ))
  for (suffix in c("_df1_C", "_df2_C", "_df3_C", "_df_C")) {
    assign(paste0(base, suffix), list())
  }
  start <- grep(paste0("^    ", base, "_df_C <- list\\(\\)"), source_text)
  end <- grep(paste0("^    if \\(length\\(", base, "_df_C\\) > 0"), source_text)
  stopifnot(length(start) == 1, length(end) == 1)
  eval(parse(text = source_text[(start + 1):(end - 1)]))
  results <- get(paste0(base, "_df_C"))
  merged <- do.call(Map, c(f = rbind, results))
  stopifnot(identical(names(merged), conditions),
            nrow(merged$WT) == 4,
            nrow(merged$RGS19KO_1) == 2,
            nrow(merged$RGS19KO_2) == 2,
            all(merged$RGS19KO_1$cluster == "C1"),
            all(merged$RGS19KO_2$cluster == "C2"))
}
cat("Missing-condition gene and motif export regressions passed\n")
