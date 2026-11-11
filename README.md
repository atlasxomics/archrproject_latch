# create ArchRProject

<div align="center">
    <img src="images/data.png" alt="data" width="1000"/>
</div>

<br>
<br>

**create ArchRProject** is a [latch.bio](https://latch.bio/) workflow for generating R objects and data for downstream analysis of epigenomic [DBiT-seq](https://www.nature.com/articles/s41586-022-05094-1) experiments.  Provided fragments from a single-cell ATAC-seq preprocessing and alignment workflow and spatial information, **create ArchRProjectr** performs the heavy computational steps of ArchR and Seurat and returns files that can be easily input into custom scripts for more neuanced analysis without the need to perform intensive computation.

The workflow utilizes [ArchR](https://www.archrproject.com/articles/Articles/tutorial.html) to perform epigenomic single-cell analysis and [Seurat](https://satijalab.org/seurat/) to spatially align the data.  The workflow can take data from either a single tissue-sample analyzed via DBiT-seq or multiple tissue-samples; in ATX parlance, tissue-samples analyzed via DBIT-seq are termed 'Runs'.  All Runs input to **create ArchRProject** are merged into a single ArchRProject for analysis.  


## Inputs
All input files for **create ArchRProject** must be on the latch.bio [file system](https://wiki.latch.bio/wiki/data/overview).  Each run in the workflow takes the following parameters,

* [fragments.tsv.gz file](https://support.10xgenomics.com/single-cell-atac/software/pipelines/latest/output/fragments): A BED-like, tab-delimited file in which each row contains an ATAC-seq fragment

* [tissue_positions_list.csv](https://docs.atlasxomics.com/projects/AtlasXbrowser/en/latest/SpatialFolder.html): A comma-separated file in which each row contains a unique barcode, an indicator for whether the tixel is 'on-tissue' (1, 0), and a row/column index

* [Spatial folder](https://docs.atlasxomics.com/projects/AtlasXbrowser/en/latest/SpatialFolder.html): A directory containing tissue images and experiment metadata

* Run ID: An identifier for the run

* Condition (_optional_):  An experimental Condition descriptor (ie. 'control', 'diseased')

Individual runs are batched in a Project with the following global parameters,

* Project Name: A name for the output folder

* Genome: A reference genome to be used for alignment

* Upload to SLIMS _(ATX-internal only)_: A T/F toggle for whether to push QC results to LIMS

* LSI resolution: A decimal value used as input to the `clusterParams` parameter of the `addIterativeLSI` function in [ArchR](https://www.archrproject.com/reference/addIterativeLSI.html);

* LSI varFeatures: An integer used as input to the `varFeatures` parameter of the `addIterativeLSI` function in [ArchR](https://www.archrproject.com/reference/addIterativeLSI.html);

* clustering resolution: A decimal value used as input to the `resolution` parameter of the `addClusters` function in [ArchR](https://www.archrproject.com/reference/addClusters.html).

* disable Harmony (`disable_harmony`, hidden, default `False`): Skip Harmony batch correction and use the uncorrected IterativeLSI embedding for clustering and UMAP. By default, Harmony runs when more than one sample remains after filtering.

* SVG point size (`svg_point_size`, hidden, default `2.0`): Point size for spatially variable gene and motif plots, passed to the spatial scatter `size` argument.

> The Project also takes a series of single-value parameters that can be found under the 'Hidden Parameters' dropdown; these parameters are less commonly varied inputs to ArchR functions.



## Running the workflow (_in progress_)

The **create ArchRProject** workflow can be found in the [Workflows](https://wiki.latch.bio/workflows/overview) module in your latch.bio workspace. For access to an ATX-collaborator workspace, please contact your AtlasXomics Support Scientist or email support@atlasxomics.com.  See [here](https://wiki.latch.bio/workflows/overview) for general instructions for running workflows in latch.bio.

1. Navigate to the **optimize archr** workflow in the Workflows module in your latch.bio workspace.  Ensure you are on the 'Parameters' tab of the workflow.

<div align="center">
    <img src="images/first_wf.png" alt="first_wf" width="800"/>
</div>

2. To add Runs to the Project, select the '+ runs' icon.  Add values for the Run parameters described above; repeat for each Run in the Project.

<div align="center">
    <img src="images/second_wf.png" alt="second_wf" width="800"/>
</div>

3. Scroll to the bottom of the page and input values for global project parameters.

<div align="center">
    <img src="images/third_wf.png" alt="third_wf" width="800"/>
</div>

4. Click the 'Hidden Parameters' button and change the global parameters as needed.

5. Click the 'Launch Workflow' button on the bottom-right of the parameters page.  This will automatically navigate you to the Executions tab of the workflow.

6. From the Executions tab, you can view the status of the launched workflow.  Once the workflow has completed running, the status will change to 'Succeeded'; if the workflow has the status 'Failed', please contact an AtlasXomics Support Scientist.  You can click on the workflow execution to view a more granular workflow status and see output logs.

7. Workflow outputs are loaded into the latch.bio [Data module](https://wiki.latch.bio/wiki/data/overview) under `<output directory>/<project name>/` (default: `epi_analysis_archr/<project name>/`).


## Outputs

Outputs from **create ArchRProject** are loaded into latch.bio [Data module](https://wiki.latch.bio/wiki/data/overview) under `<output directory>/<project name>/`. By default this is `epi_analysis_archr/<project name>/`.

File names use the submitted `<run_id>`. In condition-specific names, `<n>` is the 1-based index of a condition component split on `-` (for example, `control-before` defines two components). Outputs reflect cells retained after QC and on-tissue filtering. Comparison tables may be empty when no features meet the analysis thresholds.

* `<project_name>_ArchRProject/`
  * Saved ArchRProject directory containing the Arrow files, ArchR project state, peak matrices, reproducible peak sets, motif annotations, and ArchR-generated group bigWig files.
* `seurat_objects/`
  * All Seurat `.rds` objects for the project:
    * `<run_id>_SeuratObj.rds` — one Seurat object per run using the gene accessibility matrix from the ArchR `GeneScoreMatrix`, with spatial coordinates and ArchR metadata.
    * `<run_id>_SeuratObjMotif.rds` — one Seurat object per run using imputed motif deviation z-scores for selected marker motifs. If no motif features remain, the objects contain zero-valued `no-motif-deviation-features-1` and `no-motif-deviation-features-2` placeholders.
    * `combined.rds` and `combined_m.rds` — combined gene and motif Seurat objects across all runs.
    * `<run_id>_BP/` — BPCells matrix storage used by large combined Seurat objects, created when the combined cell-by-feature matrix exceeds `2^31 - 1` entries. Keep these directories with the corresponding R objects.
    * `seqlogo.rds` — motif probability matrices for plotting sequence logos.
* `anndata/`
  * All AnnData `.h5ad` objects for the project:
    * `<run_id>_g_converted.h5ad` and `<run_id>_m_converted.h5ad` — per-run AnnData conversions of the gene and motif Seurat objects.
    * `combined_ge.h5ad` and `combined_motifs.h5ad` — full combined gene and motif AnnData objects with cell metadata, UMAP (`X_umap`), original spatial coordinates (`spatial`), tiled per-sample coordinates (`spatial_offset`), and available marker, enrichment, heatmap, and condition-comparison tables in `.uns`.
    * `combined_sm_ge.h5ad` and `combined_sm_motifs.h5ad` — **visualization/plotting only**. These retain selected cell metadata, `X_umap`, `spatial_offset`, and analysis results, while removing layers, raw data, and other embeddings and reducing the feature matrix to float16 where possible. The reduced gene file is chunked for efficient per-gene access. Use the full objects for downstream analysis.
    * The combined gene files also include spatial neighborhood enrichment, precomputed enrichment for available sample/condition groups (`.uns["cluster_nhood_enrichment_by_group"]`), and Ripley's L results. Gene and motif files include Moran's I results (`.uns["moranI"]`) when spatial autocorrelation succeeds.
* `cluster_coverages/`, `sample_coverages/`, and `condition_coverages/`
  * Copied `.bw` coverage tracks from ArchR group bigWig outputs. Cluster and sample folders are created for every execution; `condition_coverages/` is created for multiple distinct conditions and copies the `condition_1` tracks. Folders can be empty if no tracks are available. Tracks for other condition components remain in the ArchRProject's `GroupBigWigs/` directory.
* `cluster_peak_beds/`, `sample_peak_beds/`, `condition_peak_beds/`, and `condition_<n>_peak_beds/`
  * Reproducible peak sets exported as `<group>.peaks.bed` (or `Union.peaks.bed` when group labels are unavailable). Cluster BEDs are exported for every execution; sample BEDs require multiple samples. Condition BEDs require multiple distinct conditions: one condition component uses `condition_peak_beds/`, while multiple components use `condition_<n>_peak_beds/`.
* `Launch_Plots/artifact.json`
  * Latch Plots artifact metadata for opening the output in the configured AtlasXomics Plots template.
* `figures/`
  * Generated figures, with numbered PNG pages starting at `001`:
    * `umap_plots_<page>.png`, `spatial_plots_<page>.png`, and `qc_plots_<page>.png` — UMAP groupings, spatial clusters, and spatial QC metrics.
    * `heatmaps_all.pdf` — cluster gene accessibility, marker peak, and motif enrichment heatmaps, when features are available.
    * `volcano_plots_<condition>.pdf` and `volcano_plots_motifs_<n>_<condition>.pdf` — condition-comparison volcano plots, when available.
    * `all_neighborhoods.pdf` and the Ripley's L PDF — spatial neighborhood enrichment and cluster spatial distribution.
    * `svg_spatial_genes_<page>.png` and `svg_spatial_motifs_<page>.png` — per-sample plots of the top 10 spatially variable features, with matching `svg_spatial_genes.html` and `svg_spatial_motifs.html` galleries when plotting succeeds. Keep each HTML file beside its PNG pages.
    * Additional ArchR-generated PDFs copied from the saved project's `Plots/` directory.
* `tables/input_parameters.csv`
  * ArchR analysis parameters recorded for the execution.
* `tables/UMAPHarmony.csv` and `tables/spatial.csv`
  * UMAP and spatial embeddings used in the Seurat and AnnData outputs. `UMAPHarmony.csv` keeps this filename even when Harmony is disabled or skipped.
* `tables/obs.csv`
  * Cell metadata from the combined gene AnnData object.
* `tables/req_meta_data.csv`
  * Metadata exported while combining the Seurat objects.
* `tables/medians.csv`
  * Per-run median QC summaries, including TSS enrichment, fragments, FRIP, and condition.
* `tables/ranked_genes_per_cluster.csv`, `tables/ranked_genes_per_sample.csv`, and `tables/ranked_genes_per_condition_<n>.csv`
  * Ranked gene accessibility markers for clusters, samples, and condition comparisons. Sample and condition files are produced only when the comparison has enough groups.
* `tables/genes_per_cluster_hm.csv`, `tables/genes_per_sample_hm.csv`, and `tables/genes_per_condition_<n>_hm.csv`
  * Gene accessibility heatmap matrices for cluster, sample, and condition groupings; sample and condition files require multiple groups.
* `tables/marker_peaks_per_cluster.csv`, `tables/marker_peaks_per_sample.csv`, and `tables/marker_peaks_per_condition-<n>.csv`
  * Marker peak tables for cluster, sample, and condition groupings.
* `tables/complete_peak_list_cluster.csv`, `tables/complete_peak_list_sample.csv`, and `tables/complete_peak_list_condition-<n>.csv`
  * Marker peak tables joined to genomic peak coordinates and annotations.
* `tables/enrichedMotifs_cluster.csv`, `tables/enrichedMotifs_sample.csv`, and `tables/enrichedMotifs_condition_<n>.csv`
  * Enriched motif tables for cluster, sample, and condition peak sets. Sample enrichment requires multiple samples; condition enrichment requires multiple distinct conditions.
* `tables/motif_per_cluster_hm.csv`, `tables/motif_per_sample_hm.csv`, and `tables/motif_per_condition_<n>_hm.csv`
  * Motif enrichment heatmap matrices with the same availability as the corresponding enriched motif tables.
* `tables/volcanoMarkers_genes_<n>_<condition>.csv` and `tables/volcanoMarkers_motifs_<n>_<condition>.csv`
  * Gene and motif volcano plot source tables for condition comparisons.
* `tables/svg_genes.csv` and `tables/svg_motifs.csv`
  * Moran's I spatial autocorrelation results for tested genes and motifs, when the corresponding analysis succeeds. A failed gene or motif autocorrelation/plotting step is reported as a warning and can leave its tables or figures absent.
* Additional `tables/*.csv`
  * ArchR peak-call tables copied from the saved project's `PeakCalls/` directory, when available.


## Next Steps

Analysis can be performed locally or in a latch.bio [Pod](https://wiki.latch.bio/wiki/pods/overview).  For access to ATX-specific Pods, please contact your AtlasXomics Support Scientist.  

Open `Launch_Plots/artifact.json` in the [Latch Plots](https://wiki.latch.bio/plots/overview) module to visualize the project with the configured AtlasXomics Plots template. For access to the template, please contact your AtlasXomics Support Scientist. Use the full AnnData files, Seurat objects, or saved ArchRProject for further analysis.
 

## Support
Questions? Comments?  Contact support@atlasxomics.com or post in AtlasXomics [Discord](https://discord.com/channels/1004748539827597413/1005222888384770108).
