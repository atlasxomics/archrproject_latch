''' Workflow for converting ATAC fragments (fragments.tsv.gz) into ArchR
objects for downstream analysis; additionally, generates UMAP and
SpatialDimPlots for a list of lsi_varfeatures.
'''
import glob
import gzip
import json
import logging
import os
import subprocess

from pathlib import Path
from typing import List

from latch import custom_task, message, workflow
from latch.resources.launch_plan import LaunchPlan
from latch.types import (
    LatchAuthor,
    LatchDir,
    LatchFile,
    LatchMetadata,
    LatchParameter,
    LatchRule
)
from latch.types.plots import (
    PlotsArtifactBindings, PlotsArtifactTemplate, PlotsArtifact, Widget
)

import wf.features as ft
import wf.spatial as sp
import wf.utils as utils
from atx_common import get_LatchFile
from wf.upload_to_registry import upload_to_registry, Run


logging.basicConfig(
    format="%(levelname)s - %(asctime)s - %(message)s", level=logging.INFO
)


def _join_latch_dir(parent: str, child: str) -> str:
    """Join a child name to a Latch URI without duplicating path separators."""
    parent = parent.rstrip("/")
    if parent == "latch:":
        parent = "latch://"

    return f"{parent}/{child.lstrip('/')}"


def _validate_fragment_inputs(runs: List[Run]) -> None:
    errors = []

    for run in runs:
        remote_path = run.fragments_file.remote_path
        filename = remote_path.rstrip("/").rsplit("/", 1)[-1]
        lowercase_filename = filename.lower()

        if lowercase_filename.endswith((".tbi", ".csi", ".bai")):
            errors.append(
                f"Run {run.run_id}: '{filename}' is an index file, not a "
                "fragments data file. Select the corresponding compressed "
                "fragments file (for example, 'fragments.tsv.gz'); do not "
                "select its '.tbi' index."
            )
            continue

        if not lowercase_filename.endswith((".gz", ".bgz")):
            errors.append(
                f"Run {run.run_id}: '{filename}' is not a supported compressed "
                "fragments filename. Expected a file ending in '.gz' or '.bgz', "
                "such as 'fragments.tsv.gz'."
            )
            continue

        local_path = run.fragments_file.local_path
        try:
            fragment_fields = None
            with gzip.open(local_path, "rt", encoding="utf-8") as fragments:
                for line in fragments:
                    if line.strip() and not line.startswith("#"):
                        fragment_fields = line.rstrip("\r\n").split("\t")
                        break

            if fragment_fields is None:
                raise ValueError("the file contains no fragment records")
            if len(fragment_fields) < 4:
                raise ValueError(
                    "the first fragment record has fewer than four "
                    "tab-delimited fields"
                )

            start = int(fragment_fields[1])
            end = int(fragment_fields[2])
            if not fragment_fields[0] or not fragment_fields[3]:
                raise ValueError(
                    "the first fragment record has an empty chromosome or barcode"
                )
            if start < 0 or end <= start:
                raise ValueError(
                    "the first fragment record has invalid genomic coordinates"
                )
        except (OSError, UnicodeError, ValueError, IndexError) as error:
            errors.append(
                f"Run {run.run_id}: '{filename}' is not a readable fragments "
                f"file ({error}). Select the compressed fragments data file, "
                "not an index or another auxiliary file."
            )

    if errors:
        details = "\n".join(f"- {error}" for error in errors)
        raise ValueError(f"Invalid fragments input(s):\n{details}")


def allocate_mem(runs: List[Run], **kwargs) -> int:
    '''Dynamic memory allocation for archr_task; counts total channels in
    execution, if total channels greater than one 220 (48,400) use 750 GiB RAM,
    otherwise use 384 GiB RAM.
    '''

    channels = []
    for run in runs:
        spatial_dir = run.spatial_dir.local_path
        metadata_json = f'{spatial_dir}/metadata.json'

        with open(metadata_json, 'r') as f:
            metadata = json.load(f)
            channels.append(metadata['numChannels'])

    try:
        total_channels = sum([int(channel) ** 2 for channel in channels])
    except ValueError as e:
        raise ValueError(
            f"Invalid value in channels: {channels}. All values must be \
            integers."
        ) from e

    if total_channels < 48400:
        return 384
    elif total_channels < 100000:
        return 750
    else:
        return 975


@custom_task(cpu=62, memory=allocate_mem, storage_gib=4949)
def archr_task(
    runs: List[Run],
    project_name: str,
    genome: utils.Genome,
    tile_size: int,
    min_TSS: float,
    min_frags: int,
    lsi_iterations: int,
    lsi_resolution: float,
    lsi_varfeatures: int,
    clustering_resolution: float,
    maximum_dims: int,
    umap_mindist: float,
    num_threads: int,
    min_cells_cluster: int,
    max_clusters: int,
    include_y_chromosome: bool,
    output_dir: LatchDir,
    disable_harmony: bool = False,
    svg_point_size: float = 12.5,
) -> LatchDir:

    _validate_fragment_inputs(runs)

    output_dir = _join_latch_dir(output_dir.remote_path, project_name)

    groups = utils.get_groups(runs)
    logging.info(f"Comparing features amoung groups {groups}.")

    results_dir = project_name
    subprocess.run(['mkdir', f'{results_dir}'])

    tables_dir = Path(f'/root/{results_dir}/tables')
    tables_dir.mkdir(parents=True, exist_ok=True)

    figures_dir = Path(f'/root/{results_dir}/figures')
    figures_dir.mkdir(parents=True, exist_ok=True)

    dirs = {"tables": tables_dir, "figures": figures_dir}

    _archr_cmd = [
        'Rscript',
        '/root/wf/archr_objs.R',
        project_name,
        genome.value,
        f'{tile_size}',
        f'{min_TSS}',
        f'{min_frags}',
        f'{lsi_iterations}',
        f'{lsi_resolution}',
        f'{lsi_varfeatures}',
        f'{clustering_resolution}',
        f'{maximum_dims}',
        f'{umap_mindist}',
        f'{num_threads}',
        f'{min_cells_cluster}',
        f'{max_clusters}',
        f'{include_y_chromosome}',
        f'{disable_harmony}'
    ]

    position_files = {}
    missing_positions = []
    for run in runs:
        position_file = get_LatchFile(run.spatial_dir, 'tissue_positions_list.csv')
        if position_file is None:
            missing_positions.append(f"{run.run_id} ({run.spatial_dir.remote_path})")
            continue
        position_files[run.run_id] = position_file

    if missing_positions:
        missing_str = ", ".join(missing_positions)
        raise FileNotFoundError(
            "Unable to resolve 'tissue_positions_list.csv' for one or more runs: "
            f"{missing_str}. Ensure each spatial directory contains exactly one "
            "'tissue_positions_list.csv' file."
        )

    runs = [
        f'{run.run_id},{run.sample_name},{run.fragments_file.local_path},{utils.sanitize_condition(run.condition)},{position_files[run.run_id].local_path},{run.spatial_dir.local_path},'
        for run in runs
    ]

    _archr_cmd.extend(runs)
    subprocess.run(_archr_cmd, check=True)

    # Combined all converted h5ad for genes and motifs
    adata_gene, adata_motif = ft.load_and_combine_data()

    # Transfer UMAP and spatial embeddings
    ft.transfer_embedding_data(
        adata_gene, adata_motif, "/root/UMAPHarmony.csv", "X_umap"
    )
    ft.transfer_embedding_data(
        adata_gene, adata_motif, "/root/spatial.csv", "spatial"
    )

    for adata in [adata_gene, adata_motif]:
        # Rename obs columns for consistency
        adata = utils.rename_obs_columns(adata)

    # Save metadata
    adata_gene.obs.to_csv("/root/obs.csv", index=True)

    # Run spatial analysis
    adata_gene = sp.run_squidpy_analysis(
        adata_gene,
        figures_dir,
        sample_key="sample" if "sample" in groups else None,
        group_keys=groups,
    )

    # Spatially variable genes and motifs
    for mod_adata, modality, prefix in [
        (adata_gene, "Genes", "genes"),
        (adata_motif, "Motifs", "motifs"),
    ]:
        try:
            svg_df = sp.run_spatial_autocorr(mod_adata, n_jobs=4)
            svg_df.to_csv(tables_dir / f"svg_{prefix}.csv")
            sp.plot_svg_spatial(
                mod_adata,
                svg_df,
                figures_dir,
                filename=f"svg_spatial_{prefix}.png",
                modality=modality,
                top_n=10,
                pt_size=svg_point_size,
                html_output_path=str(figures_dir / f"svg_spatial_{prefix}.html"),
            )
        except Exception as e:
            warning = f"Spatial autocorrelation ({modality}) failed: {e}"
            logging.warning(warning)
            message(typ="warning", data={"title": f"SVG {modality} failed", "body": warning})

    # Load differential analysis results
    ft.load_analysis_results(adata_gene, adata_motif, groups)

    # Save AnnData
    ft.save_anndata_objects(adata_gene, adata_motif, results_dir)

    # Move the saved ArchRProject directory into the results directory
    project_dirs = glob.glob(f'{project_name}_*')
    if project_dirs:
        subprocess.run(['mv'] + project_dirs + [results_dir], check=True)

    # Collect per-run .rds/.h5ad objects (written to the working directory)
    # into the results directory alongside the combined objects
    cwd_objs = glob.glob('*.rds') + glob.glob('*.h5ad')
    if cwd_objs:
        subprocess.run(['mv'] + cwd_objs + [results_dir], check=True)

    # Organize R and AnnData objects into dedicated subfolders
    seurat_dir = Path(f'/root/{results_dir}/seurat_objects')
    anndata_dir = Path(f'/root/{results_dir}/anndata')
    seurat_dir.mkdir(parents=True, exist_ok=True)
    anndata_dir.mkdir(parents=True, exist_ok=True)

    rds_objs = glob.glob(f'/root/{results_dir}/*.rds')
    if rds_objs:
        subprocess.run(['mv'] + rds_objs + [str(seurat_dir)], check=True)

    h5ad_objs = glob.glob(f'/root/{results_dir}/*.h5ad')
    if h5ad_objs:
        subprocess.run(['mv'] + h5ad_objs + [str(anndata_dir)], check=True)

    csv_tables = glob.glob('*.csv')
    csv_tables = [  # Exclude heatmap csv
        f for f in csv_tables if not f.endswith("*_hm.csv")
    ]
    volcanos = glob.glob('*.txt')

    _mv_tables_cmd = ['mv'] + csv_tables + volcanos + [str(tables_dir)]
    subprocess.run(_mv_tables_cmd)

    # Move figures into subfolder
    figures = [fig for fig in glob.glob('*.pdf') if fig != 'Rplots.pdf']
    _mv_figures_cmd = ['mv'] + figures + [str(figures_dir)]
    subprocess.run(_mv_figures_cmd)

    logging.info("Copying group coverages from ArchRProject...")
    coverage_groups = groups if "sample" in groups else groups + ["sample"]
    for group in coverage_groups:
        coverage_dir = f"{results_dir}/{group}_coverages"
        os.makedirs(coverage_dir, exist_ok=True)
        archr_path = f"{results_dir}/{project_name}_ArchRProject/GroupBigWigs/{utils.coverage_dict[group]}"
        if os.path.exists(archr_path):
            bws = glob.glob(f"{archr_path}/*.bw")
            if not bws:
                logging.warning(f"No .bw files found in {archr_path}")
                continue
            subprocess.run(["cp"] + bws + [coverage_dir])
        else:
            logging.warning(f"No coverages for {group} found in {archr_path}")

    utils.copy_peak_files(project_name, dirs)

    logging.info("Making Plots Artifact...")
    artifact = PlotsArtifact(
        bindings=PlotsArtifactBindings(
            plot_templates=[
                PlotsArtifactTemplate(
                    template_id="1750",
                    widgets=[
                        Widget(
                            transform_id="502107",
                            key="data_path",
                            value=output_dir
                        ),
                        Widget(
                            transform_id="502110",
                            key="coverages_genome",
                            value=genome.value
                        )
                    ],
                )
            ]
        )
    )
    artifact_dict = artifact.asdict()

    artifacts_dir = f"{results_dir}/Launch_Plots"
    os.makedirs(artifacts_dir, exist_ok=True)
    with open(f"{artifacts_dir}/artifact.json", "w") as f:
        json.dump(artifact_dict, f, indent=2)

    logging.info("Uploading data to Latch...")
    return LatchDir(f'/root/{results_dir}', output_dir)


metadata = LatchMetadata(
    display_name='create ArchRProject',
    author=LatchAuthor(
        name='AtlasXomics, Inc.',
        email='jamesm@atlasxomics.com',
        github='github.com/atlasxomics',
    ),
    repository='https://github.com/atlasxomics/archrproject_latch',
    license='MIT',
    parameters={
        'runs': LatchParameter(
            display_name='runs',
            description='List of runs to be analyzed; each run must contain a \
                        run_id and fragments.tsv file; optional: condition, \
                        spatial folder for SpatialDimPlot. Note that multiple \
                        Coditions must be separted by -, for example: \
                        Non_responder-post_treatment-One_month.',
            batch_table_column=True,
            samplesheet=True
        ),
        'project_name': LatchParameter(
            display_name='project name',
            description='Name of output directory in epi_analysis_archr/',
            batch_table_column=True,
            rules=[
                LatchRule(
                    regex="^[^/].*",
                    message="project name cannot start with a '/'"
                )
            ]
        ),
        'genome': LatchParameter(
            display_name='genome',
            description='Reference genome to be used for geneAnnotation and \
                        genomeAnnotation',
            batch_table_column=True,
        ),
        'tile_size': LatchParameter(
            display_name='tile size',
            description='The size of the tiles used for binning counts in the \
                        TileMatrix.',
            batch_table_column=True,
            hidden=True
        ),
        'min_TSS': LatchParameter(
            display_name='minimum TSS',
            description='The minimum numeric transcription start site (TSS) \
                        enrichment score required for a cell to pass \
                        filtering.',
            batch_table_column=True,
            hidden=True
        ),
        'min_frags': LatchParameter(
            display_name='minimum fragments',
            description='The minimum number of mapped ATAC-seq fragments \
                        required per cell to pass filtering.',
            batch_table_column=True,
            hidden=True
        ),
        'lsi_iterations': LatchParameter(
            display_name='LSI iterations',
            description='iterations parameter from addIterativeLSI function.',
            batch_table_column=True,
            hidden=True
        ),
        'lsi_resolution': LatchParameter(
            display_name='LSI resolution',
            description='resolution parameter from \
                        addIterativeLSI/clusterParams function.',
            batch_table_column=True
        ),
        'lsi_varfeatures': LatchParameter(
            display_name='LSI varFeatures',
            description='varFeatures parameter from addIterativeLSI function.',
            batch_table_column=True
        ),
        'clustering_resolution': LatchParameter(
            display_name='clustering resolution',
            description='resolution parameter from addClusters function.',
            batch_table_column=True
        ),
        'maximum_dims': LatchParameter(
            display_name='maximum LSI dimensions',
            description='Upper limit of ArchR::addIterativeLSI.dimsToUse \
                (i.e., 1:n); comparable to snapatac2.tl.spectral.n_comps .',
            batch_table_column=True
        ),
        'umap_mindist': LatchParameter(
            display_name='UMAP minimum distance',
            description='minDist parameter from addUMAP function.',
            batch_table_column=True,
            hidden=True
        ),
        'num_threads': LatchParameter(
            display_name='number of threads',
            description='This is for peak calling step with MACS2. If you get \
                        OOMKilled Error set it to 1!',
            batch_table_column=True,
            hidden=True
        ),
        'min_cells_cluster': LatchParameter(
            display_name='minimum cells per cluster',
            description='Minimum number of cells in a cluster; passed to the \
                        nOutlier parameter of ArchR::addClusters. If a \
                        cluster falls below the minimum, it is merged into a \
                        neighboring cluster',
            batch_table_column=True,
            hidden=True
        ),
        'max_clusters': LatchParameter(
            display_name='maximum clusters',
            description='Maximum number of clusters allow for the project; \
                        passed to the maxClusters parameter of \
                        ArchR::addClusters. If above maximum clusters, \
                        clusters are merged.',
            batch_table_column=True,
            hidden=True
        ),
        'include_y_chromosome': LatchParameter(
            display_name='include y chromosome',
            description='Include the Y chromosome in ArchR matrices and '
                        'downstream analyses.',
            batch_table_column=True,
            hidden=True
        ),
        'disable_harmony': LatchParameter(
            display_name='disable Harmony',
            description='Skip Harmony batch correction and use the uncorrected '
                        'IterativeLSI embedding. Defaults to False.',
            batch_table_column=True,
            hidden=True,
        ),
        'svg_point_size': LatchParameter(
            display_name='SVG point size',
            description='Point size for spatially variable gene and motif plots. '
                        'Defaults to 12.5; passed to the spatial scatter size argument.',
            batch_table_column=True,
            hidden=True,
        ),
        "output_dir": LatchParameter(
            display_name="output directory",
            description="Folder in Latch Data to save outputs; defaults to \
                'epi_analysis_archr'. Outputs will be saved in a subfolder \
                named with the project name defined above.",
            batch_table_column=True,
            hidden=True,
        ),
        'run_table_id': LatchParameter(
            display_name='Registry Table ID',
            description='The runs will be updated in Registry with its \
                        corresponding condition, spatial directory, \
                        condition, and location of the output archR project.'
        ),
        'project_table_id': LatchParameter(
            display_name='The ID of the SOWs Registry table',
            description='The ArchR project will be inserted into the SOW \
                        table for the corresponding runs.'
        )
    },
    tags=[],
)


@workflow(metadata)
def archrproject_workflow(
    runs: List[Run],
    genome: utils.Genome,
    project_name: str,
    tile_size: int = 5000,
    min_TSS: float = 2.0,
    min_frags: int = 0,
    lsi_iterations: int = 2,
    lsi_resolution: float = 0.5,
    lsi_varfeatures: int = 25000,
    clustering_resolution: float = 1.0,
    maximum_dims: int = 30,
    umap_mindist: float = 0.0,
    num_threads: int = 50,
    min_cells_cluster: int = 20,
    max_clusters: int = 25,
    include_y_chromosome: bool = False,
    output_dir: LatchDir = LatchDir("latch:///epi_analysis_archr/"),
    run_table_id: str = "761",
    project_table_id: str = "779",
    disable_harmony: bool = False,
    svg_point_size: float = 2.0,
) -> LatchDir:
    '''Workflow for converting fragment.tsv.gz files to ArchRProjects.

    # create ArchRProject

    **create ArchRProject** is a [latch.bio](https://latch.bio/) workflow for
    generating R objects and data for downstream analysis of epigenomic
    [DBiT-seq](https://www.nature.com/articles/s41586-022-05094-1) experiments.
    Provided fragments from a single-cell ATAC-seq preprocessing and alignment
    workflow and spatial information, **create ArchRProjectr** performs the
    heavy computational steps of ArchR and Seurat and returns files that can
    be easily input into custom scripts for more neuanced analysis without the
    need to perform intensive computation.  The workflow utilizes
    [ArchR](https://www.archrproject.com/articles/Articles/tutorial.html) to
    perform epigenomic single-cell analysis and
    [Seurat](https://satijalab.org/seurat/) to spatially align the data.
    The workflow can take data from either a single tissue-sample analyzed via
    DBiT-seq or multiple tissue-samples; in ATX parlance, tissue-samples
    analyzed via DBIT-seq are termed 'Runs'.  All Runs input to **create
    ArchRProject** are merged into a single ArchRProject for analysis.

    ## Inputs
    All input files for **create ArchRProject** must be on the latch.bio
    [file system](https://wiki.latch.bio/wiki/data/overview).  Each run in the
    workflow takes the following parameters,
    * [fragments.tsv.gz file](https://support.10xgenomics.com/single-cell-atac/software/pipelines/latest/output/fragments): A BED-like, tab-delimited file in which each row contains an ATAC-seq fragment
    * [Spatial folder](https://docs.atlasxomics.com/projects/AtlasXbrowser/en/latest/SpatialFolder.html): A directory containing tissue images and experiment metadata
    * Run ID: An identifier for the run
    * Condition (_optional_):  An experimental Condition descriptor
    (ie. 'control', 'diseased')
    Individual runs are batched in a Project with the following global
    parameters,
    * Project Name: A name for the output folder
    * Genome: A reference genome to be used for alignment
    * Upload to SLIMS _(ATX-internal only)_: A T/F toggle for whether to push
    QC results to LIMS
    * LSI resolution: A decimal value used as input to the `clusterParams`
    parameter of the `addIterativeLSI` function in
    [ArchR](https://www.archrproject.com/reference/addIterativeLSI.html);
    * LSI varFeatures: An integer used as input to the `varFeatures` parameter
    of the `addIterativeLSI` function in
    [ArchR](https://www.archrproject.com/reference/addIterativeLSI.html);
    * clustering resolution: A decimal value used as input to the `resolution`
    parameter of the `addClusters` function in
    [ArchR](https://www.archrproject.com/reference/addClusters.html).
    * disable Harmony: Optional toggle under Hidden Parameters (default False).
    When enabled, skip batch correction and use IterativeLSI for clustering and UMAP.
    * SVG point size: Point size for spatially variable gene and motif plots
    under Hidden Parameters (default 2).
    > The Project also takes a series of single-value parameters that can be
    found under the 'Hidden Parameters' dropdown; these parameters are less
    commonly varied inputs to ArchR functions.

    ## Running the workflow (_in progress_)
    The **create ArchRProject** workflow can be found in the
    [Workflows](https://wiki.latch.bio/workflows/overview) module in your
    latch.bio workspace. For access to an ATX-collaborator workspace, please
    contact your AtlasXomics Support Scientist or email
    support@atlasxomics.com.  See
    [here](https://wiki.latch.bio/workflows/overview) for general instructions
    for running workflows in latch.bio.
    1. Navigate to the **optimize archr** workflow in the Workflows module in
    your latch.bio workspace.  Ensure you are on the 'Parameters' tab of the
    workflow.
    2. To add Runs to the Project, select the '+ runs' icon.  Add values for
    the Run parameters described above; repeat for each Run in the Project.
    3. Scroll to the bottom of the page and input values for global project
    parameters.
    4. Click the 'Hidden Parameters' button and change the global parameters
    as needed.
    5. Click the 'Launch Workflow' button on the bottom-right of the parameters
      page.  This will automatically navigate you to the Executions tab of the
      workflow.
    6. From the Executions tab, you can view the status of the launched
    workflow. Once the workflow has completed running, the status will change
    to 'Succeeded'; if the workflow has the status 'Failed', please contact an
    AtlasXomics Support Scientist.  You can click on the workflow execution to
    view a more granular workflow status and see output logs.
    7. Workflow outputs are loaded into the latch.bio
    [Data module](https://wiki.latch.bio/wiki/data/overview) in the
    `<output directory>/<project name>/` directory (default:
    `epi_analysis_archr/<project name>/`).

    ## Outputs

    Outputs from **create ArchRProject** are loaded into latch.bio [Data module](https://wiki.latch.bio/wiki/data/overview) under `<output directory>/<project name>/`. By default this is `epi_analysis_archr/<project name>/`.

    File names use the submitted `<run_id>`. In condition-specific names, `<n>` is the 1-based index of a condition component split on `-` (for example, `control-before` defines two components). Outputs reflect cells retained after QC and on-tissue filtering. Comparison tables may be empty when no features meet the analysis thresholds.

    * `<project_name>_ArchRProject/`
      * Saved ArchRProject directory containing the Arrow files, ArchR project state, peak matrices, reproducible peak sets, motif annotations, and ArchR-generated group bigWig files.
    * `seurat_objects/`
      * All Seurat `.rds` objects for the project:
        * `<run_id>_SeuratObj.rds` — one Seurat object per run using the gene accessibility matrix from the ArchR `GeneScoreMatrix`, with spatial coordinates and ArchR metadata.
        * `<run_id>_SeuratObjMotif.rds` — one Seurat object per run using imputed chromVAR motif deviation z-scores (not log-transformed) for selected marker motifs; z-scores that chromVAR leaves undefined are set to zero before imputation. If no motif features remain, the objects contain zero-valued `no-motif-deviation-features-1` and `no-motif-deviation-features-2` placeholders.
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
    Analysis can be performed locally or in a latch.bio
    [Pod](https://wiki.latch.bio/wiki/pods/overview).  For access to
    ATX-specific Pods, please contact your AtlasXomics Support Scientist.
    Open `Launch_Plots/artifact.json` in the
    [Latch Plots](https://wiki.latch.bio/plots/overview) module to visualize
    the project with the configured AtlasXomics Plots template. For access
    to the template, please contact your AtlasXomics Support Scientist.
    Use the full AnnData files, Seurat objects, or saved ArchRProject for
    further analysis.

    ## Support
    Questions? Comments?  Contact support@atlasxomics.com or post in
    AtlasXomics
    [Discord](https://discord.com/channels/1004748539827597413/1005222888384770108).

    '''
    archr_project = archr_task(
        runs=runs,
        project_name=project_name,
        genome=genome,
        tile_size=tile_size,
        min_TSS=min_TSS,
        min_frags=min_frags,
        lsi_iterations=lsi_iterations,
        lsi_resolution=lsi_resolution,
        lsi_varfeatures=lsi_varfeatures,
        clustering_resolution=clustering_resolution,
        maximum_dims=maximum_dims,
        umap_mindist=umap_mindist,
        num_threads=num_threads,
        min_cells_cluster=min_cells_cluster,
        output_dir=output_dir,
        max_clusters=max_clusters,
        include_y_chromosome=include_y_chromosome,
        disable_harmony=disable_harmony,
        svg_point_size=svg_point_size,
    )

    archr_project = upload_to_registry(
        runs=runs,
        archr_project=archr_project,
        run_table_id=run_table_id,
        project_table_id=project_table_id
    )

    return archr_project


LaunchPlan(
    archrproject_workflow,
    'defaults',
    {
        'runs': [
            Run(
                'default',
                'default',
                LatchFile(
                    'latch:///chromap_outputs/demo/chromap_output/fragments.tsv.gz'
                ),
                LatchDir('latch:///spatials/demo/spatial'),
                'demo',
                )
        ],
        'project_name': 'demo',
        'genome': utils.Genome.hg38,
        'run_table_id': '761',
        'project_table_id': '779'
    },
)

if __name__ == '__main__':
    archr_task(
        runs=[Run(
                'default',
                'default',
                LatchFile('latch://13502.account/chromap_outputs/demo/chromap_output/fragments.tsv.gz'),
                LatchDir('latch:///spatials/demo/spatial'),
                'demo',
        )],
        genome=utils.Genome.hg38,
        project_name="demo_fix_revert",
        tile_size=5000,
        min_TSS=2.0,
        min_frags=0,
        lsi_iterations=2,
        lsi_resolution=0.5,
        lsi_varfeatures=25000,
        clustering_resolution=1.0,
        maximum_dims=30,
        umap_mindist=0.0,
        num_threads=50,
        min_cells_cluster=20,
        max_clusters=25,
        include_y_chromosome=False,
    )
