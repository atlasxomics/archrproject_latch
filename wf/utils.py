import logging
from enum import Enum

from wf.upload_to_registry import Run

# Shared AtlasXomics utilities — re-exported for `import wf.utils as utils`
from atx_common import (  # noqa: F401
    copy_peak_files,
    filter_anndata,
    get_groups,
    rename_obs_columns,
    sanitize_condition,
)


class Genome(Enum):
    """Genomes supported by this workflow, including its custom rn8 reference."""

    hg38 = "hg38"
    mm10 = "mm10"
    mm39 = "mm39"
    rnor6 = "rnor6"
    rn8 = "rn8"


logging.basicConfig(
    format="%(levelname)s - %(asctime)s - %(message)s", level=logging.INFO
)


# ---------------------------------------------------------------------------
# Workflow-specific reference data
# ---------------------------------------------------------------------------
coverage_dict = {
    "cluster": "Clusters",
    "sample": "Sample",
    "condition": "condition_1",
}
