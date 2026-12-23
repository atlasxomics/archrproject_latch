"""Moran's I must only use neighbors from the same sample."""
import ast
import logging
import unittest
from pathlib import Path
from typing import Optional

import anndata
import numpy as np
import pandas as pd

namespace = dict(anndata=anndata, logging=logging, np=np, pd=pd, Optional=Optional)
module = ast.parse(Path('wf/spatial.py').read_text())
functions = [node for node in module.body if isinstance(node, ast.FunctionDef)
             and node.name in {'_ensure_obs_categorical', 'run_spatial_autocorr'}]
exec(compile(ast.Module(body=functions, type_ignores=[]), 'wf/spatial.py', 'exec'), namespace)
run_spatial_autocorr = namespace['run_spatial_autocorr']


def make_adata(samples, offset):
    """Samples on overlapping grids: a gradient that reverses between samples."""
    side = 12
    rows, cols = np.divmod(np.arange(side * side), side)
    grid = np.column_stack([cols, rows]).astype(float)
    parts = []
    for i, sample in enumerate(samples):
        gradient = cols if i % 2 == 0 else side - 1 - cols
        noise = np.random.default_rng(i).normal(size=side * side)
        part = anndata.AnnData(
            np.column_stack([gradient, noise]).astype(float),
            obs=pd.DataFrame({'sample': sample},
                             index=[f'{sample}#{j}' for j in range(side * side)]),
            var=pd.DataFrame(index=['gradient', 'noise']),
        )
        part.obsm['spatial'] = grid + i * offset
        parts.append(part)
    return anndata.concat(parts)


class SpatialAutocorrSamplesTest(unittest.TestCase):
    def test_neighbors_stay_within_sample(self):
        adata = make_adata(['a', 'b'], offset=0.1)
        result = run_spatial_autocorr(adata, n_jobs=1)
        edges = adata.obsp['spatial_connectivities'].tocoo()
        sample = adata.obs['sample'].astype(str).to_numpy()
        self.assertGreater(edges.nnz, 0)
        self.assertTrue((sample[edges.row] == sample[edges.col]).all())
        self.assertEqual(result.index[0], 'gradient')
        self.assertGreater(result.loc['gradient', 'I'], 0.8)

    def test_single_sample(self):
        result = run_spatial_autocorr(make_adata(['a'], offset=0), n_jobs=1)
        self.assertGreater(result.loc['gradient', 'I'], 0.8)


if __name__ == '__main__':
    unittest.main()
