from __future__ import annotations

import anndata
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from scipy.stats import ttest_ind

from cytetype.preprocessing.marker_detection import rank_genes_groups_backed


def _results_by_gene(
    adata: anndata.AnnData, group: str, key: str = "rank_genes_groups"
) -> dict[str, tuple[float, float]]:
    r = adata.uns[key]
    names = r["names"][group]
    scores = r["scores"][group]
    pvals = r["pvals"][group]
    return {
        str(names[i]): (float(scores[i]), float(pvals[i])) for i in range(len(names))
    }


@pytest.mark.parametrize("as_sparse", [False, True])
def test_rank_genes_groups_backed_constant_group_expression_matches_scipy(
    as_sparse: bool,
) -> None:
    """Constant nonzero expression in one group must not collapse to score=0, pval=1."""
    n_a, n_b = 50, 100
    rng = np.random.default_rng(42)
    X = np.zeros((n_a + n_b, 5), dtype=np.float32)
    # Genes with constant float32 values in group A whose naive sum_sq - sum^2/n
    # can go slightly negative due to floating-point cancellation or float32 squaring.
    X[:n_a, 0] = np.float32(0.3)
    X[n_a, 0] = np.float32(0.01)
    X[:n_a, 1] = np.float32(1.1)
    X[n_a:, 1] = rng.uniform(0.0, 0.05, size=n_b).astype(np.float32)
    X[:n_a, 2] = np.float32(0.7)
    X[n_a:, 2] = rng.uniform(0.0, 0.05, size=n_b).astype(np.float32)
    # Regular differentially expressed marker
    X[:n_a, 3] = rng.normal(2.0, 0.5, size=n_a).astype(np.float32)
    X[n_a:, 3] = rng.normal(0.1, 0.1, size=n_b).astype(np.float32)
    # All-zero gene (zero variance and identical means -> score=0, pval=1)
    X[:, 4] = np.float32(0.0)

    mat: np.ndarray | sp.csr_matrix = sp.csr_matrix(X) if as_sparse else X.copy()
    adata = anndata.AnnData(
        X=mat,
        obs=pd.DataFrame(
            {"cluster": ["A"] * n_a + ["B"] * n_b},
            index=[f"cell_{i}" for i in range(n_a + n_b)],
        ),
        var=pd.DataFrame(index=[f"G{i}" for i in range(5)]),
    )

    rank_genes_groups_backed(adata, groupby="cluster", cell_batch_size=37)
    got = _results_by_gene(adata, "A")

    ref_t, ref_p = ttest_ind(
        X[:n_a].astype(np.float64),
        X[n_a:].astype(np.float64),
        axis=0,
        equal_var=False,
    )
    for idx in range(4):
        gene = f"G{idx}"
        score, pval = got[gene]
        np.testing.assert_allclose(score, float(ref_t[idx]), rtol=1e-5, atol=1e-5)
        np.testing.assert_allclose(pval, float(ref_p[idx]), rtol=1e-5, atol=1e-300)

    assert got["G4"] == (0.0, 1.0)


def test_rank_genes_groups_backed_sparse_matches_dense_float32() -> None:
    """Sparse and dense float32 inputs should yield identical Welch t-test stats."""
    rng = np.random.default_rng(7)
    n_cells, n_genes = 120, 12
    X = np.maximum(rng.normal(1.5, 0.4, size=(n_cells, n_genes)), 0.0).astype(
        np.float32
    )
    # Make one column constant nonzero in cluster 0
    X[:40, 0] = np.float32(0.3)
    X[40:, 0] = rng.uniform(0.0, 0.1, size=80).astype(np.float32)

    obs = pd.DataFrame(
        {"cluster": ["0"] * 40 + ["1"] * 40 + ["2"] * 40},
        index=[f"c{i}" for i in range(n_cells)],
    )
    var = pd.DataFrame(index=[f"gene_{j}" for j in range(n_genes)])

    adata_dense = anndata.AnnData(X=X.copy(), obs=obs.copy(), var=var.copy())
    adata_sparse = anndata.AnnData(X=sp.csr_matrix(X), obs=obs.copy(), var=var.copy())

    rank_genes_groups_backed(adata_dense, groupby="cluster", cell_batch_size=25)
    rank_genes_groups_backed(adata_sparse, groupby="cluster", cell_batch_size=25)

    for grp in ("0", "1", "2"):
        dense_res = _results_by_gene(adata_dense, grp)
        sparse_res = _results_by_gene(adata_sparse, grp)
        for gene in var.index:
            np.testing.assert_allclose(
                sparse_res[gene][0], dense_res[gene][0], rtol=1e-6, atol=1e-6
            )
            np.testing.assert_allclose(
                sparse_res[gene][1], dense_res[gene][1], rtol=1e-6, atol=1e-300
            )
