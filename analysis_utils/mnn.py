# -*- coding: utf-8 -*-
"""Minimal mutual nearest neighbours (MNN) batch correction, one reference + one query.

Haghverdi et al. 2018, "Batch effects in single-cell RNA-sequencing data are
corrected by matching mutual nearest neighbors", https://www.nature.com/articles/nbt.4091

Quick start
-----------
    from mnn import mnn_correct
    query_corrected = mnn_correct(ref, query)   # same scale as `query` (e.g. log-expression)
    both = np.vstack([ref, query_corrected])    # now directly comparable

Cosine normalisation is used only to find neighbours and weight the smoothing;
the correction itself is computed on, and applied to, the values you pass in
(the paper's option of correcting without cosine normalisation, so the output
stays on the log-transformed scale).

This follows Algorithm 1 in the paper's Supplementary Note 5. Not included:
the paper's option of finding MNNs on highly variable genes but correcting a
different "inquiry" gene set, and its diagnostics (angle to the first SVD
components, edge-cell warning). The later scran additions, variance adjustment
and biological-subspace removal, are not part of the paper's algorithm.
"""
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist


def cosine_normalise(x):
    """Scale every row (cell) of `x` to unit Euclidean length.

    x : (n_cells, n_genes) float array
    Returns an array of the same shape. Raises ValueError if any cell is all
    zeros, since its direction is undefined.
    """
    norms = np.linalg.norm(x, axis=1, keepdims=True)
    if np.any(norms == 0):
        raise ValueError("Some cells are all zeros; filter them out first.")
    return x / norms


def mutual_nn(ref, query, k):
    """Find mutual nearest neighbour pairs between two batches.

    A pair (r, q) is mutual when ref cell `r` is among the `k` nearest ref cells
    of query cell `q` AND query cell `q` is among the `k` nearest query cells of
    ref cell `r`. Distances are Euclidean.

    ref   : (n_ref, n_genes) array
    query : (n_query, n_genes) array, same genes as `ref`
    k     : int, neighbours per cell in each direction (clamped to batch size)

    Returns two int arrays (r, q) of equal length; pair i is
    (ref[r[i]], query[q[i]]). A cell may appear in several pairs. Never empty,
    because the closest cross-batch pair is always mutual.
    """
    k = min(k, len(ref), len(query))
    ref_nn_of_query = cKDTree(ref).query(query, k)[1].reshape(len(query), -1)  # (n_query, k)
    query_nn_of_ref = cKDTree(query).query(ref, k)[1].reshape(len(ref), -1)    # (n_ref, k)
    # query cell q picks ref cell r; is q also among r's neighbours?
    q_ids = np.arange(len(query))[:, None, None]
    mutual = (query_nn_of_ref[ref_nn_of_query] == q_ids).any(axis=2)           # (n_query, k)
    q, j = np.nonzero(mutual)
    return ref_nn_of_query[q, j], q


def mnn_correct(ref, query, k=20, sigma=1.0, density_normalise=False):
    """Correct the batch effect in `query` so that it lines up with `ref`.

    Parameters
    ----------
    ref : (n_ref, n_genes) array-like
        Reference batch. Not changed.
    query : (n_query, n_genes) array-like
        Batch to correct. Must have the same genes, in the same order, as `ref`.
    k : int, default 20
        Neighbours used when searching for MNNs. Larger finds more pairs but is
        less specific; clamped to the size of the smaller batch.
    sigma : float, default 1.0
        Gaussian kernel width (the paper's sigma squared), compared against the
        squared distance between cosine-normalised cells (range 0-4). Larger
        gives smoother corrections that vary less from cell to cell. 1.0 is the
        paper's default; newer scran versions default to 0.1.
    density_normalise : bool, default False
        If True, divide each MNN cell's kernel weight by its density, the sum of
        kernel weights from all MNN cells to it, so that a tight crowd of MNN
        cells counts about as much as one isolated MNN cell instead of
        outvoting it. Not in the paper's Algorithm 1 (hence off by default);
        mnnpy does this, and scran probably does too.

    Both inputs should be dense log-normalised expression, ideally restricted to
    highly variable genes. Every cell needs non-zero total expression.

    Returns
    -------
    (n_query, n_genes) float array
        Corrected query cells, in input order, on the same scale as the values
        you passed in (not cosine-normalised), so they can be stacked directly
        with `ref`. Cosine normalisation is used internally to find MNNs and to
        weight the smoothing; the correction vectors themselves are differences
        of the unnormalised values. Inputs are not modified.

    Raises
    ------
    ValueError
        If either input is not 2D, the gene counts differ, or a cell is all zeros.
    """
    ref, query = np.asarray(ref, dtype=float), np.asarray(query, dtype=float)
    if ref.ndim != 2 or query.ndim != 2:
        raise ValueError("ref and query must be 2D (cells x genes) arrays.")
    if ref.shape[1] != query.shape[1]:
        raise ValueError("ref and query must have the same number of genes.")
    ref_unit, query_unit = cosine_normalise(ref), cosine_normalise(query)  # for distances only

    r, q = mutual_nn(ref_unit, query_unit, k)

    # 1. Pair vectors point from each query MNN cell to its ref partners (computed
    #    on the unnormalised values); average them per query MNN cell.
    mnn_cells, inv = np.unique(q, return_inverse=True)
    total = np.zeros((len(mnn_cells), query.shape[1]))
    np.add.at(total, inv, ref[r] - query[q])
    vectors = total / np.bincount(inv)[:, None]

    # 2. Every query cell gets a Gaussian-weighted average of those vectors,
    #    with weights from distances between cosine-normalised cells.
    d2 = cdist(query_unit, query_unit[mnn_cells], "sqeuclidean")  # (n_query, n_mnn)
    w = np.exp(-(d2 - d2.min(axis=1, keepdims=True)) / sigma)    # shift avoids underflow
    if density_normalise:
        w /= np.exp(-d2[mnn_cells] / sigma).sum(axis=0)          # density >= 1 (a cell counts itself)
    w /= w.sum(axis=1, keepdims=True)

    return query + w @ vectors
