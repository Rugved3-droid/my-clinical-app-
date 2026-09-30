"""Memory-frugal h5ad readers.

The RNA matrix is a 218k x 23.7k CSC matrix with 7.4e8 stored values (~6 GB if
materialised). The engineering budget is ~12 GB RAM, and the shared feature
space is ~20 genes, so we read only the columns we need straight out of the
CSC arrays instead of loading the matrix.
"""
from __future__ import annotations

import h5py
import numpy as np


def matrix_info(path) -> dict:
    with h5py.File(path, "r") as f:
        X = f["X"]
        if isinstance(X, h5py.Group):
            return {
                "encoding": X.attrs["encoding-type"],
                "shape": tuple(int(v) for v in X.attrs["shape"]),
                "nnz": int(X["data"].shape[0]),
                "dtype": str(X["data"].dtype),
            }
        return {"encoding": "dense", "shape": tuple(X.shape), "nnz": None,
                "dtype": str(X.dtype)}


def read_csc_columns(path, col_idx) -> np.ndarray:
    """Densify only the requested columns of a CSC-encoded h5ad X."""
    col_idx = list(col_idx)
    with h5py.File(path, "r") as f:
        X = f["X"]
        enc = X.attrs["encoding-type"]
        if enc != "csc_matrix":
            raise RuntimeError(f"read_csc_columns expects csc_matrix, got {enc}")
        n_rows = int(X.attrs["shape"][0])
        indptr = X["indptr"][:]
        data, indices = X["data"], X["indices"]
        out = np.zeros((n_rows, len(col_idx)), dtype=np.float64)
        for j, c in enumerate(col_idx):
            s, e = int(indptr[c]), int(indptr[c + 1])
            if e > s:
                out[indices[s:e], j] = data[s:e]
    return out


def row_sums_streaming(path, chunk: int = 20_000_000) -> np.ndarray:
    """Total counts per cell, accumulated without materialising the matrix."""
    with h5py.File(path, "r") as f:
        X = f["X"]
        if X.attrs["encoding-type"] != "csc_matrix":
            raise RuntimeError("row_sums_streaming expects csc_matrix")
        n_rows = int(X.attrs["shape"][0])
        data, indices = X["data"], X["indices"]
        nnz = int(data.shape[0])
        tot = np.zeros(n_rows, dtype=np.float64)
        for s in range(0, nnz, chunk):
            e = min(s + chunk, nnz)
            np.add.at(tot, indices[s:e], data[s:e])
    return tot
