"""Similarity matrices used by DSSC: S = 1 / (1 + d), d = 1 - Pearson."""
from __future__ import annotations

import numpy as np


def pearson_similarity(M: np.ndarray, axis: int = 1) -> np.ndarray:
    """Similarity between columns (axis=1, sample-sample) or rows (axis=0, gene-gene).

    For X (genes x samples): axis=1 -> Ss (n x n), axis=0 -> Sg (g x g).
    """
    A = np.asarray(M, float)
    if axis == 0:
        A = A.T
    A = A - A.mean(axis=0, keepdims=True)
    norm = np.linalg.norm(A, axis=0)
    norm[norm == 0] = 1.0
    A = A / norm
    r = np.clip(A.T @ A, -1.0, 1.0)
    return 1.0 / (1.0 + (1.0 - r))
