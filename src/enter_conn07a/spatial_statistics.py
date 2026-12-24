"""Hexagonal 1-hop Visium neighborhood and layer-constrained spatial permutation wrappers."""
from __future__ import annotations
import numpy as np
import enter_spatial

def layer_constrained_spatial_permutation(
    x: np.ndarray,
    y: np.ndarray,
    layer_labels: np.ndarray,
    coords: np.ndarray,
    *,
    n_perms: int = 200,
    seed: int = 202607,
) -> enter_spatial.SpatialNullResult:
    return enter_spatial.spatial_correlation_under_null(
        x=np.asarray(x, dtype=float),
        y=np.asarray(y, dtype=float),
        coords=np.asarray(coords, dtype=float),
        strata=np.asarray(layer_labels),
        method=enter_spatial.SpatialNullMethod.STRATIFIED_PERMUTATION,
        n_permutations=n_perms,
        seed=seed,
    )
