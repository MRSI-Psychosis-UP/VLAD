"""Spatial standardization and mask-aware gauge subtraction within one subject."""

from __future__ import annotations

import numpy as np


def subject_gauge(maps, masks):
    """Standardize each map in its own mask and subtract the available-map mean.

    ``maps`` is one subject's ``(metabolite, X, Y, Z)`` array. ``masks`` may be
    one shared ``(X, Y, Z)`` mask for compatibility or a distinct binary signal-
    support mask per metabolite with shape ``(metabolite, X, Y, Z)``. The gauge
    at each voxel is the mean of the z maps whose support includes that voxel. Where
    only one map is available, the gauge is zero so that map keeps its own
    standardized value. Spatial standard deviations use ``ddof=0``.

    Return per-map ``mean`` and ``std``, ``z`` maps, the voxelwise ``gauge``,
    contributor counts, and ``corrected = z - gauge`` maps. Outputs are zero
    outside each map's mask. Inputs are never modified.
    """
    maps = np.asarray(maps, dtype=np.float64)
    region = np.asarray(masks)
    if maps.ndim != 4 or maps.shape[0] < 2:
        raise ValueError('Subject gauge input must contain at least two metabolite maps with shape (metabolite, X, Y, Z).')
    if region.ndim == 3 and region.shape == maps.shape[1:]:
        region = np.broadcast_to(region, maps.shape)
    if region.ndim != 4 or region.shape != maps.shape:
        raise ValueError('Gauge masks must be 3D shared support or one 3D mask per metabolite.')
    if not np.isin(region, (0, 1)).all():
        raise ValueError('The subject gauge mask must be finite and binary (0 or 1).')
    region = region.astype(bool)
    counts_by_map = region.reshape((maps.shape[0], -1)).sum(axis=1)
    if (counts_by_map < 2).any():
        indices = ', '.join(str(index) for index in np.flatnonzero(counts_by_map < 2))
        raise ValueError(f'Gauge correction needs at least two voxels in each metabolite mask (map indices: {indices}).')
    z = np.zeros(maps.shape, dtype=np.float64)
    mean = np.zeros(maps.shape[0], dtype=np.float64)
    std = np.zeros(maps.shape[0], dtype=np.float64)
    for index, mask in enumerate(region):
        values = maps[index][mask]
        if not np.isfinite(values).all():
            raise ValueError(f'Subject gauge correction requires finite values inside metabolite mask {index}.')
        scale = np.max(np.abs(values))
        scale = scale if scale > 0 else 1.
        scaled = values / scale
        scaled_mean = scaled.mean()
        centered = scaled - scaled_mean
        scaled_std = np.sqrt(np.mean(centered * centered))
        if not np.isfinite(scaled_std) or scaled_std <= np.finfo(np.float64).eps:
            raise ValueError(f'Subject gauge correction needs a nonconstant map inside metabolite mask {index}.')
        mean[index] = scaled_mean * scale
        std[index] = scaled_std * scale
        z[index][mask] = centered / scaled_std
    contributors = region.sum(axis=0, dtype=np.uint16)
    gauge = np.zeros(maps.shape[1:], dtype=np.float64)
    support = contributors >= 2
    gauge[support] = z.sum(axis=0)[support] / contributors[support]
    corrected = np.zeros(maps.shape, dtype=np.float64)
    for index, mask in enumerate(region):
        corrected[index][mask] = z[index][mask] - gauge[mask]
    return {'mean': mean, 'std': std, 'z': z, 'gauge': gauge,
            'corrected': corrected, 'contributors': contributors}


def standardize_subject_map(values, mask):
    """Spatially z-score one map within its finite, nonzero signal support."""
    values = np.asarray(values, dtype=np.float64)
    mask = np.asarray(mask, dtype=bool)
    if values.ndim != 3 or mask.shape != values.shape:
        raise ValueError('Analyzed signal and support must be matching 3D arrays.')
    selected = values[mask]
    if selected.size < 2:
        raise ValueError('Gauge correction needs at least two voxels in each analyzed map support.')
    if not np.isfinite(selected).all():
        raise ValueError('Gauge correction requires finite values inside analyzed map support.')
    scale = np.max(np.abs(selected))
    scaled = selected / (scale if scale > 0 else 1.)
    mean = scaled.mean()
    centered = scaled - mean
    std = np.sqrt(np.mean(centered * centered))
    if not np.isfinite(std) or std <= np.finfo(np.float64).eps:
        raise ValueError('Gauge correction needs a nonconstant analyzed map inside signal support.')
    result = np.zeros(values.shape, dtype=np.float32)
    result[mask] = (centered / std).astype(np.float32)
    return result, float(mean * (scale if scale > 0 else 1.)), float(std * (scale if scale > 0 else 1.))
