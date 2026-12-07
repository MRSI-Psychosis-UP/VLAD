"""Spatial standardization and common-gauge subtraction within one subject."""

from __future__ import annotations

import numpy as np


def subject_gauge(maps, mask):
    """Z-score each metabolite spatially, then subtract their voxelwise mean.

    ``maps`` is one subject's ``(metabolite, X, Y, Z)`` array. All metabolites
    use the same binary, three-dimensional ``mask``. Spatial standard deviations
    use ``ddof=0``; valid zero-valued voxels are included. The common gauge is
    the mean of *all* metabolite z maps, including the map being corrected.

    Return ``mean`` and ``std`` vectors, the individual ``z`` maps, the common
    ``gauge`` map, and ``corrected = z - gauge`` maps. Map outputs are zero
    outside the mask. Inputs are never modified, and no subject averaging,
    logarithm, or rescaling back to input units is performed.
    """
    maps = np.asarray(maps, dtype=np.float64)
    region = np.asarray(mask)
    if maps.ndim != 4 or maps.shape[0] < 2:
        raise ValueError('Subject gauge input must contain at least two metabolite maps with shape (metabolite, X, Y, Z).')
    if region.ndim != 3 or region.shape != maps.shape[1:]:
        raise ValueError('The subject gauge mask must be 3D and match the metabolite map shape.')
    if not np.isin(region, (0, 1)).all():
        raise ValueError('The subject gauge mask must be finite and binary (0 or 1).')
    region = region.astype(bool)
    if np.count_nonzero(region) < 2:
        raise ValueError('Subject gauge correction requires at least two voxels in the analysis mask.')
    values = maps[:, region]
    if not np.isfinite(values).all():
        raise ValueError('Subject gauge correction requires finite metabolite values inside the analysis mask.')

    # Scaling during the calculation avoids overflowing sums or squared values.
    # It does not change the z-score or the input units of the saved mean/std.
    scale = np.max(np.abs(values), axis=1)
    scale = np.where(scale > 0, scale, 1.)
    scaled = values / scale[:, None]
    scaled_mean = scaled.mean(axis=1)
    centered = scaled - scaled_mean[:, None]
    scaled_std = np.sqrt(np.mean(centered * centered, axis=1))
    invalid = ~np.isfinite(scaled_std) | (scaled_std <= np.finfo(np.float64).eps)
    if invalid.any():
        indices = ', '.join(str(index) for index in np.flatnonzero(invalid))
        raise ValueError('Subject gauge correction needs nonconstant metabolite maps with nonzero spatial '
                         f'standard deviation inside the analysis mask (map indices: {indices}).')
    mean = scaled_mean * scale
    std = scaled_std * scale
    if not np.isfinite(std).all() or (std <= 0).any():
        raise ValueError('Subject gauge spatial standard deviations cannot be represented as finite positive values.')
    z_values = centered / scaled_std[:, None]
    gauge_values = z_values.mean(axis=0)
    z = np.zeros(maps.shape, dtype=np.float64)
    gauge = np.zeros(region.shape, dtype=np.float64)
    corrected = np.zeros(maps.shape, dtype=np.float64)
    z[:, region] = z_values
    gauge[region] = gauge_values
    corrected[:, region] = z_values - gauge_values
    return {'mean': mean, 'std': std, 'z': z, 'gauge': gauge, 'corrected': corrected}
