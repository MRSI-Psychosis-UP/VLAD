#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Centred log-ratio (CLR) maps of one subject, for the MRSI analyses of VLAD.

In each voxel:  CLR(x) = ln(x) - mean(ln(all metabolites of the set))

The whole set must always be given, even if only one metabolite is analysed
later, because the mean is taken over all of them.

A logarithm only exists for finite values above 0. Voxels where at least one
metabolite does not fulfil this are set to 0 in the CLR maps. As 0 is also a
real CLR value (the metabolite equals the geometric mean of the set), these
voxels are removed from the CLR quality mask, which is the product of the
quality masks of all the metabolites.

Called by Prep_VLAD_b6.1.sh. Needs numpy and nibabel.
"""

import argparse
import os
import sys

import nibabel as nib
import numpy as np


def compute_clr(values):
    """Return the CLR maps and the mask of valid voxels (metabolites on axis 0)."""
    values = np.asarray(values, dtype=np.float64)
    valid = np.all(np.isfinite(values) & (values > 0), axis=0)
    clr = np.zeros_like(values)
    logs = np.log(values[:, valid])
    clr[:, valid] = logs - logs.mean(axis=0)
    return clr, valid


def load_on_grid(path, reference=None):
    """Load an image, and stop if it is not on the same grid as the reference."""
    img = nib.load(path)
    if reference is not None:
        if img.shape != reference.shape:
            raise ValueError(f"{path} has shape {img.shape}, expected {reference.shape}")
        if not np.allclose(img.affine, reference.affine, atol=1e-3):
            raise ValueError(f"{path} is not aligned with {reference.get_filename()}")
    return img


def save_image(data, reference, dtype, path):
    """Write to a temporary file first, so an interrupted run leaves no partial map."""
    header = reference.header.copy()
    header.set_data_dtype(dtype)
    header.set_slope_inter(1, 0)
    header["cal_min"] = header["cal_max"] = 0
    directory, filename = os.path.split(path)
    temporary = os.path.join(directory, f"tmp-{os.getpid()}-{filename}")
    try:
        nib.save(type(reference)(data.astype(dtype), reference.affine, header), temporary)
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.remove(temporary)


def main():
    parser = argparse.ArgumentParser(description="Create the CLR maps and CLR quality mask of one subject.")
    parser.add_argument("--maps", nargs="+", required=True, help="concentration maps of ALL the metabolites of the set")
    parser.add_argument("--qmasks", nargs="+", required=True, help="quality masks of the same metabolites")
    parser.add_argument("--outputs", nargs="+", required=True, help="CLR maps to create, in the order of --maps")
    parser.add_argument("--output-qmask", required=True, help="CLR quality mask to create")
    args = parser.parse_args()

    if len(args.maps) < 2:
        parser.error("at least two metabolites are needed")
    if not len(args.maps) == len(args.qmasks) == len(args.outputs):
        parser.error("--maps, --qmasks and --outputs must have the same number of files")

    reference = load_on_grid(args.maps[0])
    values = np.stack([load_on_grid(p, reference).get_fdata() for p in args.maps])
    quality = np.all([load_on_grid(p, reference).get_fdata() > 0 for p in args.qmasks], axis=0)

    clr, valid = compute_clr(values)
    clr_mask = quality & valid
    if not clr_mask.any():
        raise ValueError("no voxel has good quality and values above 0 for all the metabolites")

    for data, path in zip(clr, args.outputs):
        save_image(data, reference, np.float32, path)
    save_image(clr_mask, reference, np.uint8, args.output_qmask)

    removed = int(np.count_nonzero(quality & ~valid))
    print(f"CLR done: {int(clr_mask.sum())} voxels in the CLR QMask, "
          f"{removed} good quality voxels removed because a value was missing, 0 or negative "
          f"({removed / quality.sum():.2%})")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, nib.filebasedimages.ImageFileError) as error:
        print(f"CLR error: {error}", file=sys.stderr)
        sys.exit(1)
