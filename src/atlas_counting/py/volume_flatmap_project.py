#!/usr/bin/env python
"""Project a 10 um Allen-CCF volume onto the butterfly cortical flatmap.

Standalone worker called by the MATLAB function volumeToFlatmap.m. Every
flatmap pixel takes a reduction (mean / max / min / sum, NaN-aware) of the
volume along the cortical streamline that owns it - the same projection as
ccf_streamlines Isocortex2dProjector.project_volume - but:
  * both hemispheres in one butterfly image, in the frame of cellsToFlatmap
    (left wing x < midline, right wing mirrored at 2*midline - x), so cell
    positions from cellsToFlatmap overlay it directly;
  * low memory: the volume is read through a memory map of the raw file MATLAB
    wrote (no 4.8 GB in-memory copy) and the streamlines are streamed in
    chunks instead of loaded whole;
  * optional restriction of each streamline to cortical layers or a depth
    window (um below pia, arc length along the streamline).

The pixel -> streamline ownership comes from the cellsToFlatmap cache
(<resourcedir>/cells_flatmap_cache, built on first use by
cells_flatmap_project.ensure_cache).

Input raw file: the volume in MATLAB (column-major) order, shape
(1320, 800, nml) = (AP, DV, ML), with nml = 1140 (whole brain) or 570 (one
hemisphere, starting at ML index --ml0: 0 = left half, 570 = right half).

Usage:
  python volume_flatmap_project.py --input vol.bin --dtype float32 --nml 1140 \
      --ml0 0 --output out.mat --resourcedir D:/AllenAtlas/flatmaps \
      [--kind mean] [--layers "L2/3,L5"] [--depthmin 0 --depthmax 300] \
      [--rowchunk 20000] [--no-boundaries]
"""
import argparse
import os
import sys
import time

import h5py
import numpy as np
from scipy.io import savemat

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cells_flatmap_project as cfp  # noqa: E402

NAP, NDV, NML = cfp.VOLUME_SHAPE
log = cfp.log


def reduce_rows(vals, kind):
    """NaN-aware row reduction; rows without a finite value give NaN."""
    n = np.sum(np.isfinite(vals), 1)
    with np.errstate(all="ignore"):
        if kind == "mean":
            r = np.nansum(vals, 1) / n
        elif kind == "sum":
            r = np.nansum(vals, 1)
        elif kind == "max":
            r = np.max(np.where(np.isfinite(vals), vals, -np.inf), 1)
        else:
            r = np.min(np.where(np.isfinite(vals), vals, np.inf), 1)
    r = r.astype(np.float64)
    r[n == 0] = np.nan
    return r, n


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True, help="raw volume file (column-major)")
    p.add_argument("--dtype", required=True, help="numpy dtype of the raw file")
    p.add_argument("--nml", type=int, default=NML, help="ML size of the file (1140 or 570)")
    p.add_argument("--ml0", type=int, default=0, help="CCF ML index of the file's first plane")
    p.add_argument("--output", required=True)
    p.add_argument("--resourcedir", required=True)
    p.add_argument("--kind", default="mean", choices=["mean", "max", "min", "sum"])
    p.add_argument("--layers", default="", help="comma-separated subset of "
                   + ",".join(cfp.LAYER_NAMES) + " (default: whole cortex)")
    p.add_argument("--depthmin", type=float, default=-np.inf, help="um below pia")
    p.add_argument("--depthmax", type=float, default=np.inf, help="um below pia")
    p.add_argument("--rowchunk", type=int, default=20000, help="streamlines per chunk")
    p.add_argument("--no-boundaries", action="store_true")
    args = p.parse_args()
    t0 = time.time()

    # ---- volume (memory-mapped, MATLAB column-major) -----------------------
    nvox = NAP * NDV * args.nml
    dt = np.dtype(args.dtype)
    if os.path.getsize(args.input) != nvox * dt.itemsize:
        sys.exit("input file is %d bytes, expected %d for (%d,%d,%d) %s" %
                 (os.path.getsize(args.input), nvox * dt.itemsize, NAP, NDV, args.nml, dt))
    vol = np.memmap(args.input, dtype=dt, mode="r", shape=(nvox,))
    ml0, ml1 = args.ml0, args.ml0 + args.nml
    do_left = ml0 < NML // 2           # file covers (part of) the left hemisphere
    do_right = ml1 > NML // 2
    log("volume (%d,%d,%d) %s, CCF ML [%d,%d) -> %s" %
        (NAP, NDV, args.nml, dt, ml0, ml1,
         "+".join(h for h, d in (("left", do_left), ("right", do_right)) if d)))

    layers = [s.strip() for s in args.layers.split(",") if s.strip()]
    bad = [s for s in layers if s not in cfp.LAYER_NAMES]
    if bad:
        sys.exit("unknown layer(s) %s; use %s" % (bad, cfp.LAYER_NAMES))
    lsel = np.array([cfp.LAYER_NAMES.index(s) for s in layers], int)

    # ---- streamlines that own flatmap pixels ------------------------------
    cdir = cfp.ensure_cache(args.resourcedir)
    rows = np.load(os.path.join(cdir, "stream_rows.npy"))        # sorted path rows
    view_k = np.load(os.path.join(cdir, "view_k.npy"))
    layer_ext = np.load(os.path.join(cdir, "stream_layer_ext.npy"), mmap_mode="r")
    vm, maxx, px, py, okx = cfp.butterfly_viewmask(cdir)
    okx &= view_k >= 0
    owned = np.unique(view_k[okx])
    need = np.zeros(rows.size, bool)
    need[owned] = True
    k_of_row = np.full(int(rows.max()) + 1, -1, np.int64)
    k_of_row[rows] = np.arange(rows.size)

    valL = np.full(rows.size, np.nan)
    valR = np.full(rows.size, np.nan)
    nL = np.zeros(rows.size, np.int32)
    nR = np.zeros(rows.size, np.int32)
    with h5py.File(os.path.join(args.resourcedir, "surface_paths_10_v3.h5"), "r") as f:
        d = f["paths"]
        nrow = min(d.shape[0], k_of_row.size)
        for r0 in range(0, nrow, args.rowchunk):
            r1 = min(r0 + args.rowchunk, nrow)
            kk = k_of_row[r0:r1]
            sel = np.flatnonzero(kk >= 0)
            sel = sel[need[kk[sel]]]
            if sel.size == 0:
                continue
            ks = kk[sel]
            P = d[r0:r1][sel]                                    # uint32 voxel ids
            valid = P > 0
            ap, dv, ml = np.unravel_index(P, cfp.VOLUME_SHAPE)

            if layers or np.isfinite(args.depthmin) or np.isfinite(args.depthmax):
                xyz = np.stack((ap, dv, ml), -1).astype(np.float32)
                step = np.sqrt(np.sum(np.diff(xyz, axis=1) ** 2, 2))
                step[~(valid[:, 1:] & valid[:, :-1])] = 0
                arc = np.zeros(P.shape, np.float32)
                np.cumsum(step, 1, out=arc[:, 1:])
                arc *= cfp.RES_UM
                del xyz, step
                valid &= (arc >= args.depthmin) & (arc <= args.depthmax)
                if layers:
                    ext = np.asarray(layer_ext[ks])[:, lsel, :]   # (n, L, 3) start end thick
                    inl = np.zeros(P.shape, bool)
                    for j in range(lsel.size):
                        s, e = ext[:, j, 0:1], ext[:, j, 1:2]
                        inl |= (e > 0) & (arc >= s) & (arc <= e)
                    valid &= inl

            for hemi, ok in (("L", do_left), ("R", do_right)):
                if not ok:
                    continue
                mlh = ml if hemi == "L" else NML - 1 - ml          # mirror for the right wing
                v = valid & (mlh >= ml0) & (mlh < ml1)
                idx = ap.astype(np.int64) + NAP * (dv.astype(np.int64) + NDV * (mlh.astype(np.int64) - ml0))
                vals = np.full(P.shape, np.nan)
                ii = np.flatnonzero(v.ravel())
                if ii.size:
                    src = idx.ravel()[ii]
                    o = np.argsort(src)                             # sequential page access
                    g = np.empty(ii.size)
                    g[o] = vol[src[o]]
                    vals.ravel()[ii] = g
                r, n = reduce_rows(vals, args.kind)
                if hemi == "L":
                    valL[ks], nL[ks] = r, n
                else:
                    valR[ks], nR[ks] = r, n
            del P, valid, ap, dv, ml
    log("projected %d streamlines in %.0f s" % (owned.size, time.time() - t0))

    # ---- paint the butterfly image (cellsToFlatmap frame) ------------------
    H = vm.shape[1]
    flat = np.full((2 * maxx + 1, H), np.nan, np.float32)
    nv = np.zeros((2 * maxx + 1, H), np.float32)
    pxo, pyo, ko = px[okx], py[okx], view_k[okx]
    if do_left:
        flat[pxo, pyo] = valL[ko]
        nv[pxo, pyo] = nL[ko]
    if do_right:
        flat[2 * maxx - pxo, pyo] = valR[ko]
        nv[2 * maxx - pxo, pyo] = nR[ko]

    out = {"flatmap": flat, "nvox": nv, "viewmask": vm, "midline_x": np.float64(maxx),
           "has_left": np.float64(do_left), "has_right": np.float64(do_right)}
    if not args.no_boundaries:
        out.update(cfp.butterfly_boundaries(args.resourcedir))
    savemat(args.output, out, do_compression=True)
    log("wrote %s (%.1f s)" % (args.output, time.time() - t0))


if __name__ == "__main__":
    main()
