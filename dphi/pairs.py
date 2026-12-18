"""ROOT event kernel. EPOS generator IDs, not PDG codes."""
import math

import numpy as np

from .model import BINS, check

WIDTH = math.pi / BINS
IDS = (1120, 120, 2130, 130, 2140, 140)  # ordered as FLAVORS
PARTICLE = ("id", "ist", "ity", "ior", "zus", "px", "py", "pz")
KEY = ("bim", "phi", "phir", "npt", "ngl", "kol", "nev")


def sectors(phi, axis):
    """Both opposite wedges are accepted; a 45 degree boundary belongs to both."""
    def inside(a):
        return abs(math.remainder(phi - a, math.pi)) <= math.pi / 4
    return inside(axis), inside(axis + math.pi/2)


def sorted_os(a, b):
    """Count circular offsets in O(B n log n), without a dense n x n matrix."""
    a, b = np.mod(a, math.tau), np.sort(np.mod(b, math.tau))
    b = np.concatenate([b, b + math.tau])
    edges = np.arange(BINS + 1) * WIDTH
    plus = np.searchsorted(b, a[:, None] + edges, side="left")
    # Positive branch [0, pi] includes pi in schema-9's large-list counter.
    plus[:, -1] = np.searchsorted(b, a + math.pi, side="right")
    minus = np.searchsorted(b, a[:, None] + (math.tau - edges), side="right")
    minus[:, 0] = np.searchsorted(b, a + math.tau, side="left")
    return np.diff((plus-minus).sum(0))


def direct(a, b, same=False):
    """Fold unordered SS once, or all cross-list OS. DDChain excludes exactly pi."""
    if same:
        i, j = np.triu_indices(len(a), 1)
        delta = np.abs(a[i] - a[j])
    else:
        delta = np.abs(a[:, None] - b).ravel()
    bins = (np.minimum(delta, math.tau-delta) / WIDTH).astype(np.int64)
    return np.bincount(bins, minlength=BINS)[:BINS]


def fill(hist, event, axis, mask, *, cuts=True, ss=False):
    """Accumulate a view indexed by [cut, direction, charge channel, bin]."""
    ids = event["id"][mask]
    if len(ids) < 2:
        return
    x, y, z = (event[k][mask].astype(float) for k in ("px", "py", "pz"))
    pt = np.sqrt(x*x+y*y)
    valid = np.isfinite(pt) & np.isfinite(z) & (pt >= 1e-6)
    # Historical schema-9 switches algorithms before eta and direction selection.
    size = int(valid.sum())
    large = not ss and size*(size-1)//2 > 4096
    eta = np.arcsinh(np.divide(z, pt, out=np.zeros_like(z), where=valid))
    keep = valid & (np.abs(eta) < 4)
    if keep.sum() < 2:
        return
    pt = pt[keep]
    phi = np.arctan2(y[keep], x[keep])
    pos = ids[keep] > 0
    if not ss and (not pos.any() or pos.all()):
        return
    both = np.ones(len(phi), dtype=bool)
    directions = list(np.array([sectors(p, axis) for p in phi]).T)
    if ss:
        directions.insert(0, both)
    windows = [both]
    if cuts:
        windows.extend((pt < 1, (pt >= 1) & (pt < 2.5), (pt >= 2.5) & (pt < 5), pt > 2.5))

    def accumulate(selected, dest, sign):
        a, b = phi[selected & ~pos], phi[selected & pos]
        if len(a) and len(b):
            dest[0] += sign * (sorted_os(b, a) if large else direct(a, b))
        if ss:  # D0 = -140, Dbar = +140
            for i, p in enumerate((a, b), 1):
                if len(p) > 1:
                    dest[i] += sign * direct(p, p, True)

    for k, window in enumerate(windows):
        for d, direction in enumerate(directions):
            use = window & direction
            if use.sum() < 2:
                continue
            accumulate(use, hist[k, d], 1)
            if k == 4:  # both >2.5, minus pairs with neither leg >5
                accumulate(use & (pt <= 5), hist[k, d], -1)


def fill_event(counts, system, group, c, e):
    """Distinguish the all-final neutral D sample from the Fig. 4 legacy selection."""
    check(0 <= c < 3 and all(len(e[k]) == e["np"] for k in PARTICLE), "bad event")
    axis = math.remainder(float(e["phi"])+float(e["phir"]), math.tau)
    check(math.isfinite(axis), "nonfinite geometry axis")
    ids, st = np.abs(e["id"]), e["ist"]
    final = (st == 0) | (st == 1)
    fill(counts[system + "_dd"][group, c], e, axis, (ids == 140) & final, ss=True)
    fill(counts[system + "_cc"][group, c, :, :, None], e, axis, (ids == 4) & (st == 21))
    if system != "PbPb" or c != 1:
        return
    z = e["zus"].astype(float)
    charm = final & (e["ity"] == 60) & ((np.abs(z+2) < .25) | (np.abs(z+1) < .25))
    # The first eight zus values are event metadata, not mother flags.
    no_mother = np.abs(z+2) < .25
    no_mother[:8] = e["ior"][:8] < 0
    for i, code in enumerate(IDS):
        mask = charm if code in (2140, 140) else no_mother & (final if code == 2130 else st == 0)
        fill(counts["PbPb_flavor"][group, i, None, :, None], e, axis,
             mask & (ids == code), cuts=False)
