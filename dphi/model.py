"""Shared conventions for the article. All counts are before area normalization."""

import hashlib
from pathlib import Path

import numpy as np

SYSTEMS = ("PbPb", "OO")
CENT = ("0-10", "20-50", "60-100")
PT = ("all", "both_0_1", "both_1_2p5", "both_2p5_5", "high_asymmetric")
FLAVORS = ("pp", "pi_pi", "Lambda", "KK", "Lc", "DD")
PLANES = ("parallelToEventPlane", "perpendicularToEventPlane")
BINS = 30
# Leading axis = non-overlapping file groups, last = folded opening angle.
SHAPES = {
    "dd": (3, 5, 3, 3),  # percentile, pT, all/in/out, OS/DD/DbarDbar
    "cc": (3, 5, 2),     # percentile, pT, in/out
    "flavor": (6, 2),     # PbPb 20-50%, no pT selection
    "candidate": (3, 3),  # PbPb, inclusive pT, percentile, all/in/out
}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def rank(multiplicity):
    """Stable order of saved events. -1 = unmatched, 3 = excluded percentile gap."""
    m = np.asarray(multiplicity, dtype=np.int64)
    check(m.ndim == 1 and np.all(m >= -1), "invalid multiplicities")
    valid = np.flatnonzero(m >= 0)
    order = valid[np.argsort(-m[valid], kind="stable")]
    n = len(order)
    labels = np.full(len(m), -1, dtype=np.int8)
    labels[order] = 3
    labels[order[:n // 10]] = 0
    labels[order[n // 5:n // 2]] = 1
    labels[order[3 * n // 5:]] = 2
    return labels


def blank(groups):
    check(groups >= 2, "need at least two disjoint file groups")
    out = {}
    for kind, dims in SHAPES.items():
        for system in SYSTEMS if kind in ("dd", "cc") else ("PbPb",):
            out[f"{system}_{kind}"] = np.zeros((groups, *dims, BINS), dtype=np.int64)
    return out


def validate(counts):
    check("PbPb_dd" in counts and counts["PbPb_dd"].ndim == 6, "invalid PbPb_dd axes")
    templates = blank(len(counts["PbPb_dd"]))
    check(counts.keys() == templates.keys(), "missing or unexpected count arrays")
    for key, expected in templates.items():
        x = counts[key]
        # A signed difference must not wrap when same-sign pairs dominate a bin.
        check(x.shape == expected.shape and x.dtype.kind == "i" and x.itemsize == 8 and np.all(x >= 0),
              f"{key}: invalid count shape or values")
        if key.endswith("_dd"):
            check(np.all(x[:, :, :, :1] >= x[:, :, :, 1:]), f"{key}: sector exceeds inclusive")
        if key.endswith(("_dd", "_cc")):
            check(np.all(x[:, :, 0] >= x[:, :, 1:].sum(2)), f"{key}: pT cuts overlap")
    c = counts["PbPb_candidate"]
    check(np.all(c[:, :, :1] >= c[:, :, 1:]), "candidate sector exceeds inclusive")
