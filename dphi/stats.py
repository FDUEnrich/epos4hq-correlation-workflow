"""Two unit-area distributions and their shape ratio. No significance mask."""
from dataclasses import dataclass

import numpy as np

from .model import BINS, CENT, FLAVORS, PT, SYSTEMS, check

# Frozen Fig. 5 convention: Student t_63 quantile at Phi(1), from the 64 groups.
Q5 = 1.0079997457596548


@dataclass
class Result:
    counts: np.ndarray    # 2 x bins, rebinned, before normalization (signed for net)
    value: np.ndarray     # numerator density, denominator density, ratio
    lower: np.ndarray     # +/- one standard error or bounded Fieller interval
    upper: np.ndarray
    factors: np.ndarray   # delete-group covariance = F.T @ F, flattened series-major
    status: list
    q: float

    @property
    def sd(self):
        return np.linalg.norm(self.factors, axis=0).reshape(self.value.shape)

    def series(self, index):
        return self.value[index], self.lower[index], self.upper[index]


def rebin(x, bins):
    check(x.ndim == 2 and x.shape[1] == BINS and bins > 0 and BINS % bins == 0,
          "expected [groups, 30] counts and a divisor of 30")
    return x.reshape(len(x), bins, -1).sum(-1)


def density(x):
    area = x.sum(axis=-1, keepdims=True) * (np.pi / x.shape[-1])
    return np.divide(x, area, out=np.full(x.shape, np.nan), where=area > 0)


def ratio(n, d):
    return np.divide(n, d, out=np.full(n.shape, np.nan), where=d != 0)


def fieller(n, d, vn, vd, cross, q):
    """Finite endpoints of A*r² - 2*B*r + C <= 0. Never draw unbounded sets as bands."""
    if not np.isfinite([n, d, vn, vd, cross]).all():
        return np.nan, np.nan, "invalid_normalization"
    if d == 0:
        return np.nan, np.nan, "zero_denominator"
    a, b, c = d*d - q*q*vd, n*d - q*q*cross, n*n - q*q*vn
    if a <= 0:
        return np.nan, np.nan, "unbounded"
    delta = b*b - a*c
    # Round-off can change the sign of a double root (e.g. identical curves).
    if delta < -32 * np.finfo(float).eps * (b*b + abs(a*c)):
        raise ValueError("inconsistent Fieller covariance")
    s = np.sqrt(max(delta, 0.0))
    return (b-s)/a, (b+s)/a, "bounded"


def compare(numerator, denominator, bins=10, *, independent=False, q=1.0):
    """Paired file groups within a system; vary one system at a time across systems."""
    a, b = [rebin(x, bins) for x in (numerator, denominator)]
    g = len(a)
    check(g == len(b) and g >= 2, "inconsistent file groups")
    total = np.stack([a.sum(0), b.sum(0)])
    n, d = density(total)
    value = np.stack([n, d, ratio(n, d)])
    nr, dr = density(total[0] - a), density(total[1] - b)
    if independent:
        nr = np.vstack([nr, np.broadcast_to(n, nr.shape)])
        dr = np.vstack([np.broadcast_to(d, dr.shape), dr])
    samples = np.stack([nr, dr, ratio(nr, dr)], axis=1).reshape(-1, g, 3, bins)
    factors = ((samples - samples.mean(1, keepdims=True)) * np.sqrt((g-1)/g)).reshape(-1, 3*bins)
    if independent:
        factors[:g, bins:2*bins] = 0
        factors[g:, :bins] = 0
    var = np.sum(factors**2, axis=0).reshape(3, bins)
    cross = np.sum(factors[:, :bins] * factors[:, bins:2*bins], axis=0)
    low, high = value - np.sqrt(var), value + np.sqrt(var)
    status = []
    for i in range(bins):
        low[2, i], high[2, i], kind = fieller(n[i], d[i], var[0, i], var[1, i], cross[i], q)
        status.append(kind)
    return Result(total, value, low, high, factors, status, q)


def calculate(counts):
    """One result per distinct comparison, shared by all corresponding panels."""
    results = {}
    for j, c in enumerate(CENT):
        for s in SYSTEMS:
            dd = counts[s + "_dd"][:, j]
            cc = counts[s + "_cc"][:, j]
            for k, cut in enumerate(PT):
                results[f"dd/{s}/{c}/{cut}"] = compare(dd[:, k, 1, 0], dd[:, k, 2, 0])
                results[f"cc/{s}/{c}/{cut}"] = compare(cc[:, k, 0], cc[:, k, 1])
        results["systems/" + c] = compare(
            *(counts[s + "_dd"][:, j, 0, 0, 0] for s in SYSTEMS), independent=True)
        for side, label in enumerate(("global", "in", "out")):
            os, ss1, ss2 = counts["PbPb_dd"][:, j, 0, side].transpose(1, 0, 2)
            candidate = counts["PbPb_candidate"][:, j, side]
            # Sum raw event differences; NOT a mean of individually normalized events.
            results[f"balance/{c}/{label}"] = compare(candidate, os-ss1-ss2, bins=15, q=Q5)

    x = counts["PbPb_flavor"]
    for i, sp in enumerate(FLAVORS):
        results["flavor/" + sp] = compare(x[:, i, 0], x[:, i, 1])
        if i % 2 == 0:
            for k, side in enumerate(("in", "out")):
                results[f"species/{sp}/{side}"] = compare(x[:, i, k], x[:, i+1, k])
    return results
