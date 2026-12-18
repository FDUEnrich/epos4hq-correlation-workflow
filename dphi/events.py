"""Two passes: freeze system ranks first; never rank independently in a shard."""
import csv
from pathlib import Path

import numpy as np
import uproot

from . import ordinal
from .model import SYSTEMS, blank, check, rank, sha
from .pairs import KEY, PARTICLE, fill_event


def manifest(path):
    files = {s: [] for s in SYSTEMS}
    seen = set()
    with path.open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            system, group = row["system"], int(row["group"])
            check(system in files and group >= 0, "invalid system or group")
            root = (path.parent / row["root"]).resolve(strict=True)
            hq = (path.parent / row["hq2"]).resolve(strict=True) if row["hq2"] != "-" else None
            for p in (root, hq):
                if p is not None:
                    ident = p.stat().st_dev, p.stat().st_ino
                    check(p.is_file() and ident not in seen, f"invalid or duplicate input: {p}")
                    seen.add(ident)
            files[system].append((group, root, hq))
    n = len({v[0] for v in files["PbPb"]})
    for s, items in files.items():
        check({v[0] for v in items} == set(range(n)), f"{s}: missing file groups")
    return n, files


def records(path, fields):
    with uproot.open(path) as f:
        tree = f["teposevent0"]
        check(tree.num_entries > 0, f"empty input: {path}")
        for chunk in tree.iterate(fields, step_size="64 MB", library="np", how=dict):
            for values in zip(*chunk.values(), strict=True):
                yield dict(zip(chunk, values))


def keys_match(a, b):
    return all(abs(float(x)-y) <= (1e-6 if i < 3 else 0)
               for i, (x, y) in enumerate(zip(a, b, strict=True)))


def scan(root, hq):
    mult, keys = [], []
    for e in records(root, ["np", "ist", *KEY]):
        check(e["np"] == len(e["ist"]), f"{root}: bad ist length")
        mult.append(np.count_nonzero(e["ist"] == 0))
        keys.append(tuple(e[k] for k in KEY))
    if hq is None:
        return mult, None
    # Reject the entire ambiguous join, never match by row number alone.
    if len(set(keys)) != len(keys):
        return mult, None
    candidates, seen = [], set()
    for i, (key, pairs) in enumerate(ordinal.events(hq)):
        if key in seen or i >= len(keys) or not keys_match(keys[i], key):
            return mult, None
        seen.add(key)
        candidates.append(pairs)
    return mult, candidates if len(candidates) == len(keys) else None


def stamp(path):
    st = path.stat()
    return st.st_size, st.st_mtime_ns


def load(path):
    groups, files = manifest(path)
    counts, audit = blank(groups), {"manifest_sha256": sha(path)}
    for system, items in files.items():
        sizes, multiplicities, hmult, candidates = [], [], [], []
        for g, root, hq in items:
            before = stamp(root)
            if hq:
                hbefore = stamp(hq)
            mult, pairs = scan(root, hq)
            check(not hq or hbefore == stamp(hq), f"{hq}: file changed")
            sizes.append((before, len(mult)))
            multiplicities.extend(mult)
            if system == "PbPb":
                hmult.extend(mult if pairs is not None else [-1] * len(mult))
                if pairs is not None:
                    start = len(multiplicities) - len(mult)
                    candidates.extend((g, start+i, p) for i, p in enumerate(pairs) if p)
        labels = rank(multiplicities)
        selected = np.bincount(labels, minlength=4)
        exposure = np.zeros(groups, dtype=int)
        start = 0
        for (g, root, _), (before, size) in zip(items, sizes, strict=True):
            check(before == stamp(root), f"{root}: file changed")
            stream = records(root, ["np", "phi", "phir", *PARTICLE])
            for c, e in zip(labels[start:start+size], stream, strict=True):
                if c < 3:
                    fill_event(counts, system, g, c, e)
            check(before == stamp(root), f"{root}: file changed")
            exposure[g] += size
            start += size
        audit[system] = dict(files=len(items), events=[len(labels), *selected[:3].tolist()],
                             events_by_group=exposure.tolist())
        if system == "PbPb":
            hlabels = rank(hmult)
            for g, index, pairs in candidates:
                c = hlabels[index]
                if 0 <= c < 3:
                    for b, inside, outside in pairs:
                        counts["PbPb_candidate"][g, c, :, b] += (1, inside, outside)
            audit["candidate"] = dict(events=len(hmult), unmatched=int((hlabels < 0).sum()),
                                      selected=[int((hlabels == j).sum()) for j in range(3)])
    return counts, audit
