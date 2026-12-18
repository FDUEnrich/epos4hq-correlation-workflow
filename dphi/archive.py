"""Import verified 64-group DDChain, schema-9 and ordinal-event archives."""

import csv
import gzip
import hashlib
import io
import json
import struct
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import uproot

from .model import BINS, CENT, FLAVORS, PLANES, PT, SYSTEMS, blank, check, rank, sha

N = 64
STEM = "D0DeltaPhi_eventPlaneOrientation_"
equal = np.testing.assert_array_equal


def read_json(path):
    return json.loads(path.read_bytes())


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def metadata(f, key, numeric=False):
    return f[key].member("fVal" if numeric else "fTitle")


def ddchain(folder, system, counts):
    path = folder / "DDChain_final.root"
    tag = read_json(folder / "COMPLETE.json")
    digest = sha(path)
    check(tag["status"] == "PASS" and digest == tag["final_root_sha256"], f"{path}: incomplete")
    with uproot.open(path) as f:
        check(metadata(f, "system") == system and "EP=phi+phir" in metadata(f, "selection")
              and metadata(f, "directions").split(";")[1:] == list(PLANES)
              and metadata(f, "cohorts").startswith("finalD0_status01;")
              and metadata(f, "centralities").split(";")[1:] == ["cent_" + c for c in CENT]
              and metadata(f, "observables").split(";")[:3] == ["OS", "SS_D0D0", "SS_DbarDbar"],
              f"{path}: incompatible selection")
        t = f["raw_shards"]
        ids = t["shard"].array(library="np")
        equal(np.sort(ids), np.arange(N))
        x = t["counts"].array(library="np")[np.argsort(ids)]
        check(x.shape == (N, 4, 2, 11, 3, 7, BINS) and x.min() >= 0, "DDChain shape")
        equal(x, x.astype("i8"))
        equal(x.sum(0), f["raw"]["counts"].array(library="np")[0])
        equal(x[..., 0, :], x[..., 3:, :].sum(-2))  # ancestor audit, not a cut
        equal(x[:, :, :, 1], x[:, :, :, 10])         # angle45 == eta4
        counts[system + "_dd"][:] = x[:, 1:, 0, :, :, :3][:, :, [1, 3, 4, 5, 6]]
        return digest, f["raw"]["events_by_cent"].array(library="np")[0].tolist()


def sectors(folder, system, bounds, counts, events):
    files = {k: v for v, k in (s.split() for s in (folder / "ALL_RESULT_SHA256SUMS")
                                .read_text().splitlines() if s.strip())}
    cuts = ("angle45", *("pt_" + p for p in PT[1:4]), "pt_one_gt5_other_gt2p5")
    hist = [(f"cent_{c}/c/OS", cut, side) for c in CENT for cut in cuts for side in PLANES]
    if system == "PbPb":
        hist += [(f"cent_20-50/{sp}/OS", "angle45", side) for sp in FLAVORS for side in PLANES]

    def read(i):
        final = i == N
        name = STEM + ("final.root" if final else f"shard_{i:02}.raw.root")
        buf = (folder / name).read_bytes()
        check(hashlib.sha256(buf).hexdigest() == files[name], name + ": checksum")
        with uproot.open(io.BytesIO(buf)) as f:
            def val(key):
                return metadata(f, key, True)

            check(metadata(f, "system_label") == system and val("analysis_schema") == 9
                  and val("ranked_events") == events[0], name + ": metadata")
            if final:
                check(val("complete_selected_input") and val("default_abs_eta_max") == 4
                      and metadata(f, "plane_selection") == "transverse_momentum_phi"
                      and "theta_EP=phi+phir" in metadata(f, "event_plane_orientation")
                      and metadata(f, "quark_stage") == "pre_string_ist21"
                      and metadata(f, "provenance_mode") == "legacy_root_operational_prompt",
                      name + ": wrong sample or axes")
                equal([val(f"selected_events_cent_{j}") for j in range(3)], events[1:])
            else:
                check(val("raw_shard_complete") and not val("files_failed")
                      and val("shard_count") == N and val("shard_index") == i
                      and (val("shard_start"), val("shard_end")) == bounds[i], name + ": shard")
            data = []
            for group, cut, side in hist:
                key = f"h_{cut}_{side}"
                obj = f[f"{group}/raw/{key}_raw" if final else f"{group}/{key}"]
                v = obj.values(flow=True)
                check(v.shape == (BINS + 2,) and v[0] == v[-1] == 0 and v.min() >= 0,
                      name + ": invalid histogram")
                np.testing.assert_allclose(obj.axis().edges(), np.linspace(0, np.pi, BINS + 1),
                                           atol=1e-14, rtol=0)
                data.append(v[1:-1])
            x = np.stack(data)
            equal(x, x.astype("i8"))
            return metadata(f, "input_signature"), val("events_used"), x.astype("i8")

    signature, used, total = read(N)
    with ThreadPoolExecutor(max_workers=4) as pool:
        parts = list(pool.map(read, range(N)))
    check(all(item[0] == signature for item in parts) and sum(x[1] for x in parts) == used,
          "schema-9 mixed inputs or incomplete coverage")
    raw = np.stack([x[2] for x in parts])
    equal(raw.sum(0), total)
    counts[system + "_cc"][:] = raw[:, :30].reshape(N, 3, 5, 2, BINS)
    if system == "PbPb":
        counts["PbPb_flavor"][:] = raw[:, 30:].reshape(N, 6, 2, BINS)
    return files[STEM + "final.root"]


def candidates(folder, lookup, target):
    """Reconstruct the .hq2 sample rank, pairing file groups rather than particle rows."""
    freeze = read_json(folder / "FREEZE.json")
    jobs = sorted(k for k in freeze["jobs"] if k.startswith("PbPb_"))
    check(jobs and jobs == [f"PbPb_{i:04d}" for i in range(len(jobs))], "hq2 job order")
    seen, matched = set(), set()
    chunks = []
    for key in jobs:
        mf = folder / "manifests" / (key + ".json")
        gz = folder / "events" / (key + ".gz")
        ok = read_json(gz.with_suffix(".ok.json"))
        check(sha(mf) == freeze["jobs"][key] and sha(gz) == ok["data"]
              and ok["sig"] == freeze["sig"], f"{key}: cache checksum")
        records = read_json(mf)
        check(len(records) == ok["files"], key + ": file count")
        raw = memoryview(gzip.decompress(gz.read_bytes()))
        mult = np.empty(ok["events"], dtype=np.int32)
        offset = event = 0
        pairs = []
        for path, _, _, size, root, length, stamp in records:
            check(path not in seen and size >= 0, "duplicate hq2 or invalid length")
            seen.add(path)
            if root in lookup:
                block, z, t = lookup[root]
                check(root not in matched and (z, t) == (length, stamp), "ROOT match changed")
                matched.add(root)
            else:
                block = int.from_bytes(hashlib.sha256(path.encode()).digest()[:8], "big") % N
            for _ in range(size):
                m, mapped, n = struct.unpack_from("<iii", raw, offset)
                offset += 12
                check(m >= -1 and 0 <= n <= mapped and offset + 2*n <= len(raw), key + ": truncated")
                mult[event] = m
                for code, in struct.iter_unpack("<H", raw[offset:offset+2*n]):
                    check(code % 32 < BINS and code >> 8 <= 4, "bad pair encoding")
                    if code & 32:  # |eta| < 4; all pT, including pairs outside the four cuts
                        pairs.append((event, block, (code >> 6) & 3, code % 32))
                offset += 2*n
                event += 1
        check(offset == len(raw) and event == len(mult), key + ": event count")
        chunks.append((mult, np.asarray(pairs, dtype=np.int32).reshape(-1, 4)))

    labels = rank(np.concatenate([m for m, _ in chunks]))
    start = 0
    for m, pairs in chunks:
        ev, group, mask, angle = pairs.T
        c = labels[start + ev]
        start += len(m)
        for side in range(3):
            use = (c >= 0) & (c < 3)
            if side:
                use &= (mask & side) != 0
            np.add.at(target, (group[use], c[use], side, angle[use]), 1)
    return dict(freeze_sha256=sha(folder / "FREEZE.json"), shared_files=len(matched),
                hq2_only=len(seen)-len(matched), root_only=len(lookup)-len(matched),
                unmatched=int((labels < 0).sum()), events=len(labels),
                selected=np.bincount(labels[labels >= 0], minlength=4)[:3].tolist())


def load(dd, schema9, hq2):
    counts, audit = blank(N), {}
    for system in SYSTEMS:
        inputs, source = dd / "inputs" / system, schema9 / "run" / system
        for name in ("input_inventory.tsv", "shards.tsv"):
            check(sha(inputs / name) == sha(source / name), f"{system}: different {name}")
        inventory = rows(inputs / "input_inventory.tsv")
        bounds, lookup = [], {}
        for i, row in enumerate(rows(inputs / "shards.tsv")):
            a, b = int(row["start"]), int(row["end"])
            check(int(row["shard_index"]) == i and a == (bounds[-1][1] if i else 0)
                  and b - a == int(row["files"]) > 0, "invalid shard boundaries")
            bounds.append((a, b))
            for j in range(a, b):
                v = inventory[j]
                check(int(v["index"]) == j and v["path"] not in lookup, "duplicate input")
                lookup[v["path"]] = i, int(v["bytes"]), int(v["mtime_ns"])
        check(len(bounds) == N and len(lookup) == len(inventory), "partial input")
        digest, events = ddchain(dd / "output" / system, system, counts)
        signature = sectors(schema9 / "output" / system, system, bounds, counts, events)
        audit[system] = dict(files=len(inventory), events=events, dd_sha256=digest,
                             schema9_sha256=signature, inventory_sha256=sha(inputs / "input_inventory.tsv"),
                             shards_sha256=sha(inputs / "shards.tsv"))
        if system == "PbPb":
            audit["candidate"] = candidates(hq2, lookup, counts["PbPb_candidate"])
    return counts, audit
