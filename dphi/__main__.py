"""CLI: raw EPOS trees or archived groups -> the same counts, tables and plots."""
import argparse
import csv
import json
from pathlib import Path
import platform
import tempfile

import numpy as np
import uproot

from . import archive, events, model, stats


def tables(out, results):
    factors = {}
    with (out / "results.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow("comparison bin low_rad high_rad raw_a raw_b f_a sd_a f_b sd_b "
                        "ratio sd_ratio lower upper interval q".split())
        for key, result in results.items():
            factors[key] = result.factors
            n, d, ratio = result.value
            sn, sd, sr = result.sd
            edges = np.linspace(0, np.pi, len(n)+1)
            for i, status in enumerate(result.status):
                writer.writerow([key, i+1, edges[i], edges[i+1], *result.counts[:, i],
                                 n[i], sn[i], d[i], sd[i], ratio[i], sr[i],
                                 result.lower[2, i], result.upper[2, i], status, result.q])
    np.savez_compressed(out / "cov_factors.npz", **factors)


def build(args, out):
    if args.mode == "events":
        counts, info = events.load(args.manifest)
    elif args.mode == "archive":
        counts, info = archive.load(args.dd, args.schema9, args.hq2)
    else:
        with np.load(args.counts, allow_pickle=False) as inputs:
            counts = dict(inputs)
        info = {"source_sha256": model.sha(args.counts)}
    model.validate(counts)
    results = stats.calculate(counts)
    np.savez_compressed(out / "counts.npz", **counts)
    tables(out, results)
    versions = {"python": platform.python_version(), "numpy": np.__version__, "uproot": uproot.__version__}
    if args.plots:
        from . import figures
        figures.draw(results, out)
        versions["matplotlib"] = figures.mpl.__version__
    flags = {k: {i+1: s for i, s in enumerate(r.status) if s != "bounded"} for k, r in results.items()}
    manifest = dict(mode=args.mode, inputs=info, versions=versions,
                    groups=len(counts["PbPb_dd"]), centrality=model.CENT, pt=model.PT,
                    flavor=model.FLAVORS, selection="momentum; phi+phir; 45 deg; |eta|<4",
                    energy_TeV=5.02, energy_basis="article setting, not inferred from ROOT",
                    flagged_bins={k: v for k, v in flags.items() if v},
                    code={p.name: model.sha(p) for p in sorted(Path(__file__).parent.glob("*.py"))},
                    outputs={p.name: model.sha(p) for p in sorted(out.iterdir()) if p.is_file()})
    (out / "run.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")
    return len(results), sum(map(len, flags.values()))


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    modes = cli.add_subparsers(dest="mode", required=True)
    raw = modes.add_parser("events", help="read original EPOS ROOT and .hq2 files")
    raw.add_argument("manifest", type=Path, help="ordered TSV: system, group, root, hq2")
    old = modes.add_parser("archive", help="audit and reduce the archived inputs")
    old.add_argument("--dd", required=True, type=Path, help="DDChain snapshot")
    old.add_argument("--schema9", required=True, type=Path, help="momentum-sector run")
    old.add_argument("--hq2", required=True, type=Path, help="ordinal download with FREEZE.json")
    replay = modes.add_parser("replay", help="start from an earlier counts.npz")
    replay.add_argument("counts", type=Path)
    for sub in (raw, old, replay):
        sub.add_argument("--out", type=Path, required=True, help="new output directory")
        sub.add_argument("--plots", action="store_true", help="also render the nine article plots")
    args = cli.parse_args(argv)
    dst = args.out.resolve()
    if dst.exists():
        cli.error(f"output already exists: {dst}")
    dst.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dst.parent) as tmp:
        folder = Path(tmp) / "ready"
        folder.mkdir()
        n, flagged = build(args, folder)
        folder.rename(dst)
    print(f"{n} comparisons, {flagged} flagged bins (see run.json): {dst}")


if __name__ == "__main__":
    main()
