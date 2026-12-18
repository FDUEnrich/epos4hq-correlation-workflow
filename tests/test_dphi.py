"""Reproducible tests; no project data, server, TeX, PyROOT or network required."""
import contextlib
import csv
import gzip
import io
import json
from pathlib import Path
import struct
import tempfile
import unittest

import awkward as ak
import numpy as np
import uproot

from dphi import archive, events, model, ordinal, pairs, stats
from dphi.__main__ import main

equal = np.testing.assert_array_equal
close = np.testing.assert_allclose


def event(ids, px, py=None):
    n = len(ids)
    data = dict(id=ids, ist=np.zeros(n), ity=np.full(n, 60), zus=np.full(n, -2.),
                ior=np.full(n, -1), px=px, py=np.zeros(n) if py is None else py, pz=np.zeros(n))
    return dict(np=n, phi=0., phir=0., **{k: np.asarray(v) for k, v in data.items()})


class Selection(unittest.TestCase):
    def test_rank_gaps_unmatched_and_stable_ties(self):
        equal(model.rank([7]*10 + [-1]), [0, 3, 1, 1, 1, 3, 2, 2, 2, 2, -1])
        equal(model.rank([1, 9, 8, 4, 6, 3, 7, 2, 0, 5]), [2, 0, 3, 3, 1, 2, 1, 2, 2, 1])

    def test_axis_folding_and_endpoints(self):
        self.assertEqual(pairs.sectors(np.pi, 0), (True, False))
        self.assertEqual(pairs.sectors(np.pi/2, 0), (False, True))
        self.assertEqual(pairs.sectors(np.pi/4, 0), (True, True))
        a, b = np.array([0.]), np.array([np.pi])
        self.assertEqual(pairs.direct(a, b).sum(), 0)
        self.assertEqual(pairs.sorted_os(a, b)[-1], 1)
        self.assertEqual(pairs.direct(np.array([3.13]), np.array([-3.13]))[0], 1)
        x, y = np.random.default_rng(42).uniform(-np.pi, np.pi, (2, 256))
        equal(pairs.direct(x, y), pairs.sorted_os(x, y))

    def test_os_ss_is_unordered_and_stage_is_not_prompt(self):
        h = model.blank(2)
        e = event([-140, -140, 140, 140, 4, -4, 4, -4], np.ones(8))
        e["ist"][4:] = [21, 21, 25, 25]
        e["ity"][0] = 0
        pairs.fill_event(h, "PbPb", 0, 1, e)
        equal(h["PbPb_dd"][0, 1, 0, :, :, 0], [[4, 1, 1], [4, 1, 1], [0, 0, 0]])
        self.assertEqual(h["PbPb_cc"][0, 1, 0, 0, 0], 1)
        self.assertEqual(h["PbPb_flavor"][0, 5, 0, 0], 2)

    def test_mixed_orientation_and_pt_edges(self):
        for x, y, cut in [(.5, .5, 1), (1., 1., 2), (2.5, 3., 3), (2.5, 6., 0),
                          (3., 5., 0), (5.1, 3., 4), (3., 5.1, 4)]:
            h = model.blank(2)
            e = event([-140, 140], [x, 0], [0, y])
            pairs.fill_event(h, "OO", 0, 0, e)
            totals = h["OO_dd"][0, 0, :, :, 0].sum(-1)
            self.assertEqual(totals[:, 1:].sum(), 0)
            equal(np.flatnonzero(totals[:, 0]), sorted({0, cut}))

    def test_ordinal_skips_type_four_without_consuming_quarks(self):
        def hadron(i, typ=0):
            return (i, typ, 1., 0., 0. if i < 0 else np.pi)
        a, b = hadron(-140), hadron(140)
        records = [hadron(140, 4), a, hadron(130), hadron(-130), a, b, a]
        self.assertEqual(list(ordinal.pairs([4, -4, 1, -1], records, 0)), [(29, True, False)])
        for initial in ([4, 4], [4], [], [4, -5]):
            self.assertFalse(list(ordinal.pairs(initial, [a, b], 0)))


class Errors(unittest.TestCase):
    def test_joint_covariance_and_independent_systems(self):
        data = np.random.default_rng(21).poisson(25, size=(64, 30))
        z = stats.compare(data, data)
        close(z.value[2], 1)
        close(z.sd[2], 0, atol=1e-14)
        close(z.lower[2], 1, atol=1e-7)
        other = stats.compare(data, data, independent=True)
        self.assertTrue(np.all(other.sd[2] > 0))
        c = z.factors.T @ z.factors
        close(c[:10, :10].sum(axis=1), 0, atol=1e-16)
        raw = stats.rebin(data, 10)
        replicas = stats.density(raw.sum(0) - raw)
        pseudo = 64*z.value[0] - 63*replicas
        close(c[:10, :10], np.cov(pseudo.T)/64, atol=1e-16)

    def test_net_is_summed_then_normalized_and_can_have_negative_bins(self):
        x = np.ones((3, 30), dtype=int)
        y = x.copy()
        y[0, :3] = 30
        y[:, -3:] = -1
        z = stats.compare(x, y)
        close(z.value[1], stats.density(stats.rebin(y, 10).sum(0)))
        self.assertLess(z.value[1, -1], 0)
        self.assertFalse(np.allclose(z.value[1], stats.density(stats.rebin(y, 10)).mean(0)))
        self.assertEqual(stats.fieller(1., .01, 0, .04, 0, 1)[2], "unbounded")
        self.assertEqual(stats.fieller(1., 0., 0, .04, 0, 1)[2], "zero_denominator")
        self.assertTrue(np.isnan(stats.compare(x, -x).lower[2]).all())


def fixture(folder, name, mismatched=False):
    """Real jagged ROOT branches and fixed-width Fortran sections, synthetic particles."""
    root, hq = (folder / (name+suffix) for suffix in (".root", ".hq2"))
    particle = event([-140, 140, 4, -4], [1., 1., 1., 1.])
    particle["ist"][2:] = [21, 21]
    data = {k: ak.Array([particle[k].tolist()]*10) for k in pairs.PARTICLE}
    data.update({k: np.zeros(10) for k in pairs.KEY})
    data.update(nev=np.arange(10), np=np.full(10, 4))
    with uproot.recreate(root) as f:
        types = {k: v.type.content if isinstance(v, ak.Array) else v.dtype for k, v in data.items()}
        f.mktree("teposevent0", types).extend(data)
    with hq.open("w") as stream:
        for i in range(10):
            stream.write(f"0 0 8\n0 0 0 0 0 0 {i+int(mismatched)}\n0 0 0 0 0 0 0 0\n")
            for ids in ((4, -4), (), (-140, 140), (), ()):
                stream.write(f"{len(ids)}\n")
                for j, code in enumerate(ids, 1):
                    p = "".join(f"{v:13.6E}" for v in (1, 0, 0, 1, 0))
                    stream.write(f" {j:7}{code:7}{p}  1\n")
        stream.write("-1\n10 10\nend\n")
    return root, hq


class Pipeline(unittest.TestCase):
    def test_require_signed_counts_for_replay(self):
        counts = model.blank(2)
        model.validate(counts)
        counts["OO_dd"] = counts["OO_dd"].astype("u8")
        with self.assertRaises(ValueError):
            model.validate(counts)

    def test_archive_ordinal_masks_and_checksum(self):
        with tempfile.TemporaryDirectory() as folder:
            home = Path(folder)
            mf = home / "manifests/PbPb_0000.json"
            gz = home / "events/PbPb_0000.gz"
            mf.parent.mkdir()
            gz.parent.mkdir()
            mf.write_text(json.dumps([["a.hq2", 0, 0, 10, "a.root", 2, 3]]))
            freeze = {"sig": "test", "jobs": {"PbPb_0000": model.sha(mf)}}
            (home / "FREEZE.json").write_text(json.dumps(freeze))
            # One selected in-plane entry, one out-of-acceptance entry per event.
            gz.write_bytes(gzip.compress(struct.pack("<iiiHH", 5, 2, 2, 7|32|64, 9|128) * 10))
            ok = {"sig": "test", "data": model.sha(gz), "files": 1, "events": 10}
            gz.with_suffix(".ok.json").write_text(json.dumps(ok))
            target = model.blank(2)["PbPb_candidate"]
            lookup = {"a.root": (1, 2, 3)}
            archive.candidates(home, lookup, target)
            equal(target[1, :, 1, 7], [1, 3, 4])
            self.assertEqual(target.sum(), 16)
            gz.write_bytes(b"corrupted")
            with self.assertRaisesRegex(ValueError, "checksum"):
                archive.candidates(home, lookup, target)

    def test_require_matched_headers_and_footer(self):
        with tempfile.TemporaryDirectory() as folder:
            root, hq = fixture(Path(folder), "bad", mismatched=True)
            self.assertIsNone(events.scan(root, hq)[1])
            hq.write_text("-1\n0 0\n")
            with self.assertRaises(ValueError):
                list(ordinal.events(hq))

    def test_raw_rank_output_and_non_destructive_replay(self):
        with tempfile.TemporaryDirectory() as folder:
            home = Path(folder)
            manifest = home / "manifest.tsv"
            with manifest.open("w", newline="") as stream:
                writer = csv.writer(stream, delimiter="\t")
                writer.writerow(["system", "group", "root", "hq2"])
                for s in model.SYSTEMS:
                    for g in range(2):
                        root, hq = fixture(home, s+str(g))
                        writer.writerow([s, g, root.name, hq.name if s == "PbPb" else "-"])
            out, other = home / "raw", home / "replay"
            with contextlib.redirect_stdout(io.StringIO()):
                main(["events", str(manifest), "--out", str(out)])
                replay = ["replay", str(out / "counts.npz"), "--out", str(other)]
                main(replay)
                with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
                    main(replay)
            with np.load(out / "counts.npz") as a:
                # A global stable rank, not two local percentiles.
                equal(a["PbPb_dd"][:, :, 0, 1, 0, 0], [[2, 6, 0], [0, 0, 8]])
                equal(a["PbPb_candidate"][:, :, 1, 0], a["PbPb_cc"][:, :, 0, 0, 0])
            self.assertEqual((out / "results.csv").read_bytes(), (other / "results.csv").read_bytes())
            self.assertTrue(json.loads((out / "run.json").read_text())["flagged_bins"])
            with manifest.open("a") as f:
                f.write("OO\t0\tOO0.root\t-\n")
            with self.assertRaises(ValueError):
                events.manifest(manifest)


if __name__ == "__main__":
    unittest.main()
