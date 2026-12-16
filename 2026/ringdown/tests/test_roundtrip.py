"""Local handoff regression. Saved simulator counts are test fixtures only."""
import csv
import gzip
import lzma
from itertools import islice
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from qiskit import qasm2
from gates import roundtrip as rt


def archived(readout, mode):
    path = rt.ROOT / "replication" / f"counts-{readout}.csv.gz"
    with gzip.open(path, "rt", encoding="utf-8", newline="") as file:
        rows = (row for row in csv.DictReader(file)
                if int(row["mode"]) == mode and int(row["seed"]) == 301)
        return list(islice(rows, 170))


def histogram(row):
    if row["arm"] == "ancilla":
        return {"0": int(row["k"]), "1": int(row["one"])}
    return {f"{i:03b}": int(row[f"v{i:03b}"]) for i in range(8)}


def coords(row):
    return [float(row[k]) for k in rt.FIELDS]


class RoundtripTests(unittest.TestCase):
    def test_complete_compact_replay_from_eight_bins(self):
        # Exercise every recorded batch through the file exchange interface.
        def chosen(r):
            return (r["encoding"] == "compact" and r["allocation"] == "adaptive"
                    and int(r["mode"]) == 221 and int(r["seed"]) == 701
                    and float(r["dep"]) == .001 and float(r["flip"]) == .01)

        folder = rt.ROOT / "allocation"
        with lzma.open(folder / "counts.csv.xz", "rt") as f:
            logs = list(islice((r for r in csv.DictReader(f) if chosen(r)), 170))
        with (folder / "history.csv").open() as f:
            states = [r for r in csv.DictReader(f) if chosen(r)]
        self.assertEqual((len(logs), len(states)), (170, 11))
        with TemporaryDirectory() as tmp:
            src = Path(tmp) / "0"
            packet = rt.start(src, 221, "vote", "compact", "adaptive")
            cursor = 0
            for batch in range(20):
                reply = rt.read(src / "template.json")
                self.assertEqual(len(packet["circuits"]), 1 if batch % 2 else 16)
                for c in packet["circuits"]:
                    row = logs[cursor]
                    self.assertEqual(row["role"], packet["role"])
                    self.assertEqual(c["shots"], int(row["eval_shots"]))
                    self.assertEqual(c["cx"], int(row["cx"]))
                    self.assertEqual(qasm2.load(str(src / c["file"]), strict=True).num_qubits, 5)
                    reply["counts"][c["file"]] = {f"{i:03b}": int(row[f"v{i:03b}"]) for i in range(8)}
                    if batch % 2:
                        np.testing.assert_allclose(coords(c["parameters"]), coords(states[batch//2+1]),
                                                   atol=2e-7, rtol=0.)
                    cursor += 1
                rt.write(src / "reply.json", reply)
                nxt = Path(tmp) / str(batch+1)
                packet = rt.advance(src, src / "reply.json", nxt)
                src = nxt
            self.assertEqual((cursor, packet["shots"]), (170, 1566720))
            np.testing.assert_allclose(coords(packet["endpoint"]), coords(states[-1]), atol=2e-7, rtol=0.)

    def test_compact_adaptive_shots_follow_probes(self):
        # Decoded k, second-step shot schedule and endpoint from compact/adaptive
        # 221, dep=.001, seed 701. The two-bin histograms are synthetic fixtures
        # preserving those k values. Varying the monitor must leave sizes unchanged.
        first = [59, 54, 50, 57, 47, 66, 57, 48, 59, 54, 45, 37, 48, 58, 67, 52]
        second = [18, 13, 20, 13, 16, 9, 19, 14, 15, 19, 20, 11, 169, 140, 160, 155]
        schedule = [2953, 2977, 2841, 2946, 3074, 2851, 26756, 29330]
        with TemporaryDirectory() as tmp:
            src = Path(tmp) / "01"
            with self.assertRaisesRegex(ValueError, "vote"):
                rt.start(src, 221, "ancilla", "compact", "adaptive")
            packet = rt.start(src, 221, "vote", "compact", "adaptive")
            for i, ks in enumerate([first, [0], second]):
                response = rt.read(src / "template.json")
                shots = [c["shots"] for c in packet["circuits"]]
                expected = np.repeat(schedule, 2).tolist() if i == 2 else [9216]*len(ks)
                self.assertEqual(shots, expected)
                self.assertEqual(packet["shots_per_circuit"], None if i == 2 else 9216)
                for c, k in zip(packet["circuits"], ks, strict=True):
                    qc = qasm2.load(str(src / c["file"]), strict=True)
                    self.assertEqual((qc.num_qubits, qc.count_ops()["cx"]), (5, 15))
                    response["counts"][c["file"]] = {"000": k, "111": c["shots"] - k}
                good = src / "reply.json"
                rt.write(good, response)
                nxt = Path(tmp) / f"after{i}"
                if i == 2:
                    # Preserve the total while assigning two individual files the wrong sizes.
                    bins = list(response["counts"].values())
                    bins[0]["111"] += 1
                    bins[1]["111"] -= 1
                    rt.write(src / "wrong.json", response)
                    with self.assertRaisesRegex(ValueError, "2953 shots"):
                        rt.advance(src, src / "wrong.json", nxt)
                    self.assertFalse(nxt.exists())
                packet = rt.advance(src, good, nxt)
                src = nxt
            self.assertEqual(packet["role"], "monitor")
            self.assertEqual(packet["circuits"][0]["shots"], 9216)
            np.testing.assert_allclose(coords(packet["state"])[:2],
                                       [.5035144385057, .2537466745615072], atol=1e-9, rtol=0)

    def test_replication_probes_monitor_and_next_step(self):
        for readout, mode, width in [("ancilla", 221, 1), ("vote", 220, 3)]:
            with self.subTest(readout=readout), TemporaryDirectory() as tmp:
                folder = Path(tmp)
                rows = archived(readout, mode)
                probes, monitor, nxt = (folder / s for s in ["first", "check", "next"])
                first = rt.start(probes, mode, readout)
                self.assertEqual(len(first["circuits"]), 16)
                files = [c["file"] for c in first["circuits"]]
                self.assertEqual(len(set(files)), 16)
                for c, row in zip(first["circuits"], rows[:16], strict=True):
                    qc = qasm2.load(str(probes / c["file"]), strict=True)
                    self.assertEqual(qc.num_qubits, width+2)
                    self.assertEqual(qc.num_clbits, width)
                    self.assertEqual(qc.count_ops()["measure"], width)
                    np.testing.assert_allclose(coords(c["parameters"]), coords(row), atol=1e-10)
                # Reversing the JSON keys must not reverse the optimizer directions.
                raw = rt.read(probes / "template.json")
                raw["counts"] = {files[i]: histogram(rows[i]) for i in reversed(range(16))}
                rt.write(folder / "first.json", raw)
                m = rt.advance(probes, folder / "first.json", monitor)
                self.assertEqual(m["role"], "monitor")
                np.testing.assert_allclose(coords(m["state"]), coords(rows[16]), atol=1e-10)
                decoded = rt.read(monitor / "previous.json")["decoded"]
                for i, name in enumerate(files):
                    self.assertEqual(decoded[name]["decoded_zero_count"], int(rows[i]["k"]))
                reply = rt.read(monitor / "template.json")
                reply["counts"][m["circuits"][0]["file"]] = histogram(rows[16])
                rt.write(folder / "monitor.json", reply)
                second = rt.advance(monitor, folder / "monitor.json", nxt)
                self.assertEqual(second["step"], 2)
                self.assertEqual(second["state"], m["state"])
                for c, saved in zip(second["circuits"], rows[17:33], strict=True):
                    np.testing.assert_allclose(coords(c["parameters"]), coords(saved), atol=1e-8)

    def test_validation_and_last_monitor(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            src, target = folder / "last", folder / "end"
            row = archived("vote", 221)[-1]
            m = rt.packet(src, 221, "vote", 10, "monitor", np.array(coords(row)))
            name = m["circuits"][0]["file"]
            reply = rt.read(src / "template.json")
            for i, wrong in enumerate([{}, {name: None}, {name: {"0": 9216}},
                                       {name: {"000": 9215}}, {name: {"000": 9216.0}},
                                       {name: {"000": True, "111": 9215}},
                                       {name: {"000": -1, "111": 9217}}]):
                path = folder / f"bad{i}.json"
                rt.write(path, dict(reply, counts=wrong))
                with self.assertRaises(ValueError):
                    rt.advance(src, path, target)
                self.assertFalse(target.exists())
            reply["counts"][name] = histogram(row)
            path = folder / "wrong_batch.json"
            rt.write(path, dict(reply, manifest_sha256="wrong"))
            with self.assertRaises(ValueError):
                rt.advance(src, path, target)
            path.write_text('{"counts": {}, "counts": {}}', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                rt.read(path)
            rt.write(folder / "valid.json", reply)
            final = rt.advance(src, folder / "valid.json", target)
            self.assertEqual(final["endpoint"], m["state"])
            self.assertEqual(final["shots"], 1566720)
            self.assertEqual(final["monitor"][name]["decoded_zero_count"], int(row["k"]))
            with self.assertRaises(FileExistsError):
                rt.advance(src, folder / "valid.json", target)
            (src / name).write_bytes(b"edited")
            with self.assertRaisesRegex(ValueError, "Circuit file mismatch"):
                rt.advance(src, folder / "valid.json", folder / "tamper")
            with self.assertRaisesRegex(ValueError, "outside"):
                rt.start(rt.ROOT, 220, "ancilla")


if __name__ == "__main__":
    unittest.main()
