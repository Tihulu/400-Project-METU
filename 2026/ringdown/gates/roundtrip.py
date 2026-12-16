"""Export a local QR batch or advance it from raw counts. No execution service."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import uuid

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gates.decode import decode
from gates.stress import READOUTS, compiled, export
from adaptive_search import ENCODINGS, POLICIES, MINIMUM, allocate
from compact import compact_circuit
from gate_search import compiler
from optimize import ANGLES, ROOT, START, init, paired
from replicate import Q
import numpy as np

FIELDS = ("u", "v", *ANGLES)


def read(path):
    def unique(pairs):
        obj = dict(pairs)
        if len(obj) != len(pairs):
            raise ValueError(f"Duplicate JSON key in {path}")
        return obj
    obj = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique)
    if not isinstance(obj, dict):
        raise ValueError("Expected a JSON object")
    return obj


def write(path, obj):
    with path.open("x", encoding="utf-8") as file:
        json.dump(obj, file, indent=2, allow_nan=False)
        file.write("\n")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def state(x):
    return dict(zip(FIELDS, map(float, x), strict=True))


def names(step, role):
    if role == "monitor":
        return [f"s{step:02d}-monitor.qasm"]
    return [f"s{step:02d}-p{i:02d}.qasm" for i in range(1, 17)]


def schedule(readout, encoding, allocation, x, step, role, lag):
    """Rebuild the requested sizes from the last probe counts, never the monitor."""
    if encoding not in ENCODINGS or allocation not in POLICIES:
        raise ValueError("Unknown encoder or allocation")
    if readout != "vote" and (encoding != "dense" or allocation != "uniform"):
        raise ValueError("Compact and adaptive settings require --readout vote")
    if allocation == "adaptive" and (step > 1 or role == "monitor"):
        if (not isinstance(lag, list) or len(lag) != 16
                or any(type(k) is not int or type(s) is not int or not 0 <= k <= s
                       or s < MINIMUM for k, s in lag)
                or sum(s for _, s in lag) != 16*Q
                or any(lag[i][1] != lag[i+1][1] for i in range(0, 16, 2))):
            raise ValueError("Invalid probe history")
    if role == "monitor":
        return [Q]
    return [s for s in allocate(allocation, x, step-1, lag) for _ in range(2)]


def packet(dest, mode, readout, step, role, x, previous=None, *,
           encoding="dense", allocation="uniform", lag=None):
    """Make an immutable successor. Never write into the study or reuse a folder."""
    dest = Path(dest).expanduser().resolve()
    if dest.is_relative_to(ROOT):
        raise ValueError("Use a new destination outside the study directory")
    if role != "complete":
        sizes = schedule(readout, encoding, allocation, x, step, role, lag)
    dest.mkdir(parents=True, exist_ok=False)
    if previous is not None:
        write(dest / "previous.json", previous)
    if role == "complete":
        result = dict(mode=mode, readout=readout, encoding=encoding, allocation=allocation,
                      steps=10, shots=170*Q,
                      endpoint=state(x), monitor=previous["decoded"])
        write(dest / "final.json", result)
        return result

    xs = paired(x, step-1)[0] if role == "probe" else [x]
    files = names(step, role)
    circuits = []
    for name, y, shots in zip(files, xs, sizes, strict=True):
        qc = (compiler().run(compact_circuit(y)) if encoding == "compact"
              else compiled(y, readout))
        path = dest / name
        path.write_bytes(export(qc).encode("ascii"))
        circuits.append(dict(file=name, sha256=digest(path), parameters=state(y),
                             shots=shots, depth=qc.depth(), cx=qc.count_ops()["cx"]))
    manifest = dict(batch=uuid.uuid4().hex, mode=mode, readout=readout, step=step,
                    encoding=encoding, allocation=allocation, prior_probes=lag,
                    role=role, state=state(x), shots_per_circuit=Q if set(sizes) == {Q} else None,
                    circuits=circuits)
    write(dest / "manifest.json", manifest)
    write(dest / "template.json", dict(manifest_sha256=digest(dest / "manifest.json"),
                                       counts=dict.fromkeys(files)))
    return manifest


def start(dest, mode, readout, encoding="dense", allocation="uniform"):
    if mode not in START or readout not in READOUTS:
        raise ValueError("Unknown mode or readout")
    return packet(dest, mode, readout, 1, "probe", init(mode),
                  encoding=encoding, allocation=allocation)


def advance(source, response, dest):
    """Bind counts to this exact packet and evaluate one update or one monitor."""
    src = Path(source).expanduser().resolve()
    path = src / "manifest.json"
    manifest, raw = read(path), read(Path(response).expanduser())
    if set(raw) != {"manifest_sha256", "counts"} or raw["manifest_sha256"] != digest(path):
        raise ValueError("Expected the matching template with its original manifest hash")
    step, role = manifest["step"], manifest["role"]
    mode, readout = manifest["mode"], manifest["readout"]
    # Original fixed-shot packets have no encoder, allocation or per-file shot fields.
    encoding = manifest.get("encoding", "dense")
    allocation = manifest.get("allocation", "uniform")
    lag = manifest.get("prior_probes")
    if (mode not in START or readout not in READOUTS
            or type(step) is not int or not 1 <= step <= 10 or role not in ("probe", "monitor")):
        raise ValueError("Invalid batch settings")
    x = np.array([manifest["state"][k] for k in FIELDS], dtype=float)
    if x.shape != (8,) or not np.isfinite(x).all():
        raise ValueError("Invalid starting state")
    sizes = schedule(readout, encoding, allocation, x, step, role, lag)
    if manifest["shots_per_circuit"] != (Q if set(sizes) == {Q} else None):
        raise ValueError("Inconsistent batch shot count")
    files = names(step, role)
    counts = raw["counts"]
    if not isinstance(counts, dict) or set(counts) != set(files):
        raise ValueError("Supply exactly one histogram per listed circuit")
    if role == "probe":
        xs, update = paired(x, step-1)
    else:
        xs = [x]
    decoded = {}
    for name, row, y, shots in zip(files, manifest["circuits"], xs, sizes, strict=True):
        if row["file"] != name or digest(src / name) != row["sha256"]:
            raise ValueError(f"Circuit file mismatch for {name}")
        recorded = [row["parameters"][k] for k in FIELDS]
        if not np.allclose(y, recorded, atol=1e-10, rtol=0):
            raise ValueError("Probe mismatch. Use the same software environment.")
        info = decode(counts[name], readout)
        requested = row["shots"] if "allocation" in manifest else Q
        if type(requested) is not int or requested != shots or info["shots"] != shots:
            raise ValueError(f"{name} requires exactly {shots} shots")
        decoded[name] = info
    if role == "probe":
        x = update([decoded[name]["uncorrected_cost"] for name in files])
        if allocation == "adaptive":
            lag = [[decoded[name]["decoded_zero_count"], decoded[name]["shots"]]
                   for name in files]
        next_role = "monitor"
    else:
        next_role = "complete" if step == 10 else "probe"
        step += 1
    return packet(dest, mode, readout, step, next_role, x,
                  previous=dict(response=raw, decoded=decoded),
                  encoding=encoding, allocation=allocation, lag=lag)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    first = commands.add_parser("start", help="Export the first 16 probes")
    first.add_argument("--mode", type=int, choices=START, required=True)
    first.add_argument("--readout", choices=READOUTS, required=True)
    first.add_argument("--encoding", choices=ENCODINGS, default="dense")
    first.add_argument("--allocation", choices=POLICIES, default="uniform")
    first.add_argument("destination", type=Path)
    nxt = commands.add_parser("advance", help="Validate a response and write a fresh successor")
    nxt.add_argument("batch", type=Path)
    nxt.add_argument("response", type=Path)
    nxt.add_argument("destination", type=Path)
    args = parser.parse_args()
    try:
        if args.command == "start":
            result = start(args.destination, args.mode, args.readout, args.encoding, args.allocation)
        else:
            result = advance(args.batch, args.response, args.destination)
    except (OSError, KeyError, TypeError, ValueError) as exc:
        parser.error(str(exc))
    print(json.dumps({k: v for k, v in result.items() if k not in ("circuits", "prior_probes")}, indent=2))
    for row in result.get("circuits", []):
        print(row["file"], row["shots"], "shots")
    print("Output directory", args.destination)


if __name__ == "__main__":
    main()
