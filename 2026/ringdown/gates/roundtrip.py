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


def packet(dest, mode, readout, step, role, x, previous=None):
    """Make an immutable successor. Never write into the study or reuse a folder."""
    dest = Path(dest).expanduser().resolve()
    if dest.is_relative_to(ROOT):
        raise ValueError("Use a new destination outside the study directory")
    dest.mkdir(parents=True, exist_ok=False)
    if previous is not None:
        write(dest / "previous.json", previous)
    if role == "complete":
        result = dict(mode=mode, readout=readout, steps=10, shots=170*Q,
                      endpoint=state(x), monitor=previous["decoded"])
        write(dest / "final.json", result)
        return result

    xs = paired(x, step-1)[0] if role == "probe" else [x]
    files = names(step, role)
    circuits = []
    for name, y in zip(files, xs, strict=True):
        qc = compiled(y, readout)
        path = dest / name
        path.write_bytes(export(qc).encode("ascii"))
        circuits.append(dict(file=name, sha256=digest(path), parameters=state(y),
                             depth=qc.depth(), cx=qc.count_ops()["cx"]))
    manifest = dict(batch=uuid.uuid4().hex, mode=mode, readout=readout, step=step,
                    role=role, state=state(x), shots_per_circuit=Q, circuits=circuits)
    write(dest / "manifest.json", manifest)
    write(dest / "template.json", dict(manifest_sha256=digest(dest / "manifest.json"),
                                       counts=dict.fromkeys(files)))
    return manifest


def start(dest, mode, readout):
    if mode not in START or readout not in READOUTS:
        raise ValueError("Unknown mode or readout")
    return packet(dest, mode, readout, 1, "probe", init(mode))


def advance(source, response, dest):
    """Bind counts to this exact packet and evaluate one update or one monitor."""
    src = Path(source).expanduser().resolve()
    path = src / "manifest.json"
    manifest, raw = read(path), read(Path(response).expanduser())
    if set(raw) != {"manifest_sha256", "counts"} or raw["manifest_sha256"] != digest(path):
        raise ValueError("Expected the matching template with its original manifest hash")
    step, role = manifest["step"], manifest["role"]
    mode, readout = manifest["mode"], manifest["readout"]
    if (mode not in START or readout not in READOUTS or manifest["shots_per_circuit"] != Q
            or type(step) is not int or not 1 <= step <= 10 or role not in ("probe", "monitor")):
        raise ValueError("Invalid batch settings")
    x = np.array([manifest["state"][k] for k in FIELDS], dtype=float)
    if x.shape != (8,) or not np.isfinite(x).all():
        raise ValueError("Invalid starting state")
    files = names(step, role)
    counts = raw["counts"]
    if not isinstance(counts, dict) or set(counts) != set(files):
        raise ValueError("Supply exactly one histogram per listed circuit")
    if role == "probe":
        xs, update = paired(x, step-1)
    else:
        xs = [x]
    decoded = {}
    for name, row, y in zip(files, manifest["circuits"], xs, strict=True):
        if row["file"] != name or digest(src / name) != row["sha256"]:
            raise ValueError(f"Circuit file mismatch for {name}")
        recorded = [row["parameters"][k] for k in FIELDS]
        if not np.allclose(y, recorded, atol=1e-10, rtol=0):
            raise ValueError("Probe mismatch. Use the same software environment.")
        info = decode(counts[name], readout)
        if info["shots"] != Q:
            raise ValueError(f"{name} requires exactly {Q} shots")
        decoded[name] = info
    if role == "probe":
        x = update([decoded[name]["uncorrected_cost"] for name in files])
        next_role = "monitor"
    else:
        next_role = "complete" if step == 10 else "probe"
        step += 1
    return packet(dest, mode, readout, step, next_role, x,
                  previous=dict(response=raw, decoded=decoded))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    first = commands.add_parser("start", help="Export the first 16 probes")
    first.add_argument("--mode", type=int, choices=START, required=True)
    first.add_argument("--readout", choices=READOUTS, required=True)
    first.add_argument("destination", type=Path)
    nxt = commands.add_parser("advance", help="Validate a response and write a fresh successor")
    nxt.add_argument("batch", type=Path)
    nxt.add_argument("response", type=Path)
    nxt.add_argument("destination", type=Path)
    args = parser.parse_args()
    try:
        if args.command == "start":
            result = start(args.destination, args.mode, args.readout)
        else:
            result = advance(args.batch, args.response, args.destination)
    except (OSError, KeyError, TypeError, ValueError) as exc:
        parser.error(str(exc))
    print(json.dumps({k: v for k, v in result.items() if k != "circuits"}, indent=2))
    print("Output directory", args.destination)


if __name__ == "__main__":
    main()
