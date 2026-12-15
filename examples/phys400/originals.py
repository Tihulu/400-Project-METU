# SPDX-License-Identifier: AGPL-3.0-only
"""Verify or export the recorded PHYS 400 sources offline, without executing them."""

import argparse
import ast
import hashlib
from pathlib import Path
import shutil

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REVISION = "add2ed1b980913eff8ef74ce39177acca4312e91"
SHA256 = {
    "hawkingrad.py": "3694ef012cef2532383db75228012bbe9fd332b951836540e0b6eff7c357d4b8",
    "runhamiltonian.py": "bafc02ca50acb5c927a76913b85d7e02bfb329981a93dcf2551be27e2b5b1c53",
}


def source(name):
    """Remove only the four added lines and restore the recorded newline convention."""
    expected = SHA256[name]
    data = (ROOT / name).read_bytes().replace(b"\r\n", b"\n")
    body = data.split(b"\n", 4)[-1]
    if name == "hawkingrad.py":
        body = body.replace(b"\n", b"\r\n")
    if hashlib.sha256(body).hexdigest() != expected:
        raise ValueError(f"{name} differs from {REVISION}. Check the root files.")
    return body


def pauli_terms(name):
    """Read the active, top-level four-qubit sum. Ignore comments and quoted examples."""
    target = {"hawkingrad.py": "Hp", "runhamiltonian.py": "H2_op"}[name]
    tree = ast.parse(source(name), filename=name)
    value, = (node.value for node in tree.body if isinstance(node, ast.Assign)
              and isinstance(node.targets[0], ast.Name) and node.targets[0].id == target)

    def terms(node):
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
            yield from terms(node.left)
            yield from terms(node.right)
            return
        # The old opflow syntax was (coefficient * A ^ B ^ C ^ D).
        tail = []
        while isinstance(node, ast.BinOp) and isinstance(node.op, ast.BitXor):
            tail.insert(0, node.right.id)
            node = node.left
        if not isinstance(node, ast.BinOp) or not isinstance(node.op, ast.Mult):
            raise ValueError("Unexpected Pauli expression")
        word = node.right.id + "".join(tail)
        if len(word) != 4 or set(word) - set("IXYZ"):
            raise ValueError(f"Unexpected Pauli word {word}")
        yield word, complex(ast.literal_eval(node.left))

    return list(terms(value))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path, help="write the two files and notices to a NEW directory")
    args = parser.parse_args()
    files = {name: source(name) for name in SHA256}
    print(f"Recorded revision {REVISION}")
    for name, body in files.items():
        print(f"{hashlib.sha256(body).hexdigest()}  {name}  ({len(body)} bytes)")
    if args.export:
        out = args.export
        if out.exists():
            parser.error(f"{out} exists. Choose a new directory.")
        out.mkdir(parents=True)
        for name, body in files.items():
            (out / name).write_bytes(body)
        (out / "LICENSES").mkdir()
        for path in ["LICENSE", "LICENSES/Apache-2.0.txt"]:
            shutil.copyfile(ROOT / path, out / path)
        shutil.copyfile(HERE / "NOTICE.md", out / "NOTICE.md")
        print(f"Exported sources and accompanying notices to {out}")


if __name__ == "__main__":
    main()
