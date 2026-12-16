"""Recreate the 16 s unfiltered excerpts from GWOSC HDF5. Optional network step."""
import argparse
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen
import shutil

import numpy as np
import h5py

ROOT = Path(__file__).resolve().parent
FS = 4096
EVENTS = {
    # GPS start, catalog center offset in samples, URL prefix, name after detector,
    # H1 SHA-256, L1 SHA-256. Checksums cover the complete GWOSC HDF5 products.
    "GW250114": (1420877824, round(317.2 * FS),
        "https://gwosc.org/archive/data/O4b_4KHZ_R1/1420820480/",
        "_GWOSC_O4b_4KHZ_R1-1420877824-4096.hdf5",
        "db0b394ff10573f0e86b484adc59f176307c53fdc5f5ba5109a898f712674889",
        "d95a6ebf274800f48fd966caf9198d6e2f91928d50d339c0c592defee06e82c1"),
    "GW150914": (1126259447, round(15.4 * FS),
        "https://gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3/",
        "_GWOSC_4KHZ_R1-1126259447-32.hdf5",
        "c5ea87beced5094b56b4d694f3a36e6d59f74d3a46e546b980a6a199d1f252a9",
        "9d65bde82f7ec035bea4c02228bce4acb3dcaae774c047edce71ef2ad64f1cc4")
}


def require_bits(group, key, required, seconds):
    names = [name.decode() for name in group[key + "Shortnames"][:]]
    mask = group[key + "mask"][seconds]
    for name in required:
        if not (mask & (1 << names.index(name))).all():
            raise ValueError(f"{name} failed in source interval")


def extract(path, sha, detector, start, center):
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != sha:
            raise ValueError(f"Unexpected HDF5 checksum for {path.name}")
    first, end = center - 8*FS, center + 8*FS
    seconds = slice(first // FS, (end + FS - 1) // FS)
    with h5py.File(path) as f:
        raw = f["strain/Strain"]
        if (f["meta/Detector"][()].decode() != detector
                or f["meta/GPSstart"][()] != start
                or raw.attrs["Xstart"] != start
                or raw.attrs["Xspacing"] != 1/FS):
            raise ValueError("GWOSC metadata mismatch")
        require_bits(f["quality/simple"], "DQ", ["DATA", "CBC_CAT1", "CBC_CAT2", "CBC_CAT3"], seconds)
        require_bits(f["quality/injections"], "Inj", ["NO_CBC_HW_INJ", "NO_BURST_HW_INJ"], seconds)
        x = raw[first:end].astype("<f8")
    if len(x) != 16*FS or not np.isfinite(x).all():
        raise ValueError("Bad strain samples")
    return x


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="Local HDF5 directory. Omit for GWOSC download.")
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        for event, (start, center, prefix, suffix, *digests) in EVENTS.items():
            for detector, sha in zip(("H1", "L1"), digests, strict=True):
                name = detector[0] + "-" + detector + suffix
                path = (args.source or Path(temp)) / name
                if args.source is None:
                    with urlopen(prefix + name, timeout=180) as src, path.open("wb") as target:
                        shutil.copyfileobj(src, target)
                x = extract(path, sha, detector, start, center)
                print(event, detector, hashlib.sha256(x.tobytes()).hexdigest())
                np.savez_compressed(ROOT / f"{event}_{detector}.npz", strain=x)


if __name__ == "__main__":
    main()
