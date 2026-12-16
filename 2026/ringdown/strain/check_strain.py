"""Offline GWOSC strain check. This statistic does not estimate quasinormal modes."""
import argparse
import csv
import hashlib
from pathlib import Path
import numpy as np
from scipy import signal

ROOT = Path(__file__).resolve().parent
FS = 4096
WIDTH = FS // 4
OFFSETS = np.r_[np.arange(-14, -3), np.arange(4, 15)] * WIDTH
GPS = {"GW250114": 1420878141.2, "GW150914": 1126259462.4}
DIGESTS = {
    "GW250114_H1": "6721c33757570ab0f65a26d6a3ad4e6edd027f92c6580395757cc8d43e97d05d",
    "GW250114_L1": "5ca0ef71a89034e01660c825fb8742bd004a3f0228e5448d7edb5d1df9609a5b",
    "GW150914_H1": "684ed5f993c041d05290e95dc81807db9e89d308a5dcfc55f01090500e00a2a4",
    "GW150914_L1": "75e4f96d8c5545da0169a8fbf52976a967ad69ae224084f8fdfe89402ffac2ef",
}


def load(event, detector):
    key = f"{event}_{detector}"
    with np.load(ROOT / (key + ".npz"), allow_pickle=False) as archive:
        x = archive["strain"].astype("<f8")
    if x.shape != (16*FS,) or hashlib.sha256(x.tobytes()).hexdigest() != DIGESTS[key]:
        raise ValueError(f"Bad GWOSC excerpt for {key}")
    return x


def kernel(x):
    # Train only on [-8, -4) and [4, 8), in seconds from the rounded center.
    noise = np.stack((x[:4*FS], x[-4*FS:]))
    f, p = signal.welch(noise, FS, window="hann", nperseg=FS, noverlap=FS//2,
                        detrend="constant", scaling="density", average="mean")
    psd = p.mean(axis=0)
    gain = np.interp(f, [35, 50, 335, 350], [0, 1, 1, 0])
    h = np.fft.fftshift(np.fft.irfft(gain / np.sqrt(psd)))
    # Limit support to ±250 ms. Remove residual DC and linear trend response.
    h = h[FS//4:3*FS//4+1]
    taper = signal.windows.tukey(len(h), alpha=0.25)
    return (h - np.average(h, weights=taper)) * taper


def evaluate(x):
    filtered = signal.fftconvolve(x, kernel(x), mode="same")
    sample = np.arange(-WIDTH//2, WIDTH//2) + len(x)//2
    on = filtered[sample]
    off = filtered[OFFSETS[:, None] + sample]
    power = np.mean(off**2, axis=1)
    baseline = np.median(power)
    return on / np.sqrt(baseline), power / baseline


def analyze():
    """Return one summary per detector, individual controls, and normalized traces."""
    summary, controls, trace = [], [], []
    for event, gps in GPS.items():
        data = {}
        for detector in ("H1", "L1"):
            on, off = evaluate(load(event, detector))
            ratio = float(np.mean(on**2))
            summary.append(dict(event=event, detector=detector, gps=gps, ratio=ratio,
                                controls=len(off), exceedances=int(np.count_nonzero(off >= ratio))))
            for t, power in zip(OFFSETS, off, strict=True):
                controls.append(dict(event=event, detector=detector, offset_s=float(t/FS),
                                     ratio=float(power)))
            data[detector] = on
        for i in range(WIDTH):
            trace.append(dict(event=event, time_ms=(i-WIDTH//2)*1000/FS,
                              H1=float(data["H1"][i]), L1=float(data["L1"][i])))
    return summary, controls, trace


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate all three CSVs.")
    args = parser.parse_args()
    outputs = analyze()
    for name, rows in zip(("summary", "controls", "trace"), outputs, strict=True):
        path = ROOT / (name + ".csv")
        if args.write:
            with path.open("w", newline="", encoding="utf-8") as file:
                writer = csv.DictWriter(file, fieldnames=rows[0], lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
        with path.open(encoding="utf-8") as file:
            recorded = list(csv.DictReader(file))
        if len(recorded) != len(rows):
            raise ValueError(f"{name} row count mismatch")
        for key, example in rows[0].items():
            if isinstance(example, str):
                if any(old[key] != new[key] for old, new in zip(recorded, rows)):
                    raise ValueError(f"{name} {key} mismatch")
            else:
                np.testing.assert_allclose([float(r[key]) for r in recorded],
                                           [r[key] for r in rows], atol=1e-8, rtol=1e-8)
    # Check the FFT implementation with direct sliding dot products for all windows.
    for row in outputs[0]:
        x = load(row["event"], row["detector"])
        h = kernel(x)
        assert np.allclose(h, h[::-1], atol=np.max(abs(h))*1e-14)
        assert abs(h.sum()) < np.max(abs(h))*1e-12
        windows = np.lib.stride_tricks.sliding_window_view(x, len(h))
        centers = len(x)//2 + np.r_[0, OFFSETS] - len(h)//2
        indexes = centers[:, None] + np.arange(-WIDTH//2, WIDTH//2)
        assert indexes.min() >= 4*FS and indexes.max()+len(h) <= 12*FS
        power = np.array([np.mean((windows[i[0]:i[-1]+1] @ h)**2) for i in indexes])
        np.testing.assert_allclose(power[0]/np.median(power[1:]), row["ratio"], rtol=1e-8)
        assert np.sum(power[1:] >= power[0]) == row["exceedances"]
    for row in outputs[0]:
        print(row)


if __name__ == "__main__":
    main()
