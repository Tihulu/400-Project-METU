# SPDX-License-Identifier: AGPL-3.0-only
"""PHYS 400 · Pauli normalizasyonu ve yarıçap döngüsü, ayrı kontroller.

Python 3.12. Kurulum için
    python -m pip install numpy==2.3.5 scipy==1.17.0 qiskit==2.2.3
Çalıştırma
    python hawkingrad_fixed.py --out results
    python hawkingrad_fixed.py --source /path/to/hawkingrad.py --out results

Özgün betiği içe aktarmıyorum. --source verilirse metindeki etkin Hp
katsayılarını okur ve aşağıdaki sayılarla karşılaştırırım.
Arşiv: https://github.com/Tihulu/400-Project-METU/blob/064e80fc738c0896bbe84aa4b6a245f77558c98d/hawkingrad.py
"""
# %% inputs
from pathlib import Path
import csv
import re
import numpy as np
from scipy.optimize import minimize
from qiskit.circuit.library import n_local
from qiskit.quantum_info import SparsePauliOp, Statevector

MASS = 5.0
RADII = np.arange(1, 40, dtype=float) / 10
SEED = 50
# Soldan sağa q3, q2, q1, q0. Arşivdeki etkin Hp, satır 82–89.
ORIGINAL = {
    "XIII": 0.19634954084936204,
    "IIIX": 0.3926990816987241,
    "IIXX": 0.3926990816987241,
    "IXXI": 0.39269908169872414,
    "XXII": 0.39269908169872414,
    "IIXI": 0.5890486225480861,
    "IXII": 0.5890486225480861,
    "IIII": 1.7671458676442584,
}


def read_original(path):
    # Dosyayı çalıştırmamak, eski Qiskit bağımlılıklarına ihtiyaç bırakmaz.
    src = Path(path).read_text(encoding="utf-8")
    block = src.split("Hp = ((", 1)[1].split("\n\n", 1)[0]
    terms = re.findall(r"\(([0-9.]+)\)\s*\*\s*([IX](?:\s*\^\s*[IX]){3})", "((" + block)
    active = {re.sub("[^IX]", "", w): float(a) for a, w in terms}
    if len(terms) != 8 or active != ORIGINAL:
        raise ValueError("Etkin Hp, incelenen sekiz katsayıyla uyuşmuyor.")
    return active


def scale(r, mass=MASS):
    r = np.asarray(r, dtype=float)
    if not np.all(np.isfinite(r)) or np.any(r <= 0) or not np.isfinite(mass) or mass < 0:
        raise ValueError("Sonlu r > 0 ve M >= 0 gerekiyor.")
    return 0.5 * (1 + mass / (2 * r)) ** 0.25


# %% operators
def make_operators(terms):
    # Birinci yol, özgün HmtrxP. Aynı dört nokta ve üç örtüşen çift.
    j = np.arange(4)
    Q = np.diag((j - 2) * np.sqrt(np.pi / 8))
    F = np.exp(2j * np.pi * np.outer(j, j) / 4) / 2
    P = F.conj().T @ Q @ F
    B = P @ P
    Bx = np.kron(B, np.eye(4))
    By = np.kron(np.kron(np.eye(2), B), np.eye(2))
    Bz = np.kron(np.eye(4), B)
    K = (Bx + By + Bz) / 2

    # İkinci yol, Pauli tablosu. Düzeltme yalnızca burada, bir kez.
    Hp_old = SparsePauliOp.from_list(list(terms.items()))
    Hp_fixed = 0.5 * Hp_old
    np.testing.assert_allclose(Hp_fixed.to_matrix(), K, atol=1e-14, rtol=0)
    # İz üzerinden tüm katsayıları ayrıca doğrula.
    for label, value in terms.items():
        W = SparsePauliOp.from_list([(label, 1)]).to_matrix()
        np.testing.assert_allclose(np.trace(W @ K) / 16, value / 2, atol=1e-14, rtol=0)
    return K, Hp_old, Hp_fixed


def hamiltonian(r, Hp_fixed, mass=MASS):
    # Her çağrıda sabit tabandan başla. Önceki H(r) bu fonksiyona girmez.
    return float(scale(r, mass)) * Hp_fixed


# %% controls
def controls(radii, mass, K, Hp_old, Hp_fixed):
    # 'history' değişkenleri yalnızca eski davranışı ölçmek için var.
    old_history = Hp_old.to_matrix()
    half_history = Hp_fixed.to_matrix()
    rows = []
    for r in radii:
        s = float(scale(r, mass))
        old_history = s * old_history
        half_history = s * half_history
        reset_only = s * Hp_old.to_matrix()
        corrected = hamiltonian(r, Hp_fixed, mass).to_matrix()
        dense = s * K
        np.testing.assert_allclose(corrected, dense, atol=1e-14, rtol=0)
        np.testing.assert_allclose(old_history, 2 * half_history, atol=1e-14, rtol=0)
        eig = np.linalg.eigvalsh
        np.testing.assert_allclose(eig(reset_only), 2 * eig(dense), atol=2e-14, rtol=0)
        np.testing.assert_allclose(eig(dense)[0], s * np.pi / 16, atol=3e-15, rtol=0)
        rows.append(dict(r=float(r), s=s,
                         old_loop=eig(old_history)[0],
                         half_only=eig(half_history)[0],
                         reset_only=eig(reset_only)[0],
                         fixed=eig(corrected)[0], dense=eig(dense)[0]))
    return rows


def verify_order(rows, K, old, fixed):
    reverse = controls(RADII[::-1], MASS, K, old, fixed)[::-1]
    repeated = controls([1.0, 1.0], MASS, K, old, fixed)
    flat = controls(RADII, 0.0, K, old, fixed)
    for a, b, c in zip(rows, reverse, flat, strict=True):
        np.testing.assert_allclose(a["fixed"], b["fixed"], atol=1e-14, rtol=0)
        np.testing.assert_allclose(c["fixed"], np.pi / 32, atol=1e-14, rtol=0)
    np.testing.assert_allclose(repeated[0]["fixed"], repeated[1]["fixed"], atol=1e-14, rtol=0)
    factors = np.cumprod(scale(RADII))
    np.testing.assert_allclose([row["half_only"] for row in rows],
                               np.pi / 16 * factors, rtol=1e-12, atol=0)


# %% vqe
def run_vqe(rows, Hp_fixed):
    # Eski defterdeki Ry ve tam bağlantılı CZ düzeni. Üç dolanıklık
    # katmanı ve son dönüş katmanı birlikte 16 serbest açı veriyor.
    circuit = n_local(4, "ry", "cz", entanglement="full", reps=3)
    x0 = np.random.default_rng(SEED).uniform(-np.pi, np.pi, circuit.num_parameters)
    for row in rows:
        # Aynı başlangıç, her yarıçapta bağımsız SLSQP optimizasyonu.
        H = hamiltonian(row["r"], Hp_fixed, MASS).to_matrix()

        def objective(theta):
            psi = Statevector.from_instruction(circuit.assign_parameters(theta)).data
            return float(np.vdot(psi, H @ psi).real)

        result = minimize(objective, x0.copy(), method="SLSQP",
                          options={"ftol": 1e-12, "maxiter": 1000})
        if not result.success:
            raise RuntimeError(f"r={row['r']}: {result.message}")
        err = abs(float(result.fun) - row["dense"])
        row.update(vqe=float(result.fun), abs_error=err, evaluations=int(result.nfev))
    return rows


# %% csv
def save_csv(rows, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v, ".16g") for k, v in row.items()})


def summary(rows):
    print("r       eski döngü    yalnız /2    yalnız sıfırla   iki düzeltme    VQE")
    for i in [0, 1, 4, 9, 19, 38]:
        a = rows[i]
        print(f"{a['r']:.1f} {a['old_loop']:14.8g} {a['half_only']:13.8g} "
              f"{a['reset_only']:15.8f} {a['fixed']:14.8f} {a['vqe']:14.8f}")
    print("En büyük mutlak VQE hatası", format(max(r["abs_error"] for r in rows), ".3e"))
    print("Toplam enerji değerlendirmesi", sum(r["evaluations"] for r in rows))


# %% main
if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="PHYS 400 · /2 normalizasyon kontrolü")
    parser.add_argument("--out", type=Path, default=Path("results"))
    parser.add_argument("--source", type=Path, help="İsteğe bağlı özgün hawkingrad.py yolu")
    args = parser.parse_args()
    terms = read_original(args.source) if args.source else ORIGINAL
    K, old, fixed = make_operators(terms)
    rows = controls(RADII, MASS, K, old, fixed)
    verify_order(rows, K, old, fixed)
    run_vqe(rows, fixed)
    summary(rows)
    save_csv(rows, args.out / "PHYS400-39-radius.csv")

