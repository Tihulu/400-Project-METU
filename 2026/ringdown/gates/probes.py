"""Offline geometry of the first eight paired contrasts. No sampled runs here."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from gates.stress import assigned_zero, probabilities
from optimize import START, ancilla_circuit, chart, init, matrix, metric, paired, save
from gate_search import DEP, FLIP, Q, READOUTS, compiler, vote_circuit
import numpy as np


def projection(x):
    """Spectral rows of the start's linear map from probability pairs to a step."""
    L = metric(x, chart(x))
    h = np.minimum(.033, np.minimum(
        .08 / np.maximum(np.linalg.norm(L[:6], axis=0), 1e-12),
        .012 / np.maximum(np.linalg.norm(L[6:], axis=0), 1e-12)))
    return -.53 * L[6:] / h


def alignment(x, y):
    return float(np.clip((x @ y)/(np.linalg.norm(x)*np.linalg.norm(y)), -1., 1.))


def statistics(p, ideal, A):
    # All positive and negative probes use separate shot batches.
    d = p[::2] - p[1::2]
    d0 = ideal[::2] - ideal[1::2]
    variance = (p*(1.-p)).reshape(8,2).sum(axis=1)/Q
    signal = np.linalg.norm(d)/np.sqrt(8)
    noise = np.sqrt(variance.mean())
    freq = A @ d
    freq_signal = np.linalg.norm(freq)
    freq_noise = np.linalg.norm(A*np.sqrt(variance))
    return dict(signal_rms=signal,noise_rms=noise,snr=signal/noise,
                alignment=alignment(d,d0),freq_signal=freq_signal,
                freq_noise=freq_noise,freq_snr=freq_signal/freq_noise,
                freq_alignment=alignment(freq,A@d0),
                **{f'p{i//2+1}_{"minus" if i%2 else "plus"}':v for i,v in enumerate(p)})


def generate():
    for mode in START:
        x = init(mode)
        params, _ = paired(x,0)
        A = projection(x)
        assert len(params) == 16
        for readout in READOUTS:
            base = [vote_circuit(y) if readout=='vote' else
                    ancilla_circuit(matrix(y),y[2:]) for y in params]
            circuits = compiler().run(base, num_processes=1)
            for dep in DEP:
                populations = [probabilities(c,dep) for c in circuits]
                for flip in FLIP:
                    p = np.array([assigned_zero(q,flip) for q in populations])
                    if dep == 0 and flip == 0:
                        ideal = p
                    yield dict(mode=mode,readout=readout,dep=dep,flip=flip,
                               **statistics(p,ideal,A))


if __name__ == '__main__':
    save(HERE/'probes.csv',list(generate()))
