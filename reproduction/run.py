# SPDX-License-Identifier: AGPL-3.0-only
"""Run the controlled four-qubit comparison without executing the old notebooks."""

import argparse
import base64
import csv
import json
from pathlib import Path

import numpy as np
from qiskit.circuit.library import n_local
from qiskit.primitives import StatevectorEstimator
from qiskit.quantum_info import Operator, SparsePauliOp, Statevector
from qiskit_algorithms import VQE
from qiskit_algorithms.optimizers import SLSQP, SPSA
from qiskit_algorithms.utils import algorithm_globals

from model import RADII, kinetic, oscillator, scale, sweep
from plot import draw

HERE = Path(__file__).resolve().parent
SEED = 50


def write_csv(path, header, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def archived_plots(destination):
    """Copy the saved PNGs, without inferring numeric samples from pixels."""
    notebook = json.loads((HERE.parent / 'hawkingradipytsim.ipynb').read_text(encoding='utf-8'))
    for label in ('slsqp', 'spsa'):
        marker = 'y = result_aer' + label
        matches = [c for c in notebook['cells'] if c['cell_type'] == 'code'
                   and ''.join(c['source']).startswith('#plot\nx = np.arange(0.1,4,0.1)\n' + marker)]
        cell, = matches
        png, = [o['data']['image/png'] for o in cell['outputs'] if 'image/png' in o.get('data', {})]
        (destination / f'archive-{label}.png').write_bytes(base64.b64decode(''.join(png)))


def optimize(operator):
    circuit = n_local(4, 'ry', 'cz', entanglement='full', reps=3)
    initial = np.random.default_rng(SEED).uniform(-np.pi, np.pi, circuit.num_parameters)
    for name, optimizer in [('SLSQP', SLSQP(maxiter=1000, ftol=1e-12)),
                            ('SPSA', SPSA(maxiter=1000))]:
        algorithm_globals.random_seed = SEED
        evaluations = []

        def record(count, parameters, energy, metadata):
            evaluations.append(float(energy))

        solver = VQE(StatevectorEstimator(), circuit, optimizer,
                     initial_point=initial.copy(), callback=record)
        solution = solver.compute_minimum_eigenvalue(operator)
        state = Statevector(circuit.assign_parameters(solution.optimal_point))
        value = float(state.expectation_value(operator).real)
        np.testing.assert_allclose(value, solution.eigenvalue, atol=1e-11, rtol=0)
        yield name, value, np.asarray(evaluations)


def run(out):
    base = kinetic()
    operator = SparsePauliOp.from_operator(Operator(base), atol=1e-12, rtol=0)
    np.testing.assert_allclose(operator.to_matrix(), base, atol=1e-12, rtol=0)
    minimum = np.linalg.eigvalsh(base)[0]
    exact, cumulative = sweep(base)
    np.testing.assert_allclose(exact, np.pi / 16 * scale(RADII), rtol=0, atol=1e-12)
    h1, h2 = oscillator()
    energies = [np.linalg.eigvalsh(h)[0] for h in (h1, h2)]
    np.testing.assert_allclose(energies, [0.5, 1.0], rtol=0, atol=1e-12)
    print(f'Oscillator E0 (1D, 2D) = {energies[0]:.6f}, {energies[1]:.6f}')
    print(f'K ground energy = {minimum:.12f}  |  {len(operator)} Pauli terms')
    out.mkdir(exist_ok=True, parents=True)
    archived_plots(out)
    write_csv(out / 'pauli.csv', ['pauli', 'coefficient_K', 'units_of_pi_over_32'],
              [(p, f'{c.real:.15g}', round(c.real * 32 / np.pi)) for p, c in operator.to_list()])

    estimates = {}
    histories = {}
    for name, value, trace in optimize(operator):
        if value < minimum - 1e-10:
            raise ValueError('Statevector energy below the variational bound')
        estimates[name] = value
        histories[name] = trace
        print(f'{name}  E(K) = {value:.12f}  gap = {value-minimum:.6g}  evaluations = {len(trace)}')

    # A positive scalar leaves the variational minimizer unchanged.
    slsqp, spsa = (scale(RADII) * estimates[k] for k in ('SLSQP', 'SPSA'))
    write_csv(out / 'radius.csv', ['r', 'exact', 'slsqp_scaled', 'spsa_scaled',
                                   'double_only', 'cumulative_minimum'],
              [[f'{r:.1f}', *(f'{x:.12g}' for x in row)]
               for r, *row in zip(RADII, exact, slsqp, spsa, 2 * exact, cumulative)])
    write_csv(out / 'evaluations.csv', ['method', 'evaluation', 'energy_K'],
              ((key, i, f'{x:.15g}') for key, t in histories.items()
               for i, x in enumerate(t, start=1)))
    for lang in ('en', 'tr'):
        draw(out / f'comparison-{lang}.svg', lang, RADII, exact, cumulative, histories, minimum)
    print(f'Wrote {len(RADII)} radii, evaluation traces and plots to {out}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=HERE / 'output')
    run(parser.parse_args().out)
