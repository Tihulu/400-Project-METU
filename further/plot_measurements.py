# SPDX-License-Identifier: AGPL-3.0-only
"""Plot the measured occupation in the simulated six-qubit Hawking experiment.

From the repo root, after running field_shots.py, use
    python further/plot_measurements.py --input results/field_shots.csv --out results/

The left panel zooms in on w >= 0.08, where a 1% readout probability
becomes competitive with the signal. The right panel fixes the frequency
and changes the shots in every training and readout circuit. Both include
negative corrected estimates. The bands are pointwise empirical percentiles.
"""
import argparse
import csv
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

HERE = Path(__file__).resolve().parent
BG, INK, SOFT, RULE = '#0c121c', '#f7f5ef', '#bdcadb', '#314052'
TEAL, AMBER, LILAC = '#70e3ce', '#ffb56e', '#c4aeff'
# Each entry specifies the simulated detector, columns, color and marker.
SERIES = [(0., '', TEAL, 'o'), (.01, '', AMBER, 's'), (.01, 'corr_', LILAC, '^')]
BUDGETS = [256, 1024, 4096]


def load(path):
    with path.open(encoding='utf-8', newline='') as fp:
        rows = list(csv.DictReader(fp))
    lookup = {(round(float(row['w']), 8), int(row['shots']), float(row['error'])): row
              for row in rows}
    keys = {(w/100, shots, p) for w in range(2, 61, 2)
            for shots in BUDGETS for p in (0., .01)}
    if set(lookup) != keys or len(lookup) != len(rows):
        raise ValueError('Expected one row for each of 30 frequencies × 3 budgets × 2 detectors')
    trials = {int(row['repeats']) for row in rows}
    if len(trials) != 1:
        raise ValueError('The figure requires equal trial counts across the grid')
    return lookup, trials.pop()


def quantiles(rows, prefix):
    values = np.array([[float(row[prefix + key]) for row in rows]
                       for key in ('p10', 'median', 'p90')])
    if not np.isfinite(values).all() or np.any(np.diff(values, axis=0) < 0):
        raise ValueError('Expected finite ordered percentiles')
    return values


def draw(data, repeats, path, tr):
    def t(en, turkish):
        return turkish if tr else en

    def decimal(x, _position=None):
        label = f'{x:.2f}'.replace('-', '−')
        return label.replace('.', ',') if tr else label

    fig = Figure(figsize=(12.8, 7.3), dpi=150, facecolor=BG)
    FigureCanvasAgg(fig)
    left = fig.add_axes([.103, .202, .492, .44], facecolor=BG)
    right = fig.add_axes([.680, .202, .277, .44], facecolor=BG)

    def label(x, y, text, size, color=INK, **props):
        return fig.text(x, y, text, color=color, size=size, va='center', **props)

    label(.04, .922, t('Measuring a single Hawking mode', 'Tek bir Hawking modunun ölçümü'),
          24, family='DejaVu Serif')
    label(.958, .924, t('Qiskit Aer   /   6-qubit VQE', 'Qiskit Aer   /   6 kübitli VQE'),
          12, color=TEAL, weight='bold', ha='right')
    label(.042, .85, t('The bits carry weights 1, 2 and 4. At p = 1% error per bit, even vacuum yields an apparent mean of 0.07 quanta.',
                       'Bitlerin ağırlıkları 1, 2 ve 4. Bit başına okuma hatası p = %1 ise vakumda ortalama 0,07 kuanta ölçülüyor.'),
          13.1, SOFT)

    def legend_key(x, name, color, marker=None):
        line = Line2D([x, x+.04], [.772, .772], color=color, lw=1.9,
                      ls='-' if marker else (0, (4, 3)), transform=fig.transFigure)
        fig.add_artist(line)
        if marker:
            fig.add_artist(Line2D([x+.02], [.772], marker=marker, lw=0, ms=7.6, mfc=color,
                                  mec=BG, mew=1, transform=fig.transFigure))
        label(x+.05, .771, name, 12.5)

    legend_key(.043, t('8-level target', '8 düzeyli hedef'), INK)
    for x, name, (_, _, color, marker) in zip(
            [.265, .472, .674],
            [t('0% bit error', '%0 hata'), t('1% bit error', '%1 hata'),
             t('1% with final correction', '%1 hata, son okuma düzeltilmiş')],
            SERIES, strict=True):
        legend_key(x, name, color, marker)

    label(.102, .689, t('4,096 shots per setting', 'Ayar başına 4.096 ölçüm'), 14, weight='bold')
    label(.679, .689, t('Fixed Mω = 0.12', 'Sabit Mω = 0,12'), 14, weight='bold')

    for ax in (left, right):
        ax.spines[['left', 'top', 'right']].set_visible(False)
        ax.spines['bottom'].set_color(RULE)
        ax.tick_params(colors=SOFT, length=0, pad=7, labelsize=11.8)
        ax.grid(axis='y', color=RULE, lw=.7)
        ax.set_axisbelow(True)
        ax.yaxis.set_major_formatter(FuncFormatter(decimal))

    freq = np.arange(8, 61, 2)/100
    target = np.array([float(data[w, 4096, 0.]['target']) for w in freq])
    left.set_xlim(.069, .611)
    left.set_xticks([.08, .20, .30, .40, .50, .60])
    left.xaxis.set_major_formatter(FuncFormatter(decimal))
    left.set_xlabel(t('Frequency  Mω', 'Frekans  Mω'), color=INK, labelpad=9, fontsize=13.2)
    left.set_ylabel(t(r'Mean occupation  $\bar n$', r'Ortalama doluluk  $\bar n$'),
                    color=INK, labelpad=9, fontsize=13.2)
    right.set_xlim(-.48, 2.48)
    right.set_xticks(range(3), [str(b) for b in BUDGETS])
    right.set_xlabel(t('Shots per setting', 'Ayar başına ölçüm'), color=INK,
                     labelpad=9, fontsize=13.2)
    right.axhline(float(data[.12, 4096, 0.]['target']), color=INK,
                  lw=1.6, ls=(0, (4, 3)), zorder=2)
    left.plot(freq, target, color=INK, lw=1.8, ls=(0, (4, 3)), zorder=4)
    # Stagger the clean and corrected markers along overlapping curves.
    for j, (p, prefix, color, marker) in enumerate(SERIES):
        lo, mid, hi = quantiles([data[w, 4096, p] for w in freq], prefix)
        left.fill_between(freq, lo, hi, color=color, alpha=.19, linewidth=0)
        left.plot(freq, mid, color=color, lw=1.35, marker=marker, mfc=color, ms=5.8,
                  mec=BG, mew=.6, markevery=[(0, 2), 1, (1, 2)][j], zorder=3)
        low, med, high = quantiles([data[.12, b, p] for b in BUDGETS], prefix)
        right.errorbar(np.arange(3)+.21*(j-1), med, yerr=[med-low, high-med],
                       fmt=marker, color=color, lw=2, capsize=4.5, capthick=1.6,
                       ms=8.5, mec=BG, mew=1.1, zorder=4)

    left.set_yticks([0., .05, .10, .15, .20, .25])
    right.set_yticks([0., .05, .10, .15])
    # Include the observed intervals and any negative corrected values.
    for ax, top in [(left, .26), (right, .17)]:
        ax.set_ylim(min(-.018, ax.get_ylim()[0]), max(top, ax.get_ylim()[1]))
    left.annotate(t('Vacuum offset   7p = 0.07', 'Vakumda kayma   7p = 0,07'),
                  xy=(.46, .074), xytext=(.29, .167), color=AMBER, fontsize=12.1,
                  arrowprops={'arrowstyle': '->', 'color': AMBER, 'lw': 1.15,
                              'connectionstyle': 'angle,angleA=0,angleB=90,rad=4'})
    fig.add_artist(Line2D([.042, .958], [.081, .081], lw=.8, color=RULE, transform=fig.transFigure))
    label(.042, .04, t(f'Medians over {repeats} fits. Bands and bars span the 10th to 90th percentiles. Only the final readout is corrected.',
                       f'{repeats} denemenin ortancası. Bant ve çubuklar 10. ile 90. yüzdelikler arasını gösteriyor. Yalnızca son okuma düzeltildi.'),
          11.6, SOFT)
    fig.savefig(path, facecolor=BG)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=HERE / 'field_shots.csv')
    parser.add_argument('--out', type=Path, default=Path('results'))
    args = parser.parse_args()
    data, repeats = load(args.input)
    args.out.mkdir(parents=True, exist_ok=True)
    with mpl.rc_context({'font.family': 'DejaVu Sans', 'mathtext.fontset': 'dejavusans'}):
        for tr, name in [(False, 'measurements.png'), (True, 'measurements.tr.png')]:
            draw(data, repeats, args.out/name, tr)


if __name__ == '__main__':
    main()
