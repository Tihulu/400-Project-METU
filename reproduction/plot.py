# SPDX-License-Identifier: AGPL-3.0-only
"""Bilingual plots from numerical results. No archived VQE values are inferred."""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter, LogFormatterMathtext

INK, MUTED, GRID = '#142f43', '#496274', '#dce6ea'
TEAL, AMBER, BLUE = '#007867', '#b3481c', '#36549f'


def draw(path, lang, radii, exact, cumulative, histories, minimum):
    tr = lang == 'tr'
    with plt.rc_context({'font.family': 'DejaVu Sans', 'font.size': 12,
                         'svg.hashsalt': 'metu-400', 'axes.labelcolor': MUTED,
                         'xtick.color': MUTED, 'ytick.color': MUTED}):
        fig = plt.figure(figsize=(13.2, 5.2), facecolor='#f7fafb')
        left = fig.add_axes([.071, .155, .395, .56])
        right = fig.add_axes([.576, .155, .398, .56])
        titles = ('Yarıçap ve temel durum enerjisi', 'VQE yakınsaması') if tr else (
            'Ground energy across 39 radii', 'VQE convergence')
        for tag, x, ax, title in zip(('A', 'B'), (.026, .531), (left, right), titles):
            fig.text(x, .909, tag, color='white', fontsize=13, weight='bold',
                     bbox=dict(boxstyle='round,pad=0.28', facecolor=INK, linewidth=0))
            fig.text(x + .032, .907, title, fontsize=17, weight='bold', color=INK)
            ax.set_facecolor('#f7fafb')
            ax.spines[:].set_visible(False)
            ax.tick_params(length=0, pad=7, labelsize=11)
            ax.grid(axis='y', color=GRID)
            ax.set_axisbelow(True)
        left.plot(radii, exact, color=TEAL, lw=2.8, marker='o', ms=4, markevery=2,
                  label='Poster')
        left.plot(radii, 2 * exact, color=BLUE, lw=2.3, ls='--',
                  label='İki katı' if tr else 'Doubled')
        left.plot(radii, cumulative, color=AMBER, lw=2.3, marker='s', ms=3.8, markevery=2,
                  label='Birikimli' if tr else 'Cumulative')
        left.set(xlim=(0, 4), ylim=(-.015, .475), xticks=[.1, 1, 2, 3, 3.9],
                 yticks=[0, .1, .2, .3, .4])
        decimal = ',' if tr else '.'
        left.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f'{x:g}'.replace('.', decimal)))
        left.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f'{y:.1f}'.replace('.', decimal)))
        left.set_xlabel('Yarıçap  r' if tr else 'Radius  r', labelpad=9)
        left.set_ylabel('Enerji' if tr else 'Energy', labelpad=7)

        for (name, trace), color, style in zip(histories.items(), (BLUE, AMBER), ('-', '--')):
            # Keep the lowest value seen, including SPSA calibration and perturbations.
            gap = np.maximum(np.minimum.accumulate(trace) - minimum, 1e-14)
            right.step(np.arange(1, len(trace) + 1), gap, where='post', lw=2.5,
                       label=name, color=color, ls=style)
            right.scatter(len(trace), gap[-1], color=color, s=44, zorder=3)
        right.set_yscale('log')
        limit = max(2130, 1.035 * max(map(len, histories.values())))
        right.set(xlim=(-30, limit),
                  ylim=(3e-15, 5), yticks=10. ** np.arange(-12, 1, 3))
        if limit == 2130:
            right.set_xticks([0, 500, 1000, 1500, 2000])
        right.yaxis.set_major_formatter(LogFormatterMathtext())
        right.set_xlabel('Enerji hesabı sayısı' if tr else 'Energy evaluations', labelpad=9)
        right.set_ylabel('En küçük enerji hatası' if tr else 'Best energy error', labelpad=4)
        for ax in (left, right):
            ax.legend(loc='lower left', bbox_to_anchor=(-.01, 1.075), ncol=3, borderaxespad=0,
                      borderpad=0, frameon=False, handlelength=2.1, columnspacing=1.5,
                      handletextpad=.55, labelcolor=INK, fontsize=12)
        fig.savefig(path, metadata={'Date': None})
        plt.close(fig)
