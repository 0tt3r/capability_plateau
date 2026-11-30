"""Draw the manuscript's four-panel QUOPS capability figure from cached results.

    .venv/bin/python scripts/make_quops_comparison.py

Direct and the sequential-PBC surface code are shown on all four panels. The 2D
panels read the surface code from baseline.json and STAR from star_comparison.json.
The all-to-all panels read Pinnacle and the surface code from pinnacle.json (the
same surface-code model, with fold-transversal cultivation in place of color-code
cultivation, which all-to-all hardware allows) and Pinnacle + STAR from
pinnacle_star.json. The script writes the figure and a summary of the plotted
curves, including hashes of the four source files.
"""
import json
import sys
from dataclasses import asdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from capability import curves
from capability.config import BASELINE, HARDWARE, N_MAX
from scripts.make_pinnacle_curves import HASH_FORMAT, canonical_json_sha256, with_probes, write_json

plt.rcParams.update({'pdf.fonttype': 42,                       # TrueType fonts, as in the draft's figure
                     'axes.linewidth': 0.7, 'xtick.major.width': 0.7, 'ytick.major.width': 0.7,
                     'grid.linewidth': 0.7, 'grid.alpha': 0.18})

DIRECT, SURFACE, STAR, PINNACLE = '#2878b5', '#c95424', '#8143a1', '#087858'
SERIES = {
    'direct': ('Direct', DIRECT, '-'),
    'surface': ('Surface code (sequential PBC)', SURFACE, '-'),
    'star': ('STAR', STAR, '--'),
    'pinnacle_star': ('Pinnacle + STAR', STAR, ':'),
    'pinnacle': ('Pinnacle', PINNACLE, '-.'),
}
KEYS = ('H1', 'H2', 'H3', 'H4')
TITLES = {'H1': 'H1  2D grid, uniform', 'H2': 'H2  all-to-all, uniform', 'H3': 'H3  2D grid, bimodal', 'H4': 'H4  all-to-all, bimodal'}


def step(rows, n_max=N_MAX):
    """Vertices of the capability staircase: the best passing size at each distinct qubit count, one vertex pair per
    increase, ending at N = 1e6."""
    best_at = {}
    for r in rows:
        if r['passes'] and r['qubits'] <= n_max:
            best_at[r['qubits']] = max(best_at.get(r['qubits'], 0), r['s'])
    xs, ys, best = [], [], 0
    for q in sorted(best_at):
        if best_at[q] > best:
            if best:
                xs.append(q); ys.append(best)
            xs.append(q); ys.append(best_at[q]); best = best_at[q]
    xs.append(n_max); ys.append(best)
    return np.array(xs, float), np.array(ys, float)


def designs(rows):
    """The fields that determine which designs contribute to a curve."""
    return sorted((r['ensemble'], r['w'], r['s'], r['qubits'], r['passes']) for r in rows)


def normalized(value):
    return json.loads(json.dumps(value))  # JSON turns tuples into lists.


def load(filename, ch):
    data = json.loads((ROOT/'results'/filename).read_bytes())
    if data.get('choices') != normalized(asdict(ch)):
        raise ValueError(f'Cached results/{filename} choices do not match the shared choices.')
    hardware = data.get('hardware', data)
    for key, hw in HARDWARE.items():
        if key in hardware and hardware[key]['hardware'] != normalized(asdict(hw)):
            raise ValueError(f'Cached results/{filename} hardware does not match config.py for {key}.')
    return data


def load_references(ch=BASELINE):
    baseline = load('baseline.json', ch)
    star = load('star_comparison.json', ch)
    pinnacle = load('pinnacle.json', ch)
    pinnacle_star = load('pinnacle_star.json', ch)
    hashes = {name: canonical_json_sha256(data) for name, data in (
        ('baseline.json', baseline), ('star_comparison.json', star),
        ('pinnacle.json', pinnacle), ('pinnacle_star.json', pinnacle_star))}
    for filename, data in (('pinnacle.json', pinnacle), ('pinnacle_star.json', pinnacle_star)):
        if data.get('provenance_hash_format') != HASH_FORMAT:
            raise ValueError(f'Cached results/{filename} has a missing or unsupported provenance hash format.')
        if data.get('baseline_sha256') != hashes['baseline.json']:
            raise ValueError(f'Cached results/{filename} was compared against a different results/baseline.json. '
                             'Regenerate it before drawing the combined figure.')

    rows = {name: {} for name in SERIES}
    for key, hw in HARDWARE.items():
        base = baseline[key]
        rows['direct'][key] = base['direct']
        if hw.connectivity == 'grid':
            value = star['hardware'][key]
            # Yu's STAR sweep recomputes its baseline. Its diagnostics can differ
            # by roundoff, so compare only the designs that determine the curves.
            for name in ('direct', 'surface'):
                if designs(value[name]) != designs(base[name]):
                    raise ValueError(f'results/star_comparison.json {key} {name} rows differ from '
                                     'results/baseline.json. Regenerate both with the same code.')
            rows['surface'][key] = with_probes(base['surface'], base['probes'])
            rows['star'][key] = with_probes(value['star'], {n: p['star'] for n, p in value['probes'].items()})
        else:
            rows['surface'][key] = pinnacle[key]['surface_sc']['rows']
            for name, data in (('pinnacle', pinnacle), ('pinnacle_star', pinnacle_star)):
                if data[key]['supported']:
                    rows[name][key] = data[key][name]
    return rows, hashes


def summarize(rows, hashes):
    out = dict(provenance_hash_format=HASH_FORMAT, input_sha256=hashes, n_max=N_MAX,
               labels={name: style[0] for name, style in SERIES.items()})
    for key in KEYS:
        out[key] = {}
        for name in SERIES:
            if key not in rows[name]:
                continue
            designs_at_budget = [r for r in rows[name][key] if r['passes'] and r['qubits'] <= N_MAX]
            if designs_at_budget:
                best = max(designs_at_budget, key=lambda r: (r['s'], -r['qubits']))
                cross = None if name == 'direct' else curves.crossover(rows['direct'][key], designs_at_budget)
                out[key][name] = dict(s_at_n_max=best['s'], first_qubits_at_that_s=best['qubits'],
                                      crossover_vs_direct=cross)
    return out


def plot(rows, out):
    fig, axes = plt.subplots(2, 2, figsize=(8.1, 5.0), sharex=True, sharey=True)
    for ax, key in zip(axes.flat, KEYS):
        for name, (label, color, style) in SERIES.items():
            if key in rows[name]:
                ax.plot(*step(rows[name][key]), color=color, ls=style, lw=1.9, label=label)
        ax.set(xscale='log', yscale='log', xlim=(1, 10**6.0172), ylim=(3.0, 1.6e9))
        ax.set_title(TITLES[key], loc='left', fontsize=10, pad=4)
        ax.set_xticks([1, 1e2, 1e4, 1e6])
        ax.grid(True, which='major')
        ax.minorticks_off()
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
        ax.tick_params(labelsize=9)
    fig.supxlabel('Physical qubits $N$', fontsize=10, y=0.015)
    fig.supylabel('QUOPS capability $s$', fontsize=10, x=0.025)
    handles, labels = [], []
    for ax in axes.flat:
        for h, l in zip(*ax.get_legend_handles_labels()):
            if l not in labels:
                handles.append(h); labels.append(l)
    fig.legend(handles, labels, loc='upper center', bbox_to_anchor=(0.5, 0.995),
               ncol=len(SERIES), frameon=False, fontsize=9, handlelength=1.5)
    fig.subplots_adjust(left=0.115, right=0.980, top=0.870, bottom=0.115, wspace=0.130, hspace=0.270)
    for ext in ('pdf', 'png'):
        fig.savefig(Path(out).with_suffix('.' + ext), dpi=180)
    plt.close(fig)


def main(out=ROOT/'figures/quops_comparison'):
    rows, hashes = load_references()
    write_json(summarize(rows, hashes), ROOT/'results/quops_comparison.json')
    plot(rows, out)


if __name__ == '__main__':
    main()
