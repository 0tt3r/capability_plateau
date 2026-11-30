"""Pinnacle + STAR QUOPS curves on all-to-all hardware against the cached baseline.

    python scripts/make_pinnacle_star_curves.py

Writes results/pinnacle_star.json. Direct and surface-code curves are read from the
cached results/baseline.json (validated and hashed as in make_pinnacle_curves.py) and
are never recomputed here. The combined manuscript figure is make_quops_comparison.py.
"""
import json
import sys
from dataclasses import asdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from capability import all_to_all, curves, star
from capability.config import BASELINE, HARDWARE, N_MAX, STAR_BASELINE
from scripts.make_pinnacle_curves import HASH_FORMAT, PAPER, load_references, with_probes, write_json

PROBES = (1e4, N_MAX)
KEYS = ('H1', 'H2', 'H3', 'H4')
MODEL_LABEL = 'Pinnacle + STAR'
MODELING_NOTES = [
    'One serial Pinnacle processing unit whose magic engine is replaced by one surface-code STAR station.',
    'GB block footprints, bridges and the measurement fit follow capability/pinnacle.py (arXiv:2602.11457v2).',
    'Idle GB blocks use the published memory fit; the station uses the surface-code memory fit throughout.',
    'Resource states use the counted optimistic STAR model (STAR_BASELINE); auxiliary corrections are ideal.',
    'The startup and joint surgery use GB cycles; STAR preparation and resource readout use surface-code cycles.',
    'QUOPS ends without a terminal data readout. Station exposure is charged in surface-code cycles.',
    'H1 and H3 are not modeled: GB block placement on a 2D grid is not compiled; this is not an impossibility claim.',
    'H4 uses the same p=1e-3 GB fits as H2, without a claimed bimodal-noise gain for the GB blocks.',
    'Week throughput uses expected runtime, as in the shared baseline.',
    'Direct and surface-code curves are cached baseline references and are never recomputed by this script.',
]


def compute_pinnacle_star(hw, ch=BASELINE, sc=STAR_BASELINE, ac=all_to_all.A2A_BASELINE):
    reason = all_to_all.support_reason(hw)
    if reason is not None:
        return dict(supported=False, unsupported_reason=reason, pinnacle_star=[],
                    probes={f'{N:.0e}': None for N in PROBES})
    rows = all_to_all.sweep(hw, ch, sc, ac)
    probes = {f'{N:.0e}': star.best_at(N, rows) for N in PROBES}
    return dict(supported=True, unsupported_reason=None, pinnacle_star=with_probes(rows, probes),
                probes=probes)


def compute(ch=BASELINE, sc=STAR_BASELINE, ac=all_to_all.A2A_BASELINE):
    reference, digest = load_references(ch)
    out = dict(model_label=MODEL_LABEL, choices=asdict(ch), star_choices=asdict(sc),
               host_choices=asdict(ac), source_paper=dict(url=PAPER, version='v2'),
               provenance_hash_format=HASH_FORMAT, baseline_sha256=digest,
               source_of_reference='cached results/baseline.json; reference models were not rerun',
               modeling_notes=MODELING_NOTES)
    for key in KEYS:
        record = compute_pinnacle_star(HARDWARE[key], ch, sc, ac)
        record.update(hardware=asdict(HARDWARE[key]))
        record['crossover_vs_direct'] = (curves.crossover(reference[key]['direct'], record['pinnacle_star'])
                                         if record['supported'] else None)
        out[key] = record
    return out


def main():
    data = compute()
    write_json(data, ROOT/'results/pinnacle_star.json')
    for key in KEYS:
        value = data[key]
        if not value['supported']:
            print(f"{key}: Pinnacle + STAR unsupported ({value['unsupported_reason']})", flush=True)
            continue
        top = star.best_at(N_MAX, value['pinnacle_star'])
        first = min(r['qubits'] for r in value['pinnacle_star'] if r['passes'] and r['s'] >= top['s'])
        crossing = value['crossover_vs_direct']
        print(f"{key}: Pinnacle + STAR/direct crossover N={crossing:,.0f}; "
              f"plateau s={top['s']:,} from N={first:,}", flush=True)


if __name__ == '__main__':
    main()
