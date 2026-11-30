"""The combined figure accepts only inputs computed against the same cached baseline."""
import json
from dataclasses import asdict

import pytest

from capability.config import BASELINE, HARDWARE
from scripts import make_quops_comparison as runner


def row(qubits, s, ensemble='shallow', w=2):
    return dict(passes=True, qubits=qubits, s=s, ensemble=ensemble, w=w)


@pytest.fixture
def inputs(tmp_path, monkeypatch):
    results = tmp_path/'results'
    results.mkdir()
    choices = json.loads(json.dumps(asdict(BASELINE)))
    baseline = dict(choices=choices)
    stars = dict(choices=choices, hardware={})
    for key, hw in HARDWARE.items():
        hardware = json.loads(json.dumps(asdict(hw)))
        baseline[key] = dict(hardware=hardware, direct=[row(4, 8)], surface=[row(4000, 64, w=4)], probes={})
        if hw.connectivity == 'grid':
            stars['hardware'][key] = dict(hardware=hardware, direct=[row(4, 8)], surface=[row(4000, 64, w=4)],
                                          star=[row(1000, 16, w=3)], probes={})
    digest = runner.canonical_json_sha256(baseline)
    derived = {}
    for name in ('pinnacle', 'pinnacle_star'):
        data = dict(choices=choices, provenance_hash_format=runner.HASH_FORMAT, baseline_sha256=digest)
        for key, hw in HARDWARE.items():
            supported = hw.connectivity == 'all_to_all'
            data[key] = dict(hardware=json.loads(json.dumps(asdict(hw))), supported=supported,
                             **{name: [row(2000, 32, w=5)] if supported else []})
        derived[name] = data
    files = {'baseline.json': baseline, 'star_comparison.json': stars,
             'pinnacle.json': derived['pinnacle'], 'pinnacle_star.json': derived['pinnacle_star']}
    for key in ('H2', 'H4'):
        derived['pinnacle'][key]['surface_sc'] = dict(rows=[row(3000, 64)])
    for filename, value in files.items():
        (results/filename).write_text(json.dumps(value))
    monkeypatch.setattr(runner, 'ROOT', tmp_path)
    return results, files


def test_consistent_inputs_load(inputs):
    rows, hashes = runner.load_references()
    assert set(hashes) == {'baseline.json', 'star_comparison.json', 'pinnacle.json', 'pinnacle_star.json'}
    assert set(rows['pinnacle_star']) == {'H2', 'H4'} and set(rows['star']) == {'H1', 'H3'}
    assert set(rows['pinnacle']) == {'H2', 'H4'} and set(rows['surface']) == {'H1', 'H2', 'H3', 'H4'}
    summary = runner.summarize(rows, hashes)
    assert summary['H2']['pinnacle_star']['crossover_vs_direct'] == 2000
    assert summary['H2']['surface']['crossover_vs_direct'] == 3000 and summary['H1']['surface']['crossover_vs_direct'] == 4000


@pytest.mark.parametrize('filename', ['pinnacle.json', 'pinnacle_star.json'])
def test_rejects_results_from_a_different_baseline(inputs, filename):
    results, files = inputs
    files[filename]['baseline_sha256'] = '0'*64
    (results/filename).write_text(json.dumps(files[filename]))
    with pytest.raises(ValueError, match='different results/baseline.json'):
        runner.load_references()


def test_rejects_star_references_that_differ_from_baseline(inputs):
    results, files = inputs
    files['star_comparison.json']['hardware']['H1']['surface'] = [row(5000, 64, w=4)]
    (results/'star_comparison.json').write_text(json.dumps(files['star_comparison.json']))
    with pytest.raises(ValueError, match='differ from results/baseline.json'):
        runner.load_references()
