"""Checks of Pinnacle STAR resource accounting and protected error rates."""
from dataclasses import replace
from math import ceil, log1p

import pytest

from capability import all_to_all as a
from capability.config import BASELINE, HARDWARE, STAR_BASELINE
from capability.quops import layer_counts
from capability.surface import p_sc


def test_pinnacle_chain_counts_terminal_bridge_and_no_complete_graph():
    code = a.GB_CODES[1]
    w = 20
    x = a.pinnacle_design(w, 'shallow', HARDWARE['H2'], BASELINE,
                          STAR_BASELINE, a.A2A_BASELINE, code, 3, surface_distance=7)
    n, k, d, ng, nb = code
    b = ceil(w/k)
    assert x['blocks'] == b
    assert x['interblock_bridges'] == b - 1
    # Replace the spare terminal bridge with the published ancillary bridge.
    assert x['processing_bridge_qubits'] == (3*b + b - 1)*nb
    assert x['surface_bridge_qubits'] == 13
    assert x['bridge_qubits'] == (4*b-1)*nb+13
    assert x['interface_qubits'] == x['surface_bridge_qubits']
    expected = b*(2*n+4*ng+4*nb)-nb+13+13**2
    assert x['qubits_per_copy'] == expected
    lr, _ = layer_counts(w, 'shallow')
    assert x['cnot_slots'] == 0
    assert x['startup_slots'] == 1 and x['final_measurements'] == 0
    assert x['measurement_slots'] == pytest.approx(1+x['resource_states'])
    assert x['deadline_seconds'] == x['run_seconds']
    assert x['cnot_layer_cycles'] == 0
    trial = STAR_BASELINE.preparation_cycles + 7
    slot = max(d+2, 10)
    assert x['cycles'] == pytest.approx(slot + .5*trial*x['preparation_attempts'] + 10*x['resource_states'])
    assert x['resource_states'] >= 2*w*lr


@pytest.mark.parametrize('key', ['H2', 'H4'])
def test_gb_single_basis_rates_and_measurement_loss(key):
    code = a.GB_CODES[2]
    pm, pq = a.gb_rates(code, HARDWARE[key])
    assert pm == pytest.approx(5.9*(.001/.0179)**5.5)
    assert pq == pytest.approx(6.2*(.001/.0158)**5.47)
    row = a.pinnacle_design(14, 'deep', HARDWARE[key], BASELINE, STAR_BASELINE, a.A2A_BASELINE, code, 3)
    assert row['loss_measurements'] == pytest.approx(2*row['blocks']*row['measurement_slots']*-log1p(-pq))


def test_cross_code_error_once_per_consumed_state():
    args = (14, 'deep', HARDWARE['H4'], BASELINE, STAR_BASELINE)
    code = a.GB_CODES[3]
    ideal = a.pinnacle_design(*args, a.A2A_BASELINE, code, 3)
    link = replace(a.A2A_BASELINE, interface_error=1e-4)
    noisy = a.pinnacle_design(*args, link, code, 3)
    assert noisy['loss_total'] - ideal['loss_total'] == pytest.approx(
        ideal['resource_states'] * -log1p(-link.interface_error))
    assert noisy['qubits'] == ideal['qubits']
    assert noisy['cycles'] == ideal['cycles']


@pytest.mark.parametrize('code', a.GB_CODES)
def test_ancillary_measurement_rounds_and_error_allowance(code):
    row = a.pinnacle_design(8, 'shallow', HARDWARE['H4'], BASELINE,
                            STAR_BASELINE, a.A2A_BASELINE, code, 3)
    assert row['joint_measurement_cycles'] >= row['handoff_distance']
    assert row['joint_measurement_cycles'] >= code[2]+2
    assert row['consumption_cycles'] >= row['joint_measurement_cycles']+.5
    assert row['consumption_cycles'] >= a.A2A_BASELINE.reaction_cycles
    assert row['handoff_patch_cycles'] >= row['handoff_consumption_patch_cycles']
    source_rate = p_sc(row['surface_error_distance'], HARDWARE['H4'], BASELINE)
    ancillary_loss = row['handoff_consumption_patch_cycles']*-log1p(-source_rate)
    assert row['loss_handoff'] >= ancillary_loss


def test_direct_injection_counts_one_region_and_no_tmr_growth():
    row = a.pinnacle_design(10, 'shallow', HARDWARE['H2'], BASELINE,
                            STAR_BASELINE, a.A2A_BASELINE, a.GB_CODES[2], 3)
    assert row['surface_distance'] == row['preparation_distance'] == 6
    assert not row['expanded']
    assert row['station_qubits'] == 121
    assert row['expansion_qubits'] == row['growth_cycles_per_tmr_attempt'] == 0
    assert row['tmr_preparation_trial_cycles'] == 4
    assert row['original_preparation_trial_cycles'] == 9
    assert row['qubits_per_copy'] == 433+11+121
    assert row['surface_error_distance'] == 5

    pure_tmr = replace(STAR_BASELINE, protocol_switching=False)
    direct = a.pinnacle_design(10, 'shallow', HARDWARE['H2'], BASELINE,
                               pure_tmr, a.A2A_BASELINE, a.GB_CODES[2], 3)
    # Direct TMR and its auxiliary states all take four cycles per trial.
    expected_cycles = 12 + .5*4*direct['preparation_attempts'] + 12.5*direct['resource_states']
    assert direct['cycles'] == pytest.approx(expected_cycles)
    assert direct['run_seconds'] == pytest.approx(expected_cycles*1.2e-6)
    assert direct['handoff_patch_cycles'] == pytest.approx(direct['run_seconds']/6e-7)
    assert direct['idle_code_cycles'] == pytest.approx(
        .5*(4*direct['preparation_attempts'] + direct['resource_states']))
    rate = p_sc(direct['surface_error_distance'], HARDWARE['H2'], BASELINE)
    assert direct['loss_handoff'] == pytest.approx(direct['handoff_patch_cycles']*-log1p(-rate))


def test_expansion_and_long_surgery_are_independent_of_gb_distance():
    row = a.pinnacle_design(8, 'shallow', HARDWARE['H4'], BASELINE,
                            STAR_BASELINE, a.A2A_BASELINE, a.GB_CODES[2], 3,
                            surface_distance=15)
    assert row['expanded']
    assert row['surface_distance'] == 15 and row['distance'] == 10
    assert row['station_qubits'] == 29**2
    assert row['joint_measurement_cycles'] == 15
    assert row['consumption_cycles'] == 15.5
    _, rate = a.gb_rates(a.GB_CODES[2], HARDWARE['H4'])
    periods = 1+row['resource_states']*15/12
    assert row['loss_measurements'] == pytest.approx(2*row['blocks']*periods*-log1p(-rate))
    with pytest.raises(ValueError, match='Injection distance'):
        a.pinnacle_design(8, 'shallow', HARDWARE['H4'], BASELINE,
                          STAR_BASELINE, a.A2A_BASELINE, a.GB_CODES[2], 3,
                          surface_distance=5)


def test_distance_optimizer_matches_unpruned_menu():
    sc = replace(STAR_BASELINE, groups=(3,), angle_points=64)
    ac = replace(a.A2A_BASELINE, surface_distances=(6, 7, 9))
    rows = [a.pinnacle_design(8, 'shallow', HARDWARE['H2'], BASELINE,
                              sc, ac, code, 3, surface_distance=ds)
            for code in a.GB_CODES for ds in ac.surface_distances]
    expected = min((r for r in rows if r['passes']),
                   key=lambda r: (r['qubits'], r['cycles']))
    chosen = a.min_qubits(8, 'shallow', HARDWARE['H2'], BASELINE, sc, ac)
    assert chosen == expected


def test_gb_codes_match_original_pinnacle_table():
    from capability import pinnacle
    assert len(a.GB_CODES) == len(pinnacle.CODES)
    for (n, k, d, gadget, bridge), code in zip(a.GB_CODES, pinnacle.CODES):
        assert (n, k, d) == (code.n, code.k, code.d)
        assert code.dt == d + 2
        assert code.qubits == 2*n + 4*gadget + 4*bridge


def test_measurement_fit_is_shared_with_original_pinnacle():
    from capability import pinnacle
    for code, upstream in zip(a.GB_CODES, pinnacle.CODES):
        _, measurement = a.gb_rates(code, HARDWARE['H2'])
        assert measurement == pytest.approx(pinnacle.p_block(upstream, HARDWARE['H2']))
    assert a.A2A_BASELINE.pinnacle_basis_factor == pinnacle.BASELINE.eta
    assert a.A2A_BASELINE.reaction_cycles == pinnacle.BASELINE.reaction
    assert a.support_reason(HARDWARE['H1']) is not None
    assert a.support_reason(HARDWARE['H2']) is None
