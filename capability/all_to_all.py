"""Pinnacle + STAR: sequential Clifford+phi STAR on Pinnacle GB blocks (arXiv:2602.11457v2).

Layout [paper, Table 1 and Eq. 4]: one processing unit of ceil(w/k) bridged GB
processing blocks, as in capability/pinnacle.py, with the magic engine replaced
by one surface-code STAR preparation station. The spare terminal GB bridge is
replaced by Pinnacle's ancillary bridge of 2 d_s - 1 qubits [paper, Eq. 4].
The station is an unrotated distance-d_s region [choice] that contains the
smaller preparation patch. Only all-to-all hardware is supported.

Schedule [paper, Sec. V.2.2]: commute Cliffords into the frame, prepare and
consume one accepted resource state per joint Pauli measurement. QUOPS ends
without terminal data readout. Joint surgery lasts max(d+2, d_s) rounds at the
GB cadence [choice]; preparation and resource readout use the surface cadence.
Consumption slots are at least the reaction time [paper].

Error model: GB blocks use the logical-measurement fit of capability/pinnacle.py
during measurements and the published memory fit while idle [paper, Table 2],
with the same two-sector factor [choice]. The station uses the surface-code
fit throughout the run. Resource states use the counted STAR model of
capability/star.py and star_states.py [choice: optimistic, see
docs/star_surface_code_estimation.md]. Runtime uses the mean, matching the
shared week criterion. See docs/all_to_all_star.md for formulas and limits.
"""
from dataclasses import dataclass, replace
from functools import lru_cache
from math import ceil, exp, isfinite, log, log1p, sqrt

import numpy as np

from . import pinnacle
from .config import BASELINE, GB_CYCLE_SECONDS, STAR_BASELINE, N_MAX, WEEK_SECONDS
from .pinnacle_factories import p_block_d
from .quops import ENSEMBLES, layer_counts, size
from .star import rotation_losses
from .star_states import correction_supply, state_profile, uniform_angles
from .surface import p_sc


@dataclass(frozen=True)
class AllToAllChoices:
    interface_error: float = 0.  # [choice] additional cross-code fault probability per joint measurement
    surface_distances: tuple = tuple(range(3, 32))
    gb_cycle_seconds: float = GB_CYCLE_SECONDS  # [choice] config.GB_CYCLE_STEPS native operation times
    surface_cycle_seconds: float = pinnacle.BASELINE.surface_cycle_seconds
    reaction_cycles: int = pinnacle.BASELINE.reaction  # [paper] t_r/t_c
    # [choice] The Pinnacle fits are for one Pauli sector; use the full-FT model's factor for both.
    pinnacle_basis_factor: float = pinnacle.BASELINE.eta
    pinnacle_error_scale: float = 1.


A2A_BASELINE = AllToAllChoices()
# [paper] Table 1: n data, k logical, d, gadget qubits, bridge qubits. Bridges are
# listed separately because one terminal bridge is replaced. Each entry matches
# pinnacle.CODES: qubits = 2n + 4*gadget + 4*bridge, dt = d + 2.
GB_CODES = ((30, 8, 4, 13, 7), (62, 10, 6, 19, 11),
            (126, 12, 10, 31, 19), (254, 14, 16, 57, 31),
            (510, 16, 24, 99, 51))
# [paper] Table 2 memory fit for idle GB blocks; capability/pinnacle.py has no idle term.
MEMORY_FIT = (5.9, .0179, .50)


def support_reason(hw):
    """None if modeled; otherwise explain the missing mapping, as pinnacle.support_reason."""
    if hw.connectivity != 'all_to_all':
        return '2D nearest-neighbor placement, routing, and error costs are not modeled'
    return pinnacle.support_reason(hw)


def _validate(hw, ch, sc, ac):
    if hw.connectivity != 'all_to_all':
        raise ValueError('These implementations require all-to-all hardware')
    if not 0 < sc.deadline_failure < 1 - exp(-ch.threshold):
        raise ValueError('Invalid deadline failure budget')
    if not 0 <= ac.interface_error < 1:
        raise ValueError('Invalid additional interface error')
    if not ac.surface_distances or any(
            not isinstance(d, int) or not 3 <= d <= 31 for d in ac.surface_distances):
        raise ValueError('Surface distances must be integers from 3 to 31')
    if ac.pinnacle_error_scale < 0 or ac.reaction_cycles < 1:
        raise ValueError('Invalid Pinnacle noise scale or reaction time')
    if any(not isfinite(t) or t <= 0 for t in (ac.gb_cycle_seconds, ac.surface_cycle_seconds)):
        raise ValueError('GB and surface-code cycle durations must be finite and positive')


@lru_cache(maxsize=512)
def profile(hw, ch, sc, handoff_distance, groups):
    # Only the LOCAL preparation circuit is 2D. The computational host stays H2/H4.
    preparation_hw = replace(hw, connectivity='grid')
    return state_profile(uniform_angles(sc.angle_points), groups, handoff_distance,
                         preparation_hw, ch, sc)


def gb_rates(code, hw, ac=A2A_BASELINE):
    """Per-block/per-logical-cycle memory and measurement proxy probabilities.

    Published single-basis fits. The caller scales the block log-loss. Using max
    physical rate retains uniform-noise fits for H4; no threshold gain is invented.
    """
    d = code[2]
    p = max(hw.eps_1q, hw.eps_2q)
    scale = ac.pinnacle_error_scale
    a, b, c = MEMORY_FIT
    return scale*a*(p/b)**(d/2 + c), scale*p_block_d(d, p)


def _finish(row, cycles, loss, ch, sc, cycle_seconds, *, mean_deadline=False):
    # Jensen bound within the effective stochastic model. The adopted schedule
    # uses mean runtime; the historical Markov deadline remains selectable.
    success = exp(-loss) if mean_deadline else max(0., exp(-loss) - sc.deadline_failure)
    total_loss = -log(success) if success else float('inf')
    mean_seconds = cycles*cycle_seconds
    deadline_seconds = mean_seconds if mean_deadline else mean_seconds/sc.deadline_failure
    per_copy = ch.executions if deadline_seconds == 0 else min(
        ch.executions, int(WEEK_SECONDS/deadline_seconds))
    copies = ceil(ch.executions/max(1, per_copy))
    return dict(row, cycles=float(cycles), run_seconds=float(mean_seconds),
                deadline_seconds=float(deadline_seconds), copies=copies,
                runs_per_copy=per_copy, qubits=int(copies*row['qubits_per_copy']),
                loss_deadline=float(total_loss - loss), loss_total=float(total_loss),
                success_probability_lower_bound=float(success),
                passes=bool(total_loss <= ch.threshold and per_copy >= 1))


def pinnacle_design(w, ensemble, hw, ch, sc, ac, code, groups,
                     surface_distance=None):
    """Evaluate one serial in-place station; default to direct TMR injection."""
    _validate(hw, ch, sc, ac)
    if w < 2 or w % 2 or ensemble not in ENSEMBLES or code not in GB_CODES:
        raise ValueError('Invalid Pinnacle workload/code')
    n, k, d, ng, nb = code
    blocks = ceil(w/k)  # All entangling Cliffords are tracked in the frame.
    dt = d + 2
    slot = max(dt, ac.reaction_cycles)
    dp = sc.rotation_weight*groups
    dh = dp if surface_distance is None else surface_distance
    if not isinstance(dh, int) or not dp <= dh <= min(31, sc.max_distance):
        raise ValueError('Injection distance must lie between preparation distance and 31')
    # Even TMR distances have the same correctable weight as the next lower
    # odd distance. Use that fit, and the existing original-STAR table there.
    fit_distance = dh if dh % 2 else dh-1
    p = profile(hw, ch, sc, fit_distance, groups)
    growth_cycles = sc.growth_steps*dh if dh > dp else 0
    tmr_trial = sc.preparation_cycles + growth_cycles
    # Original STAR always includes its seed growth and verification, even
    # when the TMR branch needs no further expansion.
    original_trial = sc.preparation_cycles + sc.growth_steps*fit_distance
    # Pinnacle V.2.2 repeats ancillary surgery for d_h joint rounds. Run at
    # the GB cadence and retain at least one native GB logical period.
    joint_cycles = max(dt, dh)
    surface_in_gb_cycles = ac.surface_cycle_seconds/ac.gb_cycle_seconds
    consume = max(joint_cycles + surface_in_gb_cycles, ac.reaction_cycles)
    lr, _ = layer_counts(w, ensemble)
    rotations = w*lr
    aux_attempts, aux_states = correction_supply(p, groups, replace(hw, connectivity='grid'), sc)
    # Folding a doubled uniform QUOPS angle preserves its distribution.
    states = 2*rotations*(1 + np.mean(p.correction_probability*aux_states))
    attempts = 2*rotations*np.mean(1/p.acceptance + p.correction_probability*aux_attempts)
    trial_times = np.where(p.fallback, original_trial, tmr_trial)
    preparation_cycles = 2*rotations*np.mean(
        trial_times/p.acceptance + p.correction_probability*aux_attempts*tmr_trial)
    # One startup slot, followed by resource preparation and consumption.
    # The circuit score does not require any terminal data measurements.
    preparation_gb_cycles = preparation_cycles*surface_in_gb_cycles
    cycles = slot + preparation_gb_cycles + states*consume
    loss_interface = states*(-log1p(-ac.interface_error))
    measured_cycles = dt + states*joint_cycles
    idle_cycles = max(0., cycles - measured_cycles)
    pm, pq = gb_rates(code, hw, ac)
    loss_measurements = ac.pinnacle_basis_factor*blocks*(measured_cycles/dt)*(-log1p(-pq))
    loss_memory = ac.pinnacle_basis_factor*blocks*(idle_cycles/dt)*(-log1p(-pm))
    # Convert elapsed time to equivalent surface-code cycles for station loss.
    # The full-run exposure already includes joint surgery and resource readout.
    handoff_consumption_volume = states*(joint_cycles/surface_in_gb_cycles + 1)
    handoff_volume = cycles/surface_in_gb_cycles
    loss_handoff = handoff_volume*(-log1p(-p_sc(fit_distance, hw, ch)))
    injection, preparation = rotation_losses(p)
    # An open processing chain uses 3B internal and B-1 interblock bridges.
    # Replace the remaining terminal bridge in B*n_pb by Pinnacle Eq. (4)'s
    # surface-source bridge, 2*d_h-1 qubits, including check ancillas.
    processing_bridge_qubits = (4*blocks - 1)*nb
    surface_bridge_qubits = 2*dh - 1
    bridge_qubits = processing_bridge_qubits + surface_bridge_qubits
    area_gb = blocks*(2*n + 4*ng) + processing_bridge_qubits
    station_qubits = (2*dh - 1)**2
    prep_area = (2*p.preparation_distance - 1)**2
    area = area_gb + surface_bridge_qubits + station_qubits
    row = dict(architecture='pinnacle_pbc_star', compilation='sequential_clifford_phi',
               deadline_model=sc.deadline_model, startup_slots=1, final_measurements=0, ensemble=ensemble, w=w,
               s=size(w, ensemble), distance=d, groups=groups, stations=1,
               code_n=n, code_k=k, blocks=blocks, capacity=blocks*k,
               code_cycles_per_logical_cycle=dt, logical_measurement_slot=slot,
               interblock_bridges=max(0, blocks - 1), bridge_qubits=bridge_qubits,
               processing_qubits=area_gb, interface_qubits=surface_bridge_qubits,
               interface_model='pinnacle_ancillary_surgery',
               surface_layout='unrotated_in_place', surface_distance=dh,
               surface_error_distance=fit_distance, station_qubits=station_qubits,
               expanded=dh > dp, expansion_qubits=station_qubits-prep_area,
               growth_cycles_per_tmr_attempt=growth_cycles,
               tmr_preparation_trial_cycles=tmr_trial,
               original_preparation_trial_cycles=original_trial,
               preparation_cycles=float(preparation_cycles),
               auxiliary_resource_states=float(states-2*rotations),
               original_state_fraction=float(p.fallback.mean()),
               processing_bridge_qubits=processing_bridge_qubits,
               surface_bridge_qubits=surface_bridge_qubits,
               replaced_terminal_bridge_qubits=nb,
               joint_measurement_cycles=joint_cycles, consumption_cycles=consume,
               handoff_patch_cycles=float(handoff_volume),
               handoff_consumption_patch_cycles=float(handoff_consumption_volume),
               handoff_distance=dh, handoff_qubits=station_qubits,
               # preparation_qubits_per_station is a subset of station_qubits.

               preparation_distance=p.preparation_distance,
               preparation_qubits_per_station=prep_area, qubits_per_copy=int(area),
               resource_states=states, preparation_attempts=attempts,
               measurement_slots=float(1 + states), cnot_slots=0,
               interface_error=ac.interface_error, loss_interface=float(loss_interface),
               loss_injection=rotations*injection, loss_preparation=rotations*preparation,
               loss_memory=float(loss_memory), loss_measurements=float(loss_measurements),
               loss_handoff=float(loss_handoff), idle_code_cycles=float(idle_cycles),
               cnot_layer_cycles=0,
               rotation_layer_cycles=float((preparation_gb_cycles + states*consume)/lr))
    loss = (loss_interface + loss_measurements + loss_memory + loss_handoff +
            rotations*(injection + preparation))
    return _finish(row, cycles, loss, ch, sc, ac.gb_cycle_seconds,
                   mean_deadline=sc.deadline_model == 'mean')


def min_qubits(w, ensemble, hw, ch=BASELINE, sc=STAR_BASELINE, ac=A2A_BASELINE):
    _validate(hw, ch, sc, ac)
    best = None
    for groups in sc.groups:
        dp = sc.rotation_weight*groups
        for surface_distance in sorted(set(ac.surface_distances)):
            if not dp <= surface_distance <= sc.max_distance:
                continue
            for code in GB_CODES:
                row = pinnacle_design(w, ensemble, hw, ch, sc, ac, code, groups,
                                      surface_distance)
                if row['passes'] and (best is None or
                        (row['qubits'], row['cycles']) < (best['qubits'], best['cycles'])):
                    best = row
    return best


def sweep(hw, ch=BASELINE, sc=STAR_BASELINE, ac=A2A_BASELINE):
    _validate(hw, ch, sc, ac)
    budget = -log(exp(-ch.threshold) + sc.deadline_failure)
    designs = [(g, d if d % 2 else d-1)
               for g in sc.groups for d in ac.surface_distances
               if sc.rotation_weight*g <= d <= sc.max_distance]
    if not designs:
        raise ValueError('No injection distance covers the preparation patches')
    if sc.deadline_model == 'mean':
        budget = ch.threshold
    floor = min(sum(rotation_losses(profile(hw, ch, sc, d, g)))
                for g, d in designs)
    if floor <= 0:
        raise ValueError('Zero-noise sweeps require an explicit width limit')
    ceiling = 2*budget/floor
    rows = []
    for ensemble in ENSEMBLES:
        upper = sqrt(ceiling) if ensemble == 'shallow' else np.cbrt(ceiling)
        for w in range(2, int(upper) + 1, 2):
            row = min_qubits(w, ensemble, hw, ch, sc, ac)
            if row is not None and row['qubits'] <= N_MAX:
                rows.append(row)
    return rows
