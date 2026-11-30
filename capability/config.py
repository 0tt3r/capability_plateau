"""Every modeling input and choice, in one place.

Inputs fixed by the draft (Overleaf, Secs. 2.1, 2.2, 3.2, 3.5) are marked [draft]. Choices the draft
leaves open are marked [choice]; their defaults are the simplest reasonable option, and
scripts/what_matters.py changes them one at a time to show which ones move the curves.
"""
from dataclasses import dataclass, replace

P = 1e-3                       # [draft] physical error parameter, fixed throughout
WEEK_SECONDS = 7*24*3600       # [draft] time budget
N_MAX = 1e6                    # [choice] largest machine considered; curves and probes stop here
T_OP = 100e-9                  # [draft] duration of every native physical operation (Sec. 2.1)
SURFACE_CYCLE_STEPS = 6        # [draft] surface code: preparation, four CNOT layers, measurement (Sec. 3.5)
GB_CYCLE_STEPS = 12            # [choice] Pinnacle GB blocks: steps per syndrome-extraction round; source to be confirmed
SURFACE_CYCLE_SECONDS = SURFACE_CYCLE_STEPS*T_OP   # 600 ns: surface code, STAR, and surface-code factories
GB_CYCLE_SECONDS = GB_CYCLE_STEPS*T_OP             # 1.2 us: Pinnacle, Frozen Pinnacle, and the Pinnacle + STAR host


@dataclass(frozen=True)
class Hardware:
    """[draft] Sec. 2.1. eps_1q: H, Z(theta), and idle locations. eps_2q: CNOT, preparation, measurement."""
    label: str
    name: str
    connectivity: str          # 'grid' (2D nearest neighbor) or 'all_to_all'
    noise: str                 # 'uniform' or 'bimodal'
    eps_1q: float
    eps_2q: float
    p: float = P


HARDWARE = {
    'H1': Hardware('H1', '2D grid, uniform', 'grid', 'uniform', P, P),
    'H2': Hardware('H2', 'all-to-all, uniform', 'all_to_all', 'uniform', P, P),
    'H3': Hardware('H3', '2D grid, bimodal', 'grid', 'bimodal', P/1000, P),
    'H4': Hardware('H4', 'all-to-all, bimodal', 'all_to_all', 'bimodal', P/1000, P),
}


@dataclass(frozen=True)
class Choices:
    # ---- shared
    threshold: float = 0.5               # [draft] pass if mean no-fault probability >= exp(-threshold)
    executions: int = 1                  # [choice] runs that must fit in the week; the draft states no shot count
    prep_and_readout: bool = False       # [draft] QUOPS has no state preparation or final readout. True charges
                                         #          w preparations and w readouts (direct: 2w locations at eps_2q;
                                         #          sequential PBC and STAR: w transformed readouts of d cycles each)
    # ---- direct implementation (Sec. 3.2)
    idle_errors: bool = True             # [choice] each data qubit untouched in a time step is a location at eps_1q
    rotation_compile: str = 'euler'      # [choice] 'euler': R_Z 1, R_X 3 (H Z H), R_Y 5 (S H Z H Sdg) time steps;
                                         #          'native': any R_P(theta) in one step (not in the draft gate set)
    router: str = 'snake'                # [choice] 2D grid only: 'snake' (odd-even transposition along a
                                         #          boustrophedon path) or 'rcr' (row-column-row sorting)
    samples: int = 64                    # Monte Carlo circuits per (width, ensemble) on the grid
    # ---- surface code (Sec. 3.5)
    sc_prefactor: float = 0.03           # [draft] P_SC = A (p/p_th)^((d+1)/2) per live patch-cycle
    sc_threshold_uniform: float = 0.01   # [draft]
    sc_threshold_bimodal: float = 0.015  # [draft]
    qubits_per_patch: str = '2d^2'       # [draft] approximately 2 d^2
    t_per_injection_steps: int = 1       # [choice] surgery steps per state on the PBC block (T or STAR)
    synthesis_charge: str = 'squared'    # [choice] each rotation synthesized to diamond-norm tolerance eps counts
                                         #          as eps^2 ('squared', its infidelity) or eps ('linear')
    synthesis_scale: float = 1.0         # [choice] multiplies that charge; scripts/check_synthesis_accumulation.py
                                         #          measures the mean output infidelity of QUOPS circuits
    synthesis_budget: float = None       # [choice] None: synthesis shares the threshold with stochastic failure;
                                         #          a number: stochastic failure gets the whole threshold and the
                                         #          summed synthesis error has this separate budget
    factories: tuple = ('cultivation', 'litinski')   # [choice] which published factory families may be used
    cycle_seconds: float = SURFACE_CYCLE_SECONDS   # [draft] surface-code cycle, six native steps; only enters
                                         #          the one-week limit. GB blocks use GB_CYCLE_SECONDS.


BASELINE = Choices()


@dataclass(frozen=True)
class SurfaceArchitecture:
    """Layout and execution policy, separate from hardware/noise/task choices.

    The counted fast-column layout supports sequential Pauli-product measurements.
    All Clifford gates, including CNOTs, are absorbed into measurement axes.
    PBC adds one output buffer tile per state in a simultaneous factory batch.
    Delivery and feed-forward costs are per resource-state measurement, in code cycles.
    """
    layout: str = 'fast_columns'
    schedule: str = 'pbc'
    delivery_cycles: float = 0.
    feedforward_cycles: float = 0.
    supply: str = 'buffered'             # or 'throughput_bound': optimistic draft constraint only
    units: tuple = tuple(range(2, 9))    # finite menu for the open-chain parallel PBC model
    reaction_cycles: float = 1.          # measurement + decoding per T layer in the unit pipeline
    pair_preparation_steps: int = 2      # added post-corrected-state conversion per factory batch
    correction_storage_factor: int = 2   # one storage tile plus one access tile per correction qubit

    def __post_init__(self):
        object.__setattr__(self, 'units', tuple(self.units))
        if self.schedule not in ('pbc', 'pbc_units'):
            raise ValueError('Only PBC schedules are supported; the layered model was removed')
        if self.layout != 'fast_columns':
            raise ValueError('Use the counted fast_columns layout')


PBC = SurfaceArchitecture()
PBC_DRAFT_BOUND = replace(PBC, supply='throughput_bound')
PBC_COLUMNS = PBC                     # existing name for the counted sequential model
PBC_UNITS = replace(PBC_COLUMNS, schedule='pbc_units')
SURFACE_ARCHITECTURES = {
    'pbc': PBC,
    'pbc_draft_bound': PBC_DRAFT_BOUND,
    'pbc_columns': PBC_COLUMNS,
    'pbc_units': PBC_UNITS,
}


@dataclass(frozen=True)
class StarChoices:
    """Toshio STAR on a 2D grid. These are estimator choices, not calibrated device parameters.

    Weight m=1 uses Choi's single-qubit rotations; m=2 uses Toshio's ZZ rotations.
    d_p = m*k; odd k avoids the extra even-k Clifford in the preparation gadget.
    See docs/star_surface_code_estimation.md for the uncalibrated noise assumptions.
    """
    # Historical gate-scheduled layout and timing (surface_architecture=None).
    tiles_per_data_patch: float = 2.0
    cnot_layer: str = 'parallel'        # uncompiled routing assumption; or 'serial'
    groups: tuple = (3, 5, 7, 9)
    max_distance: int = 31
    angle_points: int = 512
    # 'legacy' preserves the October analytic model; the adopted m=2 default
    # below uses circuit acceptance and retained single-fault logical errors.
    state_model: str = 'legacy'         # 'legacy' or 'counted'
    omitted_sector_stress: bool = False
    correction_rounds: int = 48
    deadline_model: str = 'markov'      # 'markov' or shared-baseline 'mean'
    protocol_switching: bool = True
    # [choice] Effective fault opportunities in the selectively postselected strip.
    rejection_scale: float = 1.0
    strip_2q_per_distance: float = 24.0
    strip_1q_per_distance: float = 8.0
    # [choice] Full-patch rejection surrogate for the original-protocol fallback.
    fallback_2q_per_distance_squared: float = 8.0
    fallback_1q_per_distance_squared: float = 4.0
    # [paper] About four cycles per state preparation attempt (m <= 3).
    preparation_cycles: int = 4
    # [choice] Charge growth on every attempt, including rejected ones (conservative).
    growth_steps: int = 1
    # Gate-scheduled consumption only. PBC takes its service time from the shared block.
    injection_steps: int = 1
    delivery_steps: int = 1
    clifford_steps: int = 1
    # [choice] Background QEC floor during accepted preparation, separately from injection.
    preparation_floor_scale: float = 1.0
    # Markov deadline bound per execution; this probability is charged to success as well.
    deadline_failure: float = 1e-6
    timing_tail_tolerance: float = 1e-9
    rotation_weight: int = 2
    postselection: str = 'strip'         # 'strip' (Toshio) or 'full' (Choi)
    full_2q_per_distance_squared: float = 8.0
    full_1q_per_distance_squared: float = 4.0
    # [choice] Effective physical fault exposures per rotated data qubit for m=1.
    # Eight CNOT exposures (four per round, two rounds), with marginal Z rate 4p/15.
    # Three one-qubit exposures: rotation plus two representing initialization/idling.
    # These are not a propagated syndrome-circuit count; vary the scale to assess them.
    single_qubit_2q_locations: float = 8.0
    single_qubit_1q_locations: float = 3.0
    single_qubit_undetected_scale: float = 1.0
    # Old configurations without this field retain their original schedule.
    surface_architecture: SurfaceArchitecture | None = None

    def __post_init__(self):
        object.__setattr__(self, 'groups', tuple(self.groups))
        if isinstance(self.surface_architecture, dict):
            object.__setattr__(self, 'surface_architecture', SurfaceArchitecture(**self.surface_architecture))


STAR_LEGACY = StarChoices()
# Adopted optimistic comparison, assumptions 1–5 and 7; STAR-specific factory
# growth, storage and synchronized scheduling remain provisional (assumption 6).
STAR_BASELINE = replace(STAR_LEGACY, state_model='counted', preparation_floor_scale=0.,
                        delivery_steps=0, clifford_steps=0, deadline_model='mean', surface_architecture=PBC)
# The m=1 preparation channel has not received the m=2 circuit calibration.
STAR_SINGLE_QUBIT = replace(STAR_LEGACY, rotation_weight=1, postselection='full', surface_architecture=PBC)


def vary(**changes):
    return replace(BASELINE, **changes)
