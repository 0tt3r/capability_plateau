# Pinnacle + STAR on all-to-all QUOPS

Run `.venv/bin/python scripts/make_pinnacle_star_curves.py` to write the H2/H4
`pinnacle_star` rows to `results/pinnacle_star.json`. As in
`make_pinnacle_curves.py`, the script validates and hashes the cached
`results/baseline.json` and never recomputes the direct or surface-code curves.
Then `.venv/bin/python scripts/make_quops_comparison.py` draws the manuscript
figure `figures/quops_comparison.pdf` from the cached baseline, STAR, original
Pinnacle and Pinnacle + STAR results. Each passing design records its distance,
preparation group count, expected attempts, consumed states, time and loss components.
The model is `capability/all_to_all.py` and uses one serial processing unit.
GB code footprints, the logical-measurement fit and the two-sector factor are
shared with `capability/pinnacle.py`; the idle memory fit is the additional
Table 2 term this schedule needs.

Sequential Clifford+φ compilation absorbs CNOTs into later Pauli axes. One
startup slot prepares the computational-basis input. Each accepted resource
requires one joint Pauli measurement and a surface-patch readout. QUOPS ends
without terminal measurements of the data blocks.

For block [[n,k,d]], allocate B=ceil(w/k) processing blocks. Their open
chain uses 3B internal and B−1 interblock bridges. Replace the spare terminal
bridge in B*n_pb by Pinnacle's ancillary bridge, which costs 2ds−1.
The single station is an unrotated surface-code region of distance ds.
It contains (2ds−1)² qubits including syndrome ancillas, and includes the
smaller preparation region. The footprint is

B*(2n+4ng+4nb) − nb + (2ds−1) + (2ds−1)².

The search independently varies ds over every integer from dp=2k to 31,
k over 3/5/7/9, and the five GB codes. The surface_distances setting can
restrict that menu. The default single-design evaluator uses ds=dp,
representing direct TMR injection. Larger ds selects in-place growth.

The TMR branch uses the unrotated family throughout preparation and growth.
An even ds uses the next lower odd distance do in the logical-memory fit.
The original-STAR branch uses its existing rotated-code acceptance and
retained-error table at do. That code fits within the allocated station
footprint, and its seed growth is still charged. The label expanded refers
to additional growth beyond the TMR preparation distance. It does not
remove the original protocol's built-in seed growth.

The GB cycle is 1.2 μs and the surface-code cycle is 0.6 μs. Startup takes
D=max(d+2,10) GB cycles. Joint surgery takes U=max(d+2,ds) rounds at the GB
cadence, a timing assumption for the mixed-code check circuit. Consumption
takes the larger of the joint-surgery time plus one surface-code cycle
for resource readout and ten GB cycles for reaction.
Direct TMR preparation takes four surface-code cycles per attempt. Expanded
TMR takes 4+ds, and original preparation takes 4+do, including growth on
rejected trials.
The estimator averages the selected protocol's time divided by its
angle-dependent acceptance, then adds auxiliary correction preparation and
consumption. The two protocols can therefore have different trial times.
Auxiliary corrections use TMR and retain the existing ideal-error assumption.

All GB blocks incur their measurement fit during startup and joint
surgery, and their idle fit during the remaining time. The surface station
uses the surface-code fit at do over the total elapsed time converted to
equivalent surface-code cycles. This includes surgery and resource readout.
The additional interface_error allowance defaults to zero. All runs are
serial, with one station and a one-week mean-runtime limit.

The nested unrotated station footprint and growth schedule are analytical
layout assumptions. The finite-distance memory fit is a proxy for the
unrotated station and growth. The accepted-state error model retains only
the source tables' specified sectors. This is a resource estimate without
an additional circuit-level calibration of expansion or mixed-code surgery.

The first expanded point in the capability envelope occurs at 615 qubits
on both noise models, with dp=6 and ds=7.
H2 then supports 512 QUOPS, and H4 supports 1728. The direct crossovers are
565 and 1135 qubits. The plateaus are 1156 and 3136, reached at 3011
and 3715 qubits. Both plateau designs have GB distance 16. H2 uses ds=11,
and H4 uses ds=9.

JSON records station_qubits once in the footprint, together with
surface_distance, surface_error_distance, expanded, expansion_qubits,
and preparation_cycles. The preparation_qubits_per_station field is a
subset of station_qubits, not an additional allocation. The legacy
handoff_distance and handoff_qubits fields alias the final station distance
and full station footprint.
Preparation and station exposure counts use surface-code cycles. Total,
idle, and consumption cycles use GB-equivalent cycles.

Sources
- Pinnacle Section V.2.2, Eq. (4), https://arxiv.org/html/2602.11457v2
- Generalized gadget bridging, Section II.2.2, https://arxiv.org/html/2511.15989

The combined figure reads full-FT Pinnacle from `results/pinnacle.json` and
2D STAR from `results/star_comparison.json`. It verifies the shared baseline
before plotting; the H2 and H4 panels show only direct execution and the two
Pinnacle curves.
