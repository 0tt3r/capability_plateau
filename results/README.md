# Result status

Current entry points produce:

- `baseline.json`: counted sequential PBC and direct execution.
- `what_matters.json`: sensitivities of that PBC baseline.
- `pinnacle.json`: serial Pinnacle, its comparison with the PBC baseline, and supply sensitivities.
- `frozen_pinnacle.json` and `frozen_pinnacle_sensitivity.json`: Frozen Pinnacle phase catalysis, with the PBC and serial Pinnacle comparisons.
- `star_comparison.json`: STAR and Clifford+T on the same sequential PBC data block, compared with direct execution.
- `pinnacle_star.json`: serial Pinnacle with a surface-code STAR station on H2 and H4.
- `quops_comparison.json`: source hashes, crossovers and maxima for the curves in the four-panel comparison figure.
- `pbc_comparison_v2/`: supported PBC architectures and an explicitly optimistic bound.
- `architecture_audit_v3/`: current layout, circuit, and resource checks.
- `synthesis_fit.json` and `synthesis_accumulation.json`: synthesis inputs and finite validation.

Git commit `9e5b00a` preserves the retired layered model, its baseline, and its figures.
