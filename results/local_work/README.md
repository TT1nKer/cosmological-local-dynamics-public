# Artifact map

- `trial_bands.json`: frozen decimal candidate barriers. Every band is verified;
  their exploratory origin is not a proof assumption.
- `main_4.2_source.json`: primary physical certificate. Other named source
  files are arithmetic controls, width/kick checks, matched time or rejected
  cases. `sources.json` is their compact index.
- `*_states.csv`: classical tracer classifications. Both radial grids at
  T=4.2 have identical membership. Reproduction hashes are in
  `reproduction_receipt.json`.
- `*_timeseries.csv`, `*_tracers.csv`, `*_final.npz`: numerical challenges,
  never proof inputs. Four completed per-case receipts are checked by
  `numerical_receipt.json`; particle CSV flags denote the simpler fixed-
  boundary criterion, while the classical membership audit is in `audit.json`.
- `audit.json`, `audit.log`: final 52,717-check audit. `proof_audit.*` is an
  intermediate arithmetic-only audit before adding global tracer-work checks
  and the numerical integration. `tests.log` records all 152 tests.
- `analysis.json`, `analysis_receipt.json`: headline comparisons and figure
  provenance. The figure lives in `figures/local_work.*`.
- `exploratory_*.npz`, `*_exploration.log`: floating searches, not certificates.
  `centered_exploration_superseded.log` used an invalid branch near a cut;
  the corrected search and every production certificate use the safe branch.
- `prototype_source.json`: preliminary interval run, retained as history;
  use the named production source and receipts for reproducibility.
- `numerical.log` and `numerical_interrupted.log`: the interrupted combined
  numerical run. All four controls were subsequently regenerated separately;
  these partial logs are excluded from the assembled validation.

Exact decimal dual multipliers are in each source's top-level `gammas`.
The associated intercept records render those inputs as Arb balls; an audit
must recover the unique original input rather than treating a display as
an independently rounded exact number. See `scripts/audit_local_work.py`.

Derivation, scope, failed cases and commands: [report](../../docs/local_work.md).
