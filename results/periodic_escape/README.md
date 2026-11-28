# Periodic-source escape artifacts

The proof report is [docs/periodic_escape.md](../../docs/periodic_escape.md).
The original warm-source guarantee remains T=4.2; this is a different exact
source used to investigate a proposed universal long-time shortcut.

- `point_128.json`, `point_192.json`: singleton escape proof by analytic Arb
  quadrature and exact harmonic interior motion. No numerical ODE is input.
- `point_riemann.json`: separate real-interval quadrature control.
- `box_4096.json`, `box_8192.json`, `box_192.json`: full initial box proof.
- `coarse_box.json`, `wide_box.json`: failed sufficient enclosures, preserved.
- `small_amplitude_128.json`, `small_amplitude_192.json`: constants for the
  analytical small-amplitude existence proof, not a numerical epsilon threshold.
- `proof_receipt.json`, `proof.log`: generating code hashes and execution.
- `numerical_controls.json`, `*_trajectory.csv`, `numerical.log`: independent
  radial/Cartesian ODE checks, 27 box samples, three frozen controls and ten
  positive/reversed-phase small-amplitude controls. Finite ODE integrations
  are diagnostics, not the proof of future fate.
- `numerical_receipt.json`: numerical input/output hashes.
- `audit.json`, `audit.log`: 222 checks including independent 55-digit direct
  interior-work quadrature, coefficient integration and all execution hashes.
- `first_tests_failed.log`: a mistaken test threshold (1 instead of .8 for
  a positive .81931 edge kinetic energy); corrected without changing the proof.
- `tests.log`: final complete test-suite run.
- `reproduction.log`: byte-identical regeneration of the main point, whole
  box and small-amplitude coefficient JSON artifacts.
- `packaging.json`: final artifact checks, including an explicitly identified
  old first-run receipt whose runner was subsequently corrected in that study.

Exploratory selection: initial searches used source (R,U)=(.4,+sqrt(719/15000)),
J=.02,.05,.1,.15,.2,.3, r0=.6, v0=-.1 through -.6, followed by first-pass
comparisons at source minimum, maximum and both R=.4 crossings. Some initial
examples escaped only after a second source encounter. The source-minimum
phase with J=.1,v0=-.1 was selected because it produces a robust first-pass
escape and permits a transparent quadrature proof. No population frequency
is inferred from this exploratory grid. The selected result and all stated
controls have standalone reproduction scripts and saved outputs.
