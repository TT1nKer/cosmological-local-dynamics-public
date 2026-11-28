# Population escape experiment — 2026-11-17

- `experiment.json`: all 10,674 first-pass numerical evaluations, 24 selected
  independent-method controls, phase-window roots, numerical energy
  thresholds and population summaries. Not a random population catalogue.
- `receipt.json`: executable/input and experiment-output SHA-256 hashes and
  elapsed time. Predictions use the earlier high-precision coefficient file.
- `execution.log`: completed five-amplitude run, after event segmentation.
- `audit.json` and `audit.log`: 10,825 assertions, observed scaling exponents,
  independent 55-digit source periods, conservation/method comparisons.
- `tests.log`: complete repository suite, 164 passed.
- `exploration/`: source/runner snapshots and two amplitude summaries from
  the interrupted unsplit run. Energy/work errors reached about 1.76e-6;
  the production runner splits entry and exit events and reaches 1.82e-11.
  The preliminary run was not accepted as the final result.

The analytic asymptotic law and hypotheses are in
[`docs/escape_population.md`](../../docs/escape_population.md). These
population results are floating numerical evidence, not interval
certificates, observed galactic mass-loss rates, or a finite-mass source
stability theorem. A first-pass failure is not permanent confinement.

Reproduction commands are in the report. The global artifact manifest
covers these records and the final report/code/figure files.
