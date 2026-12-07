# Public research edition

This edition publishes the scientific files from the recorded research checkpoints. The source revisions below identify the original work. Public snapshot commits use their publication time. The research protocols and derived measurement files retain their original bytes.

| Source timestamp | Source revision | Scientific checkpoint |
| --- | --- | --- |
| 2026-11-20T17:05:17-05:00 | `a72b161e4d541c56b3ea63d67c3d720cd09eb4ff` | Publish the scientific baseline and reproducible Local Group escape experiment |
| 2026-11-28T04:27:28-05:00 | `3ed8e22e98c664cfa5a769c57f7d3e189ceceda9` | Include the pre-specified physical and external-data audit protocol |
| 2026-11-28T04:40:47-05:00 | `2ca17884888e89e91afeace6cb0c2828486df6b4` | Publish the expansion-history tests and conditional astrometry protocol |
| 2026-11-28T04:49:28-05:00 | `81aa67d7dcb71264c72eadcd3588302676d70a80` | Publish the transverse-motion results, figures and reproducible report |

The release was tested from its own checkout. All 188 tests passed. A byte comparison with the final source revision covered 272 files, including the latest report and its data, all scripts, tests, package source and figures. [Read the report, with a Chinese summary](docs/physical_history_audit.md).

## Work recorded directly in this edition

The table above ends at the 2026-11-28 source revision. Later work was committed to this repository directly, so its checkpoints are public commits here and have no separate source revision. The comet checkpoints are listed below; each registration was public before the data it governs were opened.

| Public commit time | Public commit | Scientific checkpoint |
| --- | --- | --- |
| 2026-11-29T04:16:04-05:00 | `f318038` | Register the later-position test of the Saturn-ejected comet C/2024 L5 |
| 2026-11-29 | `a6bf043` to `49a8180` | Score C/2024 L5 forecasts, early-measurement influence, tail-angle and image checks |
| 2026-11-29T17:29:42-05:00 | `617924a` | Register the 96-comet down-weighting cohort, thresholds and random controls |
| 2026-11-29 | `6f65d50`, `048ef55` | Freeze the sample, the early and later observation split, all orbits and 3,744 random controls before scoring |
| 2026-11-29 | `4b58ee0`, `4378dfa` | Record first-era and two-era outcomes: 40 practical gains, 9 practical harms and 47 smaller changes in 96 comets |
| 2026-11-29 | `76859cb`, `ca4fe8b`, `781533a` | Same-record and fixed-count follow-ups on the short-arc sensitivity |
| 2026-12-06 | `0f04be7` | Register an independent replication on 72 unscreened candidates before requesting any observation ([protocol](docs/comet_weighting_replication_prereg.md)) |
| 2026-12-07 | `5f83a2c` | Compare the first cohort with noise-only twins ([report](docs/comet_noise_twins.md)) and register its predictions for 221 unused 2010-2017 candidates ([protocol](results/comet_weighting_extension/protocol.json)) |
| 2026-12-07 | `256e04a`, `78098d5`, `7bcd36b` | Execute both registrations in the registered public order: rosters and early/later splits, then every frozen fit, then scores and R1-R4 verdicts for 37 and 106 new comets |
| 2026-12-07 | `9ffa542` | Report the registered outcome: incidence undetermined (37 comets) and failed (106 comets), short-arc harm failed in both, same-row sensitivity replicated in both ([report](docs/comet_weighting_replication_results.md)) |
| 2026-12-07 | `1811aba`, this commit | Registered noise-twin tests on both new samples, run on Frontenac after the scores were public: noise baseline replicated in both (N1, N2), N3 held at both arcs, N4 held in neither ([verdicts](results/comet_weighting_twins/extension_verdicts.json)) |

The research log records that all 257 repository tests passed on 2026-11-29 with the comet and validation dependencies installed. On 2026-12-07 the suite was rerun in a fresh environment without the optional Arb dependency: 210 tests passed and 38 were skipped for that dependency, including three new tests of the twin simulation. [Comet cohort report](docs/comet_weighting_cohort.md).
