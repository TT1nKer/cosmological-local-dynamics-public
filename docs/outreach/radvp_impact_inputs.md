# Inputs for the radVP impact follow-up

Date: 2026-11-08. No new dynamics or scientific-impact conclusion is reported.

The pinned upstream README associates `Parameters/2` with thesis section 8.4.
Its five input files specify nonlinear VP, an isotropic `k=1`, `Rmax=1`
polytrope, amplitude `1.01`, steady-state step `1e-7`, particle radial step
`.001`, `dt/dr=2`, and final time `200`. The initialization starts with
100 speed steps and 25 angle steps, then increases quadrature to reach at
least 40 million particles. The resulting lower bound is four trillion
particle-time steps, before accounting for Runge–Kutta stages or field work.
A full paired reproduction therefore needs a measured resource estimate;
a small illustrative run cannot stand in for this configuration.

Read sections 4.4, A.3 and A.5 of the previously archived
[Straub preprint v1](https://arxiv.org/html/2405.01235v1).
It describes nonlinear runs with 10–100 million particles and radial steps
comparable to those of its linearized runs. Its figure 4.7 uses amplitude
`1.001`, which differs from the supplied thesis parameter set. The text does
not provide a complete input manifest per figure. The journal PDF's appendix
could not be re-fetched in this follow-up, so the preprint-version distinction
is retained.

Copied the README and five exact upstream files to
`results/radvp_impact_inputs/`, together with hashes, the upstream commit and
the cached-preprint digest. Keep separate the exact thesis configuration,
any reconstructed journal configuration, and reduced-resolution pilots.
Period/damping conclusions require paired originals/corrections and separate
spatial, time-step and particle-quadrature controls. The original/corrected
origin-mass audit already completed does not provide those dynamical controls.
