# Additional material (added after the referee release)

The files listed in `checksums.sha256` are the referee release exactly as originally
curated and are unchanged. This note and the two folders below were added afterwards;
their SHA-256 sums are in `checksums_additional.sha256`.

All numerical statements concern the declared sequential reference model. Nothing here is a
device certification or an experimental result.

## `matched_statistics_package/`

Sensitivity of the sampled positive-key reaches to the heterogeneity profile when the pooled
statistics are held fixed (Supplementary Note "Sensitivity of the sampled reaches at matched
pooled statistics", Table S10 and Fig. S9 of the manuscript).

* Uses the unmodified Phase 8 engine (`phase8_benchmark.py`, `phase6_finite_key.py`,
  `verify_certificates.py`, `verify_phase8.py`), byte-identical to
  `numerics/reference/phase8/`.
* Seven synthetic profile families (dispersion scale s = 0, 1/4, 1/2, 3/4, 1 and two
  group-average profiles) share the same equal-weight pooled mean flip and the same sector
  yields at every distance, so the pooled analysis A is identical across them.
* Independent standard-library verifier: 8,706 exact residual certificates, 7,392 exact budget
  records (all Renyi orders), and 2,292 summary integer keys re-derived.
* Limits: synthetic profiles, equal sector yields, fixed retention threshold, sampled
  boundaries (not continuous maxima). See `matched_statistics_package/README.txt`.

## `supplement_state_level_checks/`

Three small, self-contained scripts for state-level and geometric items of the Supplementary
Information. They are **not** part of the certified finite-key pipeline and contain no
hyperchaotic or PSB schedule.

* `dqkd_qiskit_verification.py` - Qiskit check of the sector reduction for M = 8 and 32
  preparations (compensated fidelity, mutual unbiasedness, Gram invariance, receiver QBER at
  Delta = 0 and 2*pi/M). Requires `qiskit`. The residuals are round-off level; the last digits
  may differ between platforms and from the values printed in the supplement table.
* `dqkd_qber_vs_sync_error.py` - QBER(Delta) = [1 - V cos(Delta)]/2 with V = 0.97.
  The 11% line in the plot is a visual guide, not the threshold of the finite-key analysis.
* `qkd_fubini_study_qber_fixed.py` - Fubini-Study / QBER illustration.

The earlier exploratory scripts and figures that were in this repository before the release
are not deleted: they remain in the git history (last commit before the replacement:
`abeeb36`). Their numerical results are superseded by the certified reference-model results
of the release.
