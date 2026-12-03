# Additional material (added after the referee release)

The files listed in `checksums.sha256` are the referee release exactly as originally
curated and are unchanged. This note and the four folders below were added afterwards;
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

## `psb_schedule/`

Executable reference realization of the public sector schedule (response to the request to
specify the hyperchaotic map `F`, Hamiltonian, initial conditions, trajectory and phase-to-sector
quantizer). `psb_schedule.py` fixes `F` (one RK4 step of the 7-dimensional flow, bit-exact),
the control embedding, the qubit Hamiltonian, the PSB windowed phase (Definition 1) and the
sector quantizer `Q_M` (Definition 2), and outputs the sector labels and populations.

* `README.md` gives the specification, the commands, the known-answer test
  (`python psb_schedule.py --selftest`), the realized populations and the window-length
  sensitivity.
* Stored record: `reference_schedule_L50000_N2000.json` (first 2000 windows at `L = 50000`):
  `N_m = 227, 249, 243, 248, 223, 257, 289, 264`; largest deviation from 1/8 is +15.6 %; the labels
  are serially dependent.
* This is a declared reference choice. The certified reaches of the manuscript do **not** use it;
  they assume exactly equal sector populations. No certified reach is claimed for the realized
  populations, and a block of `N = 10^12` rounds is not generated. The sector error profile is a
  model input, not computed from this schedule.
* Reproducible only bit-exactly with this map: the flow is extremely sensitive to initial data.

## `supplement_state_level_checks/`

Three small, self-contained scripts for state-level and geometric items of the Supplementary
Information. They are **not** part of the certified finite-key pipeline and contain no
hyperchaotic or PSB schedule (see `psb_schedule/` for that).

* `dqkd_qiskit_verification.py` - Qiskit check of the sector reduction for M = 8 and 32
  preparations (compensated fidelity, mutual unbiasedness, Gram invariance, receiver QBER at
  Delta = 0 and 2*pi/M). Requires `qiskit`. The residuals are round-off level; the last digits
  may differ between platforms and from the values printed in the supplement table.
* `dqkd_qber_vs_sync_error.py` - QBER(Delta) = [1 - V cos(Delta)]/2 with V = 0.97.
  The 11% line in the plot is a visual guide, not the threshold of the finite-key analysis.
* `qkd_fubini_study_qber_fixed.py` - Fubini-Study / QBER illustration.

## `device_model_exploration/`

Exploratory scripts that run assumed sector-dependent error profiles (modulator gain error,
nonlinearity, amplitude noise, inter-symbol residue, timing drift) through the exact key engine
and print the resulting integer key lengths of the analyses A, B, C, D. They are **not** part of
the certified release and none of their numbers is a manuscript result.

* All magnitudes are assumed, not measured; no device, PSB trajectory or channel data are used.
* `engine/phase8_benchmark_weighted.py` is the Phase 8 module with sector weights;
  `check_equal_weights.py` confirms that it returns the same key lengths as the unmodified module
  when all weights are 1/8 (20 cases). See `device_model_exploration/README.md`.
* The outcome depends on how much the assumed error differs between labels; with the same error
  for every sector, A = B = C = D.

The earlier exploratory scripts and figures that were in this repository before the release
are not deleted: they remain in the git history (last commit before the replacement:
`abeeb36`). Their numerical results are superseded by the certified reference-model results
of the release.
