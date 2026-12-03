# Exploratory device-error models run through the certified key engine

These scripts compute certified finite-key lengths for **assumed** sector-dependent error
profiles. They are exploratory: they are not part of the certified release, and the numbers they
print are not results of the manuscript.

**Scope.** All error magnitudes (gain error, cubic nonlinearity, amplitude noise, inter-symbol
residue, timing drift) are assumed values chosen to span a range, not measurements. No real
modulator, PSB trajectory or optical channel is used. The key lengths are those of the declared
sequential reference model (single-photon or decoy-state source, `N = 10^12` unless stated).

## What is here

| file | purpose |
|---|---|
| `devmodel.py` | phase-only error model `e_m = (1 - V cos Delta_m)/2` with a sector-dependent residual phase `Delta_m`; interface to the weighted engine |
| `timing.py` | timing-drift model: the error depends on the step between consecutive phases; sector label and public step-class label |
| `run_scan.py` | gain-error scan and four combined scenarios (good / mediocre / poor / very poor), centered and unwrapped phase conventions |
| `run_thr.py`, `run_thr2.py` | gain error needed for a given sector advantage (linear scan, 1e-3 steps) |
| `run_extra.py` | decoy-state source and block-length dependence for the same scenarios |
| `run_timing.py R [SP\|WCP]` | timing model at `R` ps per km of RMS delay drift; writes `output/timing_rR_SRC.json` |
| `show_timing.py R [SP\|WCP]` | prints the stored timing results at selected distances |
| `make_tables_figures.py` | CSV tables and two figures from the stored timing results and the gain-error scan |
| `check_equal_weights.py` | consistency check of the weighted engine against the unmodified engine (below) |
| `engine/phase8_benchmark_weighted.py` | the Phase 8 benchmark module with sector weights |

## The weighted engine

`engine/phase8_benchmark_weighted.py` is `numerics/reference/phase8/phase8_benchmark.py` with
three changes: (i) sector weights `WEIGHTS` (default `1/8` each) replace the factor `1/8` in the
retained-set sums, (ii) the anchor group average is weighted, (iii) `ROOT` points to the repository's
`numerics/reference/phase8` directory so that its `inputs/` are found (the output directory is
set through `OUTDIR`; `devmodel.py` uses a temporary one that is discarded). `phase6_finite_key.py`,
`verify_certificates.py` and `inputs/` are the unmodified repository files.

With all weights equal to `1/8` the weighted module must return the same integer key lengths as the
unmodified module. `python check_equal_weights.py` compares them on 20 cases (four error profiles,
`L = 0, 20, 60, 100` km single-photon and `L = 10` km decoy-state; analyses A, B, C, D) and exits
with status 0 only if all key lengths are identical. The weighted module has not been checked
against anything but this equal-weight comparison.

## Running

```bash
python -m pip install -r ../requirements.txt     # numpy and scipy are needed
cd device_model_exploration
python check_equal_weights.py
python run_scan.py
python run_thr.py
python run_thr2.py
python run_extra.py
python run_timing.py 2 SP      # R = 2 ps per km; SP = single-photon source, WCP = decoy-state source
python show_timing.py 2 SP
python make_tables_figures.py  # needs matplotlib and the timing results in output/
```

The stored results were produced with `run_timing.py R SP` for `R = 0.5, 1, 2, 4, 8` and
`run_timing.py R WCP` for `R = 2, 8` (about 15 s per single-photon case, about 45 s per decoy-state case).

`timing.py`, `run_scan.py` and `run_extra.py` read the stored schedule `../psb_schedule/reference_schedule_L50000_N2000.json`
(first 2000 windows: transition counts and populations of the reference schedule).

## Stored outputs (`output/`)

Everything below was produced by the scripts of this folder; the integer key lengths are exact.

| file | content |
|---|---|
| `output/scan_out.txt`, `thresholds_run_thr.txt`, `thresholds_run_thr2.txt`, `extra_out.txt`, `check_equal_weights.txt` | printed output of `run_scan.py`, `run_thr.py`, `run_thr2.py`, `run_extra.py`, `check_equal_weights.py` |
| `output/timing_rR_SRC.json` | keys at `L = 0, 10, ..., 200` km and reaches for the four timing cases (sector or step-class label; reference-schedule or independent uniform label statistics) |
| `output/tables/timing_reach.csv`, `timing_keys.csv` | the same timing results as tables (`timing_keys.csv` has one row per case and distance) |
| `output/tables/gain_error_scan.csv` | sector error profile, retained sectors and keys at 20 km versus the assumed gain error; `rel_gain_C_over_A` is a fraction, empty where analysis A has no key |
| `output/tables/combined_scenarios.csv` | four assumed scenarios (error per sector in percent, keys at 20 km, reaches); `rel_gain_C_over_A_20km` is a fraction |
| `output/figures/fig_timing_keys.{png,pdf}` | key length versus distance for analyses A, C, D at 2 and 8 ps/km, sector label and step-class label (analysis B is in the tables) |
| `output/figures/fig_gain_error_scan.{png,pdf}` | key gain of C over A at 20 km and number of retained sectors versus the assumed gain error |

Analyses: A pooled over all sectors, B pooled over the selected sectors, C sector-conditioned over
all sectors, D sector-conditioned over the selected sectors (retention rule `e_m <= 0.08`).
The figure files were made with matplotlib 3.10.8; their bytes (PDF creation date, fonts) can
differ on another installation, the tables do not.

## Limits

* The outcome depends on the assumed profile. When the error is the same for every sector, the
  pooled and the sector-conditioned analyses coincide (the `sector-independent` case of
  `check_equal_weights.py`). A sector-conditioned gain requires an error that differs between
  labels, and its size depends on how much it differs.
* In `timing.py` the error depends on the step between consecutive phases. With independent,
  uniformly distributed sector labels every sector then has the same error, so the sector label
  itself carries no heterogeneity; the step class does. Results are reported for both labels.
* The timing model counts the leading edge only, with an assumed drive waveform and an assumed
  drift per kilometre.
* The reference schedule covers 2000 windows; a block of `10^12` rounds is not generated, and the
  transition statistics are those of that short record.
* `run_scan.py` previously ended with a threshold section that used bisection and failed near the
  retention limit; it was removed and `run_thr.py` (linear scan) replaces it.
