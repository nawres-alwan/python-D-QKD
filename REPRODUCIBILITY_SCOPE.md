# Research-code / result correspondence

| Publication asset | Executable | Source data |
| --- | --- | --- |
| F01 architecture, F10 receiver QBER, F12 equatorial, F13 Jensen | numerics/make_publication_figures.py | declared equations / tabulated nominal receiver parameters |
| F02, F03 dynamic-channel rate scans | numerics/make_publication_figures.py | numerics/reference/phase8/results/finite_key_grid.csv |
| F04 finite block-size scans | numerics/make_publication_figures.py | numerics/results/refined_static_selected.csv and exact budgets |
| F05 matched security comparison | numerics/make_publication_figures.py | numerics/tables/T06_matched_comparison.csv, reference/phase9/results/exact_records.json |
| F06 harmonic/heterogeneity scan | numerics/make_publication_figures.py | numerics/results/harmonic_selected.csv and exact records |
| F07 characterized intensity | numerics/make_publication_figures.py | numerics/tables/T11_characterized_intensity_sensitivity.csv |
| F08 chronology ablation | numerics/make_publication_figures.py | numerics/results/chronology_definition.json, chronology_selected.csv |
| F09 weak heterogeneity negative control | numerics/make_publication_figures.py | numerics/tables/T09_weak_heterogeneity_negative_control.csv |
| F11 profile diagnostics | numerics/make_publication_figures.py | numerics/reference/phase8/results/benchmark_config.json |
| Tables 1–13 (CSV) | numerics/export_publication_data.py | reference/phase8, reference/phase9, and numerics/results/ |
| Paper TeX tables | numerics/make_publication_tables.py | numerics/tables/*.csv |

## Verification design

The bundled verifiers reconstruct exact residual certificate conditions, score
coefficients, acceptance and leakage accounting, every stored Renyi choice,
integer-key lengths, candidate selection and published CSV exports. The
Phase 9 matched comparison uses different tested coefficients and statistical
completeness settings from the Phase 8 scans; these are separate designs.

The small `checks/` scripts provide supporting algebraic and modeling tests.
Successful numerical checks are not a proof of security for arbitrary devices or
attack models. Independent and trusted receiver assumptions, timing constraints,
correct phase randomization and leakage accounting remain essential.

## File-set boundaries

This **curated** release intentionally does not include original or revised paper
PDFs, full historical audit archives, duplicates of older generators, unused
manuscript assets, old comparison documents, physical PSB trajectory data,
or notebook caches. No physical trajectory measurements were available for
this reference-model simulation. For a history of all internal runs consult the
separate full archival bundle; do not cite it as the current reproducibility release.

This is a reproducibility aid, not a claim that all published results are direct
experiments or that external authors' optimizers were rerun.
