# Referee verification record

Validation performed on the isolated, curated release (2026-11-28).
The frozen numerical/analytic scripts were copied from the integrated
reference-model release. The root `verify_release.py` and
`reproduce_publication.py` are new thin orchestration wrappers only.

| Check | Records / result | Execution |
| --- | --- | --- |
| Phase 8 exact residual and finite-key verification | 4,590 certificates; 2,640 budgets; 820 selected rows | PASS |
| Phase 9 matched comparison | 540 certificates; 1,184 budgets; 16 matched rows | PASS |
| Harmonic heterogeneity sweep | 366 certificates; 672 budgets; 192 selected rows | PASS |
| Refined block-size sweep | 90 certificates; 532 budgets; 152 selected rows | PASS |
| Chronological-label ablation | 168 coefficient mappings; 48 selected rows | PASS |
| State-level/BB84 reference consistency check | `checks/phase1` | PASS |
| GEAT channel-compatibility sampled checks | `checks/phase2` | PASS |
| Min-trade-off sampled consistency checks | `checks/phase3` | PASS |
| Optical decoy-model consistency and negative controls | `checks/phase4` | PASS |
| Physical-reduction illustrative algebra check | `checks/phase7` | PASS, conditional/illustrative only |
| Regenerated PNG publication figures | 13 files identical by SHA-256 | PASS |
| Regenerated LaTeX publication tables | 12 files identical by SHA-256 | PASS |
| Python compilation / syntax | all distributed `.py` files | PASS |

Total **5,586 certificate records** and **5,028 key-budget records** in
Phase 8, Phase 9, harmonic and block-size numerical verifiers.
The chronology mapping reuses certified candidates and is not counted
as new numerical budgets. These counts refer to stored records, not
necessarily unique physical or mathematical certificates.

`verify_release.py` is a convenience wrapper. The tests above were run
individually to completion against this curated file set. The archived
solver-generation scripts are provided but were **not rerun from scratch**
for this curation: re-verification used their existing frozen exact
certificates and full key-budget records. Re-running an LP generator is a
separate, more expensive procedure.

A PASS means the programmed checks held for the declared sequential
reference model. It does **not** establish experimental security of an
optical PSB device, nor imply unrestricted superiority over outside QKD
protocols or continuous optimization.

The selected figures/tables correspond to the integrated manuscript
release, not superseded historical experiments.
