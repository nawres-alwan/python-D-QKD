# D-QKD / PSB / GEAT — referee reproducibility release

**Purpose.** Minimal research-facing release of the **code, numeric input data, exact
certificates, frozen integer-key budgets, publication figures, and publication tables**
used in the revised sector-conditioned D-QKD manuscript. This is **not** a record of all
historical project runs. It deliberately excludes draft manuscripts, repeated archives,
internal audits, legacy superseded plots, Springer assets, and unrelated experiments.

## Scope, not physical evidence

All security and rate claims are for the **declared sequential reference model** with
fresh private choices, ideal phase randomization in the WCP case, and a trusted
qubit-plus-vacuum receiver. The deterministic nD-HCS/PSB control and sector labels are
public. No real PSB trajectory, measured optical channel, satellite link data, or
hardware-security reduction certificate is asserted. The archived Phase 8 and Phase 9
finite-size designs differ and **their key rates must not be combined** in a matched
comparison. The reported rate is secret bits per originally emitted two-time-bin
signal round, including discarded rounds in the denominator.

## Start here

Python 3.11+ recommended. Install dependencies:

```bash
python -m pip install -r requirements.txt
python verify_release.py
```

`verify_release.py` runs the 5 key numerical checks and the reference-model
state/GEAT/decoy/reduction consistency checks. Test logs are written to the ignored
`verification_logs/` directory. It does **not** run an optimizer or certify a physical
device. The core Phase 8 / Phase 9 and additional-scan verifiers are copied unchanged.

The full frozen-record numerical verification can also be invoked separately:

```bash
python numerics/reference/phase8/verify_phase8.py
python numerics/reference/phase9/verify_phase9.py
python numerics/verify_additional.py harmonic
python numerics/verify_additional.py refined_static
python numerics/verify_chronology.py
```

To regenerate the published figures and CSV/TeX tables from the bundled records:

```bash
python reproduce_publication.py
```

The original source code that **regenerates the numerical candidates from the model**
(using SciPy LP proposals followed by exact rational certificate construction) is
also included. This is a heavier computation and is **not** run by the default test:

```bash
python numerics/reference/phase8/phase8_benchmark.py
python numerics/reference/phase9/benchmark.py
python numerics/generate_additional.py
python numerics/export_publication_data.py
python numerics/index_selected_records.py
```

Run the last group in order and on a separate copy when verifying frozen release
integrity: these generators intentionally rewrite data in place.

## Contents

- `numerics/`: all required scripts for the final reference-model figures and tables;
  Phase 8 / Phase 9 input configurations, exact certificates, complete budget grids,
  candidate selection and the recorded zero-key cases.
- `numerics/tables/T01...T13*.csv`: 13 data tables used in the revised results.
- `manuscript/figures/F01...F13*.pdf|png`: the 13 manuscript figures, viewable and reproducible.
- `manuscript/tables/`: 12 TeX table fragments used in manuscript production.
- `checks/`: small reference-model mathematical and optical consistency checks,
  plus their input records. These are *checks*, not an end-to-end formally verified proof.
- `checksums.sha256` and `file_manifest.csv`: integrity and provenance for this release.

See `REPRODUCIBILITY_SCOPE.md` for mappings, model restrictions and limitations.

## Important distinctions

- The numerical results are **certified lower bounds for a declared model**, not
  experimental secret-key rates or optimal channel capacities.
- The unitary/receiver calculations are phase-compensation consistency tests, not
  security phase-error certification.
- A computed relative improvement over a pooled lower bound does not establish
  superiority to every unrestricted external method. Restricted formula-class
  ceiling comparisons have the narrower scope stated in the paper.
- A zero candidate key length does **not** establish that a channel has no key capacity.
- No license for third-party scientific content is implied; authors should choose
  an appropriate repository license before public release.

## Traceability

`file_manifest.csv` identifies every bundled file and its origin in the current
manuscript reproducibility package. The frozen budgets and individual certificate
references are recorded in `numerics/results/selected_record_index.json` and
`numerics/results/publication_table_provenance.json`. Hashes allow reviewers to
check the integrity of this exact release.
