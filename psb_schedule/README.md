# Executable reference realization of the public PSB schedule

Purpose: make the public sector schedule of the manuscript reproducible. `psb_schedule.py`
fixes, in executable form, the hyperchaotic map `F`, its parameters and initial state, the
control embedding, the qubit Hamiltonian and initial state, the PSB windowed phase
(Definition 1), the sector quantizer `Q_M` (Definition 2) and the tie and undefined-window rules.
It outputs the sector labels `m_k` and the realized sector populations `N_m`.

**Scope.** This is a declared reference choice, not a derivation and not a security argument.
The key-rate and reach results of the manuscript do **not** use it: they assume eight sectors
with exactly equal emitted populations (`sector_weights = 1/8` in the benchmark configs; the
exact-arithmetic engine divides by 8). The sector error profile `e_m(L)` is a declared model
input and is not computed from this schedule. Nothing here is a hardware realization.

## Specification (all values are in `psb_schedule.SPEC`)

| Item | Value |
|---|---|
| Flow | `dx_i/dt = (p_i x_{i+1} - p_{i+1} x_{i-2}) x_{i-1}`, `i` in Z_7 (indices mod 7) |
| Parameters | `p = (40, 60, 8, 20, 0.1, 77, 10)` |
| Initial state | `x(0) = (1, 1, 2, 2, 1, 1, 0.1)` |
| Map `F` | one explicit classical RK4 step, `h = 10^-3`, IEEE-754 double, only `+ - *` and division by constants, evaluation order fixed in the code |
| Transient | the first 2000 applications of `F` (t = 2) are discarded |
| Control embedding | `lambda_1 = 0.6 + 4 xt_0`, `lambda_2 = 0.25 + 4 xt_1`, `xt_j = clip(2 (x_j - a_j)/(b_j - a_j) - 1, -1, 1)`, `(a_0, b_0) = (-35, 35)`, `(a_1, b_1) = (-30, 30)` |
| Hamiltonian | `H = (1/2)(lambda_1 sigma_x + lambda_2 sigma_z)`, hbar = 1, `lambda` piecewise constant on each step `h`, exact SU(2) step |
| Initial qubit state | `(|0> + |1>)/sqrt(2)`; the state is carried continuously from window to window |
| Window | `L = 50000` control steps (`tau = L h = 50`); window `k+1` starts from the end state of window `k` |
| Phase | `gamma_k = arg<psi_k|psi_{k+1}> + sum_s <psi_s|H_s|psi_s> h  (mod 2 pi)` |
| Undefined windows | `|<psi_k|psi_{k+1}>| < 1e-6` are excluded before fixing `N` (none occurred; smallest overlap in the record is 0.019) |
| Quantizer | `M = 8`, `theta_m = 2 pi m / 8`, nearest point on the circle, a tie goes to the smallest index (the tie between 7 and 0 goes to 0) |

No control sample left `[-1, 1]` before clipping in any run (`clipped_control_samples = 0`).

## Commands

```
python psb_schedule.py --selftest                                          # ~30 s, known-answer test
python psb_schedule.py --windows 2000 --labels 2000 --out reference.json   # ~17 min, reference record
python summarize_schedule.py reference.json                                # populations, chi-square, lag-1 independence
python crosscheck_qubit.py --windows 60 --steps 8000                       # needs numpy, scipy
```

`--selftest` checks (i) that the state after the 2000-step transient is bit-identical to the
stored hexadecimal values and (ii) that the first 40 labels and their SHA-256 agree with the
stored record. Only the standard library is needed except for `crosscheck_qubit.py`.

## Result: realized populations (`reference_schedule_L50000_N2000.json`)

2000 windows, none undefined:

| sector m | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|---|
| N_m | 227 | 249 | 243 | 248 | 223 | 257 | 289 | 264 |
| N_m / N (%) | 11.35 | 12.45 | 12.15 | 12.40 | 11.15 | 12.85 | 14.45 | 13.20 |

* Equal populations would be 250 per sector. The largest relative deviation is +15.6 %
  (sector 6).
* Pearson chi-square against equal populations: 12.31 on 7 degrees of freedom (p = 0.09,
  computed as if the labels were independent).
* The labels are **not** independent: the 8 x 8 transition counts have chi-square 106.7 on 49
  degrees of freedom against independence (p < 1e-5). The chi-square above therefore is not a
  valid uniformity certificate. Only the statement "realized populations differ from 1/8 by up
  to about 16 % at N = 2000" is supported.
* The sample is a prefix of 2000 windows. The block lengths of the manuscript (up to
  `N = 10^12`) are not generated: at `L = 50000` this would need `5 x 10^16` RK4 steps. Nothing in
  this folder certifies the populations of a block of that length.

## Sensitivity to the window length (`sensitivity_window_length.csv`)

All rows use the same trajectory and differ only in `L` (and in the number of windows). Every
row is reproduced by `psb_schedule.py --windows <N> --steps <L>`. Short windows put (almost)
every window into sector 0, because the phase accumulated over a short window is small.

| L | tau | windows | N_0 ... N_7 | chi-square (7 dof) | p (iid assumption) |
|---|---|---|---|---|---|
| 100 | 0.1 | 400 | 400, 0, 0, 0, 0, 0, 0, 0 | 2800 | 0 |
| 500 | 0.5 | 400 | 400, 0, 0, 0, 0, 0, 0, 0 | 2800 | 0 |
| 1000 | 1 | 400 | 400, 0, 0, 0, 0, 0, 0, 0 | 2800 | 0 |
| 2000 | 2 | 400 | 360, 12, 0, 2, 21, 0, 3, 2 | 2204 | 0 |
| 5000 | 5 | 400 | 164, 76, 56, 13, 15, 14, 18, 44 | 373 | 1e-76 |
| 10000 | 10 | 1500 | 202, 181, 216, 133, 150, 188, 227, 203 | 38.6 | 2e-6 |
| 20000 | 20 | 800 | 87, 93, 93, 126, 130, 96, 97, 78 | 23.5 | 1e-3 |
| **50000 (reference)** | 50 | 2000 | 227, 249, 243, 248, 223, 257, 289, 264 | 12.3 | 0.09 |
| 100000 | 100 | 400 | 38, 57, 44, 33, 50, 58, 65, 55 | 16.6 | 0.02 |

The reference value `L = 50000` is a declared choice, not an optimized one. The populations
do not approach equality monotonically with `L`, and no tested value gives provably equal
populations. The p-values assume independent labels, which is not the case (see above); they
are descriptive only.

## Reproducibility and caveats

* The flow is extremely sensitive to initial data (largest Lyapunov exponent about 47 per unit
  time; two exponents are clearly positive, about 47.5 and 4.9, estimated with a QR
  (Benettin) scheme on `t` in `[2, 60]`). An adaptive integrator with tolerances `1e-10` and
  `1e-12` already differs by 0.4 at `t = 1` and by 4.9 at `t = 2`. The schedule is therefore
  **defined by the map `F` above** (bit-exact) and is not reproducible with another integrator
  or with a different evaluation order.
* The qubit stage uses `math.cos`, `math.sin`, `math.atan2`, `math.sqrt`. A last-digit
  difference of the platform library could change a label only if `gamma_k` is within about
  `1e-12` of a sector boundary. `crosscheck_qubit.py` recomputes `gamma_k` with a matrix
  exponential (`scipy.linalg.expm`) and agrees to `3e-13` rad over 60 windows with
  `L = 8000`; all labels agree.
* The phase `gamma_k` is a classical number computed by the public controller. The transmitted
  photon does not acquire it as a geometric phase; it is imposed with a conventional phase
  modulator.
* Chaos is not a source of secrecy or randomness here. The schedule is public.
* The previous exploratory scripts of this repository (before the release) built sector error
  profiles by a hand-shaped nonlinear map of `M = 8` trajectory samples and did not apply `Q_M`
  to windowed phases; their results are superseded.
