MATCHED-POOLED-STATISTICS SENSITIVITY (Supplementary Note, Table S10, Fig. S9)
=============================================================================

Reference-model arithmetic only. No laboratory data, no physical certificate.
Uses the unmodified Phase 8 engine (phase8_benchmark.py, phase6_finite_key.py,
verify_certificates.py, inputs/) of the DQKD Phases 1-9 package.

What is computed
  Primary profile e_m^prim(L) = clip(e0_m + kappa_m L, 0, 1/2)   (profile "local" of the engine)
  Pooled mean e_bar(L) = (1/8) sum_m e_m^prim(L)
  Families (every one has the SAME mean e_bar(L) at every distance, equal yields, equal populations):
    s000, s025, s050, s075, s100 :  e_m = e_bar + s (e_m^prim - e_bar),  s = 0, 1/4, 1/2, 3/4, 1
    grp2, grp4                   :  the 2 (4) cleanest primary sectors share their mean flip,
                                    the remaining 6 (4) share theirs
  Retention rule for B, D: nominal e_m <= 0.08 (as in the engine). N = 10^12.

Commands (Python 3.13/3.14, numpy, scipy; run inside this folder)
  python matched_sweep.py s000 SP full        # repeat for every family and for SP, WCP
  python summarize.py                         # reaches table + check that A is identical across families
  python mk_verify.py                         # builds verify_matched.py from verify_phase8.py
  python verify_matched.py                    # independent standard-library re-derivation of all integer keys
  python mkfig_matched.py                     # Fig. S9

Regression: family s100 reproduces the primary-profile reaches 39/149/54/147 km (SP) and
20/80/23/81 km (WCP) and, at 50 km, the integer keys 0 / 8,008,873,231 / 503,853,787 / 8,161,692,746 (SP)
and 0 / 974,911,778 / 0 / 1,049,429,378 (WCP).

Results (largest sampled positive-key distance, km, A/B/C/D)
  family   SP               WCP
  s000     39/26/39/26      20/20/20/20
  s025     39/37/40/37      20/24/20/24
  s050     39/69/41/69      20/32/21/32
  s075     39/129/44/129    20/51/21/52
  s100     39/149/54/147    20/80/23/81
  grp2     39/142/42/142    20/76/21/76
  grp4     39/152/45/152    20/80/22/80

Verifier output (verify_matched.py): 8,706 exact residual certificates PASS; 7,392 exact budget records
and all Renyi orders PASS; A identical across all 7 families at 159 (source, distance) points PASS;
2,292 summary integer keys equal the reconstructed budgets PASS.

Scope: synthetic profiles; equal sector yields; fixed retention threshold 0.08 (not optimized per
profile); sampled boundaries, not continuous maxima; s > 1 not used (flips bounded by 1/2).
Earlier two-class and single-noisy-sector shapes were discarded: bounded flips forbid matching the
variance without clamping the clean sectors to zero error.
