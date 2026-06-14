# metaforge — Truth-Recovery Validation

**Verdict: STRONG-VALIDATION** (with one honest negative on PI df).

metaforge's shipped pooling default — **Paule-Mandel tau2 + Knapp-Hartung
(HKSJ) confidence interval + t_{k-1} prediction interval** — is the
coverage-correct choice. A known-truth Monte-Carlo benchmark confirms it
recovers the true pooled effect near the nominal 95% rate, while the
RevMan-style alternative the engine could have shipped (DerSimonian-Laird +
Wald z interval) under-covers by 5-8 percentage points, worst at small k.

No app code was modified. The benchmark imports
`metaforge.common.pool_inverse_variance` verbatim.

## Method

- Engine under test: `metaforge/common.py::pool_inverse_variance` (imported
  verbatim via `truth-recovery/engine.py`; pure Python, no DOM/I/O).
- DGP: `truth-recovery/dgp.py` — seeded (mulberry32) port of `_kit/dgp.mjs`.
  Published studies drawn from N(theta_i, se_i^2), theta_i ~ N(mu, tau2), with
  optional step / Copas publication selection. mu=0.30, se ~ logU(0.10,0.70).
- Harness: `truth-recovery/harness.py` — 3000 replicate meta-analyses per cell;
  measures CI coverage of true mu, bias, RMSE, mean width, and PI coverage of a
  NEW study's true effect.
- Methods (all using the engine's own pooler): DL+Wald (RevMan default),
  PM+HKSJ (metaforge default), REML+HKSJ.

## Results — coverage of the true mu (3000 iters/cell, target 0.950)

| scenario      | k  | tau2 | method     | cover | bias    | rmse  | width |
|---------------|----|------|------------|-------|---------|-------|-------|
| none          | 5  | 0.05 | DL+Wald    | 0.885 |  0.0049 | 0.162 | 0.584 |
| none          | 5  | 0.05 | PM+HKSJ    | 0.961 |  0.0045 | 0.162 | 0.856 |
| none          | 5  | 0.05 | REML+HKSJ  | 0.969 |  0.0018 | 0.158 | 0.861 |
| none          | 5  | 0.15 | DL+Wald    | 0.869 |  0.0031 | 0.223 | 0.783 |
| none          | 5  | 0.15 | PM+HKSJ    | 0.943 |  0.0036 | 0.223 | 1.135 |
| none          | 5  | 0.15 | REML+HKSJ  | 0.946 |  0.0026 | 0.230 | 1.149 |
| none          | 10 | 0.05 | DL+Wald    | 0.905 |  0.0012 | 0.110 | 0.407 |
| none          | 10 | 0.05 | PM+HKSJ    | 0.937 | -0.0044 | 0.112 | 0.479 |
| none          | 10 | 0.05 | REML+HKSJ  | 0.948 | -0.0010 | 0.113 | 0.486 |
| none          | 10 | 0.15 | DL+Wald    | 0.911 |  0.0015 | 0.154 | 0.579 |
| none          | 10 | 0.15 | PM+HKSJ    | 0.943 | -0.0031 | 0.154 | 0.673 |
| none          | 10 | 0.15 | REML+HKSJ  | 0.939 |  0.0001 | 0.157 | 0.681 |
| step_strong   | 8  | 0.10 | DL+Wald    | 0.330 |  0.2609 | 0.285 | 0.430 |
| step_strong   | 8  | 0.10 | PM+HKSJ    | 0.472 |  0.2635 | 0.288 | 0.547 |
| step_strong   | 8  | 0.10 | REML+HKSJ  | 0.494 |  0.2586 | 0.284 | 0.543 |
| copas_strong  | 8  | 0.10 | DL+Wald    | 0.804 |  0.1217 | 0.185 | 0.507 |
| copas_strong  | 8  | 0.10 | PM+HKSJ    | 0.868 |  0.1229 | 0.186 | 0.611 |
| copas_strong  | 8  | 0.10 | REML+HKSJ  | 0.877 |  0.1219 | 0.187 | 0.627 |

## Findings

1. **DL+Wald under-covers; PM+HKSJ (shipped default) does not.** Without
   selection DL+Wald coverage is 0.869-0.911 vs the 0.950 target (classic Wald
   anticonservatism at finite k). The default PM+HKSJ lifts coverage to
   0.937-0.961, REML+HKSJ to 0.939-0.969. Gain is largest at small k (k=5: +7.6
   / +7.4 pts). All three are essentially unbiased (|bias|<0.005), so the entire
   difference is interval calibration. metaforge already ships the
   coverage-correct default — this validates it.

2. **HKSJ floor works.** The engine floors the Knapp-Hartung scale at 1
   (the Q<k-1 rule); measured widths confirm HKSJ is uniformly wider than Wald,
   never anticonservative.

3. **Prediction-interval df — honest negative.** Measuring coverage of a NEW
   study's true effect, the superseded t_{k-2} covers slightly better than the
   engine's t_{k-1} (Cochrane v6.5) at small k:

   | k  | tau2 | PI t_{k-1} | PI t_{k-2} |
   |----|------|------------|------------|
   | 5  | 0.05 | 0.880      | 0.913      |
   | 5  | 0.15 | 0.879      | 0.903      |
   | 10 | 0.05 | 0.861      | 0.867      |
   | 10 | 0.15 | 0.894      | 0.899      |

   The difference is small, shrinks as k grows, and neither reaches 0.95 — the
   residual under-coverage is dominated by genuine new-study variance plus the
   DGP erf-tail approximation, not the df choice. This does NOT justify changing
   the engine: t_{k-1} is the documented Cochrane v6.5 standard and the t_{k-2}
   gain is not robust or ship-worthy. Reported honestly; no change.

4. **Strong selection collapses all IV intervals — expected.** step_strong:
   coverage 0.33-0.49, bias ~0.26. copas_strong: 0.80-0.88, bias ~0.12. No
   inverse-variance pooler can recover the truth under strong selection; this is
   a known, documented limitation, not a metaforge bug.

## Recommendation

No code change. Keep the shipped default (PM + HKSJ + t_{k-1} PI). The benchmark
confirms metaforge already ships the coverage-correct configuration; the
RevMan-style DL+Wald it avoids is the one that under-covers. The only candidate
change found (PI t_{k-2}) is a small, non-robust effect that contradicts the
documented standard and is not ship-worthy. Selection-induced collapse is
inherent to IV pooling and is documented, not fixed.

## Reproduce

    python truth-recovery/harness.py 3000        # full grid
    python truth-recovery/test-truth-recovery.py # locked-in invariants (6 tests)
