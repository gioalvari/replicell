# Workbench v0.9 · robustness reference values (synthetic demo)

All values below come from the **fully synthetic** demo in
`workbench/public/demo/` (see `docs/workbench-demo.md`). They are not evidence
about any real biology. The demo files were not changed.

## How the reference was computed

The independent functions in `stats/tests/test_workbench_robustness.R` (they do not
call the engine), run with R 4.5.3 and edgeR 4.10.7:

- Score per retained donor set: TMM factors from
  `normLibSizes(DGEList(counts[rowSums>0, retained]), "TMM")`, applied to all
  genes; `cpm(log = TRUE, prior.count = 2)`; score = mean(up) − mean(down),
  minus the mean of the background genes in the expression bin of each signature gene.
  For leave-one-out (LOO) the TMM factors and scores are **recomputed on the 23
  retained libraries**, 24 times.
- OLS coefficient for `case` (1 = case, 0 = control). HC2 variance from direct
  matrix algebra, `(XᵀX)⁻¹ Xᵀ diag(e²/(1−h)) X (XᵀX)⁻¹`. Two-sided t interval
  with Satterthwaite df, `tr(B)²/tr(B²)` where the variance is `yᵀBy`.
- Fit guard: rank-full design, ≥ 3 donors per arm, residual df ≥ 3.
- Planning (design only): s = sqrt([(XᵀX)⁻¹]case,case) on the full design,
  checked against QR (`chol2inv(qr.R)`) and SVD (differences < 1e-15).
  Power = `pt(-q, df, ncp=d/s) + pt(q, df, ncp=d/s, lower.tail=FALSE)` with
  q = `qt(0.975, df)`; MDE80 is the positive root of power = 0.8
  (`uniroot`, tol 1e-14). d is in residual-SD units.

## Demo (k = 1, adjustment `age`), n = 24, residual df = 21, Satterthwaite df = 14.649

| Quantity | Value |
|---|---|
| primary estimate | 0.3076629736948116 |
| primary ci_low / ci_high | −0.028991819354144022 / 0.64431776674376717 |
| primary se (HC2) | 0.15761727117510407 |
| `unadjusted` (index 0) estimate | 0.26214225457913753 |
| `unadjusted` ci_low / ci_high | −0.060008612631488711 / 0.58429312178976378 |
| LOO status / total / valid / flips | complete / 24 / 24 / 0 |
| LOO min / max (extrema, not an interval) | 0.2287451625221269 / 0.38342359241571894 |
| s | 0.42477412565477141 |
| mde80 | 1.2755974194065047 |
| power at d = 0.2 / 0.5 / 0.8 | 0.072535792689138678 / 0.19628710221495638 / 0.42080778353087911 |

With k = 1 there are no `omit` variants. Primary values match
`docs/workbench-demo.md`.

## Synthetic two-adjustment case (k = 2)

Same counts and signature; donors table gains a second numeric column
`z2`, computed for the i-th donor row (1-based, file order) as
`((7·i) mod 11) − 5`. Adjustments in input order: `age`, `z2`. Residual df 20, Satterthwaite df 14.120.

| Variant | estimate | ci_low | ci_high |
|---|---|---|---|
| primary (age + z2) | 0.30644827215337617 | −0.026399234001700023 | 0.6392957783084523 |
| `unadjusted` 0 | 0.26214225457913753 | −0.060008612631488711 | 0.58429312178976378 |
| `omit` 1 (drops `age`) | 0.2591428142832235 | −0.066992793423346131 | 0.58527842198979307 |
| `omit` 2 (drops `z2`) | 0.3076629736948116 | −0.028991819354144022 | 0.64431776674376717 |

`omit` 2 equals the k = 1 demo primary, which confirms the omission order.

| Quantity | Value |
|---|---|
| LOO status / total / valid / flips | complete / 24 / 24 / 0 |
| LOO min / max | 0.23286743975291746 / 0.38026934095955667 |
| s | 0.42479398943329194 |
| mde80 | 1.2791810992657979 |
| power at d = 0.2 / 0.5 / 0.8 | 0.072420416805083043 / 0.19551146447264944 / 0.41897575232830686 |

## Group-only case (k = 0), for reference

Primary estimate 0.26214225457913753 (no variants); LOO 24/24, 0 flips,
min 0.19687906713626802, max 0.32327730382131897; Satterthwaite df 21.347, mde80
1.2027237230901717, powers 0.07529197668216514 / 0.2145045372744786 /
0.46213655584326951.

Planning values describe the fixed design under homoskedastic Gaussian errors;
they are not a guarantee for robust inference and are not post hoc power.
Tests: `tests/test_workbench_robustness_integration.py` (tolerance 1e-6).
