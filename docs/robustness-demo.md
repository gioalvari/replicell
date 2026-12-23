# Workbench v0.3 · robustness reference values (synthetic demo)

All values below come from the **fully synthetic** demo in
`workbench/public/demo/` (see `docs/workbench-demo.md`). They are not evidence
about any real biology. The demo files were not changed.

## How the reference was computed

A throwaway script, independent of `stats/` and the workbench engine, run with
`../replicell-r/env/bin/Rscript --vanilla` (R 4.5.3, edgeR 4.10.7):

- Score per retained donor set: TMM factors from
  `normLibSizes(DGEList(counts[rowSums>0, retained]), "TMM")`, applied to all
  genes; `cpm(log = TRUE, prior.count = 2)`; score = mean(up) − mean(down).
  For leave-one-out (LOO) the TMM factors and scores are **recomputed on the 23
  retained libraries**, 24 times.
- OLS coefficient for `case` (1 = case, 0 = control). HC3 variance from direct
  matrix algebra, `(XᵀX)⁻¹ Xᵀ diag(e²/(1−h)²) X (XᵀX)⁻¹`. Two-sided t interval
  with df = n − p.
- Fit guard: rank-full design, ≥ 3 donors per arm, residual df ≥ 3.
- Planning (design only): s = sqrt([(XᵀX)⁻¹]case,case) on the full design,
  checked against QR (`chol2inv(qr.R)`) and SVD (differences < 1e-15).
  Power = `pt(-q, df, ncp=d/s) + pt(q, df, ncp=d/s, lower.tail=FALSE)` with
  q = `qt(0.975, df)`; MDE80 is the positive root of power = 0.8
  (`uniroot`, tol 1e-14). d is in residual-SD units.

## Demo (k = 1, adjustment `age`), n = 24, df = 21

| Quantity | Value |
|---|---|
| primary estimate | 0.32114254388546926 |
| primary ci_low / ci_high | −0.034191966509487359 / 0.67647705428042593 |
| primary se (HC3) | 0.17086562069963848 |
| `unadjusted` (index 0) estimate | 0.27302281470377926 |
| `unadjusted` ci_low / ci_high | −0.06967364264118403 / 0.61571927204874255 |
| LOO status / total / valid / flips | complete / 24 / 24 / 0 |
| LOO min / max (extrema, not an interval) | 0.2396563538073071 / 0.39014506613018074 |
| s | 0.42477412565477141 |
| mde80 | 1.2480589599341585 |
| power at d = 0.2 / 0.5 / 0.8 | 0.073469050147513038 / 0.20254129521027342 / 0.43541498771546217 |

With k = 1 there are no `omit` variants. Primary values match
`docs/workbench-demo.md`.

## Synthetic two-adjustment case (k = 2)

Same counts and signature; donors table gains a second numeric column
`z2`, computed for the i-th donor row (1-based, file order) as
`((7·i) mod 11) − 5`. Adjustments in input order: `age`, `z2`. df = 20.

| Variant | estimate | ci_low | ci_high |
|---|---|---|---|
| primary (age + z2) | 0.32008975087523611 | −0.049463504012651538 | 0.68964300576312376 |
| `unadjusted` 0 | 0.27302281470377926 | −0.06967364264118403 | 0.61571927204874255 |
| `omit` 1 (drops `age`) | 0.27047684956211576 | −0.090520959560171033 | 0.63147465868440256 |
| `omit` 2 (drops `z2`) | 0.32114254388546926 | −0.034191966509487359 | 0.67647705428042593 |

`omit` 2 equals the k = 1 demo primary, which confirms the omission order.

| Quantity | Value |
|---|---|
| LOO status / total / valid / flips | complete / 24 / 24 / 0 |
| LOO min / max | 0.24119377117129154 / 0.38829349960500759 |
| s | 0.42479398943329194 |
| mde80 | 1.2512165574801692 |
| power at d = 0.2 / 0.5 / 0.8 | 0.073357352369448625 / 0.201795201114494 / 0.43368943526880543 |

## Group-only case (k = 0), for reference

Primary estimate 0.27302281470377926 (no variants); LOO 24/24, 0 flips,
min 0.20586207745961854, max 0.32708189830951173; df 22, mde80
1.2009892804288009, powers 0.075361239605038488 / 0.21496627993838224 /
0.46317435057128686.

Planning values describe the fixed design under homoskedastic Gaussian errors;
they are not a guarantee for HC3 inference and are not post hoc power.
Tests: `tests/test_workbench_robustness_integration.py` (tolerance 1e-6).
