# Validation results

These are the adopted A-9 reviewer-response records. The contest excludes both physical-screen failures and interval failures. `salt_intervals.json` records the local conditional 95% intervals, complete candidate coefficients and their freshwater-pair, Gamma-mode and calibration-state binding. Every active term must exclude zero; unavailable or rank-deficient intervals reject the candidate. The reproduction command re-applies admission to its current pair and data. `excluded_by_interval` in the contest CSV distinguishes this condition from the physical screens.

Shape 5 denotes 3Z (lambda = c1 + c2 T + c3/T, zeta = 0), and is available for every gas. Shape 4 is omitted for the three heavy gases. The base model's printed salt form is not a candidate. All screens precede selection: take the best held-out score among admitted shapes, then the lowest calibration AAD within 0.5 percentage points. Exact ties follow parameter count and registered rung order. Freshwater fits must settle before their Gamma mode can be adopted. The source-group encounter order before the seeded fold shuffle is recorded in `data/freshwater_series_order.csv`.

The results of the paper's validation runs for the published coefficients: each needs many refits, so they are
shipped here as plain tables and the reproduce route (`python run.py reproduce`) reads them instead of refitting.
The tables step checks them before it writes the paper's tables: the fold and series sizes and the same-lab flags
against the shipped data, the adopted scores against the scores it computes itself, the medians and the pooled
held-out scores against the folds, and the shape-selection rule against the adopted shape. A file that does not
belong to the shipped data and coefficients stops the run.

Every file of this folder is recomputed by the validation route (`run.py validate`), which writes its own copy to
`output/` and compares it with these. The route refits each gas many times, so it takes far longer than the
reproduce route; the files here are the record of the paper's validation runs. Values are at full precision. `Gamma_mode` is `zero` (Gamma fixed at zero) or `fitted`; `shape` is
the salt-term shape (1-5, paper Section 3.4); a measurement series is named as in the `series` column of `data/`.

## five_fold_folds.csv
The five-fold cross-validation of the fresh-water fit (paper Section 3.2, SI gas parts): for each gas, Gamma mode
and fold, the number of measurement series held out, their calibration data points, the held-out AAD (%) of the
fit made without them, and the series held out (separated by `;`). Both Gamma modes are given; the paper's
Gamma-mode test compares them.

## five_fold_summary.csv
Per gas and Gamma mode: folds, measurement series, the seed of the split, the median held-out AAD (%) over the
folds, the AAD (%) of the fit to all calibration data points, and whether the mode is the adopted one.

## salt_leave_one_series_out.csv
For each gas and salt shape, every NaCl measurement series left out in turn: whether it shares a source with the
fresh-water calibration data (`same_lab_overlap`), its calibration data points and the held-out AAD (%) of the salt
fit made without it.

## salt_shape_contest.csv
Per gas and salt shape: the calibration AAD (%) of the shape, its held-out score (%) (the pooled held-out AAD over
the series scored, see the next file), the number of series and of series with same-lab overlap, the data points
scored, whether the extrapolation guard or the conditional interval check excludes the shape, and whether it is the adopted shape.

## salt_shape_selection.csv
Per gas: the adopted shape, which series the held-out score is taken over (`all measurement series`, or
`measurement series with no same-lab overlap` when there are such series), the best held-out score among the shapes
both the guard and interval check admit (%), the selection band (percentage points), the cutoff = best + band (%), and the shapes inside the
band; the adopted shape is the one inside the band with the lowest calibration AAD.

## salt_guard_breach.csv
The one extrapolation-guard breach the paper reports: the gas and shape, the guard (`ln gamma rises with
temperature`: the salt term must not grow with temperature above the data), the state where it breaks (T, the next
temperature step, P, NaCl molality) and the rise of ln gamma over that step.

## gamma_mode_brine_check.csv
The n-C4H10 check of the Gamma mode on salt water: the brine held-out score (%) and the brine calibration AAD (%) of
the adopted salt shape with each Gamma mode, and which mode is adopted.

## failed_salt_candidates.csv

`failed_salt_candidates.csv` preserves the non-numerical failure outcome printed
in Table S13.3: propane shape 5 failed closed during the held-out calculation
(row `c2c4_points_sds24_salts:32`, A-9 propane tournament). It is emitted alongside
the numerical candidate scores. No failed score is imputed or refitted.
