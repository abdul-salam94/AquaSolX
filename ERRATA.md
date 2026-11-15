# Errata

Corrections and reproducibility notes relative to the paper and earlier states of this repository. Each correction
gets a dated, numbered entry that says what was wrong, what fixed it, and which numbers in the paper changed, or that
none did. Entries are never renumbered or removed.

1. **2026-11-15 — reviewer-response update (0.2.0).** Adopt the final article's A-9 freshwater and salt coefficients, cross-validation scores and salt contests. Replace the fixed five freshwater steps with the settle-until-pass loop and refuse an unsettled mode. Replace the printed base-model salt candidate with shape 5 (3Z), and require every active term's local conditional interval to exclude zero. These changes update Tables 3 and 5 and the dependent results to the R1 article; the experimental measurements are unchanged. Add the article-only mixture calculation, its documented inputs, Figure 9 and Table 8. Regenerate Figure 4 in its approved four-panel layout and align the other figures' phase titles and source labels with R1. Add shared numerical result tests and extend the single reproduction command to include mixture artifacts. No optimizer was run for this update; the stored coefficients were checked against the adopted A-9 article records.
