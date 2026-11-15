# Published coefficients and limits

Reviewer-response release 0.2.0 uses the adopted A-9 records of the R1 article. In Table 3, H2S now uses the settled round-3 fitted-Gamma pair. Salt winners follow shapes 1, 2, 3, 4 and 5 (3Z); shape 5 is lambda = c1 + c2 T + c3/T and zeta = 0. The base model's printed salt form has been removed from the contest. All coefficient CSV values retain full precision; the article prints rounded values.

The coefficients of the paper, read by the engine (`aquasolx/parameters.py`), and the few shipped tables the
reproduce route reads besides the data (the k_ij band width, cited literature values, the validation results).
Values are at full precision. No route writes to this folder; a refit writes the same files to `output/`, and the engine can be pointed at that
folder with `coefficients_dir`.

## freshwater_coefficients.csv
Per gas: the Henry-constant constants `eta` (dimensionless), `tau` (cm3/g), `beta` (cm3 K^0.5/g) and `Gamma`
(cm3/(g bar)), the Peng-Robinson interaction parameter `kij`, and `Gamma_mode` (`zero`: Gamma fixed at zero;
`fitted`: Gamma fitted).

## salt_coefficients.csv
Per gas: the salt-term shape (1-5, paper Section 3.3) and the ten coefficients c1..c10 of `lambda` and of `zeta`
in Par(T, P) (T in K, P in bar). A coefficient the shape does not use is 0.

## critical_properties.csv
Critical temperature (K), critical pressure (Pa) and acentric factor of water and the eight gases.

## limits.csv
Per gas: the fitted temperature, pressure and NaCl-molality range (the union of the fresh-water and brine
calibration data), which the engine enforces, and the temperature tiers: above `core_T_max_K` and up to
`validation_T_max_K` a warning says the accuracy is reduced; above `excluded_above_K` the state is refused.

## limits_by_leg.csv
For information only (the engine does not read it): the number of calibration data points and their temperature,
pressure and NaCl-molality ranges for each part of the fit: fresh-water solubility, brine solubility and the water
content of the gas phase.

## kij_sweep_width.csv
Per gas: the relative half-width w of the band over which the paper moves `kij` to show how little the fresh-water
AAD depends on it (Section 4.5 and the note under SI Table S6.1), and the number of grid points. The band is
kij (1 - w) to kij (1 + w) around the `kij` of `freshwater_coefficients.csv`; w is the relative width of an earlier
sensitivity test of the same model. Read by the tables step (`pipeline/06_tables_and_figures.py`).

## literature_values.csv
Values printed in cited papers that the Supporting Information computes from, as printed, each with its source and
page: the two Sechenov constants of ethane in NaCl at 273.15 K of the IUPAC Solubility Data Series ethane volume (SI
Table S15.2), and Table 6 and a reading of the curve of Fig. 2a of Ziabakhsh-Ganji and Kooi (2012) (SI Note S2).
Columns `item`, `gas`, `T_K`, `P_bar` (the pressure as the source prints it, in bar), `m_NaCl_mol_per_kg`, `value`,
`unit`, `source`, `page`. Read by the tables step.

## validation/
The results of the validation route for these coefficients (five-fold cross-validation of the fresh-water fit,
leave-one-measurement-series-out scores and selection of the salt shape, the extrapolation guard, the n-C4H10 Gamma
check). See `validation/README.md`.

## article_cpa_ranges.json
Table 7's printed literature ranges, literature errors and scoring basis, from the
revised article and its CPA comparison instrument. Bounds use tolerances of
0.06 K, 0.011 MPa and 0.006 mol/kg (0.6 K, 0.06 MPa and 0.006 mol/kg for the
integer-rounded Moortgat ethane/propane ranges). The pipeline scores the shipped
calibration data and protected NaCl validation data in each box. Mole-fraction
errors use the salt-free basis m/(m + 55.508); molality errors use m directly.
The published error belongs to its cited paper's data, not a common-data ranking.

## article_table_layouts.json
The complete printed layouts of Tables 1–8 and the 43 revised SI tables. Static
cells contain labels, cited literature values, measurement metadata and printed
formatting. Calculated cells reference regenerated CSV rows and columns, with
the paper's precision and units. These references contain no stored model
answers. `pipeline/10_printed_tables.py` resolves them into numbered Markdown
tables and CSVs; a missing or ambiguous reference fails the run.

Table S18 intervals are recalculated at the adopted coefficients, without an
optimizer, using the manuscript's central finite differences and conditional
linearised least-squares covariance. Henry coefficients condition on k_ij;
k_ij conditions on the Henry coefficients; salt coefficients condition on the
freshwater pair. These are parameter intervals, not prediction intervals.
