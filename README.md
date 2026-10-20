# AquaSolX

[![tests](https://github.com/abdul-salam94/AquaSolX/actions/workflows/tests.yml/badge.svg)](https://github.com/abdul-salam94/AquaSolX/actions/workflows/tests.yml) [![Python 3.14](https://img.shields.io/badge/python-3.14-blue)](https://www.python.org/) [![Licence: code MIT, data CC-BY-4.0](https://img.shields.io/badge/licence-code%20MIT%20%7C%20data%20CC--BY--4.0-green)](LICENSE) [![Data: AquaSolDB v2.1](https://img.shields.io/badge/data-AquaSolDB%20v2.1-orange)](https://doi.org/10.5281/zenodo.23470595)

AquaSolX is the code and data for the paper "Solubility of CO2, H2 and six other gases in water and NaCl brine: an
extended Peng–Robinson–Henry model" (Abd and Abushaikha, in preparation).
It gives the solubility of eight gases in fresh water and NaCl brine, and the water content of the gas phase.

AquaSolX computes; AquaSolDB holds the measurements.

## The model

The model is an extension to Ziabakhsh-Ganji and Kooi (2012). The gas-rich phase is described by the Peng-Robinson
equation of state, and the dissolved gas by a Henry constant. One structure serves eight gases: H2, CH4, CO2, N2, H2S,
C2H6, C3H8 and n-C4H10. Only the fitted coefficients change from gas to gas. A salt term extends the model from fresh
water to NaCl brine. Each solve gives both phases: the dissolved gas in the water and the water content of the gas.
Where the cubic equation of state has three roots, the dissolved gas uses the root of lower Gibbs energy and the water
content of the gas phase uses the largest root.

## Component properties

Table S1 of the paper's Supporting Information: critical constants and acentric factors of the Peng-Robinson
equation, by gas.

| Gas | $T_c$ (K) | $P_c$ (MPa) | $\omega$ | Source<sup>a</sup> |
|---|---:|---:|---:|---|
| H2 | 33.19 | 1.313 | -0.216 | Poling et al. (2001), Appendix A |
| CH4 | 190.56 | 4.599 | 0.01142 | Poling et al. (2001), Appendix A |
| CO2 | 304.13 | 7.377 | 0.22394 | Poling et al. (2001), Appendix A |
| N2 | 126.19 | 3.396 | 0.0372 | Poling et al. (2001), Appendix A |
| H2S | 373.4 | 8.963 | 0.1005 | Poling et al. (2001), Appendix A |
| C2H6 | 305.4 | 4.88 | 0.0998 | Søreide and Whitson (1992) |
| C3H8 | 369.8 | 4.25 | 0.1517 | Søreide and Whitson (1992) |
| n-C4H10 | 425.2 | 3.8 | 0.1931 | Søreide and Whitson (1992) |

<sup>a</sup> Values as printed by the source.

These are the critical temperature, critical pressure and acentric factor that set the Peng-Robinson constants $a$
and $b$ of each gas. Water, which stays in the mixing rule, uses $T_c$ = 647.096 K, $P_c$ = 22.064 MPa and $\omega$ = 0.3443. The engine reads all nine rows from
`published/critical_properties.csv` (pressure there in Pa).

## Model equations

The equations and symbols are those of Section 2 of the paper. Inside the Henry constant and the salt term, as in the
paper, $T$ is in K, $P$ in bar and the water density in g/cm³; the engine takes SI inputs and converts.

**Gas phase.** The gas-rich phase follows the Peng-Robinson equation of state:

$$P = \frac{RT}{v - b} - \frac{a}{v\,(v + b) + b\,(v - b)}$$

Pressure from temperature and molar volume $v$; $a$ and $b$ come from the component properties above, with the alpha
function of Peng and Robinson (1976).

$$a_{ij} = \sqrt{a_i\,a_j}\,\left(1 - k_{ij}\right)$$

The cross term between the gas and water carries the one fitted constant of the gas phase, $k_{ij}$.

**Henry constant.** The dissolved gas follows a Henry constant in the form of Akinfiev and Diamond (2003), as
restated by Ziabakhsh-Ganji and Kooi (2012):

$$\ln k_{H,g} = (1-\eta_g)\ln f_w^0 + \eta_g \ln\left(\frac{RT}{M_w}\rho_w^0\right) + 2\rho_w^0\,\Delta B_g$$

$k_{H,g}$ is the Henry constant of gas $g$ in bar, $f_w^0$ the fugacity of pure liquid water in bar, $\rho_w^0$ the
density of pure water (IAPWS-IF97) and $M_w$ the molar mass of water.

$$\Delta B_g = \tau_g + \Gamma_g P + \beta_g\sqrt{1000/T}$$

The gas-water interaction term: $\eta_g$, $\tau_g$, $\beta_g$ and $\Gamma_g$ are the four fitted Henry coefficients of
each gas.

**Phase equilibrium and water content.** The dissolved gas and the water content of the gas are solved together:

$$x_g = B_g\,(1-y_w), \qquad B_g = \frac{P\,\phi_g}{k_{H,g}\,\gamma_g}$$

Henry's law: $x_g$ is the mole fraction of gas in the liquid, $y_w$ the mole fraction of water in the gas, $\phi_g$ the
Peng-Robinson fugacity coefficient of the pure gas and $\gamma_g$ the activity coefficient of the dissolved gas (1 in
pure water).

$$y_w = \frac{a_w\,f_w^0(T,P)\,(1-x_g)}{\phi_w(T,P,\mathbf y)\,P}$$

The water content: equal fugacity of water in both phases, with $a_w$ the water activity (1 in pure water) and
$\phi_w$ the fugacity coefficient of water in the gas, which depends on $k_{ij}$.

$$y_{n+1} = \frac{A(y_n)\,(1-B_g)}{1 - A(y_n)\,B_g}, \qquad A(y_n) = \frac{a_w f_w^0}{\phi_w P}$$

One pass of the iteration that solves the two equations above together; $n$ counts the passes.

$$m_g = N_w\,\frac{x_g}{1-x_g}$$

The reported solubility is the molality of the dissolved gas, with $N_w$ = 55.508 mol of water in one kilogram.

**Salt term.** In NaCl brine the activity coefficient of the dissolved gas is

$$\ln\gamma_g = 2\,\lambda_g(T,P)\,m + \zeta_g(T,P)\,m^2$$

with $m$ the NaCl molality in mol per kilogram of water. Salt also lowers the water activity $a_w$, and through it
the water content of the gas.

$$\lambda_g(T,P) = c_1 + c_2\,T + \frac{c_3}{T} + c_4\,P + \frac{c_5}{P} + c_6\,\frac{P}{T} + c_7\,\frac{T}{P^2} + c_8\,\frac{P}{630-T} + c_9\,T\ln P + c_{10}\,\frac{P}{T^2}$$

Each salt term depends on temperature and pressure; $\zeta_g$ has the same form with its own $c_1$ to $c_{10}$.

The salt term of each gas takes one of five shapes:

- Shape 1: $\lambda_g = c_1$, with no $\zeta_g$ term.
- Shape 2: $\lambda_g = c_1$, with a constant $\zeta_g$ term.
- Shape 3: $\lambda_g = c_1 + c_2\,T + c_3/T$, with a constant $\zeta_g$ term.
- Shape 4: $\lambda_g = c_1 + c_2\,T + c_3/T + c_4\,P + c_6\,P/T$, with a constant $\zeta_g$ term.
- Shape 5: the terms of $\lambda_g$ and $\zeta_g$ that Ziabakhsh-Ganji and Kooi (2012) use for the gas, all fitted
  again (CH4, CO2, N2 and H2S only).

## Recommended coefficients

### Fresh water

Table 3 of the paper: fitted freshwater coefficients per gas. The coefficients $\eta_g$, $\tau_g$, $\beta_g$ and
$\Gamma_g$ belong to the Henry constant, and $k_{ij}$ to the Peng-Robinson equation of state. The calibration range of
each gas is in Table 2 below.

| Gas | $\eta_g$ (dimensionless) | $\tau_g$ (cm³ g⁻¹) | $\beta_g$ (cm³ K½ g⁻¹) | $\Gamma_g$ (cm³ g⁻¹ bar⁻¹) | $k_{ij}$ (dimensionless) |
|---|---:|---:|---:|---:|---:|
| H2 | 0.523910 | -2.776051 | 3.991324 | 0 | 0.551450 |
| CH4 | -0.015552 | -5.006208 | 6.616069 | 0 | 0.476154 |
| CO2 | -0.199736 | -5.871632 | 6.762119 | -0.000097 | 0.172452 |
| N2 | 0.080050 | -4.466901 | 6.258741 | 0 | 0.434624 |
| H2S | 0.275974 | -3.227914 | 3.621637 | 0 | 0.114265 |
| C2H6 | -0.619543 | -8.842218 | 10.397173 | 0 | 0.532078 |
| C3H8 | -1.115087 | -12.527576 | 13.923948 | 0 | 0.512822 |
| n-C4H10 | -1.084834 | -12.046099 | 13.615128 | 0.000272 | 0.458821 |

P enters in bar, as in Ziabakhsh-Ganji and Kooi (2012). $k_{ij}$ is fitted to the water content of the gas, and the
Henry coefficients to the dissolved gas. $\Gamma_g$ is fitted for CO2 and n-C4H10 and held at 0 for the other six
gases.

### NaCl brine

Table 5 of the paper: adopted NaCl coefficients of the salt term per gas. The shape numbers follow the five shapes
above. Each coefficient enters the salt term with $T$ in K, $P$ in bar and $m$ in mol per kilogram of water, so
$\lambda_g$ is in kg mol⁻¹ and $\zeta_g$ in kg² mol⁻². The unit column gives the unit of each coefficient. A dash marks
a coefficient fixed at zero, and every coefficient not shown is zero.

| Coefficient | Unit | H2 | CH4 | CO2 | N2 | H2S | C2H6 | C3H8 | n-C4H10 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Shape |  | 1 | 3 | 5 | 3 | 5 | 3 | 1 | 2 |
| $\lambda_g$ |  |  |  |  |  |  |  |  |  |
| $c_1$ | kg mol⁻¹ | 0.099055 | -0.350648 | -0.565041 | -2.495520 | -0.351650 | -2.168646 | 0.206337 | 0.308826 |
| $c_2$ | kg mol⁻¹ K⁻¹ | – | 0.000439 | 0.000924 | 0.003820 | 0.000632 | 0.003195 | – | – |
| $c_3$ | kg mol⁻¹ K | – | 108.557536 | 122.648893 | 447.732887 | 75.635468 | 424.425374 | – | – |
| $c_4$ | kg mol⁻¹ bar⁻¹ | – | – | – | – | -0.0000440 | – | – | – |
| $c_6$ | kg mol⁻¹ K bar⁻¹ | – | – | 0.010972 | – | – | – | – | – |
| $c_8$ | kg mol⁻¹ K bar⁻¹ | – | – | 0.006196 | – | – | – | – | – |
| $c_9$ | kg mol⁻¹ K⁻¹ | – | – | -0.00000793 | – | – | – | – | – |
| $c_{10}$ | kg mol⁻¹ K² bar⁻¹ | – | – | – | – | -10.889804 | – | – | – |
| $\zeta_g$ |  |  |  |  |  |  |  |  |  |
| $c_1$ | kg² mol⁻² | – | 0.0000694 | -0.002083 | -0.007310 | -0.007379 | -0.012188 | – | -0.045778 |
| $c_2$ | kg² mol⁻² K⁻¹ | – | – | -0.0000167 | – | – | – | – | – |
| $c_6$ | kg² mol⁻² K bar⁻¹ | – | – | -0.007550 | – | – | – | – | – |
| $c_8$ | kg² mol⁻² K bar⁻¹ | – | – | 0.000892 | – | – | – | – | – |

P enters in bar, as in Ziabakhsh-Ganji and Kooi (2012).

The tables above are rounded as the paper prints them. The full-precision values are in `published/`
(`freshwater_coefficients.csv`, `salt_coefficients.csv`), and they are the values the engine uses.

## Main results

The freshwater coefficients are fitted to 5184 data points from 252 sources. The NaCl terms are fitted to 3556 data
points from 73 sources. In fresh water, the average absolute relative deviation (AARD) of the model from the fitted
data runs from 3.56 % for N2 to 11.00 % for n-C4H10. In cross-validation, the median AARD of the five folds runs from
3.92 % for N2 to 9.70 % for n-C4H10. In NaCl brine, the cross-validation AARD runs from 6.24 % for H2S to 20.77 % for
CH4. The water content of the gas phase is fitted with an AARD from 3.99 % for H2 to 17.13 % for C2H6.

### Data and calibration ranges

Table 2 of the paper: experimental data per gas. Sources count the papers with calibration data points in each
medium; the Total line counts each paper once. Calibration data points are fitted; validation data points are not.
The excluded-data columns count data points outside the fitted temperature and pressure range; the number in brackets
counts those excluded for other reasons, given in note b. T, P and m are calibration ranges.

| Gas | Sources, fresh water | Sources, NaCl brine | Calibration data points, fresh water | Calibration data points, NaCl brine | Validation data points, fresh water | Validation data points, NaCl brine | Excluded data points, fresh water | Excluded data points, NaCl brine | T, fresh water (K) | P, fresh water (MPa) | T, NaCl brine (K) | P, NaCl brine (MPa) | m NaCl (mol/kg) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---|---|---|
| H2 | 25 | 6 | 328 | 122 | 289 | 45 | 48 | 0 | 273-471 | 0.102-81.2 | 274-423 | 0.102-45.8 | 0.19-5.35 |
| CH4 | 59 | 9 | 818 | 672 | 51 | 28 | 155 | 345 | 273-473 | 0.097-100 | 273-473 | 0.102-93.2 | 0.0516-6.22 |
| CO2 | 118 | 45 | 2185 | 1804 | 88 | 14 | 355 (61) | 290 (17) | 273-473 | 0.00821-100 | 273-473 | 0.00712-100 | 0.001-6.17 |
| N2 | 33 | 4 | 465 | 169 | 29 | 24 | 46 | 0 | 273-473 | 0.0459-81.2 | 283-398 | 0.103-61.6 | 0.156-6.26 |
| H2S | 14 | 9 | 610 | 465 | 39 | 0<sup>a</sup> | 83 | 123 | 273-473 | 0.0131-32.5 | 296-470 | 0.0246-32.3 | 0.501-6.02 |
| C2H6 | 18 | 3 | 228 | 176 | 21 | 28 | 6 | 0 | 273-473 | 0.101-100 | 273-348 | 0.102-0.14 | 0.251-6.28 |
| C3H8 | 15 | 2 | 321 | 114 | 84 | 0<sup>a</sup> | 0 | 0 | 273-428 | 0.0102-20.7 | 273-298 | 0.0096-0.101 | 0.252-5.315 |
| n-C4H10 | 16 | 2 | 229 | 34 | 35 | 0<sup>a</sup> | 36 | 0 | 273-444 | 0.0698-100 | 273-293 | 0.0527-0.104 | 0.621-4.22 |
| Total | 252 | 73 | 5184 | 3556 | 636 | 139 | 729 (61) | 758 (17) |  |  |  |  |  |

<sup>a</sup> No NaCl source of this gas has a stated reason to enter the validation set (Section 3.1 of the paper).

<sup>b</sup> Other reasons: a third component, a hydrate phase present or undersaturation (fresh water); no positive
dissolved-gas value (both media); temperature below the range of the water model (NaCl brine).

The model is meant for use inside these ranges.

### Fresh water: AARD in solubility (molality, %) of each model on the full data set

Table 4 of the paper: freshwater deviations of each model on the full data set of this work. This work is fitted to
these data. The published models were fitted to smaller data sets and are applied here as published. Each cell gives
the average absolute relative deviation (AARD) of the gas solubility, as molality, in percent over the calibration data
points of the gas (Table 2). Every published model is evaluated over the full data range, including conditions outside
the range that its authors state. A single-gas model is evaluated on its home gas only, and n/a marks a gas that a
model does not cover. In each row, the lowest deviation is in bold.

| Gas | This work | Ziabakhsh-Ganji and Kooi (2012) | Wang et al. (2026) | Burgoyne and Nielsen (2027) | Single-gas model on its home gas |
|---|---|---|---|---|---|
| H2 | 5.80 | n/a | 6.77 | 11.56 | Torín-Ollarves and Trusler (2021): **4.67**; Chabab et al. (2024): 10.66 |
| CH4 | 7.44 | 7.75 | 11.77 | 9.12 | Duan and Mao (2006): **6.98** |
| CO2 | 4.51 | 5.27 | 7.47 | 12.42 | Duan and Sun (2003): **4.48**; Yan et al. (2011): 14.66 |
| N2 | **3.56** | 3.97 | 6.22 | 8.14 | Mao and Duan (2006): 3.82 |
| H2S | 5.34 | 9.96 | 9.45 | 15.04 | Duan et al. (2007): **3.04** |
| C2H6 | **8.34** | n/a | 9.88 | 16.23 | n/a |
| C3H8 | **5.19** | n/a | 6.35 | 12.66 | n/a |
| n-C4H10 | **11.00** | n/a | 14.45 | 34.49 | n/a |

The cross-validation AARD of this work, the median fold of a five-fold test (Section 4 of the paper): H2 7.27,
CH4 8.68, CO2 4.45, N2 3.92, H2S 6.34, C2H6 9.53, C3H8 4.95 and n-C4H10 9.70 %.

### NaCl brine: AARD in solubility (molality, %) of each model on the full data set

Table 6 of the paper: as Table 4, for the NaCl brine calibration data points.

| Gas | This work | Ziabakhsh-Ganji and Kooi (2012) | Wang et al. (2026) | Burgoyne and Nielsen (2027) | Single-gas model on its home gas |
|---|---|---|---|---|---|
| H2 | 7.81 | n/a | 9.68 | 9.67 | Torín-Ollarves and Trusler (2021): 11.83; Chabab et al. (2024): **7.68** |
| CH4 | **11.60** | 11.67 | 21.05 | 18.65 | Duan and Mao (2006): 12.75 |
| CO2 | **4.51** | 10.99 | 6.66 | 12.54 | Duan and Sun (2003): 5.42; Yan et al. (2011): 8.56 |
| N2 | **2.40** | 9.58 | 7.13 | 16.52 | Mao and Duan (2006): 3.46 |
| H2S | 7.42 | 15.79 | 9.76 | 48.48 | Duan et al. (2007): **6.62** |
| C2H6 | **2.75** | n/a | 6.78 | 15.56 | n/a |
| C3H8 | 9.99 | n/a | 14.04 | **9.73** | n/a |
| n-C4H10 | **6.79** | n/a | 18.75 | 32.48 | n/a |

The cross-validation AARD of this work leaves out one measurement series at a time and is taken over all left-out
data points together; for H2S it is taken only over the series that share no source with the freshwater fit
(Section 5 of the paper): H2 10.20, CH4 20.77, CO2 6.52, N2 8.96, H2S 6.24, C2H6 9.52, C3H8 19.99 and n-C4H10
12.55 %.

The fitted coefficients of every gas are in `published/` (paper Tables 3 and 5).

## Quick start

Install from a checkout (Python 3.10 or newer):

```bash
git clone https://github.com/abdul-salam94/AquaSolX.git
cd AquaSolX
pip install -e .
```

To install the exact library versions the published coefficients were refitted with, run
`pip install -r requirements-tested.txt` first (optional).

Compute H2 in fresh water and in 2 mol/kg NaCl brine at 323.15 K and 10 MPa. The engine takes SI units: T in K, P in
Pa, molality in mol per kg of water.

```python
import aquasolx

x_h2, m_h2 = aquasolx.solubility("H2", 323.15, 10e6)               # fresh water, 50 C, 10 MPa
x_br, m_br = aquasolx.solubility("H2", 323.15, 10e6, m_NaCl=2.0)   # 2 mol/kg NaCl brine
y_w = aquasolx.water_content("H2", 323.15, 10e6)                   # water mole fraction in the gas
print(f"H2 in water: x = {x_h2:.6e}, m = {m_h2:.6f} mol/kg")
print(f"H2 in brine: x = {x_br:.6e}, m = {m_br:.6f} mol/kg")
print(f"Water content of the gas: y_w = {y_w:.6e}")
```

Output:

```
H2 in water: x = 1.294094e-03, m = 0.071926 mol/kg
H2 in brine: x = 8.708315e-04, m = 0.048380 mol/kg
Water content of the gas: y_w = 1.414816e-03
```

`aquasolx.solve(...)` returns the full equilibrium result. Outside the fitted range of a gas the engine warns or
refuses. The published comparison models are called through `aquasolx.comparison.predict(model, gas, T_K, P_Pa,
m_NaCl)`.

Run the tests:

```bash
pip install -e ".[test]"
pytest
```

Other computers differ in the last digits.

GitHub runs the tests and the full reproduce on every change; refits are run by hand.

## Reproduce, refit and validate

One command runs the paper's procedure from the repository folder. The routes also draw figures, which needs
matplotlib (`pip install matplotlib`).

```bash
python run.py reproduce            # every computed number, table and figure, from the published coefficients
python run.py reproduce --quick    # the headline tables only (Tables 2 to 6 for this work), no figures
python run.py refit                # a fast direct refit, then every table and figure from it
python run.py reproduce --refit    # the paper's full procedure, then every table and figure from it
python run.py validate             # the paper's checks of the model choices
```

What each route does:

- `reproduce`: reads the data and the published coefficients, scores this work and the published models at every
  calibration data point, and writes every computed table and figure of the paper and its Supporting Information.
  No fit runs.
- `refit`: fits the fresh-water constants in the published Gamma mode (52 fixed starts) and the salt term in the
  published shape, compares the fitted coefficients with `published/`, and then writes every table and figure from
  the fitted ones. It makes no model choice.
- `reproduce --refit`: the paper's full procedure. It fits the fresh-water constants with Gamma fixed at zero and with
  Gamma fitted, picks the Gamma mode by the five-fold test, fits every salt shape and picks one by leaving one
  measurement series out at a time, compares the fitted coefficients with `published/`, and then writes every table
  and figure from the fitted ones.
- `validate`: the checks behind the model choices: the five-fold test of both Gamma modes, the salt-water check of
  the n-C4H10 Gamma mode and the salt-shape test. It writes its results in the format of `published/validation/` and
  prints how far they are from the shipped ones.

The salt fit starts from a set of starting points that includes the published salt coefficients, so a salt refit
polishes the published values. The test that the fit finds its values from scratch is the fresh-water fit, which
runs 52 fixed starts. Each fresh-water start stops after 400 evaluations of the model's error, the same on every
computer, so a slow computer gets the same result, only later. A start that stops there is recorded as not converged
and is never chosen. In the paper's fits this limit stops only one slow starting guess for CO2 (Gamma fixed at zero);
every other start finished within 335 evaluations.

Options: `--gas NAME` fits and validates one gas only (repeatable; routes that fit only; the tables and figures
always cover every gas). `--salt-starts N` sets the starts per salt fit of `refit` (default 10). `--coefficients DIR`
starts from another coefficient folder in the format of `published/`, for example one a refit wrote. `--out DIR`
sets the output folder (default `output/`). `--workers N` sets the number of worker processes; the results do not
depend on it. By default it uses the computer's cores minus four, at least 1 and at most 16; use `--workers` to
choose another number, and lower it if memory runs short. On Windows a `--workers` above 61, the most Python's
process pool takes there, is lowered to 61 with a note. `python run.py --help` lists all options.

Every route writes to the output folder only: tables in `tables/`, figures and their data in `figures/`, and, for
the routes that fit, the fitted coefficients in `coefficients/`, in the format of `published/`. No route writes to
`published/`.

Run times, measured on one machine (Windows 11, the tested library versions below):

| Command | Worker processes | Wall time |
|---|---:|---|
| `reproduce` | 16 | about 95 s |
| `reproduce --quick` | 16 | about 6 s |
| `refit` | 32 | about 40 min |
| `reproduce --refit` | 32 | about 2 h 15 min: the fresh-water fits 93 min, the five-fold Gamma-mode test 4 min, the salt-shape test 35 min, then the tables and figures |
| `validate` | 32 | about the same as `reproduce --refit`: it runs the same fits and tests, without the tables and figures (not timed for all eight gases) |
| `validate --gas n-C4H10` | 32 | about 3 min |

CO2 takes the longest in every route that fits. Other computers differ in the last digits.

### What a refit gives

With the tested library versions below, a refit lands on the published coefficients within one part in a million
(the fresh-water coefficients exactly), and every number of the paper rebuilt from the refit is within one part in a
million of the same number rebuilt from `published/`. A coefficient printed with six decimals can therefore still
differ in its last printed digit. With newer numpy or scipy versions, a few H2S salt coefficients that the data pin
down only loosely can move by up to about 1 part in 100,000, while the model's predictions stay within 2 parts in 10
million.

### Differences from the paper's own runs

- Each fresh-water start is limited by a count of evaluations of the model's error, not by clock time.
- When the salt-shape test scores the chosen shape a second time, it does not compare it with an earlier fit.
- The one exception in the choice of the C2H6 salt shape is a written rule in the code (`aquasolx/validation.py`).
- In Figure 5 and SI Figure S1 a few points sit at exactly the same pressure and molality; this code draws such tied
  points in a different order from the paper, so a few labels differ. No printed number depends on them.

## Repository layout

```
AquaSolX/
  README.md                  this file
  CITATION.cff               how to cite the paper
  LICENSE                    the terms of the code, the data and the published tables
  ERRATA.md                  dated corrections after release
  pyproject.toml             package definition
  run.py                     one command for the routes: reproduce, refit, validate
  aquasolx/                  the model, installable as a Python package
    water_properties.py        pure-water and brine properties
    equation_of_state.py       Peng-Robinson fugacity coefficients
    freshwater_model.py        Henry constant and the freshwater equilibrium
    salt_model.py              NaCl salt term, brine water activity, public calls
    parameters.py              coefficient and limits tables
    fitting.py                 the fresh-water and salt fits
    validation.py              the held-out tests and the choices they make
    scoring.py                 scores on the shipped data
    comparison/                the published comparison models, one file per model
    third_party/sw_refresh/    the Burgoyne and Nielsen (2027) engine, unchanged (see its NOTICE.md)
  pipeline/                  the numbered steps the routes run (01_load to 08_comparison_models), and the figures
  published/                 the paper's coefficients, the fitted range of each gas and the tables the reproduce
                             route reads, with a README
    validation/                the results of the paper's validation runs, with a README
  data/                      the measured data points the paper and its Supporting Information use, with a README
  tests/                     unit, data, route, figure and integration tests (pytest)
  output/                    written by the routes; not part of the repository
```

## Data

The `data/` folder holds every measured data point the paper and its Supporting Information use: the calibration
(fit) data points, the validation data points and the data points set aside before fitting, each marked in a `use`
column or, for the data points set aside for other reasons, in a file of their own. There are five plain CSV files:
gas solubility in fresh water, in NaCl brine and in brines of other chloride salts, the water content of the gas
phase, and the data points set aside for other reasons. Units are SI. The values come from AquaSolDB v2.1
(Abd and Abushaikha, 2026), https://doi.org/10.5281/zenodo.23470595; this repository is pinned to that version.
All versions of AquaSolDB: https://doi.org/10.5281/zenodo.22870466 (this link opens the newest release, which may
differ from v2.1). `data/README.md` describes each file and column and lists every source; cite the source
of a value when you use it.

## Published files

The `published/` folder holds the paper's coefficients at full precision (`freshwater_coefficients.csv`,
`salt_coefficients.csv`), the component properties, the fitted range of each gas (`limits.csv`), and the other tables
the reproduce route reads. Its `validation/` folder holds the results of the paper's validation runs, which take many
refits; the reproduce route reads them, and the validate route recomputes them. Each folder has a README that
describes its files.

## Comparison models

The paper compares the model with these published models. Each is our own implementation from the published paper,
except the Burgoyne and Nielsen (2027) engine, which is shipped unchanged, and the Yan et al. (2011) and Chabab et
al. (2024) interaction parameters, which run on that engine.

Solubility models:

- Duan Z, Sun R (2003). Chem. Geol. 193, 257-271. CO2.
- Duan Z, Mao S (2006). Geochim. Cosmochim. Acta 70, 3369-3386. CH4.
- Duan Z, Sun R, Liu R, Zhu C (2007). Energy Fuels 21, 2056-2065. H2S.
- Mao S, Duan Z (2006). Fluid Phase Equilib. 248, 103-114. N2.
- Torín-Ollarves GA, Trusler JPM (2021). Fluid Phase Equilib. 539, 113025. H2.
- Wang Z, Smith SAM, Stenby EH, Yan W (2026). Int. J. Greenh. Gas Control 156, 104784. Eight gases.
- Ziabakhsh-Ganji Z, Kooi H (2012). Int. J. Greenh. Gas Control 11, S21-S34. CO2, CH4, N2, H2S, as published.
- Burgoyne M, Nielsen MH (2027). Refreshed Søreide-Whitson framework for gas solubility in water and brine with
  extension to hydrogen. Fluid Phase Equilib. 612, 114824. DOI 10.1016/j.fluid.2026.114824. Eight gases. Their
  engine is shipped unchanged in `aquasolx/third_party/sw_refresh/`, with their citation file; source repository
  https://github.com/mwburgoyne/SW_Framework_Refresh.
- Yan W, Huang S, Stenby EH (2011). Int. J. Greenh. Gas Control 5, 1460-1477. CO2 interaction parameter, run in the
  Søreide-Whitson framework on the engine above.
- Chabab S et al. (2024). Int. J. Hydrogen Energy 50, 648-658. H2 interaction parameter, run in the Søreide-Whitson
  framework on the engine above.

Salting-out (Sechenov) coefficients, from the models above and from:

- Søreide I, Whitson CH (1992). Fluid Phase Equilib. 77, 217-240.
- Dubessy J, Tarantola A, Sterpenich J (2005). Oil Gas Sci. Technol. 60, 339-355.
- Akinfiev NN, Majer V, Shvarov YV (2016). Chem. Geol. 424, 1-11.
- Li J, Zhang Z, Luo X, Li X (2015). Appl. Geochem. 56, 23-36.

Henry constants:

- Fernández-Prini R, Alvarez JL, Harvey AH (2003). J. Phys. Chem. Ref. Data 32, 903-916.

## How to cite

If you use this code or data, please cite the paper:

> Abd A, Abushaikha A. Solubility of CO2, H2 and six other gases in water and NaCl brine: an extended
> Peng–Robinson–Henry model. In preparation.

If you use the Burgoyne and Nielsen (2027) engine, cite their paper as well. If you use a data value, cite its source
(listed in `data/README.md`). The citation details, with the authors' ORCIDs, are in [CITATION.cff](CITATION.cff).

## Licence

The terms are in [LICENSE](LICENSE):

- Our own code: MIT.
- The Burgoyne and Nielsen (2027) engine in `aquasolx/third_party/sw_refresh/` is not covered by the MIT licence. It
  keeps its authors' terms; see its `NOTICE.md`.
- The data compilation in `data/` and the tables in `published/`: CC-BY-4.0. The measured values, and the values
  taken from other papers, are the published facts of the cited sources.

## Errata

Corrections after release are listed, dated and numbered, in [ERRATA.md](ERRATA.md).

## Tested versions

Python 3.14.2, numpy 2.4.4, scipy 1.17.1, CoolProp 8.0.0 and matplotlib 3.10.8 (tests with pytest 9.1.1), on
Windows 11. `pip install -r requirements-tested.txt` installs these library versions. Newer versions also install
and pass the tests (for example numpy 2.5.3 and scipy 1.18.1); GitHub runs the tests with both the tested and the
newest versions. `reproduce` (no refit) gave the same numbers with both. A refit depends on the versions, as
described under "What a refit gives" above. Other computers differ in the last digits.
