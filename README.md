# AquaSolX

[![tests](https://github.com/abdul-salam94/AquaSolX/actions/workflows/tests.yml/badge.svg)](https://github.com/abdul-salam94/AquaSolX/actions/workflows/tests.yml) [![Python 3.14](https://img.shields.io/badge/python-3.14-blue)](https://www.python.org/) [![Licence: code MIT, data CC-BY-4.0](https://img.shields.io/badge/licence-code%20MIT%20%7C%20data%20CC--BY--4.0-green)](LICENSE) [![DOI](https://img.shields.io/badge/DOI-10.5281/zenodo.24925505-blue)](https://doi.org/10.5281/zenodo.24925505) [![Data: AquaSolDB v2.1](https://img.shields.io/badge/data-AquaSolDB%20v2.1-orange)](https://doi.org/10.5281/zenodo.23470595)

AquaSolX is the code and data for the paper "Solubility of CO2, H2 and six other gases in water and NaCl brine: an
extended Peng–Robinson–Henry model" (Abd and Abushaikha, in preparation). This reviewer-response release is version 0.2.0 and uses the revised article's adopted A-9 coefficients and R1 numbering.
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

Table S1.1 of the paper's Supporting Information: critical constants and acentric factors of the Peng-Robinson
equation, by component.

| Component | $T_c$ (K) | $P_c$ (MPa) | $\omega$ | Source<sup>a</sup> |
|---|---|---|---|---|
| H2 | 33.19 | 1.313 | -0.216 | Poling et al. (2001), Appendix A |
| CH4 | 190.56 | 4.599 | 0.01142 | Poling et al. (2001), Appendix A |
| CO2 | 304.13 | 7.377 | 0.22394 | Poling et al. (2001), Appendix A |
| N2 | 126.19 | 3.396 | 0.0372 | Poling et al. (2001), Appendix A |
| H2S | 373.4 | 8.963 | 0.1005 | Poling et al. (2001), Appendix A |
| C2H6 | 305.4 | 4.88 | 0.0998 | Søreide and Whitson (1992) |
| C3H8 | 369.8 | 4.25 | 0.1517 | Søreide and Whitson (1992) |
| n-C4H10 | 425.2 | 3.8 | 0.1931 | Søreide and Whitson (1992) |
| H2O | 647.096 | 22.064 | 0.3443 | $T_c$ and $P_c$: IAPWS critical point, Wagner et al. (2000); $\omega$: NIST / CoolProp standard value Bell et al. (2014) |

<sup>a</sup> Values as printed by the source. Water uses the same alpha function as the gases (Section 2.1).

These are the critical temperature, critical pressure and acentric factor that set the Peng-Robinson constants $a$
and $b$ of each component, including water in the mixing rule. The engine reads all nine rows from
`published/critical_properties.csv` (pressure there in Pa).

## Model equations

The equations and symbols are those of Section 2 of the paper. Inside the Henry constant and the salt term, as in the
paper, $T$ is in K, $P$ in bar and the water density in g/cm³; the engine takes SI inputs and converts.

**Gas phase.** The gas-rich phase follows the Peng-Robinson equation of state:

$$P = \frac{RT}{v - b} - \frac{a}{v\,(v + b) + b\,(v - b)}$$

Pressure from temperature and molar volume $v$; $a$ and $b$ come from the component properties above, with the alpha
function of Peng and Robinson (1976). Water uses the same alpha function, with the critical point of the IAPWS
formulation (Wagner et al., 2000) and the acentric factor given in Table S1.1.

$$a_{ij} = \sqrt{a_i\,a_j}\,\left(1 - k_{ij}\right)$$

The cross term between the gas and water carries the one fitted constant of the gas phase, $k_{ij}$.

**Henry constant.** The dissolved gas follows a Henry constant in the form of Akinfiev and Diamond (2003), as
restated by Ziabakhsh-Ganji and Kooi (2012):

$$\ln k_{H,g} = (1-\eta_g)\ln f_w^0 + \eta_g \ln\left(\frac{RT}{M_w}\rho_w^0\right) + 2\rho_w^0\,\Delta B_g$$

$k_{H,g}$ is the Henry constant of gas $g$ in bar. $f_w^0$ is the fugacity of pure liquid water in bar, computed
with IAPWS-IF97 (Wagner et al., 2000) with a Poynting correction. $\rho_w^0$ is the density of pure water in g/cm³,
$M_w$ the molar mass of water in g/mol and $R$ the gas constant in cm³ bar mol⁻¹ K⁻¹.

$$\Delta B_g = \tau_g + \Gamma_g P + \beta_g\sqrt{1000/T}$$

The gas-water interaction term: $\eta_g$, $\tau_g$, $\beta_g$ and $\Gamma_g$ are the four fitted Henry coefficients of
each gas.

**Phase equilibrium and water content.** The dissolved gas and the water content of the gas are solved together:

$$x_g = B_g\,(1-y_w), \qquad B_g = \frac{P\,\phi_g}{k_{H,g}\,\gamma_g}$$

Henry's law: $x_g$ is the mole fraction of gas in the liquid (salt-free in brine), $y_w$ the mole fraction of water in
the gas, $\phi_g$ the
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
the water content of the gas. In NaCl brine, $a_w$ is computed from the vapour pressure of the brine from Shibue (2003)
relative to that of pure water.

The salt term of each gas takes one of five shapes. Here $T$ is in K and $P$ in bar;
$\lambda_g$ is in kg mol⁻¹ and $\zeta_g$ in kg² mol⁻². Each constant $\zeta_g$ has its own fitted coefficient.

- Shape 1: $\lambda_g = c_1$, with $\zeta_g = 0$.
- Shape 2: $\lambda_g = c_1$, with a constant $\zeta_g$ term.
- Shape 3: $\lambda_g = c_1 + c_2\,T + c_3/T$, with a constant $\zeta_g$ term.
- Shape 4: $\lambda_g = c_1 + c_2\,T + c_3/T + c_4\,P + c_6\,P/T$, with a constant $\zeta_g$ term.
- Shape 5: $\lambda_g = c_1 + c_2\,T + c_3/T$, with $\zeta_g = 0$.

Shape 5 is tried for CH4, CO2, N2, H2S, C2H6, C3H8 and n-C4H10. Shape 4 is omitted for C2H6, C3H8 and n-C4H10 because their salt data are
near atmospheric pressure. The base model's printed salt form is no longer a candidate. The admission and selection
rules are given under "Reproduce, refit and validate" below.

## Recommended coefficients

### Fresh water

Table 3 of the paper: fitted freshwater coefficients per gas. The coefficients $\eta_g$, $\tau_g$, $\beta_g$ and $\Gamma_g$ belong to
the Henry constant, and $k_{ij}$ to the Peng-Robinson equation of state (Section 2). The calibration
range of each gas is in Table 2. The last column lists the published values of Burgoyne and Nielsen (2027).

| Gas | $\eta_g$ (dimensionless) | $\tau_g$ (cm³ g⁻¹) | $\beta_g$ (cm³ K½ g⁻¹) | $\Gamma_g$ (cm³ g⁻¹ bar⁻¹) | $k_{ij}$ (dimensionless) | Burgoyne and Nielsen (2027) $k_{ij}$ (dimensionless) |
|---|---|---|---|---|---|---|
| H2 | 0.523910 | -2.776051 | 3.991324 | 0 | 0.5514 | 0.468 |
| CH4 | -0.015552 | -5.006208 | 6.616069 | 0 | 0.4762 | 0.485 |
| CO2 | -0.199736 | -5.871632 | 6.762119 | -0.000097 | 0.1725 | 0.190 |
| N2 | 0.080050 | -4.466901 | 6.258741 | 0 | 0.4346 | 0.478 |
| H2S | 0.182564 | -3.783067 | 4.200366 | -0.000936 | 0.1092 | 0.161 |
| C2H6 | -0.619543 | -8.842218 | 10.397173 | 0 | 0.5321 | 0.492 |
| C3H8 | -1.115087 | -12.527576 | 13.923948 | 0 | 0.5128 | 0.553 |
| n-C4H10 | -1.084834 | -12.046099 | 13.615128 | 0.000272 | 0.4588 | 0.509 |

P enters in bar, as in Ziabakhsh-Ganji and Kooi (2012).

For six gases, the values of Burgoyne and Nielsen (2027) carry over those of Søreide and Whitson (1992). The published values are fitted with a different temperature function, so they are not directly transferable.

$k_{ij}$ is fitted to the water content of the gas, and the
Henry coefficients to the dissolved gas. $\Gamma_g$ is fitted for CO2, H2S and n-C4H10 and held at zero for the other gases.

### NaCl brine

Table 5 of the paper: adopted NaCl coefficients of the salt term per gas. The shape numbers follow the five shapes
above. Each coefficient enters the salt term with $T$ in K, $P$ in bar and $m$ in mol per kilogram of water, so
$\lambda_g$ is in kg mol⁻¹ and $\zeta_g$ in kg² mol⁻². The unit column gives the unit of each coefficient. A dash marks
a coefficient fixed at zero, and every coefficient not shown is zero.

| Coefficient | Unit | H2 | CH4 | CO2 | N2 | H2S | C2H6 | C3H8 | n-C4H10 |
|---|---|---|---|---|---|---|---|---|---|
| Shape |  | 1 | 5 | 4 | 3 | 3 | 3 | 1 | 2 |
| $\lambda_g$ |  |  |  |  |  |  |  |  |  |
| $c_1$ | kg mol⁻¹ | 0.099055 | -0.350315 | -0.582635 | -2.495520 | -0.524258 | -2.168646 | 0.206337 | 0.308826 |
| $c_2$ | kg mol⁻¹ K⁻¹ | – | 0.000439 | 0.000885 | 0.003820 | 0.000852 | 0.003195 | – | – |
| $c_3$ | kg mol⁻¹ K | – | 108.524703 | 131.626189 | 447.732887 | 106.753630 | 424.425371 | – | – |
| $c_4$ | kg mol⁻¹ bar⁻¹ | – | – | 0.000123 | – | – | – | – | – |
| $c_6$ | kg mol⁻¹ K bar⁻¹ | – | – | -0.045441 | – | – | – | – | – |
| $c_8$ | kg mol⁻¹ K bar⁻¹ | – | – | – | – | – | – | – | – |
| $c_9$ | kg mol⁻¹ K⁻¹ | – | – | – | – | – | – | – | – |
| $c_{10}$ | kg mol⁻¹ K² bar⁻¹ | – | – | – | – | – | – | – | – |
| $\zeta_g$ |  |  |  |  |  |  |  |  |  |
| $c_1$ | kg² mol⁻² | – | – | -0.009604 | -0.007310 | -0.006701 | -0.012188 | – | -0.045778 |
| $c_2$ | kg² mol⁻² K⁻¹ | – | – | – | – | – | – | – | – |
| $c_6$ | kg² mol⁻² K bar⁻¹ | – | – | – | – | – | – | – | – |
| $c_8$ | kg² mol⁻² K bar⁻¹ | – | – | – | – | – | – | – | – |

P enters in bar, as in Ziabakhsh-Ganji and Kooi (2012).

The tables above are rounded as the paper prints them. The full-precision values are in `published/`
(`freshwater_coefficients.csv`, `salt_coefficients.csv`), and they are the values the engine uses.

## Main results

The freshwater coefficients are fitted to 5184 data points from 252 sources. The NaCl terms are fitted to 3556 data points from 73 sources. In fresh water, the average absolute relative deviation (AARD) of the model from the fitted data runs from 3.56 % to 11.00 %. In cross-validation, the median AARD of the five folds runs from 3.92 % to 9.70 %. In NaCl brine, the adopted shapes' cross-validation AARD runs from 6.26 % to 19.99 %. The water content of the gas phase is fitted with an AARD from 3.99 % to 17.13 %.

### Data and calibration ranges

Table 2 of the paper: experimental data per gas. Sources count the papers with calibration data points in each
medium; the Total line counts each paper once. Calibration data points are fitted; validation data points are not.
The excluded-data columns count data points outside the fitted temperature and pressure range; the number in brackets
counts those excluded for other reasons, given in note b. T, P and m are calibration ranges.

| Gas | Sources, fresh water | Sources, NaCl brine | Calibration data points, fresh water | Calibration data points, NaCl brine | Validation data points, fresh water | Validation data points, NaCl brine | Excluded data points, fresh water | Excluded data points, NaCl brine | T, fresh water (K) | P, fresh water (MPa) | T, NaCl brine (K) | P, NaCl brine (MPa) | m NaCl (mol/kg) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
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

The model is meant for use inside these ranges. Section 6.5 of the paper gives further limits of use.

### Fresh water: AARD in solubility (molality, %) of each model on the full data set

Table 4 of the paper: AARD (%) of the gas solubility in fresh water over the calibration data of this work (Table 2). The first
line of each cell is the full data set. The second line is the data inside the range stated by the authors of each
model, or the range of their fitted data where none is stated, with this work on the same points. The lowest full-data value in each row is in bold. n/a: the model does not
cover the gas.

|  | AARD in solubility (molality, %) |
| Gas | This work | Ziabakhsh-Ganji and Kooi (2012) | Wang et al. (2026) | Burgoyne and Nielsen (2027) | Single-gas model on its home gas |
|---|---|---|---|---|---|
| H2 | 5.80 | n/a | 6.77<br><small>in range, 323 points: 6.39 (ours 5.79)</small> | 11.56<br><small>in range, 328 points: 11.56 (ours 5.80)</small> | Torín-Ollarves and Trusler (2021): **4.67**<br><small>in range, 296 points: 4.34 (ours 5.78)</small><br>Chabab et al. (2024): 10.66<br><small>in range, 122 points: 7.10 (ours 4.41)</small> |
| CH4 | 7.44 | 7.75<br><small>in range, 620 points: 6.62 (ours 6.51)</small> | 11.77<br><small>in range, 794 points: 11.11 (ours 7.35)</small> | 9.12<br><small>in range, 809 points: 9.06 (ours 7.33)</small> | Duan and Mao (2006): **6.98**<br><small>in range, 817 points: 6.98 (ours 7.44)</small> |
| CO2 | 4.51 | 5.27<br><small>in range, 1631 points: 3.87 (ours 3.87)</small> | 7.47<br><small>in range, 2129 points: 6.86 (ours 4.49)</small> | 12.42<br><small>in range, 1952 points: 10.90 (ours 4.23)</small> | Duan and Sun (2003): **4.48**<br><small>in range, 2185 points: 4.48 (ours 4.51)</small><br>Yan et al. (2011): 14.66<br><small>in range, 2107 points: 12.83 (ours 4.38)</small> |
| N2 | **3.56** | 3.97<br><small>in range, 360 points: 3.69 (ours 3.22)</small> | 6.22<br><small>in range, 461 points: 6.06 (ours 3.56)</small> | 8.14<br><small>in range, 454 points: 8.23 (ours 3.61)</small> | Mao and Duan (2006): 3.82<br><small>in range, 447 points: 3.83 (ours 3.61)</small> |
| H2S | 3.80 | 9.96<br><small>in range, 410 points: 9.82 (ours 3.91)</small> | 9.45<br><small>in range, 610 points: 9.45 (ours 3.80)</small> | 15.04<br><small>in range, 535 points: 15.42 (ours 3.92)</small> | Duan et al. (2007): **3.04**<br><small>in range, 606 points: 2.94 (ours 3.64)</small> |
| C2H6 | **8.34** | n/a | 9.88<br><small>in range, 225 points: 9.61 (ours 8.42)</small> | 16.23<br><small>in range, 225 points: 16.23 (ours 8.15)</small> | n/a |
| C3H8 | **5.19** | n/a | 6.35<br><small>in range, 321 points: 6.35 (ours 5.19)</small> | 12.66<br><small>in range, 282 points: 11.04 (ours 4.09)</small> | n/a |
| n-C4H10 | **11.00** | n/a | 14.45<br><small>in range, 227 points: 14.35 (ours 10.99)</small> | 34.49<br><small>in range, 228 points: 34.49 (ours 11.04)</small> | n/a |

The cross-validation AARD of this work, the median fold of a five-fold test (Section 4 of the paper): H2 7.27, CH4 8.68, CO2 4.45, N2 3.92, H2S 5.65, C2H6 9.53, C3H8 4.95, n-C4H10 9.70 %.

### NaCl brine: AARD in solubility (molality, %) of each model on the full data set

Table 6 of the paper: As Table 4, for NaCl brine.

|  | AARD in solubility (molality, %) |
| Gas | This work | Ziabakhsh-Ganji and Kooi (2012) | Wang et al. (2026) | Burgoyne and Nielsen (2027) | Single-gas model on its home gas |
|---|---|---|---|---|---|
| H2 | 7.81 | n/a | 9.68<br><small>in range, 122 points: 9.68 (ours 7.81)</small> | 9.67<br><small>in range, 122 points: 9.67 (ours 7.81)</small> | Torín-Ollarves and Trusler (2021): 11.83<br><small>in range, 93 points: 7.79 (ours 6.61)</small><br>Chabab et al. (2024): **7.68**<br><small>in range, 50 points: 9.50 (ours 7.47)</small> |
| CH4 | **11.59** | 11.67<br><small>in range, 330 points: 10.21 (ours 10.85)</small> | 21.05<br><small>in range, 530 points: 19.09 (ours 11.80)</small> | 18.65<br><small>in range, 629 points: 18.61 (ours 10.91)</small> | Duan and Mao (2006): 12.75<br><small>in range, 629 points: 11.01 (ours 10.91)</small> |
| CO2 | **4.80** | 10.99<br><small>in range, 1388 points: 9.70 (ours 4.53)</small> | 6.66<br><small>in range, 1769 points: 6.49 (ours 4.72)</small> | 12.54<br><small>in range, 1698 points: 12.13 (ours 4.63)</small> | Duan and Sun (2003): 5.42<br><small>in range, 1563 points: 4.98 (ours 4.56)</small><br>Yan et al. (2011): 8.56<br><small>in range, 1621 points: 8.03 (ours 4.73)</small> |
| N2 | **2.40** | 9.58<br><small>in range, 139 points: 9.39 (ours 2.09)</small> | 7.13<br><small>in range, 156 points: 6.29 (ours 2.41)</small> | 16.52<br><small>in range, 156 points: 14.76 (ours 2.41)</small> | Mao and Duan (2006): 3.46<br><small>in range, 148 points: 3.18 (ours 2.31)</small> |
| H2S | 7.47 | 15.79<br><small>in range, 364 points: 16.63 (ours 8.08)</small> | 9.76<br><small>in range, 454 points: 9.73 (ours 7.62)</small> | 48.48<br><small>in range, 448 points: 50.15 (ours 7.68)</small> | Duan et al. (2007): **6.62**<br><small>in range, 448 points: 6.50 (ours 7.07)</small> |
| C2H6 | **2.75** | n/a | 6.78<br><small>in range, 162 points: 6.85 (ours 2.75)</small> | 15.56<br><small>in range, 162 points: 14.78 (ours 2.75)</small> | n/a |
| C3H8 | 9.99 | n/a | 14.04<br><small>in range, 114 points: 14.04 (ours 9.99)</small> | **9.73**<br><small>in range, 4 points: 18.86 (ours 12.01)</small> | n/a |
| n-C4H10 | **6.79** | n/a | 18.75<br><small>in range, 34 points: 18.75 (ours 6.79)</small> | 32.48<br><small>in range, 12 points: 46.11 (ours 5.01)</small> | n/a |

The cross-validation AARD of this work leaves out one measurement series at a time and is taken over all left-out
data points together. In the code, for CO2 and H2S, the test uses only the series with no same-lab overlap with the
freshwater fit (the adopted contest scope in `published/validation/salt_shape_selection.csv`).
The cross-validation AARDs are H2 10.20, CH4 18.39, CO2 6.26, N2 8.96, H2S 8.05, C2H6 9.52, C3H8 19.99, n-C4H10 12.55 %.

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
python -m pytest -q
```

Other computers differ in the last digits.

GitHub runs the Linux tests and the full reproduce on every push and pull request. The full reproduce runs with
the tested library versions. The Windows job runs monthly or by hand. Refits are run by hand.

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

The routes run the following numbered steps. Their execution order is set by the route, rather than the filename:

| Step | Work |
|---|---|
| `01_load` | Read data and the coefficient folder; read again after fitting |
| `02_fit_freshwater` | Settle the alternating freshwater fit |
| `03_gamma_mode_test` | Five-fold held-out test of both Gamma modes |
| `03b_nc4h10_override_check` | NaCl check of the n-C4H10 Gamma mode, on the validate route |
| `04_fit_salt` | Fit the coefficient folder's adopted salt shape, on the refit route |
| `05_compare` | Compare fitted coefficients with published values |
| `06_tables_and_figures` | Single-gas results and drawings |
| `07_salt_validation` | Leave-one-series-out salt contests and shape selection |
| `08_comparison_models` | Score this work and the comparison models; precedes step 06 |
| `09_article_mixture` | Article mixture calculation and its figure and table |
| `10_printed_tables` | Printed table layouts, CPA-range scores and conditional intervals |
| `11_article_text_results` | Salt-effect minima and consistent wet-feed diagnostics |

`--gas NAME` selects gases on fitting routes (repeatable); tables and figures always cover every gas.
`--salt-starts N` changes the salt starts on the direct refit route. `--coefficients DIR` reads another coefficient
folder; `--out DIR` changes the output destination. `--workers N` changes the number of worker processes.
`python run.py --help` lists the defaults and restrictions.

Every route writes to the output folder only: tables in `tables/`, figures and plotted data in `figures/`, article
mixture results in `article_mixture/`, validation and fit records in their route folders, and fitted coefficients in
`coefficients/`. No route writes to `published/` or the experimental input files.

The full command regenerates all 51 printed tables and all 18 data figures in the revised paper and SI. It reads the adopted A-9 coefficients without fitting. Step 06 calculates single-gas results and draws the figures using `pipeline/figures.py` and `article_style.py`; step 09 calculates the mixtures; step 10 adds CPA-range scores, conditional coefficient intervals and every printed table layout; step 11 calculates the salt-effect minima and consistent wet-feed sensitivity. Literature values and published validation outcomes are shipped under `published/`.

| Prose results | Output | Precision |
|---|---|---|
| Sections 2.3 and 6.5: wet-feed changes and salt-effect minimum temperatures | `output/tables/text_results.csv` | Full-precision values and ranges, rounded results, paper values and match flags |

The A-9 salt-effect minima round to 340 K for N2, 350 K for H2S and 350 to 390 K for CO2, with the lower CO2 value at higher pressure. All three temperature diagnostics and both wet-feed summaries match the revised paper at its printed precision. Temperature scans evaluate the salt term directly; they do not claim equilibrium solutions at every scan node.

Each table below has both a Markdown file (caption, headers and printed digits) and a CSV with the same printed cells. Paths are relative to `output/tables/`. The underlying full-precision result CSVs remain beside them.

| Paper table | Markdown | Printed-cell CSV |
|---|---|---|
| Table 1 | `table_1.md` | `table_1_printed.csv` |
| Table 2 | `table_2.md` | `table_2_printed.csv` |
| Table 3 | `table_3.md` | `table_3_printed.csv` |
| Table 4 | `table_4.md` | `table_4_printed.csv` |
| Table 5 | `table_5.md` | `table_5_printed.csv` |
| Table 6 | `table_6.md` | `table_6_printed.csv` |
| Table 7 | `table_7.md` | `table_7_printed.csv` |
| Table 8 | `table_8.md` | `table_8_printed.csv` |
| Table S1.1 | `table_S1.1.md` | `table_S1.1_printed.csv` |
| Table S5.1 | `table_S5.1.md` | `table_S5.1_printed.csv` |
| Table S6.1 | `table_S6.1.md` | `table_S6.1_printed.csv` |
| Table S7.1 | `table_S7.1.md` | `table_S7.1_printed.csv` |
| Table S7.2 | `table_S7.2.md` | `table_S7.2_printed.csv` |
| Table S7.3 | `table_S7.3.md` | `table_S7.3_printed.csv` |
| Table S7.4 | `table_S7.4.md` | `table_S7.4_printed.csv` |
| Table S8.1 | `table_S8.1.md` | `table_S8.1_printed.csv` |
| Table S8.2 | `table_S8.2.md` | `table_S8.2_printed.csv` |
| Table S8.3 | `table_S8.3.md` | `table_S8.3_printed.csv` |
| Table S8.4 | `table_S8.4.md` | `table_S8.4_printed.csv` |
| Table S9.1 | `table_S9.1.md` | `table_S9.1_printed.csv` |
| Table S9.2 | `table_S9.2.md` | `table_S9.2_printed.csv` |
| Table S9.3 | `table_S9.3.md` | `table_S9.3_printed.csv` |
| Table S9.4 | `table_S9.4.md` | `table_S9.4_printed.csv` |
| Table S10.1 | `table_S10.1.md` | `table_S10.1_printed.csv` |
| Table S10.2 | `table_S10.2.md` | `table_S10.2_printed.csv` |
| Table S10.3 | `table_S10.3.md` | `table_S10.3_printed.csv` |
| Table S10.4 | `table_S10.4.md` | `table_S10.4_printed.csv` |
| Table S11.1 | `table_S11.1.md` | `table_S11.1_printed.csv` |
| Table S11.2 | `table_S11.2.md` | `table_S11.2_printed.csv` |
| Table S11.3 | `table_S11.3.md` | `table_S11.3_printed.csv` |
| Table S11.4 | `table_S11.4.md` | `table_S11.4_printed.csv` |
| Table S11.5 | `table_S11.5.md` | `table_S11.5_printed.csv` |
| Table S12.1 | `table_S12.1.md` | `table_S12.1_printed.csv` |
| Table S12.2 | `table_S12.2.md` | `table_S12.2_printed.csv` |
| Table S12.3 | `table_S12.3.md` | `table_S12.3_printed.csv` |
| Table S12.4 | `table_S12.4.md` | `table_S12.4_printed.csv` |
| Table S13.1 | `table_S13.1.md` | `table_S13.1_printed.csv` |
| Table S13.2 | `table_S13.2.md` | `table_S13.2_printed.csv` |
| Table S13.3 | `table_S13.3.md` | `table_S13.3_printed.csv` |
| Table S13.4 | `table_S13.4.md` | `table_S13.4_printed.csv` |
| Table S14.1 | `table_S14.1.md` | `table_S14.1_printed.csv` |
| Table S14.2 | `table_S14.2.md` | `table_S14.2_printed.csv` |
| Table S14.3 | `table_S14.3.md` | `table_S14.3_printed.csv` |
| Table S14.4 | `table_S14.4.md` | `table_S14.4_printed.csv` |
| Table S14.5 | `table_S14.5.md` | `table_S14.5_printed.csv` |
| Table S15.1 | `table_S15.1.md` | `table_S15.1_printed.csv` |
| Table S15.2 | `table_S15.2.md` | `table_S15.2_printed.csv` |
| Table S16.1 | `table_S16.1.md` | `table_S16.1_printed.csv` |
| Table S17.1 | `table_S17.1.md` | `table_S17.1_printed.csv` |
| Table S18.1 | `table_S18.1.md` | `table_S18.1_printed.csv` |
| Table S18.2 | `table_S18.2.md` | `table_S18.2_printed.csv` |

Each figure has its plotted inputs in CSV and its rendered drawing in PNG. Paths are relative to `output/figures/`. Figure 9 also has `fig9.pdf`; its full mixture rows and JSON Table 8 are under `output/article_mixture/`. Figure annotations are in `output/tables/figure_notes.csv`.

| Paper figure | Data | Drawing |
|---|---|---|
| Figure 2 | `fig2.csv` | `fig2.png` |
| Figure 3 | `fig3.csv` | `fig3.png` |
| Figure 4 | `fig4.csv` | `fig4.png` |
| Figure 5 | `fig5.csv` | `fig5.png` |
| Figure 6 | `fig6.csv` | `fig6.png` |
| Figure 7 | `fig7.csv` | `fig7.png` |
| Figure 8 | `fig8.csv` | `fig8.png` |
| Figure 9 | `fig9.csv` | `fig9.png` |
| Figure S7.1 | `figS7.1.csv` | `figS7.1.png` |
| Figure S8.1 | `figS8.1.csv` | `figS8.1.png` |
| Figure S8.2 | `figS8.2.csv` | `figS8.2.png` |
| Figure S9.1 | `figS9.1.csv` | `figS9.1.png` |
| Figure S10.1 | `figS10.1.csv` | `figS10.1.png` |
| Figure S10.2 | `figS10.2.csv` | `figS10.2.png` |
| Figure S11.1 | `figS11.1.csv` | `figS11.1.png` |
| Figure S12.1 | `figS12.1.csv` | `figS12.1.png` |
| Figure S13.1 | `figS13.1.csv` | `figS13.1.png` |
| Figure S14.1 | `figS14.1.csv` | `figS14.1.png` |

Figure 1 is the hand-drawn workflow, with no numerical data to regenerate. The withdrawn CPA `table-S9.md` is not printed in the revised SI and is omitted. Every SI table and figure filename above uses the revised section numbering.

`reproduce --quick` writes headline tables without figures, mixtures or complete printed layouts. `--out DIR` changes the output folder; `--coefficients DIR` evaluates another coefficient folder. No route writes to `published/` or an experimental data file.

Result tests sample every printed table and data figure, in addition to the engine, comparison, validation and mixture tests. Table results must round to exactly the printed digits. Figure references allow half the last digit of the article input CSV (absolute floor 1e-14); Figure 9 uses relative tolerance 1e-9 and absolute tolerance 1e-14. Tests regenerate into an empty temporary folder and use numerical results, without image-byte or hash pins.


Observed run times on this Windows machine during local verification (other checks were running):

| Command | Worker processes | Wall time |
|---|---:|---:|
| `reproduce` | 16 | 282.8 s |
| `reproduce --quick` | 16 | 37.1 s |

These are measured reproduction times for this release. Optional fitting routes were not timed; they can take hours.
Lower `--workers` if memory runs short. Other computers and workloads differ.

### What a refit gives

A direct refit uses the coefficient folder's Gamma modes and salt shapes; it does not choose them again.
The full procedure fits both freshwater Gamma modes, requires settlement, and applies the held-out selection rules.
Fitted coefficients and comparisons are written under `output/`, leaving the adopted published files intact.

Optional fits can take hours. The reviewer-response release was checked with the adopted A-9 coefficients and saved
step landings, without running an optimizer. Earlier release timings and coefficient-parity claims do not establish
the runtime or accuracy of these optional fitting routes. A refit depends on library versions and numerical tolerances;
inspect its convergence, settlement and validation records before using it.

### Differences from the paper's own runs

Each freshwater start is limited by a count of residual evaluations, not clock time. Only converged starts may
be selected. The adopted A-9 fitting and selection rules below govern the current release; the former C2H6
exception and the base model's printed salt candidate are not part of this contest.

The reproduction route evaluates the full-precision coefficients. Printed tables use the article's rounding, while
CSV result files retain full precision. Points with the same coordinates can be drawn in a different order, so drawing
order is not a numerical result. Revised paper and SI numbering is used throughout.

### Adopted fitting and selection rules

Freshwater fitting alternates Henry coefficients from dissolved-gas measurements with the gas–water interaction parameter from water-content measurements. From round 2 it checks movements in that parameter, AARD, residual sum of squares and both sets of predictions. It continues until all checks pass, up to 12 rounds (25 steps). The accepted pair contains the current Henry coefficients and the preceding interaction parameter. The final audit parameter is recorded separately. The accepted pair must pass the water-content fixed-point checks. An unsettled fitted-Gamma mode cannot be selected; an unsettled zero-Gamma mode stops selection.

The salt term is `ln(gamma) = 2 lambda m + zeta m²`. Its candidates are:

| Paper shape | lambda(T,P), T in K and P in bar | zeta(T,P) |
|---|---|---|
| 1 | c1 | 0 |
| 2 | c1 | c1 |
| 3 | c1 + c2 T + c3/T | c1 |
| 4 | c1 + c2 T + c3/T + c4 P + c6 P/T | c1 |
| 5 | c1 + c2 T + c3/T | 0 |

Shape 4 is omitted for C2H6, C3H8 and n-C4H10 because their salt data are near atmospheric pressure. The base model's printed salt form is no longer a candidate. A shape must pass the physical screens and the local conditional 95% interval check: every active coefficient's interval must exclude zero. Missing, rank-deficient, unavailable or stale intervals reject the candidate. These intervals assume independent rows and condition on the freshwater pair; they do not establish a predictive improvement.

Among admitted shapes within 0.5 percentage points of the best pooled held-out AARD, selection takes the lowest calibration AARD. Exact ties follow parameter count and registered rung order. Winners in gas order H2, CH4, CO2, N2, H2S, C2H6, C3H8, n-C4H10 are **1, 5, 4, 3, 3, 3, 1, 2**. `published/validation/` supplies the A-9 contests and cross-validation results. `data/freshwater_series_order.csv` preserves the source-group order before the seeded five-fold shuffle.

Optional fitting routes are `refit` (published mode and shape), `reproduce --refit` (mode and shape selection), and `validate` (held-out checks). They write to `output/` and can take hours. This update was checked using published A-9 coefficients and saved step landings, without running an optimizer. No new accuracy or runtime claim is made for the optional fitting routes.


## Article mixture calculation

This is a mixture calculation used only to generate the article's mixture figure and table, not a flash and not a general model feature.

`aquasolx/article_mixture/` contains the coupling calculation, heavy-component properties, gas-pair readings and bicarbonate-equivalent conversion. `data/article_mixture/` supplies experimental bank rows and documented composition readings. The calculation regenerates the freshwater, brine and replenished-feed results used by Figure 9 and Table 8. Its feed handling and component coverage are specific to those article cases. It is not exported by the public `aquasolx` interface.

The six Figure 9 panel AARDs are **2.897, 14.435, 1.958, 6.237, 9.858 and 7.739%**. Tests compare calculated mole fractions and molalities at relative tolerance 1e-9 (absolute floor 1e-14), deviations and Table 8 scores within 1e-7 percentage points, and annotations within 0.0005 percentage points.


## Repository layout

```
AquaSolX/
  README.md                  this file
  CITATION.cff               citation details and author identifiers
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
    intervals.py               conditional intervals and measured-row identity
    article_mixture/           article-specific coupling calculation and component readings
    scoring.py                 scores on the shipped data
    comparison/                the published comparison models, one file per model
    third_party/sw_refresh/    the Burgoyne and Nielsen (2027) engine, unchanged (see its NOTICE.md)
  pipeline/                  numbered steps 01_load through 11_article_text_results
    figures.py                 revised single-gas drawings
    article_style.py           shared article drawing style
  published/                 the paper's coefficients, the fitted range of each gas and the tables the reproduce
                             route reads, with a README
    validation/                the results of the paper's validation runs, with a README
  data/                      the measured data points the paper and its Supporting Information use, with a README
    article_mixture/           article mixture bank rows and documented composition readings
    freshwater_series_order.csv source-group order before the seeded fold shuffle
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
describes its files. This release adopts the A-9 coefficients at full precision; the coefficient tables above print
them as the revised article does.

`article_table_layouts.json` maps every printed paper and SI cell to labels, cited literature values or regenerated
results, with its precision. `article_cpa_ranges.json` supplies the literature ranges and scoring basis for the CPA
comparison. Conditional intervals are recalculated without fitting for the printed interval tables.
`validation/salt_intervals.json` contains the candidate intervals; reproduction checks their coefficients, freshwater
pair, Gamma mode and measured calibration rows before applying interval admission. Its fingerprints identify parsed
measurements, independent of line endings, row order and computed water-property caches. They do not alter fit scores.
The complete paper table and figure output map is under "Reproduce, refit and validate" above.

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

Henry constants (Fernández-Prini et al. (2003) for six gases, Rettich et al. (2024) for C3H8 and the IUPAC
Solubility Data Series, Hayduk (1986), for n-C4H10):

- Fernández-Prini R, Alvarez JL, Harvey AH (2003). J. Phys. Chem. Ref. Data 32, 903-916.
- Rettich TR, Battino R, Wilhelm E (2024). Solubility of gases in liquids. 23: high-precision determination of Henry's law constants of propane dissolved in liquid water from T = 278 K to T = 318 K. J. Solution Chem. 53, 28-42. https://doi.org/10.1007/s10953-023-01289-w
- Hayduk W (Ed.) (1986). Propane, Butane and 2-Methylpropane. IUPAC Solubility Data Series, Vol. 24. Pergamon Press, Oxford.

Water activity in NaCl brine:

- Shibue Y (2003). Vapor pressures of aqueous NaCl and CaCl2 solutions at elevated temperatures. Fluid Phase Equilib. 213, 39-51. https://doi.org/10.1016/s0378-3812(03)00284-x

## How to cite

Cite this repository as:

> Abd AS, Abushaikha A. AquaSolX v0.2.0: Peng–Robinson–Henry gas solubility model for water and NaCl brine [software]. Zenodo (2026). https://doi.org/10.5281/zenodo.24925505.
>
> Code repository: https://github.com/abdul-salam94/AquaSolX.

If you use this code or data, please also cite the article:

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

Corrections after release are listed, dated and numbered, in [ERRATA.md](ERRATA.md), including the reviewer-response entry.

## Tested versions

Python 3.14.2, numpy 2.4.4, scipy 1.17.1, CoolProp 8.0.0, matplotlib 3.10.8, pytest 9.1.1.

Checked on Windows with the normal checkout and a clean clone using LF line endings.
`pip install -r requirements-tested.txt` installs the pinned numerical libraries;
the GitHub workflow also tests the newest available libraries. Reproduction and refitting have different
numerical costs. Other computers can differ in their last digits; the printed-result tests check the article
precision and the numerical tolerances documented above.
