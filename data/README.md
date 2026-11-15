# Data

The reviewer-response update adds `article_mixture/` for Figure 9 and Table 8, `article_point_metadata.csv` for original source identities and the final article's figure labels, and `freshwater_series_order.csv` for the source-group order before the seeded cross-validation shuffle. These supplementary inputs do not alter the single-gas experimental CSVs below. Figure labels omit the extra words `experimental table`, `smoothed table` and year-letter suffixes as in the approved R1 drawings. Named Kobayashi-Katz phase and measurement subsets remain distinct; the original source identity remains explicit. `henry_reference.csv` supplies the 15 experimental propane Henry constants of Rettich et al. (2024), Table 3, and nine recommended n-butane mole fractions of Hayduk (1986), IUPAC SDS-24, Table 1. The butane conversion uses 101325 Pa gas partial pressure, pure-gas Peng-Robinson fugacity and the 76.6 cm3/mol infinite-dilution volume of Moore and Battino (1982), as in SI Table S5.1.

The measured data points behind the paper and its Supporting Information: every calibration (fit) data point, every
validation data point and every data point set aside before fitting, because it lies outside the range of the fit or
for another reason (Table 2 of the paper counts both). The values come
from AquaSolDB v2.1 (Abd and Abushaikha, 2026; https://doi.org/10.5281/zenodo.23470595), which gathers them from the sources listed at the end of
this file; cite the source of a value when you use it. The compilation is shared under CC-BY-4.0; the values remain
the published facts of the cited sources.

All files are plain CSV (comma separated, one header line, UTF-8). Units are SI: temperature in K, pressure in MPa
(the engine takes Pa: multiply by 1e6), molalities in mol per kg of water. Numbers are written in full precision.
Rows are in the order the fits read them; keep that order if you want to repeat the five-fold cross-validation
exactly, because its random split is taken over the measurement series in their order of first appearance.

Columns shared by the four solubility and water-content files (the set-aside file has its own, below):

- `gas`: H2, CH4, CO2, N2, H2S, C2H6, C3H8 or n-C4H10.
- `use`: `fit` (a calibration data point, used to fit the model), `validation` (set aside before fitting and never
  fitted) or `outside range` (set aside before fitting because it lies outside the temperature and pressure range of
  the fit; scored only where the paper says so).
- `series`: the measurement series, written as the source key plus a letter (`Chabab2020-a`, `Chabab2020-b`). The
  cross-validation of the paper leaves out whole measurement series, so this column is its grouping. A series that
  joins the points of two papers (one fresh-water H2 series) names both keys, joined by `+`.
- `source`: the source key; the full reference is in the source list below. A key names one paper (a few keys name
  two or more papers of the same first author and year; all are listed).
- `source_name` (fresh water, NaCl brine and water content only): the source as the paper's tables and figure
  legends print it, author(s) and year, for example `Wang et al. (2019)`. Where one key holds two papers of the same
  author and year the name tells them apart (`Winkler (1891a)`, `Winkler (1891b)`). Where the paper prints words
  after the year to tell one table or series of a source apart, the name keeps them, for example
  `Wiebe and Gaddy (1934), experimental table` or `Mousavi et al. (2024), low-temperature series`; where the
  `sub_series` column names the part instead, the name stops at the year and the figure key adds the part. Empty
  where no printed name of this form is on record (33 sources).

## Fresh water and NaCl brine

### freshwater_solubility.csv
Gas solubility in pure water: 6,549 data points. Columns `T_K`, `P_MPa` (total pressure;
where a source gives the partial pressure of the gas, the total pressure of the system), `m_gas_mol_per_kg`
(dissolved gas, mol per kg of water; where a source gives the mole fraction x of the gas, m = 55.508 x / (1 - x)),
`sub_series` and `drummond_derived`. `sub_series` names the part of a measurement series that the Supporting
Information scores on its own line, in the words of that line (for example `lower isotherm` and `upper isotherm` of
Selleck et al. 1952, or `experimental table` and `smoothed table` of Azarnoosh and McKetta 1958); it is filled for
seven sources (CH4: Stoessell and Byrne 1982, Yano et al. 1974, Schroder 1969; H2S: Selleck et al. 1952; C2H6:
Claussen and Polglase 1952; C3H8: Azarnoosh and McKetta 1958, Kobayashi and Katz 1953) and empty everywhere else,
where the whole series is one line. It does not change the measurement series, so the cross-validation grouping is
the `series` column alone. `drummond_derived` is `yes` on the H2S data points of Drummond (1981) that the compilation
marks as derived values with a known limitation of the source, and empty otherwise (not every Drummond data point
carries the mark; the last column of SI Table S7 counts all data points of source `Drummond1981`, not the mark). Read by the fresh-water fit, its five-fold
cross-validation, the published-model comparison and the tables. Caveat: nine validation data points have an empty
cell because the source gives no usable value there (no dissolved amount, or no temperature); the paper counts them
but cannot score them.

### brine_solubility.csv
Gas solubility in NaCl brine: 4,477 data points. Columns `T_K`, `P_MPa`,
`m_gas_mol_per_kg` and `drummond_derived` as above, plus `m_NaCl_mol_per_kg`, `salt` and `same_lab_overlap`. `salt` is `NaCl`, or `seawater` for one CO2 validation series measured in seawater; for those
data points `m_NaCl_mol_per_kg` is the NaCl molality of the same salinity S (per mille): m = (w / (1 - w)) 1000 /
58.443 with w = S / 1000. `same_lab_overlap` is `yes` when the measurement series comes from a paper that also
supplied fresh-water calibration data, `no` otherwise; it is given for calibration data points only. Read by the salt
fit, its leave-one-measurement-series-out check, the published-model comparison and the tables. Caveat: two CO2
validation data points in saturated NaCl solution have no molality (empty cell); the paper counts them but cannot
score them.

### water_content.csv
Water content of the gas-rich phase in equilibrium with pure water: 1,173 data points, all used to
fit the gas-water interaction parameter. Column `y_water` is the mole fraction of water in the gas-rich phase. Read
by the fresh-water fit and the water-content table of the Supporting Information.

### other_salt_solubility.csv
Gas solubility in brines of chloride salts other than NaCl (KCl, CaCl2, MgCl2 and mixtures): 1,471
data points, never fitted: 1,468 of CO2 and CH4, which the other-salt prediction table of the Supporting Information
(Table S8) scores, and the 3 H2S validation data points in CaCl2 brine, which SI Table S3 counts but does not score
(they lie outside the NaCl scope). Columns `salt` (the salts present), `T_K`, `P_MPa`, the ion molalities
`m_Na_mol_per_kg`, `m_K_mol_per_kg`, `m_Ca_mol_per_kg`, `m_Mg_mol_per_kg`, `m_Cl_mol_per_kg` and `m_gas_mol_per_kg`.

## Set aside for other reasons

### set_aside_solubility.csv
The 78 data points left out before fitting for a reason other than the range of the fit, all CO2 (61 in fresh water,
17 in NaCl brine): the bracketed numbers of the set-aside columns of Table 2. Columns `gas`, `medium` (`fresh water`
or `NaCl brine`), `reason`, `source`, `T_K`, `P_MPa`, `m_NaCl_mol_per_kg` (empty in fresh water) and
`m_gas_mol_per_kg`, as in the files above. `reason` is one of: `mixture with a third component` (measured with a
third component present), `hydrate-bearing` (a hydrate phase and no vapour phase), `undersaturated` (total pressure below
the saturation pressure of water), `no positive dissolved-gas value`, `no usable total pressure` and `below the
temperature range of the water model`. No step fits or scores these data points; the tables count them.

## Sources
- `Abdi2007`: Abdi MA, Hussain A, Hawboldt K, Beronich E. J. Chem. Eng. Data 52 (2007) 1741-1746. https://doi.org/10.1021/je700134r
- `Abdi2017`: Abdi, M.A., Mohebbi, A., Behbahani, R.M., 2017. J. Nat. Gas Sci. Eng. 45, 307-324. DOI: 10.1016/j.jngse.2017.05.022.
- `Addicks2002`: Addicks J, Owren GA, Fredheim AO, Tangvik K. J. Chem. Eng. Data 47 (2002) 855-860. https://doi.org/10.1021/je010292z
- `Adeney1919`: Adeney WE, Becker HG. Sci. Proc. R. Dublin Soc. 15 (1919) 609-628.
- `Ahmadi2018`: Ahmadi P, Chapoy A. Fluid Phase Equilib. 463 (2018) 80-90. https://doi.org/10.1016/j.fluid.2018.02.002
- `Alassi2022`: Alassi A, Burgass R, Chapoy A. J. Nat. Gas Sci. Eng. 108 (2022) 104732. https://doi.org/10.1016/j.jngse.2022.104732
- `Alassi2023`: Alassi A, Chapoy A, Burgass R. Fluid Phase Equilib. 574 (2023) 113902. https://doi.org/10.1016/j.fluid.2023.113902
- `AlGhafri2014`: Al Ghafri SZS, Forte E, Maitland GC, Rodriguez-Henríquez JJ, Trusler JPM. J. Phys. Chem. B 118 (2014) 14461-14478. https://doi.org/10.1021/jp509678g
- `Alimohammadi2025`: Alimohammadi S, Abiashue L, Adigun BS, Zhou P, Nyame G, Babatunde A, Mohammadzadeh O, James LA. International Symposium of the Society of Core Analysts, paper SCA2025-1089 (2025).
- `Aljeban2026`: Aljeban N, Alanazi A, Abdelgawad K, Barri AA, Al Hamad J, Hoteit H. Int. J. Hydrogen Energy 204 (2026) 153276. https://doi.org/10.1016/j.ijhydene.2025.153276
- `Alvarez1988`: Alvarez J, Crovetto R, Fernández‐Prini R. Ber. Bunsenges. Phys. Chem. 92 (1988) 935-940. https://doi.org/10.1002/bbpc.198800223
- `Alvarez1991`: Alvarez J, Fernández-Prini R. Fluid Phase Equilib. 66 (1991) 309-326. https://doi.org/10.1016/0378-3812(91)85063-z
- `Amirijafari1972`: Amirijafari B, Campbell JM. Soc. Pet. Eng. J. 12 (1972) 21-27. https://doi.org/10.2118/3106-pa
- `Anderson2002`: Anderson GK. J. Chem. Eng. Data 47 (2002) 219-222. https://doi.org/10.1021/je015518c
- `Anthony1967`: Anthony RG, McKetta JJ. J. Chem. Eng. Data 12 (1967) 17-20. https://doi.org/10.1021/je60032a006
- `Austin1963`: Austin WH, Lacombe E, Rand PW, Chatterjee M. J. Appl. Physiol. 18 (1963) 301-304. https://doi.org/10.1152/jappl.1963.18.2.301
- `Awan2010`: Awan JA, Thomsen K, Coquelet C, Fosbøl PL, Richon D. J. Chem. Eng. Data 55 (2010) 842-846. https://doi.org/10.1021/je900441f
- `Azarnoosh1958`: Azarnoosh A, McKetta JJ. Pet. Refiner 37 (1958) 275-278. As compiled in: Hayduk W (Ed.). Propane, Butane and 2-Methylpropane. IUPAC Solubility Data Series, Vol. 24. Pergamon Press, Oxford (1986).
- `Bamberger2000`: Bamberger A, Sieder G, Maurer G. J. Supercrit. Fluids 17 (2000) 97-110. https://doi.org/10.1016/s0896-8446(99)00054-6
- `Bando2003`: Bando S, Takemura F, Nishio M, Hihara E, Akai M. J. Chem. Eng. Data 48 (2003) 576-579. https://doi.org/10.1021/je0255832
- `Barone1966`: Barone G, Crescenzi V, Pispisa B, Quadrifoglio F. J. Macromol. Chem. 1 (1966) 761-771. As compiled in: Hayduk W (Ed.). Propane, Butane and 2-Methylpropane. IUPAC Solubility Data Series, Vol. 24. Pergamon Press, Oxford (1986).
- `Barone1979`: Barone G, Castronuovo G, Della Volpe C, Elia V, Grassi L. J. Phys. Chem. 83 (1979) 2703-2706. https://doi.org/10.1021/j100484a005
- `Barrett1988`: Barrett TJ, Anderson GM, Lugowski J. Geochim. Cosmochim. Acta 52 (1988) 807-811. https://doi.org/10.1016/0016-7037(88)90352-3
- `Bartels1960`: Bartels H, Wrbitzky R. Pflügers Arch. 271 (1960) 162-168. https://doi.org/10.1007/bf00363002
- `Bartholome1956`: Bartholomé E, Friz H. Chem. Ing. Tech. 28 (1956) 706-708. https://doi.org/10.1002/cite.330281105
- `Bartlett1927`: Bartlett EP. J. Am. Chem. Soc. 49 (1927) 65-78. https://doi.org/10.1021/ja01400a010
- `Bastami2014`: Bastami A, Allahgholi M, Pourafshary P. Pet. Sci. 11 (2014) 569-577. https://doi.org/10.1007/s12182-014-0373-1
- `BenNaim1973`: Ben-Naim A, Wilf J, Yaacobi M. J. Phys. Chem. 77 (1973) 95-102. https://doi.org/10.1021/j100620a021
- `BenNaim1974`: Ben-Naim A, Yaacobi M. J. Phys. Chem. 78 (1974) 170-175. https://doi.org/10.1021/j100595a600
- `Bermejo2005`: Bermejo MD, Martín A, Florusse LJ, Peters CJ, Cocero MJ. Fluid Phase Equilib. 238 (2005) 220-228. https://doi.org/10.1016/j.fluid.2005.10.006
- `Bikov1937`: Bikov MM. Tr. Voronezh. Gos. Univ. 9 (1937) 29-57. As compiled in: Battino R (Ed.). Nitrogen and Air. IUPAC Solubility Data Series, Vol. 10. Pergamon Press, Oxford (1982).
- `Blanco1978`: Blanco, L.H., Smith, N.O., 1978. High-pressure solubility of methane in aqueous calcium chloride and aqueous tetraethylammonium bromide... J. Phys. Chem. 82, 186-191. DOI: 10.1021/j100491a012.
- `Blanco1999`: Blanco ST, Velasco I, Rauzy E, Otín S. Fluid Phase Equilib. 161 (1999) 107-117. https://doi.org/10.1016/s0378-3812(99)00164-8
- `Blount1982`: Blount CW, Price LC. Final report DOE/ET/12145-1, Idaho State University, Pocatello (1982). https://doi.org/10.2172/5281520
- `Bohr1891`: Bohr C, Bock J. Ann. Phys. 280 (1891) 318-343. https://doi.org/10.1002/andp.18912801010
- `Bohr1899`: Bohr C. Ann. Phys. Chem. 68 (1899) 500-525. https://doi.org/10.1002/andp.18993040707
- `Bohr1910`: Bohr C. Z. Phys. Chem. 71 (1910) 47-50. https://doi.org/10.1515/zpch-1910-7104
- `Bottger2016`: Böttger A, Pérez-Salado Kamps Á, Maurer G. Fluid Phase Equilib. 407 (2016) 209-216. https://doi.org/10.1016/j.fluid.2015.03.041
- `Brasted1958`: Brasted RC, Hirayama C. J. Phys. Chem. 62 (1958) 125-126. As compiled in: Battino R (Ed.). Nitrogen and Air. IUPAC Solubility Data Series, Vol. 10. Pergamon Press, Oxford (1982).
- `Braun1900`: Braun L. Z. Phys. Chem. 33 (1900) 721-739. https://doi.org/10.1515/zpch-1900-3349
- `Briones1987`: Briones JA, Mullins JC, Thies MC, Kim BU. Fluid Phase Equilib. 36 (1987) 235-246. https://doi.org/10.1016/0378-3812(87)85026-4
- `Buch1926`: Buch K. Nordiska Kemistmötet, Helsingfors (1926) 184-192.
- `Bunsen1855`: Bunsen R. Philos. Mag. 9 (1855) 116-130, 181-201. https://doi.org/10.1080/14786445508641836;10.1080/14786445508641851
- `Burmakina1982`: Burmakina GV, Efanov LN, Shnet MA. Zh. Fiz. Khim. 56 (1982) 1159-1161.
- `Byrne1982`: Byrne, P.A., Stoessell, R.K., 1982. Methane solubilities in multisalt solutions. Geochimica et Cosmochimica Acta 46, 2395-2397. DOI: 10.1016/0016-7037(82)90210-1.
- `Carroll1997`: Carroll JJ, Jou FY, Mather AE. Fluid Phase Equilib. 140 (1997) 157-169. https://doi.org/10.1016/s0378-3812(97)00199-4
- `Carroll1998`: Carroll JJ, Jou F, Mather AE, Otto FD. Can. J. Chem. Eng. 76 (1998) 945-951. https://doi.org/10.1002/cjce.5450760512
- `Carvalho2015`: Carvalho PJ, Pereira LMC, Gonçalves NPF, Queimada AJ, Coutinho JAP. Fluid Phase Equilib. 388 (2015) 100-106. https://doi.org/10.1016/j.fluid.2014.12.043
- `Chabab2019`: Chabab S, Théveneau P, Corvisier J, Coquelet C, Paricaud P, Houriez C, El Ahmar E. Int. J. Greenh. Gas Control 91 (2019) 102825. https://doi.org/10.1016/j.ijggc.2019.102825
- `Chabab2020`: Chabab S, Théveneau P, Coquelet C, Corvisier J, Paricaud P. Int. J. Hydrogen Energy 45 (2020) 32206-32220. https://doi.org/10.1016/j.ijhydene.2020.08.192
- `Chabab2021b`: Chabab S, Ahmadi P, Théveneau P, Coquelet C, Chapoy A, Corvisier J, Paricaud P. J. Chem. Eng. Data 66 (2021) 609-620. https://doi.org/10.1021/acs.jced.0c00799
- `Chabab2024`: Chabab S, Kerkache H, Bouchkira I, Poulain M, Baudouin O, Moine É, Ducousso M, Hoang H, Galliéro G, Cézac P. Int. J. Hydrogen Energy 50 (2024) 648-658. https://doi.org/10.1016/j.ijhydene.2023.10.290
- `Chapoy2003`: Chapoy A, Coquelet C, Richon D. Fluid Phase Equilib. 214 (2003) 101-117. https://doi.org/10.1016/s0378-3812(03)00322-4
- `Chapoy2004`: Chapoy A, Mohammadi AH, Richon D, Tohidi B. Fluid Phase Equilib. 220 (2004) 113-121. https://doi.org/10.1016/j.fluid.2004.02.010 | Chapoy A, Mohammadi AH, Chareton A, Tohidi B, Richon D. Ind. Eng. Chem. Res. 43 (2004) 1794-1802. https://doi.org/10.1021/ie034232t | Chapoy A, Mohammadi AH, Tohidi B, Richon D. J. Chem. Eng. Data 49 (2004) 1110-1115. https://doi.org/10.1021/je049869d | Chapoy A, Mokraoui S, Valtz A, Richon D, Mohammadi AH, Tohidi B. Fluid Phase Equilib. 226 (2004) 213-220. https://doi.org/10.1016/j.fluid.2004.08.040
- `Chapoy2005`: Chapoy A, Mohammadi AH, Tohidi B, Valtz A, Richon D. Ind. Eng. Chem. Res. 44 (2005) 7567-7574. https://doi.org/10.1021/ie050201h | Chapoy A, Mohammadi AH, Tohidi B, Richon D. J. Chem. Eng. Data 50 (2005) 1157-1161. https://doi.org/10.1021/je049615s
- `Choudhary1982`: Choudhary VR, Parande MG, Brahme PH. Ind. Eng. Chem. Fundam. 21 (1982) 472-474. https://doi.org/10.1021/i100008a027
- `Christoff1906`: Christoff A. Z. Phys. Chem. 55 (1906) 622-634. https://doi.org/10.1515/zpch-1906-5537
- `Clarke1971`: Clarke ECW, Glew DN. Can. J. Chem. 49 (1971) 691-698. https://doi.org/10.1139/v71-116
- `Claussen1952`: Claussen WF, Polglase MF. J. Am. Chem. Soc. 74 (1952) 4817-4819. https://doi.org/10.1021/ja01139a026
- `Clever1957`: Clever HL, Battino R, Saylor JH, Gross PM. J. Phys. Chem. 61 (1957) 1078-1082. As compiled in: Battino R (Ed.). Nitrogen and Air. IUPAC Solubility Data Series, Vol. 10. Pergamon Press, Oxford (1982).
- `Coan1971`: Coan CR, King AD. J. Am. Chem. Soc. 93 (1971) 1857-1862. https://doi.org/10.1021/ja00737a004
- `Cosgrove1981`: Cosgrove BA, Walkley J. J. Chromatogr. 216 (1981) 161-167. https://doi.org/10.1016/s0021-9673(00)82344-4
- `Cramer1982`: Cramer SD. U.S. Bureau of Mines Report of Investigations RI 8706, Avondale (1982).
- `Crovetto1982`: Crovetto R, Fernández-Prini R, Japas ML. J. Chem. Phys. 76 (1982) 1077-1086. https://doi.org/10.1063/1.443074
- `Crovetto1992`: Crovetto R, Wood RH. Fluid Phase Equilib. 74 (1992) 271-288. https://doi.org/10.1016/0378-3812(92)85067-i
- `Crozier1974`: Crozier TE, Yamamoto S. J. Chem. Eng. Data 19 (1974) 242-244. https://doi.org/10.1021/je60062a007
- `Culberson1950`: Culberson OL, Horn AB, McKetta JJ. J. Pet. Technol. 2 (1950) 1-6. https://doi.org/10.2118/950001-g
- `Culberson1950b`: Culberson OL, McKetta JJ. J. Pet. Technol. 2 (1950) 319-322. https://doi.org/10.2118/950319-g
- `Culberson1951`: Culberson OL, McKetta JJ. J. Pet. Technol. 3 (1951) 223-226. https://doi.org/10.2118/951223-g
- `Curry1938`: Curry J, Hazelton CL. J. Am. Chem. Soc. 60 (1938) 2771-2773. https://doi.org/10.1021/ja01278a064
- `Czerski1962`: Czerski L, Czaplinski A. Ann. Soc. Chim. Polon. 36 (1962) 1827-1834. As compiled in: Hayduk W (Ed.). Ethane. IUPAC Solubility Data Series, Vol. 9. Pergamon Press, Oxford (1982).
- `Dalmolin2006`: Dalmolin I, Skovroinski E, Biasi A, Corazza ML, Dariva C, Oliveira JV. Fluid Phase Equilib. 245 (2006) 193-200. https://doi.org/10.1016/j.fluid.2006.04.017
- `Danneil1967`: Danneil A, Tödheide K, Franck EU. Chem. Ing. Tech. 39 (1967) 816-822. https://doi.org/10.1002/cite.330391309
- `Dede1926`: Dede L, Becker T. Z. Anorg. Allg. Chem. 152 (1926) 185-196. https://doi.org/10.1002/zaac.19261520120
- `DeVaney1978`: DeVaney W, Berryman JM, Kao PL, Eakin BE. Gas Processors Association Research Report RR-30, Tulsa (1978).
- `deWet1964`: de Wet WJ. J. S. Afr. Chem. Inst. 17 (1964) 9-17.
- `Dhima1998`: Dhima A, de Hemptinne JC, Moracchini G. Fluid Phase Equilib. 145 (1998) 129-150. https://doi.org/10.1016/s0378-3812(97)00211-2
- `Dhima1999`: Dhima A, de Hemptinne JC, Jose J. Ind. Eng. Chem. Res. 38 (1999) 3144-3161. https://doi.org/10.1021/ie980768g
- `Dohrn1993`: Dohrn R, Bünz AP, Devlieghere F, Thelen D. Fluid Phase Equilib. 83 (1993) 149-158. https://doi.org/10.1016/0378-3812(93)87017-u
- `dosSantos2020`: dos Santos PF, André L, Ducousso M, Contamine F, Cézac P. J. Chem. Eng. Data 65 (2020) 3230-3239. https://doi.org/10.1021/acs.jced.0c00230
- `dosSantos2021`: dos Santos PF, André L, Ducousso M, Lassin A, Contamine F, Lach A, Parmentier M, Cézac P. Chem. Geol. 582 (2021) 120443. https://doi.org/10.1016/j.chemgeo.2021.120443
- `Douglas1964`: Douglas E. J. Phys. Chem. 68 (1964) 169-174. As compiled in: Battino R (Ed.). Nitrogen and Air. IUPAC Solubility Data Series, Vol. 10. Pergamon Press, Oxford (1982).
- `Drummond1981`: Drummond SE. PhD thesis, Pennsylvania State University, University Park (1981).
- `DSouza1988`: D'Souza R, Patrick JR, Teja AS. Can. J. Chem. Eng. 66 (1988) 319-323. https://doi.org/10.1002/cjce.5450660221
- `Duffy1961`: Duffy JR, Smith NO, Nagy B. Geochim. Cosmochim. Acta 24 (1961) 23-31. https://doi.org/10.1016/0016-7037(61)90004-7
- `Eichelberger1955`: Eichelberger WC. Ind. Eng. Chem. 47 (1955) 2223-2228. https://doi.org/10.1021/ie50550a053
- `Ellis1959`: Ellis AJ. Am. J. Sci. 257 (1959) 217-234. https://doi.org/10.2475/ajs.257.3.217
- `Ellis1963`: Ellis AJ, Golding RM. Am. J. Sci. 261 (1963) 47-60. https://doi.org/10.2475/ajs.261.1.47
- `ElMaghraby2012`: El-Maghraby, R.M., Pentland, C.H., Iglauer, S., Blunt, M.J. (2012). A fast method to equilibrate carbon dioxide with brine at high pressure and elevated temperature including solubility measurements. The Journal of Supercritical Fluids 62, 55-59. DOI: 10.1016/j.supflu.2011.11.002.
- `Eucken1950`: Eucken A, Hertzberg G. Z. Phys. Chem. 195 (1950) 1-23. https://doi.org/10.1515/zpch-1950-19502
- `Farhi1963`: Farhi LE, Edwards AWT, Homma T. J. Appl. Physiol. 18 (1963) 97-106. https://doi.org/10.1152/jappl.1963.18.1.97
- `Feillolay1972`: Feillolay A, Lucas M. J. Phys. Chem. 76 (1972) 3068-3072. https://doi.org/10.1021/j100665a028
- `Findlay1910`: Findlay A, Creighton HJM. J. Chem. Soc. Trans. 97 (1910) 536-561. https://doi.org/10.1039/ct9109700536
- `Findlay1912`: Findlay A, Shen B. J. Chem. Soc. Trans. 101 (1912) 1459-1468. https://doi.org/10.1039/ct9120101459
- `Findlay1913`: Findlay A, Williams T. J. Chem. Soc. Trans. 103 (1913) 636-645. https://doi.org/10.1039/ct9130300636
- `Findlay1915`: Findlay A, Howell OR. J. Chem. Soc. Trans. 107 (1915) 282-284. https://doi.org/10.1039/ct9150700282
- `Fonseca2007`: Fonseca IMA, Almeida JPB, Fachada HC. J. Chem. Thermodyn. 39 (2007) 1407-1411. https://doi.org/10.1016/j.jct.2007.05.013
- `Fonseca2012`: Fonseca JMS, von Solms N. Fluid Phase Equilib. 329 (2012) 55-62. https://doi.org/10.1016/j.fluid.2012.05.024
- `Fox1909`: Fox CJJ. Trans. Faraday Soc. 5 (1909) 68-87. https://doi.org/10.1039/tf9090500068
- `Frost2014`: Frost M, Karakatsani E, von Solms N, Richon D, Kontogeorgis GM. J. Chem. Eng. Data 59 (2014) 961-967. https://doi.org/10.1021/je400684k
- `Gamsjager1969`: Gamsjäger H, Schindler P. Helv. Chim. Acta 52 (1969) 1395-1402. https://doi.org/10.1002/hlca.19690520603
- `Gao1997`: Gao J, Zheng DQ, Guo TM. J. Chem. Eng. Data 42 (1997) 69-73. https://doi.org/10.1021/je960275n
- `Gaudette2007`: Gaudette J, Servio P. J. Chem. Eng. Data 52 (2007) 1449-1451. https://doi.org/10.1021/je7001286
- `Geffcken1904`: Geffcken G. Z. Phys. Chem. 49 (1904) 257-302. https://doi.org/10.1515/zpch-1904-4925
- `Gerecke1969`: Gerecke J. Dissertation, Technische Hochschule für Chemie Leuna-Merseburg (1969).
- `Gerecke1971`: Gerecke J, Bittrich HJ. Wiss. Z. Tech. Hochsch. Chem. Leuna-Merseburg 13 (1971) 115-122.
- `Gilbert2016`: Gilbert K, Bennett PC, Wolfe W, Zhang T, Romanak KD. Appl. Geochem. 67 (2016) 59-67. https://doi.org/10.1016/j.apgeochem.2016.02.002
- `Gillespie1980`: Gillespie PC, Wilson GM. Gas Processors Association Research Report RR-41, Tulsa (1980).
- `Gillespie1980b`: Gillespie PC, Wilson GM. Gas Processors Association Research Report RR-41, Tulsa (1980).
- `Gillespie1982`: Gillespie PC, Wilson GM. Gas Processors Association Research Report RR-48, Tulsa (1982).
- `Goodman1931`: Goodman JB, Krase NW. Ind. Eng. Chem. 23 (1931) 401-404. https://doi.org/10.1021/ie50256a015
- `Gordon1977`: Gordon LI, Cohen Y, Standley DR. Deep-Sea Res. 24 (1977) 937-941. https://doi.org/10.1016/0146-6291(77)90563-x
- `Guo2014`: Guo H, Chen Y, Hu Q, Lu W, Ou W, Geng L. Fluid Phase Equilib. 382 (2014) 70-79. https://doi.org/10.1016/j.fluid.2014.08.032
- `Guo2016`: Guo H, Huang Y, Chen Y, Zhou Q. J. Chem. Eng. Data 61 (2016) 466-474. https://doi.org/10.1021/acs.jced.5b00651
- `Haghtalab2015`: Haghtalab A, Mohammadi M, Fakhroueian Z. Fluid Phase Equilib. 392 (2015) 33-42. https://doi.org/10.1016/j.fluid.2015.02.012
- `Hahnel1920`: Hähnel O. Centralbl. Mineral. Geol. Palaeontol. (1920) 25-32.
- `Han2011`: Han X, Yu Z, Qu J, Qi T, Guo W, Zhang G. J. Chem. Eng. Data 56 (2011) 1213-1219. https://doi.org/10.1021/je1011168
- `Harned1943`: Harned HS, Davis R. J. Am. Chem. Soc. 65 (1943) 2030-2037. https://doi.org/10.1021/ja01250a059
- `Hassanpouryouzband2019`: Hassanpouryouzband A, Farahani MV, Yang J, Tohidi B, Chuvilin E, Istomin V, Bukhanov B. Ind. Eng. Chem. Res. 58 (2019) 3377-3394. https://doi.org/10.1021/acs.iecr.8b04352
- `Hawkins1936`: Hawkins JA, Shilling CW. J. Biol. Chem. 113 (1936) 273-278. https://doi.org/10.1016/s0021-9258(18)74912-0
- `Hayashi2014`: Hayashi Y. J. Jpn. Pet. Inst. 57 (2014) 125-132. https://doi.org/10.1627/jpi.57.125
- `He1993`: He S, Morse JW. Geochim. Cosmochim. Acta 57 (1993) 3533-3554. https://doi.org/10.1016/0016-7037(93)90137-l
- `Hoballah2017`: Hoballah R. PhD thesis, Imperial College London (2017). https://doi.org/10.25560/61397
- `Hou2013a`: Hou SX, Maitland GC, Trusler JPM. J. Supercrit. Fluids 73 (2013) 87-96. https://doi.org/10.1016/j.supflu.2012.11.011
- `Hou2013b`: Hou SX, Maitland GC, Trusler JPM. J. Supercrit. Fluids 78 (2013) 78-88. https://doi.org/10.1016/j.supflu.2013.03.022
- `Howlader2017`: Howlader MS, French WT, Toghiani H, Hartenbower B, Pearson L, DuBien J, Rai N. J. Chem. Thermodyn. 104 (2017) 252-260. https://doi.org/10.1016/j.jct.2016.09.035
- `Hsu1971`: Hsu CC, Barton JR. J. Chem. Eng. Data 16 (1971) 93-95. https://doi.org/10.1021/je60048a020
- `Hufner1907`: Hüfner G. Z. Phys. Chem. 57 (1907) 611-625. https://doi.org/10.1515/zpch-1907-5733
- `Ipatev1934`: Ipat'ev VV, Teodorovich VP. Zh. Obshch. Khim. 4 (1934) 395.
- `Jackson1995`: Jackson K, Bowman LE, Fulton JL. Anal. Chem. 67 (1995) 2368-2372. https://doi.org/10.1021/ac00110a007
- `Jacob2016`: Jacob R, Saylor BZ. Chem. Geol. 424 (2016) 86-95. https://doi.org/10.1016/j.chemgeo.2016.01.013
- `Jia2019`: Jia T, Bi S, Wu J. Fluid Phase Equilib. 485 (2019) 16-22. https://doi.org/10.1016/j.fluid.2018.11.035
- `Jooss2026`: Jooss Y, Austegard A, Stang JH, Røe IT, Strøm B, Aasen A. Fluid Phase Equilib. 599 (2026) 114516. https://doi.org/10.1016/j.fluid.2025.114516
- `Kalaida1980`: Kalaida YA, Katkov YD, Kuznetsov VA, Lastovtsev AY, Lastochkin AP, Sysoev VS. Sov. At. Energy 48 (1980) 102-106. https://doi.org/10.1007/bf01121283
- `Kapustinsky1941`: Kapustinsky AF, Anvaer BI. C. R. Acad. Sci. URSS 30 (1941) 625-628.
- `Kastanidis2018`: Kastanidis P, Michalis VK, Romanos GE, Stubos AK, Economou IG, Tsimpanogiannis IN. J. Chem. Eng. Data 63 (2018) 1027-1035. https://doi.org/10.1021/acs.jced.7b00777
- `Kennan1990`: Kennan RP, Pollack GL. J. Chem. Phys. 93 (1990) 2724-2735. https://doi.org/10.1063/1.458911
- `Khanikof1867`: Khanikof N, Louguinine V. Ann. Chim. Phys. 11 (1867) 412-433.
- `Kiepe2002`: Kiepe J, Horstmann S, Fischer K, Gmehling J. Ind. Eng. Chem. Res. 41 (2002) 4393-4398. https://doi.org/10.1021/ie020154i
- `Kiepe2003`: Kiepe J, Horstmann S, Fischer K, Gmehling J. Ind. Eng. Chem. Res. 42 (2003) 5392-5398. https://doi.org/10.1021/ie030386x
- `King1992`: King MB, Mubarak A, Kim JD, Bott TR. J. Supercrit. Fluids 5 (1992) 296-302. https://doi.org/10.1016/0896-8446(92)90021-b
- `Kling1991`: Kling G, Maurer G. J. Chem. Thermodyn. 23 (1991) 531-541. https://doi.org/10.1016/s0021-9614(05)80095-3
- `Klots1963`: Klots CE, Benson BB. J. Mar. Res. 21 (1963) 48-57.
- `Kobayashi1953`: Kobayashi R, Katz D. Ind. Eng. Chem. 45 (1953) 440-446. https://doi.org/10.1021/ie50518a051
- `Kobe1935`: Kobe KA, Williams JS. Ind. Eng. Chem. Anal. Ed. 7 (1935) 37-38. https://doi.org/10.1021/ac50093a017
- `Koschel2006`: Koschel D, Coxam JY, Rodier L, Majer V. Fluid Phase Equilib. 247 (2006) 107-120. https://doi.org/10.1016/j.fluid.2006.06.006
- `Koschel2013`: Koschel D, Coxam JY, Majer V. Ind. Eng. Chem. Res. 52 (2013) 14483-14491. https://doi.org/10.1021/ie401947h
- `Kozintseva1964`: Kozintseva TN. Geokhimiya 8 (1964) 758-765. As compiled in: Fogg PGT, Young CL (Eds.). Hydrogen Sulfide, Deuterium Sulfide and Hydrogen Selenide. IUPAC Solubility Data Series, Vol. 32. Pergamon Press, Oxford (1988).
- `Krader1987`: Krader T, Franck EU. Ber. Bunsenges. Phys. Chem. 91 (1987) 627-634. https://doi.org/10.1002/bbpc.19870910610
- `Kresheck1965`: Kresheck GC, Schneider H, Scheraga HA. J. Phys. Chem. 69 (1965) 3132-3144. https://doi.org/10.1021/j100893a054
- `Kritschewsky1935`: Kritschewsky IR, Shaworonkoff NM, Aepelbaum VA. Z. Phys. Chem. 175 (1935) 232-238. https://doi.org/10.1515/zpch-1935-17518
- `Kunerth1922`: Kunerth W. Phys. Rev. 19 (1922) 512-524. https://doi.org/10.1103/physrev.19.512
- `Lannung1960`: Lannung A, Gjaldbæk JC. Acta Chem. Scand. 14 (1960) 1124-1128. https://doi.org/10.3891/acta.chem.scand.14-1124
- `LaraCruz2021`: Lara Cruz J, Neyrolles E, Contamine F, Cézac P. J. Chem. Eng. Data 66 (2021) 249-261. https://doi.org/10.1021/acs.jced.0c00592
- `LeBreton1964`: Le Breton JG, McKetta JJ. Hydrocarbon Process. Pet. Refiner 43 (1964) 136-138. As compiled in: Hayduk W (Ed.). Propane, Butane and 2-Methylpropane. IUPAC Solubility Data Series, Vol. 24. Pergamon Press, Oxford (1986).
- `Lee1977`: Lee JI, Mather AE. Ber. Bunsenges. Phys. Chem. 81 (1977) 1020-1023. https://doi.org/10.1002/bbpc.19770811029
- `Lekvam1997`: Lekvam K, Bishnoi PR. Fluid Phase Equilib. 131 (1997) 297-309. https://doi.org/10.1016/s0378-3812(96)03229-3
- `Li1971`: Li YH, Tsui TF. J. Geophys. Res. 76 (1971) 4203-4207. https://doi.org/10.1029/jc076i018p04203
- `Li2018`: Li Y, Chen X, Huang W, Yang J. J. Chem. Thermodyn. 122 (2018) 133-141. https://doi.org/10.1016/j.jct.2018.03.009
- `Liu2011`: Liu Y, Hou M, Yang G, Han B. J. Supercrit. Fluids 56 (2011) 125-129. https://doi.org/10.1016/j.supflu.2010.12.003
- `Liu2021`: Liu B, Mahmood BS, Mohammadian E, Khaksar Manshad A, Rosli NR, Ostadhassan M. Energies 14 (2021) 7222. https://doi.org/10.3390/en14217222
- `Lucile2012`: Lucile F, Cézac P, Contamine F, Serin JP, Houssin D, Arpentinier P. J. Chem. Eng. Data 57 (2012) 784-789. https://doi.org/10.1021/je200991x
- `Luo2017`: Luo X, Su L, Gao H, Wu X, Idem RO, Tontiwachwuthikul P, Liang Z. J. Chem. Eng. Data 62 (2017) 129-140. https://doi.org/10.1021/acs.jced.6b00504
- `Mackenzie1877`: Mackenzie JJ. Ann. Phys. 237 (1877) 438-451. https://doi.org/10.1002/andp.18772370709
- `Malinin1959`: Malinin SD. Geokhimiya (1959) 235-245.
- `Malinin1972`: Malinin SD, Savelyeva NI. Geokhimiya (1972) 643-653.
- `Malinin1975`: Malinin SD, Kurovskaya NA. Geochem. Int. 12 (1975) 199-201.
- `Markham1941`: Markham AE, Kobe KA. J. Am. Chem. Soc. 63 (1941) 449-454. https://doi.org/10.1021/ja01847a027
- `Matous1969`: Matouš J, Šobr J, Novák JP, Pick J. Collect. Czech. Chem. Commun. 34 (1969) 3982-3985. https://doi.org/10.1135/cccc19693982
- `McAuliffe1963`: McAuliffe C. Nature 200 (1963) 1092-1093. https://doi.org/10.1038/2001092a0
- `McAuliffe1966`: McAuliffe C. J. Phys. Chem. 70 (1966) 1267-1275. https://doi.org/10.1021/j100876a049
- `McGee1981`: McGee KA, Susak NJ, Sutton AJ, Haas JL. U.S. Geol. Surv. Open-File Rep. (1981). https://doi.org/10.3133/ofr811294
- `McKee1953`: McKee Jr OL. PhD thesis, Purdue University (1953). As compiled in: Battino R (Ed.). Nitrogen and Air. IUPAC Solubility Data Series, Vol. 10. Pergamon Press, Oxford (1982).
- `McLauchlan1903`: McLauchlan WH. Z. Phys. Chem. 44 (1903) 600-633. https://doi.org/10.1515/zpch-1903-4432
- `Messabeb2016`: Messabeb H, Contamine F, Cézac P, Serin JP, Gaucher EC. J. Chem. Eng. Data 61 (2016) 3573-3584. https://doi.org/10.1021/acs.jced.6b00505
- `Messabeb2017`: Messabeb H, Contamine F, Cézac P, Serin JP, Pouget C, Gaucher EC. J. Chem. Eng. Data 62 (2017) 4228-4234. https://doi.org/10.1021/acs.jced.7b00591
- `Meyer2015`: Meyer CW, Harvey AH. AIChE J. 61 (2015) 2913-2925. https://doi.org/10.1002/aic.14818
- `Michels1936`: Michels A, Gerver J, Bijl A. Physica 3 (1936) 797-808. https://doi.org/10.1016/s0031-8914(36)80353-x
- `Mishnina1961`: Mishnina TA, Avdeeva OI, Bozhovskaya TK. Mater. Vses. Nauchno-Issled. Geol. Inst. 46 (1961) 93-110. As compiled in: Battino R (Ed.). Nitrogen and Air. IUPAC Solubility Data Series, Vol. 10. Pergamon Press, Oxford (1982). Also in: Hayduk W (Ed.). Ethane. IUPAC Solubility Data Series, Vol. 9. Pergamon Press, Oxford (1982).
- `Mishnina1962`: Mishnina TA, Avdeeva OI, Bozhovskaya TK. Inf. Sb. Vses. Nauchno-Issled. Geol. Inst. 56 (1962) 137-145. As compiled in: Clever HL, Young CL (Eds.). Methane. IUPAC Solubility Data Series, Vol. 27/28. Pergamon Press, Oxford (1987).
- `Mohammadi2004`: Mohammadi AH, Chapoy A, Tohidi B, Richon D. Ind. Eng. Chem. Res. 43 (2004) 5418-5424. https://doi.org/10.1021/ie049747e | Mohammadi AH, Chapoy A, Richon D, Tohidi B. Ind. Eng. Chem. Res. 43 (2004) 7148-7162. https://doi.org/10.1021/ie049843f
- `Mohammadi2005`: Mohammadi AH, Chapoy A, Tohidi B, Richon D. J. Chem. Eng. Data 50 (2005) 541-545. https://doi.org/10.1021/je049676q
- `Mohammadian2015`: Mohammadian E, Hamidi H, Asadullah M, Azdarpour A, Motamedi S, Junin R. J. Chem. Eng. Data 60 (2015) 2042-2049. https://doi.org/10.1021/je501172d
- `Morgan1930`: Morgan JLR, Pyne HR. J. Phys. Chem. 34 (1930) 1578-1582. https://doi.org/10.1021/j150313a017
- `Morgan1931`: Morgan OM, Maass O. Can. J. Res. 5 (1931) 162-199. https://doi.org/10.1139/cjr31-062
- `Morrison1948`: Morrison TJ, Billett F. J. Chem. Soc. (1948) 2033. https://doi.org/10.1039/jr9480002033
- `Morrison1952`: Morrison TJ, Billett F. J. Chem. Soc. (1952) 3819. https://doi.org/10.1039/jr9520003819
- `Moudgil1974`: Moudgil BM, Somasundaran P, Lin IJ. Rev. Sci. Instrum. 45 (1974) 406-409. https://doi.org/10.1063/1.1686640
- `Moudgil1974b`: Moudgil BM, Somasundaran P, Lin IJ. Rev. Sci. Instrum. 45 (1974) 406-409. https://doi.org/10.1063/1.1686640
- `Mousavi2024`: Mousavi R, Chapoy A, Burgass R. Greenh. Gases Sci. Technol. 14 (2024) 791-828. https://doi.org/10.1002/ghg.2298
- `Muccitelli1980`: Muccitelli JA, Wen WY. J. Solution Chem. 9 (1980) 141-161. https://doi.org/10.1007/bf00644485
- `Muller1913`: Müller C. Z. Phys. Chem. 81 (1913) 483-503. https://doi.org/10.1515/zpch-1913-8127
- `Muller1988`: Müller G, Bender E, Maurer G. Ber. Bunsenges. Phys. Chem. 92 (1988) 148-160. https://doi.org/10.1002/bbpc.198800036
- `Muromachi2015`: Muromachi S, Shijima A, Miyamoto H, Ohmura R. J. Chem. Thermodyn. 85 (2015) 94-100. https://doi.org/10.1016/j.jct.2015.01.008
- `Murray1969`: Murray CN, Riley JP, Wilson TRS. Deep-Sea Res. 16 (1969) 297-310. https://doi.org/10.1016/0011-7471(69)90020-5
- `Murray1971`: Murray CN, Riley JP. Deep-Sea Res. 18 (1971) 533-541. https://doi.org/10.1016/0011-7471(71)90077-5
- `Nahoczky1933`: Nahoczky A. Banyasz. Kohasz. Lapok 66 (1933) 332-335. As compiled in: Scharlin P (Ed.). Carbon Dioxide in Water and Aqueous Electrolyte Solutions. IUPAC Solubility Data Series, Vol. 62. Oxford University Press, Oxford (1996).
- `Namiot1961`: Namiot AY. Zh. Strukt. Khim. 2 (1961) 408-417. As compiled in: Clever HL, Young CL (Eds.). Methane. IUPAC Solubility Data Series, Vol. 27/28. Pergamon Press, Oxford (1987). Also in: Hayduk W (Ed.). Propane, Butane and 2-Methylpropane. IUPAC Solubility Data Series, Vol. 24. Pergamon Press, Oxford (1986). https://doi.org/10.1007/bf00932982
- `Namiot1979`: Namiot AY, Skripka VG, Ashmyan KD. Geokhimiya (1979) 147-149. As compiled in: Clever HL, Young CL (Eds.). Methane. IUPAC Solubility Data Series, Vol. 27/28. Pergamon Press, Oxford (1987).
- `Namiot1991`: Namiot AY. Solubility of Gases in Water. Nedra, Moscow (1991). Values of Oleinik.
- `Nighswander1989`: Nighswander JA, Kalogerakis N, Mehrotra AK. J. Chem. Eng. Data 34 (1989) 355-360. https://doi.org/10.1021/je00057a027
- `Novak1961`: Novák J, Fried V, Pick J. Collect. Czech. Chem. Commun. 26 (1961) 2266-2270. https://doi.org/10.1135/cccc19612266
- `Olds1942`: Olds RH, Sage BH, Lacey WN. Ind. Eng. Chem. 34 (1942) 1223-1227. https://doi.org/10.1021/ie50394a018
- `Onda1970`: Onda K, Sada E, Kobayashi T, Kito S, Ito K. J. Chem. Eng. Jpn. 3 (1970) 18-24. https://doi.org/10.1252/jcej.3.18
- `Orcutt1937`: Orcutt FS, Seevers MH. J. Biol. Chem. 117 (1937) 501-507. https://doi.org/10.1016/s0021-9258(18)74550-x
- `OSullivan1966`: O'Sullivan TD, Smith NO, Nagy B. Geochim. Cosmochim. Acta 30 (1966) 617-619. https://doi.org/10.1016/0016-7037(66)90015-9
- `OSullivan1970`: O'Sullivan TD, Smith NO. J. Phys. Chem. 74 (1970) 1460-1466. https://doi.org/10.1021/j100702a012
- `Ou2015`: Ou W, Geng L, Lu W, Guo H, Qu K, Mao P. Fluid Phase Equilib. 391 (2015) 18-30. https://doi.org/10.1016/j.fluid.2015.01.025
- `Passauer1931`: Passauer H. Feuerungstechnik 19 (1931) 142-145. As compiled in: Scharlin P (Ed.). Carbon Dioxide in Water and Aqueous Electrolyte Solutions. IUPAC Solubility Data Series, Vol. 62. Oxford University Press, Oxford (1996).
- `PerezSaladoKamps2007`: Perez-Salado Kamps, A. (2007). J. Chem. Eng. Data 52, 817. DOI: 10.1021/je060430q.
- `Pokki2018`: Pokki JP, Lê HQ, Uusi-Kyyny P, Sixta H, Alopaeus V. J. Chem. Eng. Data 63 (2018) 4381-4391. https://doi.org/10.1021/acs.jced.8b00451
- `Portier2005`: Portier S, Rochelle C. Chem. Geol. 217 (2005) 187-199. https://doi.org/10.1016/j.chemgeo.2004.12.007
- `Postigo1987`: Postigo MA, Katz M. J. Solution Chem. 16 (1987) 1015-1024. https://doi.org/10.1007/bf00652585
- `Poulain2019`: Poulain, M.; Messabeb, H.; Lach, A.; Contamine, F.; Cézac, P.; Serin, J.P.; Dupin, J.C.; Martinez, H. (2019). J. Chem. Eng. Data 64(6), 2497-2503. DOI: 10.1021/acs.jced.9b00023.
- `Power1970`: Power GG, Stegall H. J. Appl. Physiol. 29 (1970) 145-149. https://doi.org/10.1152/jappl.1970.29.2.145
- `Pradhan2025`: Pradhan S, Bhattacherjee R, Aichele C, Bikkina P. Chem. Eng. J. 507 (2025) 160401. https://doi.org/10.1016/j.cej.2025.160401
- `Pray1952`: Pray HA, Schweickert CE, Minnich BH. Ind. Eng. Chem. 44 (1952) 1146-1151. https://doi.org/10.1021/ie50509a058
- `Pray1952b`: Pray HA, Schweickert CE, Minnich BH. Ind. Eng. Chem. 44 (1952) 1146-1151. https://doi.org/10.1021/ie50509a058
- `Price1979`: Price LC. AAPG Bull. 63 (1979) 1527-1533. https://doi.org/10.1306/2f9185e0-16ce-11d7-8645000102c1865d
- `Prutton1945`: Prutton CF, Savage RL. J. Am. Chem. Soc. 67 (1945) 1550-1554. https://doi.org/10.1021/ja01225a047
- `Prytz1895`: Prytz K, Holst H. Ann. Phys. Chem. 54 (1895) 130-138. https://doi.org/10.1002/j.0003-3804.1895.tb00009.x
- `Qin2008`: Qin J, Rosenbauer RJ, Duan Z. J. Chem. Eng. Data 53 (2008) 1246-1249. https://doi.org/10.1021/je700473e
- `Reamer1943`: Reamer HH, Olds RH, Sage BH, Lacey WN. Ind. Eng. Chem. 35 (1943) 790-793. https://doi.org/10.1021/ie50403a012
- `Reamer1944`: Reamer HH, Olds RH, Sage BH, Lacey WN. Ind. Eng. Chem. 36 (1944) 381-383. https://doi.org/10.1021/ie50412a024
- `Reamer1952`: Reamer HH, Sage BH, Lacey WN. Ind. Eng. Chem. 44 (1952) 609-615. https://doi.org/10.1021/ie50507a049
- `Rettich1981`: Rettich TR, Handa YP, Battino R, Wilhelm E. J. Phys. Chem. 85 (1981) 3230-3237. https://doi.org/10.1021/j150622a006
- `Rettich1984`: Rettich TR, Battino R, Wilhelm E. J. Solution Chem. 13 (1984) 335-348. https://doi.org/10.1007/bf00645706
- `Rettich2024`: Rettich TR, Battino R, Wilhelm E. J. Solution Chem. 53 (2024) 28-42. https://doi.org/10.1007/s10953-023-01289-w
- `Rice1976`: Rice PA, Gale RP, Barduhn AJ. J. Chem. Eng. Data 21 (1976) 204-206. https://doi.org/10.1021/je60069a021
- `Rigby1968`: Rigby M, Prausnitz JM. J. Phys. Chem. 72 (1968) 330-334. https://doi.org/10.1021/j100847a064
- `Romero2014`: Romero CM, Garzon LC, Blanco LH, Suarez AF. J. Solution Chem. 43 (2014) 1147-1155. https://doi.org/10.1007/s10953-014-0188-x
- `Ruetschi1966`: Ruetschi P, Amlie RF. J. Phys. Chem. 70 (1966) 718-723. https://doi.org/10.1021/j100875a018
- `Rumpf1994`: Rumpf B, Nicolaisen H, Öcal C, Maurer G. J. Solution Chem. 23 (1994) 431-448. https://doi.org/10.1007/bf00973113
- `Sachs1995`: Sachs W, Meyn V. Colloids Surf. A 94 (1995) 291-301. https://doi.org/10.1016/0927-7757(94)03008-1
- `Saddington1934`: Saddington AW, Krase NW. J. Am. Chem. Soc. 56 (1934) 353-361. https://doi.org/10.1021/ja01317a024
- `Sako1991`: Sako T, Sugeta T, Nakazawa N, Okubo T, Sato M, Taguchi T, Hiaki T. J. Chem. Eng. Jpn. 24 (1991) 449-455. https://doi.org/10.1252/jcej.24.449
- `Salomaa1969`: Salomaa P, Vesala A, Vesala S. Acta Chem. Scand. 23 (1969) 2107-2115. As compiled in: Scharlin P (Ed.). Carbon Dioxide in Water and Aqueous Electrolyte Solutions. IUPAC Solubility Data Series, Vol. 62. Oxford University Press, Oxford (1996). https://doi.org/10.3891/acta.chem.scand.23-2107
- `SanchezVicente2022`: Sanchez-Vicente Y, Trusler JPM. Energies 15 (2022) 3936. https://doi.org/10.3390/en15113936
- `Sander1911`: Sander W. Z. Phys. Chem. 78 (1911) 513-549. https://doi.org/10.1515/zpch-1911-7833
- `Savary2012`: Savary V, Berger G, Dubois M, Lacharpagne JC, Pages A, Thibeau S, Lescanne M. Int. J. Greenh. Gas Control 10 (2012) 123-133. https://doi.org/10.1016/j.ijggc.2012.05.021
- `Schroder1969`: Schröder W. Z. Naturforsch. B 24 (1969) 500-508. As compiled in: Clever HL, Young CL (Eds.). Methane. IUPAC Solubility Data Series, Vol. 27/28. Pergamon Press, Oxford (1987). https://doi.org/10.1515/znb-1969-0504
- `Schuler2012`: Schüler N, Hecht K, Kraut M, Dittmeyer R. J. Chem. Eng. Data 57 (2012) 2304-2308. https://doi.org/10.1021/je300332b
- `Sechenov1892`: Sechenov IM. Ann. Chim. Phys. 25 (1892) 226-270.
- `Selleck1952`: Selleck FT, Carmichael LT, Sage BH. Ind. Eng. Chem. 44 (1952) 2219-2226. https://doi.org/10.1021/ie50513a064
- `Serra2006`: Serra MCC, Pessoa FLP, Palavra AMF. J. Chem. Thermodyn. 38 (2006) 1629-1633. https://doi.org/10.1016/j.jct.2006.03.019
- `Servio2001`: Servio P, Englezos P. Fluid Phase Equilib. 190 (2001) 127-134. https://doi.org/10.1016/s0378-3812(01)00598-2
- `Shagiakhmetov1981`: Shagiakhmetov RA, Tarzimanov AA. Deposited document SPSTL 200 khp (1981, deposited 1982).
- `Shchennikova1957`: Shchennikova MK, Devyatykh GG, Korshunov IA. J. Appl. Chem. USSR 30 (1957) 881-886.
- `Shedlovsky1935`: Shedlovsky T, MacInnes DA. J. Am. Chem. Soc. 57 (1935) 1705-1710. https://doi.org/10.1021/ja01312a064
- `Shoor1969`: Shoor SK, Walker RD, Gubbins KE. J. Phys. Chem. 73 (1969) 312-317. https://doi.org/10.1021/j100722a006
- `SiqueiraCampos2009`: Siqueira Campos CEP, Villardi HGD, Pessoa FLP, Uller AMC. J. Chem. Eng. Data 54 (2009) 2881-2886. https://doi.org/10.1021/je800966f
- `SiqueiraCampos2010`: Siqueira Campos CEP, Penello JR, Pellegrini Pessoa FL, Cohen Uller AM. J. Chem. Eng. Data 55 (2010) 2576-2580. https://doi.org/10.1021/je9007958
- `Smith1962`: Smith NO, Kelemen S, Nagy B. Geochim. Cosmochim. Acta 26 (1962) 921-926. https://doi.org/10.1016/0016-7037(62)90066-2
- `Song1987`: Song KY, Kobayashi R. SPE Form. Eval. 2 (1987) 500-508. https://doi.org/10.2118/15905-pa
- `Song1994`: Song KY, Kobayashi R. Fluid Phase Equilib. 95 (1994) 281-298. https://doi.org/10.1016/0378-3812(94)80074-x
- `Springer2012`: Springer RD, Wang Z, Anderko A, Wang P, Felmy AR. Chem. Geol. 322-323 (2012) 151-171. https://doi.org/10.1016/j.chemgeo.2012.07.008
- `Steiner1894`: Steiner P. Ann. Phys. 288 (1894) 275-299. https://doi.org/10.1002/andp.18942880605
- `Stephan1956`: Stephan EF, Hatfield NS, Peoples RS, Pray HAH. Battelle Memorial Institute Report BMI-1067, Columbus (1956).
- `Stewart1970`: Stewart PB, Munjal PK. J. Chem. Eng. Data 15 (1970) 67-71. https://doi.org/10.1021/je60044a001
- `Stoessell1982`: Stoessell RK, Byrne PA. Geochim. Cosmochim. Acta 46 (1982) 1327-1332. https://doi.org/10.1016/0016-7037(82)90268-x
- `Suciu1951`: Suciu S, Zoss LM. PhD theses, Purdue University: Suciu (1951), Zoss (1952). As compiled in: Young CL (Ed.). Hydrogen and Deuterium. IUPAC Solubility Data Series, Vol. 5/6. Pergamon Press, Oxford (1981).
- `Suleimenov1994`: Suleimenov OM, Krupp RE. Geochim. Cosmochim. Acta 58 (1994) 2433-2444. https://doi.org/10.1016/0016-7037(94)90022-1
- `Sultanov1972`: Sultanov RG, Skripka VG, Namiot AY. Zh. Fiz. Khim. 46 (1972) 2160.
- `Tabasinejad2011`: Tabasinejad F, Moore RG, Mehta SA, Van Fraassen KC, Barzin Y, Rushing JA, Newsham KE. Ind. Eng. Chem. Res. 50 (2011) 4029-4041. https://doi.org/10.1021/ie101218k
- `Takenouchi1964`: Takenouchi S, Kennedy GC. Am. J. Sci. 262 (1964) 1055-1074. https://doi.org/10.2475/ajs.262.9.1055
- `Takenouchi1965`: Takenouchi S, Kennedy GC. Am. J. Sci. 263 (1965) 445-454. https://doi.org/10.2475/ajs.263.5.445
- `Teng1997`: Teng H, Yamasaki A, Chun MK, Lee H. J. Chem. Thermodyn. 29 (1997) 1301-1310. https://doi.org/10.1006/jcht.1997.0249
- `Teng1998`: Teng H, Yamasaki A. J. Chem. Eng. Data 43 (1998) 2-5. https://doi.org/10.1021/je9700737
- `Timofejew1890`: Timofejew W. Z. Phys. Chem. 6 (1890) 141-152. https://doi.org/10.1515/zpch-1890-0614
- `Todheide1963`: Tödheide K, Franck EU. Z. Phys. Chem. Neue Folge 37 (1963) 387-401. https://doi.org/10.1524/zpch.1963.37.5_6.387
- `Todheide1963b`: Tödheide K, Franck EU. Z. Phys. Chem. Neue Folge 37 (1963) 387-401. https://doi.org/10.1524/zpch.1963.37.5_6.387
- `Tokunaga1975`: Tokunaga J, Kawai M. J. Chem. Eng. Jpn. 8 (1975) 326-327. https://doi.org/10.1252/jcej.8.326
- `Tong2013`: Tong D, Trusler JPM, Vega-Maza D. J. Chem. Eng. Data 58 (2013) 2116-2124. https://doi.org/10.1021/je400396s
- `TorinOllarves2021`: Torín-Ollarves GA, Trusler JPM. Fluid Phase Equilib. 539 (2021) 113025. https://doi.org/10.1016/j.fluid.2021.113025
- `TruongLam2019`: Truong-Lam HS, Cho SJ, Lee JD. Appl. Energy 255 (2019) 113834. https://doi.org/10.1016/j.apenergy.2019.113834
- `Umano1958`: Umano S, Nakano Y. J. Soc. Chem. Ind. Jpn. 61 (1958) 536-542. https://doi.org/10.1246/nikkashi1898.61.536
- `Valtz2004`: Valtz A, Chapoy A, Coquelet C, Paricaud P, Richon D. Fluid Phase Equilib. 226 (2004) 333-344. https://doi.org/10.1016/j.fluid.2004.10.013
- `VanSlyke1934`: Van Slyke DD, Dillon RT, Margaria R. J. Biol. Chem. 105 (1934) 571-596. https://doi.org/10.1016/s0021-9258(18)75528-2
- `VanSlyke1939`: Van Slyke DD. J. Biol. Chem. 130 (1939) 545-554. https://doi.org/10.1016/s0021-9258(18)73525-4
- `Vazquez1994a`: Vázquez G, Chenlo F, Pereira G, Peaguda J. An. Quim. 90 (1994) 324-328.
- `Vazquez1994b`: Vázquez G, Chenlo F, Pereira G. Afinidad 51 (1994) 369-374.
- `Verdet1855`: Verdet E. Ann. Chim. Phys. 43 (1855) 496-508.
- `Wang2003`: Wang LK, Chen GJ, Han GH, Guo XQ, Guo TM. Fluid Phase Equilib. 207 (2003) 143-154. https://doi.org/10.1016/s0378-3812(03)00009-8
- `Wang2019`: Wang J, He B, Xie L, Bei K, Li G, Chen Z, Chou IM, Lin C, Pan Z. J. Chem. Eng. Data 64 (2019) 2484-2496. https://doi.org/10.1021/acs.jced.9b00013
- `Wang2021`: Wang X, Pan L, Wu K, Li L, Xu J, Lau HC. Appl. Geochem. 130 (2021) 105005. https://doi.org/10.1016/j.apgeochem.2021.105005
- `Wehe1961`: Wehe AH, McKetta JJ. Anal. Chem. 33 (1961) 291-293. https://doi.org/10.1021/ac60170a042 | Wehe AH, McKetta JJ. J. Chem. Eng. Data 6 (1961) 167-172. https://doi.org/10.1021/je60010a002
- `Wen1970`: Wen WY, Hung JH. J. Phys. Chem. 74 (1970) 170-180. https://doi.org/10.1021/j100696a032
- `Wetlaufer1964`: Wetlaufer DB, Malik SK, Stoller L, Coffin RL. J. Am. Chem. Soc. 86 (1964) 508-514. https://doi.org/10.1021/ja01057a045
- `Wetlaufer1964b`: Wetlaufer DB, Malik SK, Stoller L, Coffin RL. J. Am. Chem. Soc. 86 (1964) 508-514. https://doi.org/10.1021/ja01057a045
- `Wiebe1933`: Wiebe R, Gaddy VL, Heins C. J. Am. Chem. Soc. 55 (1933) 947-953. https://doi.org/10.1021/ja01330a011
- `Wiebe1934`: Wiebe R, Gaddy VL. J. Am. Chem. Soc. 56 (1934) 76-79. https://doi.org/10.1021/ja01316a022
- `Wiebe1939`: Wiebe R, Gaddy VL. J. Am. Chem. Soc. 61 (1939) 315-318. https://doi.org/10.1021/ja01871a025
- `Wiebe1940`: Wiebe R, Gaddy VL. J. Am. Chem. Soc. 62 (1940) 815-817. https://doi.org/10.1021/ja01861a033
- `Wiebe1941`: Wiebe R, Gaddy VL. J. Am. Chem. Soc. 63 (1941) 475-477. https://doi.org/10.1021/ja01847a030
- `Wiesenburg1979`: Wiesenburg DA, Guinasso NL. J. Chem. Eng. Data 24 (1979) 356-360. https://doi.org/10.1021/je60083a006
- `Wilcock1974`: Wilcock RJ, Battino R. Nature 252 (1974) 614-615. https://doi.org/10.1038/252614c0
- `Winkler1891`: Winkler LW. Ber. Dtsch. Chem. Ges. 24 (1891) 89-101. https://doi.org/10.1002/cber.18910240116 | Winkler LW. Ber. Dtsch. Chem. Ges. 24 (1891) 3602-3610. https://doi.org/10.1002/cber.189102402237
- `Winkler1901`: Winkler LW. Ber. Dtsch. Chem. Ges. 34 (1901) 1408-1422. https://doi.org/10.1002/cber.19010340210
- `Winkler1906`: Winkler LW. Z. Phys. Chem. 55 (1906) 344-354. https://doi.org/10.1515/zpch-1906-5518
- `Wolff2026`: Wolff N, Singh M, Giese R, Spangenberg E, Schmidt-Hattenberger C. Front. Energy Res. 14 (2026) 1919332. https://doi.org/10.3389/fenrg.2026.1919332
- `Wright1932`: Wright RH, Maass O. Can. J. Res. 6 (1932) 94-101. https://doi.org/10.1139/cjr32-006
- `Wroblewski1883`: Wroblewski S. Ann. Phys. Chem. 18 (1883) 290-308. https://doi.org/10.1002/andp.18832540208
- `Xia2000`: Xia J, Pérez-Salado Kamps Á, Rumpf B, Maurer G. Ind. Eng. Chem. Res. 39 (2000) 1064-1073. https://doi.org/10.1021/ie990416p
- `Yamamoto1976`: Yamamoto S, Alcauskas JB, Crozier TE. J. Chem. Eng. Data 21 (1976) 78-80. https://doi.org/10.1021/je60068a029
- `Yan2011`: Yan W, Huang S, Stenby EH. Int. J. Greenh. Gas Control 5 (2011) 1460-1477. https://doi.org/10.1016/j.ijggc.2011.08.004
- `Yano1974`: Yano T, Suetaka T, Umehara T, Horiuchi A. Kagaku Kogaku 38 (1974) 320-323. https://doi.org/10.1252/kakoronbunshu1953.38.320
- `Yano1974b`: Yano T, Suetaka T, Umehara T, Horiuchi A. Kagaku Kogaku 38 (1974) 320-323. https://doi.org/10.1252/kakoronbunshu1953.38.320
- `Yarrison2006`: Yarrison M, Cox KR, Chapman WG. Ind. Eng. Chem. Res. 45 (2006) 6770-6777. https://doi.org/10.1021/ie0513752
- `YarymAgaev1985`: Yarym-Agaev NL, Sinyavskaya RP, Koliushko IL, Levinton LY. Zh. Prikl. Khim. 58 (1985) 165-168. As compiled in: Clever HL, Young CL (Eds.). Methane. IUPAC Solubility Data Series, Vol. 27/28. Pergamon Press, Oxford (1987).
- `Yasunishi1979`: Yasunishi A, Yoshida F. J. Chem. Eng. Data 24 (1979) 11-14. https://doi.org/10.1021/je60080a007
- `Yeh1964`: Yeh SY, Peterson RE. J. Pharm. Sci. 53 (1964) 822-824. https://doi.org/10.1002/jps.2600530728
- `Yokoyama1988`: Yokoyama C, Wakana S, Kaminishi G, Takahashi S. J. Chem. Eng. Data 33 (1988) 274-276. https://doi.org/10.1021/je00053a015
- `Yuan1993`: Yuan CB, Yang JZ. Gaodeng Xuexiao Huaxue Xuebao 14 (1993) 80-83.
- `Yuan2017`: Yuan S, Chen Y, Ji X, Yang Z, Lu X. Fluid Phase Equilib. 445 (2017) 14-24. https://doi.org/10.1016/j.fluid.2017.04.001
- `Zaidin2020`: Zaidin MF. PhD thesis, Heriot-Watt University, Edinburgh (2020).
- `Zawisza1981`: Zawisza A, Malesinska B. J. Chem. Eng. Data 26 (1981) 388-391. https://doi.org/10.1021/je00026a012
- `Zelvenskii1937`: Zel'venskii YD. Zh. Khim. Prom. 14 (1937) 1250-1257.
- `Zhao2015`: Zhao H, Fedkin MV, Dilmore RM, Lvov SN. Geochim. Cosmochim. Acta 149 (2015) 165-189. https://doi.org/10.1016/j.gca.2014.11.004
- `Zhao2015b`: Zhao H, Fedkin MV, Dilmore RM, Lvov SN. Geochim. Cosmochim. Acta 149 (2015) 165-189. https://doi.org/10.1016/j.gca.2014.11.004

`article_comparison_ranges.json` supplies the range bounds used for the second lines of article Tables 4 and 6. Stated validity takes priority; where none is stated, the fitted-data range is used. Closed decimal bounds form a union, with no rounding or tolerance. The Burgoyne-Nielsen CO2/H2S comparison omits states within 10% of pure-gas saturation pressure. Range limits and the phase screen follow the article comparison protocol.
