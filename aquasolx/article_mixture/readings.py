"""Documented printed composition readings for the article mixture cases.

Each block names its publication, table, printed page and composition basis.
The readings are inputs; importing this module does not access page images.
"""

# ---------------------------------------------------------------- McKetta and Katz 1948
# Tables II-V (three-phase V/Lh/Lw, pp. 3 and 7 of the corpus = journal pp. 855, 859) and
# Table VI (two-phase Fh/Lw, p. 9 = journal p. 861). Footnote a: "In V and Lh phases the mole
# fraction of C1 and C4 are given on the dry basis" (Table VI: "In Fh phase ...").
# Per run: imposed non-aqueous phase label, (C1, C4) as printed (strings), alternate phase.
MK_FOLDER = "McKetta-Katz-1948-IEC-CH4-nC4-water"
MK_IMG = {3: "mk3-t2.png;mk3-t3.png", 7: "mk7-t4.png;mk7-t5.png", 9: "mk9-t6.png"}
MK_RUNS = {
    # Table II, 100 F (page 3)
    "3B": ("V", ("0.8710", "0.1290"), ("0.2076", "0.7924")),
    "3C": ("V", ("0.7850", "0.2150"), ("0.0694", "0.9306")),
    "3D": ("V", ("0.8580", "0.1420"), ("0.4505", "0.5495")),
    "3E": ("V", ("0.8650", "0.1350"), ("0.3070", "0.6930")),
    "3F": ("V", ("0.8470", "0.1530"), ("0.1479", "0.8521")),
    "3G": ("V", ("0.7125", "0.2875"), ("0.0480", "0.9520")),
    "3H": ("V", ("0.8140", "0.1860"), ("0.6240", "0.3760")),
    "3I": ("V", ("0.7770", "0.2230"), ("0.6690", "0.3310")),
    "3J": ("V", ("0.7490", "0.2510"), ("0.6975", "0.3025")),
    "3K": ("V", ("0.7390", "0.2610"), ("0.7130", "0.2870")),
    "3L": ("V", ("0.8040", "0.1960"), ("0.6420", "0.3580")),
    "3M": ("V", ("0.8790", "0.1210"), ("0.3860", "0.6140")),
    # Table III, 160 F (page 3); 4D: V line printed empty under "Lost Sample"
    "4A": ("V", ("0.7425", "0.2575"), ("0.5105", "0.4895")),
    "4B": ("V", ("0.7810", "0.2190"), ("0.4380", "0.5620")),
    "4C": ("V", ("0.7960", "0.2040"), ("0.2938", "0.7062")),
    "4D": ("V", None, ("0.1348", "0.8652")),
    "4E": ("V", ("0.3360", "0.6640"), ("0.0266", "0.9734")),
    "4F": ("V", ("0.7695", "0.2305"), ("0.4965", "0.5035")),
    "4G": ("V", ("0.7155", "0.2845"), ("0.5330", "0.4670")),
    "4H": ("V", ("0.7990", "0.2010"), ("0.2975", "0.7025")),
    "4I": ("V", ("0.6645", "0.3355"), ("0.5895", "0.4205")),
    "4J": ("V", ("0.7445", "0.2554"), ("0.1568", "0.8432")),
    "4K": ("V", ("0.6475", "0.3525"), ("0.60000", "0.4000")),
    # Table IV, 220 F (page 7); 5E: no V line, "Lost Sample" printed above it
    "5A": ("V", ("0.5790", "0.4210"), ("0.3202", "0.6898")),
    "5D": ("V", ("0.5770", "0.4230"), ("0.3476", "0.6524")),
    "5E": ("V", None, ("0.2620", "0.7380")),
    "5F": ("V", ("0.5875", "0.4125"), ("0.1918", "0.8082")),
    "5G": ("V", ("0.4268", "0.5732"), ("0.0775", "0.9225")),
    "5H": ("V", ("0.2380", "0.7620"), ("0.0267", "0.9733")),
    "5I": ("V", ("0.5245", "0.4755"), ("0.4545", "0.5455")),
    "5J": ("V", ("0.5550", "0.4450"), ("0.4105", "0.5895")),
    "5K": ("V", ("0.5335", "0.4665"), ("0.1264", "0.8736")),
    "5L": ("V", ("0.1618", "0.8382"), ("0.01555", "0.9845")),
    "5M": ("V", ("0.5350", "0.4650"), ("0.4360", "0.5640")),
    # Table V, 280 F (page 7)
    "6A": ("V", ("0.2220", "0.7780"), ("0.0906", "0.9094")),
    "6B": ("V", ("0.2406", "0.7594"), ("0.1680", "0.8320")),
    "6C": ("V", ("0.2358", "0.7642"), ("0.1067", "0.8933")),
    "6D": ("V", ("0.0836", "0.9164"), ("0.0053", "0.9947")),
    "6E": ("V", ("0.2348", "0.7652"), ("0.1880", "0.8120")),
    "6F": ("V", ("0.2428", "0.7572"), ("0.1378", "0.8622")),
    "6G": ("V", ("0.1977", "0.8023"), ("0.0624", "0.9376")),
    # Table VI, two-phase Fh-Lw (page 9); one non-aqueous phase, no alternate
    "3A": ("Fh", ("0.7360", "0.2640"), None),
    "10A": ("Fh", ("0.7325", "0.2675"), None),
    "10B": ("Fh", ("0.7310", "0.2690"), None),
    "10C": ("Fh", ("0.0896", "0.9104"), None),
    "7B": ("Fh", ("0.6302", "0.3698"), None),
    "7C": ("Fh", ("0.795", "0.2005"), None),   # printed so; sums to 0.9955 (Amirijafari 1972 Table 3 quotes 0.7995)
    "7D": ("Fh", ("0.7996", "0.2004"), None),
    "7E": ("Fh", ("0.1905", "0.8095"), None),
    "7F": ("Fh", ("0.1874", "0.8126"), None),
    "8A": ("Fh", ("0.4915", "0.5085"), None),
    "8B": ("Fh", ("0.4945", "0.5055"), None),
    "8C": ("Fh", ("0.0908", "0.9092"), None),
    "9A": ("Fh", ("0.2190", "0.7810"), None),
    "9B": ("Fh", ("0.2190", "0.7810"), None),
    "9C": ("Fh", ("0.0765", "0.9235"), None),
}

# ---------------------------------------------------------------- Savary et al. 2012
# Tables 4 (pure water, p. 5 = journal p. 127) and 5 (2 M NaCl, p. 7 = journal p. 129).
# chi_ii: "molar fraction of H2S in the gas mixture after equilibration, as calculated from
# the solution data and the filling procedure" (caption). One printed line per sampling.
# Key (table, P_total as printed, m2 H2S as printed) -> chi_ii as printed.
SAV_FOLDER = "Savary-2012-IJGGC-CO2-H2S-water-NaCl"
SAV_ROWS = {
    "table4": [("35.0", "2.31", "0.70"), ("24.1", "2.11", "0.74"), ("3.9", "1.23", "0.74"),
               ("33.8", "2.57", "1.0"), ("23.3", "2.51", "0.79"), ("17.3", "2.41", "0.77"), ("27.3", "2.4", "0.79"),
               ("34.4", "1.78", "0.54"), ("28.5", "1.81", "0.56"), ("24.8", "2.24", "0.52"), ("15.6", "2.2", "0.50"),
               ("34.6", "1.63", "0.52"), ("28.5", "1.84", "0.52"), ("31.0", "2.13", "0.51"), ("23.9", "2.71", "0.45"),
               ("19.5", "1.32", "0.56"),
               ("35.0", "1.42", "0.36"), ("29.2", "1.7", "0.31"), ("20.4", "1.89", "0.27"), ("13.5", "1.32", "0.35"),
               ("34.9", "1.4", "0.41"), ("33.6", "1.69", "0.31"), ("31.5", "1.43", "0.36"), ("24.5", "1.75", "0.32"),
               ("18.6", "2.27", "0.23"), ("8.6", "1.31", "0.34")],
    "table5": [("32.3", "2.16", "0.65"), ("25.8", "2.24", "0.65"), ("28.5", "2.14", "0.66"), ("21.0", "1.78", "0.68"),
               ("16.1", "1.45", "0.69"), ("12.2", "1.30", "0.69"),
               ("32.6", "1.78", "0.47"), ("26.0", "1.53", "0.51"), ("21.2", "1.18", "0.54"), ("17.6", "1.68", "0.51"),
               ("4.7", "1.11", "0.51"),
               ("24.8", "1.30", "0.35"), ("30.6", "1.22", "0.37"), ("34.4", "1.08", "0.38"), ("18.1", "1.25", "0.36")],
}
SAV_IMG = {"table4": (5, "sav5-small.png;sav5-t4.png"), "table5": (7, "sav7-small.png")}

# ---------------------------------------------------------------- Sanchez-Vicente and Trusler 2022
# Table 9 (p. 15): liquid and vapour columns are printed side by side on one line per state.
# Liquid (T, p) as printed -> vapour (T, p) printed on the same line, or None (no vapour on
# that line). Two vapour lines (323.18/15.50 and 472.90/2.79) and one (423.27/2.67) carry no
# liquid on their own line.
SV_FOLDER = "SanchezVicente-Trusler-2022-Energies-N2-H2O-CO2-VLE"
SV_LINES = {
    ("323.21", "1.44"): ("323.22", "1.45"), ("323.21", "2.36"): ("323.21", "2.34"),
    ("323.19", "4.86"): ("323.19", "4.86"), ("323.20", "7.29"): ("323.20", "7.27"),
    ("323.19", "9.71"): ("323.18", "9.71"), ("323.18", "12.71"): ("323.17", "12.75"),
    ("323.18", "20.09"): ("323.19", "20.03"),
    ("373.26", "2.51"): ("373.27", "2.50"), ("373.27", "5.21"): ("373.27", "5.14"),
    ("373.28", "7.39"): ("373.28", "7.36"), ("373.26", "10.04"): ("373.27", "10.03"),
    ("373.28", "12.53"): ("373.28", "12.48"), ("373.25", "14.86"): ("373.27", "14.79"),
    ("373.24", "14.92"): ("373.24", "14.87"), ("373.28", "17.44"): ("373.27", "17.47"),
    ("373.26", "19.96"): ("373.27", "19.81"),
    ("423.45", "1.51"): ("423.46", "1.52"), ("423.45", "2.44"): None, ("423.67", "4.89"): None,
    ("423.27", "4.97"): ("423.26", "4.94"), ("423.66", "9.89"): ("423.66", "9.85"),
    ("423.29", "12.55"): ("423.28", "12.52"), ("423.28", "15.06"): ("423.28", "15.02"),
    ("423.29", "20.60"): ("423.27", "19.82"),
    ("472.90", "2.81"): ("472.90", "2.80"), ("472.91", "4.87"): ("472.92", "4.88"),
    ("472.91", "9.63"): ("472.92", "9.58"), ("472.91", "15.33"): ("472.93", "15.34"),
    ("472.93", "20.12"): ("472.92", "20.11"),
}

# ---------------------------------------------------------------- per-source page evidence
# (corpus folder, page, crop(s), what the image shows). "text-layer" marks a statement read
# from the paper text layer only, rather than a page image.
EVIDENCE = {
    "bruusgaard2010": ("Bruusgaard-2010-FPE-CH4-CO2-H2O-hydrate-VLE", 3, "bru3.png",
                       "Table 1 caption 'Hydrate-liquid-vapor equilibrium'; every row 'Phases present H-Lw-V'"),
    "langservio2015": ("Lang-Servio-2015-JNGSE-CH4-C2H6-H2O-hydrate", 3, "lang3.png",
                       "Table 1 caption '... CH4+C2H6+H2O mixture at H-Lw-V equilibrium'"),
    "marinakis2013": ("Marinakis-2013-JCT-C1-C2-C3-mixture-solubility", 4, "mar4.png",
                      "Tables 3 and 4: aqueous phase 'in equilibrium with gas hydrates'; Table 3 footnote b three-phase "
                      "(hydrate, aqueous, vapour); footnote c on 299.13 K: 'Two phase equilibrium between the aqueous "
                      "and the vapor phase'; feed (Table 3 caption) methane 3.455e-2, ethane 6.98e-3, propane 3.47e-3, water 9.55e-1"),
    "kastanidis2017_t4": ("Kastanidis-2017-FPE-CH4-CO2-water-solubility", 20, "kas20.png",
                          "Table 4: '3 Phase' = H-Lw-V, '2 Phase' = Lw-V; y_CH4 gas-phase % mole; #12 prints '-' for y_CH4"),
    "kastanidis2017_t5": ("Kastanidis-2017-FPE-CH4-CO2-water-solubility", 21, "kas21.png",
                          "Table 5: 'near the three-phase (H-Lw-V) equilibrium line'; no hydrate stated; y_CH4 gas phase"),
    "chapoy2004": ("Chapoy-2004-FPE-CH4-water-lowT", 2, "chapoy-p2-materials.png;chapoy-p5-small.png",
                   "p.114: 'The gas mixture, 94% methane, 4% ethane (+-2%) and 2% n-butane (+-2%) was purchased'; gas "
                   "introduced 'directly from the commercial cylinder or via a gas compressor to reach the desired pressure' "
                   "(text-layer); Table 3 p.117 liquid phase only, no gas-phase composition"),
    "mckettakatz1948": (MK_FOLDER, 3, "mk3-t2.png;mk3-t3.png;mk7-t4.png;mk7-t5.png;mk9-t6.png",
                        "Tables II-V three-phase V/Lh/Lw, dry basis for V and Lh; Table VI two-phase Fh/Lw"),
    "savary2012": (SAV_FOLDER, 5, "sav5-small.png;sav5-t4.png;sav7-small.png",
                   "Tables 4, 5: chi_ii per sampling line, calculated by the authors from solution data and filling"),
    "suzuki1990": ("Suzuki-1990-JCED-10component-VLE-H2-CH4-water", 2, "suz2-t2.png",
                   "Table II: V lines are the gas; L lines are a methanol-rich liquid (H2O 0.15-0.18, MeOH about 0.60); "
                   "CO, MeOH, EtOH, 1-PrOH present"),
    "forte2013": ("Forte-2013-JSupercritFluids-propane-CO2-water-3phase", 5, "for5.png",
                  "Table 2 (VLLE, phases I propane-rich, II CO2-rich, III water-rich; I/II/III defined in Table 4 caption, "
                  "text-layer); Table 2's printed caption repeats Table 3's LLE caption; Table 3 critical II + III"),
    "huang1985": ("Huang-1985-FPE-CH4-CO2-H2S-water", 7, "hu7.png;hu10.png;hu11.png",
                  "Table 1 feed/liquid/vapor with H2O printed; Table 3 L1/L2/V; Tables 4-6 dew and bubble points only"),
    "dhima1999": ("Dhima-1999-IECR-hydrocarbons-CO2-water-highP", 2, "dh99.png",
                  "Table 1: 'equilibrium methane mole fraction in gaseous mixture (a: on dry basis)' on the same line as x"),
    "amirijafari1972": ("Amirijafari-Campbell-1972-SPEJ-hydrocarbon-mixtures-water", 5, "am5.png",
                        "Table 2: 'Mole Fraction of Hydrocarbon in the Water-Free Gas Phase' Y1-Y3; X_i total column"),
    "zhang2025": ("Zhang-2025-IJHE-H2-CH4-water-solubility-diffusivity", 6, "zh6.png",
                  "Table 2 caption: 'mole ratio of CH4:H2 being 85:15 in the gas phase'; experiment in mol/kg; materials "
                  "(text-layer p.1374): '15 mol% H2 - 85 mol% CH4 gas cylinders were purchased'; Table 3 and Figs. 5-6 on "
                  "the same page state 15:85 for the simulations"),
    "sanchezvicente2022": (SV_FOLDER, 15, "sv15.png", "Table 9: liquid and vapour printed side by side per line; y1,y2,y3 wet basis"),
    "hassanpouryouzband2019": ("Hassanpouryouzband-2019-IECR-flue-gas-CO2-N2-brine", 7, "hp6.png;hp7.png",
                               "Fig. 2: x_CO2 = n_CO2/(n_CO2 + n_N2 + n_L), n_L = m_L/M_L with m_L the loaded liquid "
                               "('deionized water or brine prepared gravimetrically', p.5); M_L for brine not defined; "
                               "vapour 'reported on the water-free basis' (text-layer, main paper lines 286-287)"),
}
