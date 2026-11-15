# Inputs for the article mixture calculation

This is a mixture calculation used only to generate the article's mixture figure and table, not a flash and not a general model feature.

The four `*_mixture_bank.csv` files retain normalized experimental rows, raw values, composition basis, phase labels, publication details and notes for the CH4, N2, H2S and C2–C4 sources. `freshwater_cases.csv` lists the freshwater states evaluated, measured values and documented non-aqueous compositions; it contains no calculated predictions. `gas_pair_readings.csv` records printed Søreide–Whitson Table 9 gas-pair constants. Unlisted pairs use the documented zero default.

Printed composition readings are in `aquasolx/article_mixture/readings.py`, grouped by publication, table and page. Bank notes retain the experimental source identifiers. Heavy-component critical constants and interaction constants are in `coupling.py` and `pairs.py`. Weisenberger–Schumpe constants, temperature dependence, bicarbonate alternatives and ion-to-molality conversion are in `equivalent_salt.py`; its comments identify the printed tables and units. Figure 9 and Table 8 use the Weisenberger–Schumpe bicarbonate value 0.0967 L/mol. The JPL alternative is retained as a documented sensitivity input.

Reproduction calculates freshwater, brine and replenished-feed rows from these inputs and the published A-9 single-gas coefficients. Stored results under `tests/article_mixture_reference/` are used only by tests.
