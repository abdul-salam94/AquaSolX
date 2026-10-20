# Third-party code: the refreshed Soreide-Whitson engine

**What it is.** Two source files of the public code that accompanies

> Burgoyne, M. and Nielsen, M. H. (2027). Refreshed Soreide-Whitson framework for gas solubility in water and
> brine with extension to hydrogen. *Fluid Phase Equilibria* 612, 114824. DOI 10.1016/j.fluid.2026.114824

- `_lib_vle_engine.py`: the authors' gas-water phase-equilibrium engine (Peng-Robinson with their water alpha
  function, aqueous-phase binary interaction parameters and salting-out routing).
- `_lib_salting_library.py`: the authors' library of published salting-out (Sechenov) correlations.
- `CITATION.cff`: the authors' citation file.

**Who wrote it.** Mark Burgoyne and Markus H. Nielsen. Source repository:
https://github.com/mwburgoyne/SW_Framework_Refresh

**Copied unchanged.** The three files above are copied byte for byte from the authors' repository. Nothing in
them was edited, restyled or removed.

**Why it is here.** The paper compares its model with the Burgoyne and Nielsen (2027) model and with two
published binary-interaction-parameter correlations evaluated inside the Soreide-Whitson (1992) framework (Yan et
al. 2011 for CO2, Chabab et al. 2024 for H2). Those comparison models run on this engine; the adapters that call it
are `aquasolx/comparison/burgoyne_nielsen_2027.py`, `yan_2011.py` and `chabab_2024.py`.

**Licence and citation.** The authors' repository carries no licence file; its `CITATION.cff` asks users to cite
the paper above. The repository author decided to ship this code unchanged with that citation. The MIT licence of
this repository does not cover these files. If you use them, cite Burgoyne and Nielsen (2027).

`__init__.py` in this folder is not part of the authors' code: it only loads the two files.
