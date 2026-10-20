"""
Loader for the refreshed Soreide-Whitson engine (Burgoyne and Nielsen 2027)
===========================================================================

The two engine files in this folder are the authors' code, copied unchanged
(see NOTICE.md). The engine imports its salting library by the flat module
name ``_lib_salting_library``, so the loader registers this folder's copy
under that name before importing the engine. Nothing is imported until
``load_engine()`` is called.

Usage:
    >>> from aquasolx.third_party.sw_refresh import load_engine
    >>> engine, salting = load_engine()
    >>> engine.SWBinaryVLE("H2", 1.0, framework="proposed").calc_gas_solubility(323.15, 10e6)
"""

from __future__ import annotations

import importlib
import sys
from types import ModuleType

_SALTING_NAME = "_lib_salting_library"


def load_engine() -> tuple[ModuleType, ModuleType]:
    """Import the engine and its salting library from this folder.

    Returns:
        (engine module, salting-library module).

    Raises:
        ImportError: a different module named ``_lib_salting_library`` is
            already loaded in this process (the engine would call it instead
            of the copy shipped here).
    """
    salting = importlib.import_module(__name__ + "." + _SALTING_NAME)
    loaded = sys.modules.setdefault(_SALTING_NAME, salting)
    if loaded is not salting:
        raise ImportError(
            f"another module named {_SALTING_NAME!r} is already loaded "
            f"({getattr(loaded, '__file__', '?')}); the shipped engine needs its own copy")
    engine = importlib.import_module(__name__ + "._lib_vle_engine")
    return engine, salting
