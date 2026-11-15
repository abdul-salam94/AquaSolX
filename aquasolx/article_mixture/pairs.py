"""Printed gas-pair readings used by the article calculation."""
import csv, re
from .inputs import D
KEY = {"CO2":"co2", "CH4":"ch4", "H2S":"h2s", "N2":"n2", "H2":"h2", "C2H6":"c2h6", "C3H8":"c3h8", "n-C4H10":"nc4h10"}


def _table():
    pairs = {}
    with (D / "gas_pair_readings.csv").open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            if r["subject"] != "Gas-gas binary interaction parameter" or r["pair"] == "H2-all gases":
                continue
            a,b = re.match(r"^(CO2|CH4|H2S|C2H6|C3H8)-(.+)$", r["pair"]).groups()
            if b != "i-C4H10":
                pairs[frozenset((KEY[a],KEY[b]))] = (float(r["value_as_printed"]), "table9")
    return pairs


PAIRS = _table()


def pair_value(a,b):
    if a == "h2" or b == "h2":
        return 0., "h2_row"
    return PAIRS.get(frozenset((a,b)), (0., "printed_default"))
