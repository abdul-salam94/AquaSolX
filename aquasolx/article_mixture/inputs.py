"""Experimental input assembly for the article mixture figure and table."""
import csv, json, re
csv.field_size_limit(10 ** 8)
from pathlib import Path
D = Path(__file__).resolve().parents[2] / "data/article_mixture"
MW = {"NaCl": 58.44, "KCl": 74.55, "CaCl2": 110.98}


def bank(path):
    with open(D / Path(path).name, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def num(pat, s):
    m = re.search(pat, s)
    return float(m.group(1).rstrip(".")) if m else None


def hp_rows():
    """Hassanpouryouzband 2019 S3-S8, liquid rows (one per T,P). x printed at 1-2 significant digits."""
    out = []
    for r in bank("n2/normalized/n2_mixture_bank.csv"):
        if not r["source_id"].startswith("hassanpouryouzband2019_si_tableS"):
            continue
        if "Aqueous/Liquid" not in r["solubility_raw_unit"]:
            continue
        n = r["notes"]
        xc, xn = num(r"xCO2=([0-9.eE-]+), xN2", n), float(r["x_N2"])
        yc, yn = num(r"yCO2=([0-9.]+), yN2=([0-9.]+)", n), num(r"yN2=([0-9.]+)", n)
        tab = re.search(r"tableS(\d)", r["source_id"]).group(1)
        out.append(dict(source="HP2019-S" + tab, point=r["point_id"], T=float(r["T_K"]), P=float(r["P_MPa"]),
                        wt=float(r["salt_conc_raw"] or 0), m_nacl=float(r["m_salt_molkg"]),
                        comp={"co2": yc, "n2": yn}, obs={"co2": xc, "n2": xn}, kind="nacl"))
    return out


def liu_rows():
    out = []
    for r in bank("n2/normalized/n2_mixture_bank.csv"):
        if r["source_id"] != "Liu-2012-JCED-Table2":
            continue
        n = r["notes"]
        x2 = num(r"x2\*10\^2=([0-9.]+)", n) / 100.0
        y1, y2 = num(r"y1 \(N2[^=]*=([0-9.]+)", n), num(r"y2 \(CO2[^=]*=([0-9.]+)", n)
        T, P = float(r["T_K"]), float(r["P_MPa"])
        # 5.0 wt% total of NaCl:KCl:CaCl2 = 1:1:1 by weight, gas-free basis (printed); m per kg water
        wt = float(r["salt_conc_raw"]); each = wt / 3.0
        sol = 100.0 - wt
        mol = {k: (each / sol * 1000.0) / MW[k] for k in MW}
        ions = {"Na": mol["NaCl"], "K": mol["KCl"], "Ca": mol["CaCl2"], "Cl": mol["NaCl"] + mol["KCl"] + 2 * mol["CaCl2"]}
        out.append(dict(source="Liu2012-T2", point=r["point_id"], T=T, P=P, wt=wt, ions=ions, comp={"n2": y1, "co2": y2},
                        obs={"n2": float(r["x_N2"]), "co2": x2}, kind="mixed", m_nacl=mol["NaCl"]))
    return out


GAO_COMP = {"n2": 1.34, "co2": 0.45, "ch4": 92.04, "c2h6": 3.46, "c3h8": 1.47, "nc4h10": 0.34, "ic4h10": 0.45,
            "c5h12": 0.07, "ic5h12": 0.14, "c6h14": 0.24}  # Gao et al. (1997), Table 1: every printed component; C6+ represented by n-hexane because plus-fraction properties are not reported
GAO_DROPPED = 0.0


def gao_rows():
    out = []
    comp_tot = sum(GAO_COMP.values())
    comp = {k: v / comp_tot for k, v in GAO_COMP.items()}
    rows = bank("ch4/normalized/ch4_mixture_bank.csv")
    c1 = {(r["T_K"], r["P_MPa"]): r for r in rows if r["source_id"] == "gao1997_naturalgas_c1component"}
    for r in rows:
        if r["source_id"] != "gao1997_naturalgas_mixture":
            continue
        k = (r["T_K"], r["P_MPa"])
        out.append(dict(source="Gao1997", point=r["point_id"], T=float(r["T_K"]), P=float(r["P_MPa"]), comp=comp,
                        total=float(r["x_CH4"]), obs={"ch4": float(c1[k]["x_CH4"]) if k in c1 else None},
                        m_salt=float(r["m_salt_molkg"]), wt=5.0, kind="nahco3"))
    return out


def tang_rows():
    out = []
    rows = bank("ch4/normalized/ch4_mixture_bank.csv")
    notes = {}
    for r in rows:
        if r["source_id"].startswith("tang2011_naturalgas_well") and "formation water TDS" in r["notes"] and r["source_id"] not in notes:
            notes[r["source_id"]] = r["notes"]
    for r in rows:
        s = r["source_id"]
        if not s.startswith("tang2011_naturalgas_well"):
            continue
        n = notes[s]
        g = {k: num(re.escape(k) + r"=([0-9.]+)", n) for k in ("CH4", "C2H6", "C3H8", "C4", "C5", "C6+", "CO2", "N2")}
        comp = {"ch4": g["CH4"], "c2h6": g["C2H6"], "c3h8": g["C3H8"], "nc4h10": g["C4"], "c5h12": g["C5"], "c6h14": g["C6+"], "co2": g["CO2"] or 0.0, "n2": g["N2"] or 0.0}
        comp = {k: v for k, v in comp.items() if v}
        t = sum(comp.values()); comp = {k: v / t for k, v in comp.items()}
        tail = n.split("formation water TDS")[1]
        mg = {i: num(re.escape(i) + r"=([0-9.]+)", tail) for i in ("Cl-", "Ca2+", "Mg2+", "Na+", "K+", "HCO3-", "SO4^2-", "CO3^2-")}
        out.append(dict(source="Tang2011-" + s[-5:], point=r["point_id"], T=float(r["T_K"]), P=float(r["P_MPa"]), comp=comp,
                        total=float(r["x_CH4"]), tds_mgkg=float(r["salt_conc_raw"]), m_bank=float(r["m_salt_molkg"]), mg=mg,
                        kind="formation"))
    return out


if __name__ == "__main__":
    for f in (hp_rows, liu_rows, gao_rows, tang_rows):
        rs = f(); print(f.__name__, len(rs)); print(rs[0]); print(rs[-1])
