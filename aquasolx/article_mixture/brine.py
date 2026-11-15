"""Scoring helpers for the article mixture figure and table only."""
import csv, json, math, warnings, types, collections
from . import coupling as MF, inputs as bd, adapter
from .pairs import pair_value
N_W = 55.508
MODEL = adapter.model
IC4_PRINTED = {frozenset(("ic4h10", "co2")): 0.130, frozenset(("ic4h10", "ch4")): 0.020}
def make_pair(base):
    from . import coupling as _mf

    def fn(a, b):
        if a in _mf.INERT or b in _mf.INERT:
            k = frozenset((a, b))
            return (IC4_PRINTED[k], "table9") if k in IC4_PRINTED else (0.0, "default_zero_inert")
        return base(a, b)
    return fn


PF = make_pair(pair_value)

def door_ions(T, P, gases, ions, aw_rule, allow):
    """Per-gas door objects for an ion vector. Other-salt path of code/other_salts/predict.py: adopted lambda/zeta with
    the full ion vector, a_w = ZG 2012; or the Shibue NaCl value. k_H from the freshwater door (salt independent)."""
    out = {}
    ion = {k: float(v) for k, v in ions.items() if float(v) != 0.0}
    for g in dict.fromkeys(x for x in gases if x not in MF.INERT):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            d0 = MODEL.solve_single_gas(T, P, g, molality_salt=None, engine=MODEL.ENGINE_FWR, allow_extrapolation=allow)
        lam, zeta = adapter.salt_vectors(g)
        lng = float(adapter.ln_gamma_ions(T, P, ion, lam, zeta)) if ion else 0.0
        if not ion:
            aw = 1.0
        elif aw_rule == "zg2012":
            aw = 55.508 / (55.508 + sum(ion.values()))
        else:
            aw = adapter.sm.brine_water_activity(T, ion.get("Na", 0.0), MODEL._load_critical_props("h2o"))[0]
        out[g] = types.SimpleNamespace(k_H_gas_Pa=d0.k_H_gas_Pa, gamma_gas=math.exp(lng), yw_aw_factor=aw,
                                       provenance={"extrapolated": bool((d0.provenance or {}).get("extrapolated"))})
    return out


def solve(T, P, comp, basis, m_nominal, ions=None, aw_rule=None, side=None):
    """comp: dict gas->fraction (zeros dropped). ions None -> standard NaCl door at m_nominal; else door_ions."""
    comp = {g: v for g, v in comp.items() if v and v > 0}
    gases = sorted(comp)
    z = [comp[g] for g in gases]
    lab = "V" if basis == "PRINTED_EQ" else "feed"
    tries = []
    for allow in (False, True):
        try:
            if ions is None:
                res = MF.mixture_solve(T, P * 1e6, gases, z, basis, lab, m_nominal, allow, pair_fn=PF, feed_side=side)
            else:
                d = door_ions(T, P * 1e6, gases, ions, aw_rule, allow)
                res = MF.mixture_solve(T, P * 1e6, gases, z, basis, lab, m_nominal, allow, pair_fn=PF, feed_side=side, door=d)
            res["scope_retry"] = bool(tries)
            return res, None
        except MF.MixtureFailure as e:
            tries.append(e)
            if e.cls == "SCOPE_REFUSAL" and not allow:
                continue
            return None, e
        except ValueError as e:  # door_ions scope refusal
            tries.append(e)
            if not allow:
                continue
            return None, MF.MixtureFailure("PURE_GAS_DOOR", "UNCLASSIFIED", str(e)[:200])
    return None, MF.MixtureFailure("PURE_GAS_DOOR", "UNCLASSIFIED", "exhausted")


ROWS = []


def add(src, pt, T, P, salt, scen, analyte, obs, calc, status, flags=""):
    d = 100.0 * (calc / obs - 1.0) if (calc is not None and obs) else ""
    ROWS.append(dict(source=src, point=pt, T_K=T, P_MPa=P, salt=salt, scenario=scen, analyte=analyte,
                     observed=obs, calc=calc, dev_pct=d, status=status, flags=flags))


def flg(res):
    return ("extrapolated;" if res["extrapolated"] else "") + "|".join(res["flags"]) + (
        ";" + res["eos_phase_verdict"] if res["eos_phase_verdict"] not in ("stable", "single_gas") else "")


def run_hp():
    for r in bd.hp_rows():
        fresh = r["wt"] == 0
        salt = "none" if fresh else "%g wt%% NaCl" % r["wt"]
        res, err = solve(r["T"], r["P"], r["comp"], "PRINTED_EQ", r["m_nacl"])
        if err:
            for g in r["obs"]:
                add(r["source"], r["point"], r["T"], r["P"], salt, "fresh" if fresh else "all", g, r["obs"][g], None, "failed:" + err.cls)
            continue
        ms = sum(res["m"].values())
        fl = flg(res)
        for g in r["obs"]:
            obs = r["obs"][g]
            if fresh:
                add(r["source"], r["point"], r["T"], r["P"], salt, "fresh", g, obs, res["x"][g], "scored", fl)
            else:
                m = res["m"][g]
                for scen, nu in (("a_salt_free", 0), ("b_ions_nu2", 2), ("c_formula_nu1", 1)):
                    c = res["x"][g] if nu == 0 else m / (N_W + ms + nu * r["m_nacl"])
                    add(r["source"], r["point"], r["T"], r["P"], salt, scen, g, obs, c, "scored", fl)


def run_liu():
    for r in bd.liu_rows():
        ion = r["ions"]
        tot = sum(ion.values())
        eq_wt = r["wt"] / (100.0 - r["wt"]) * 1000.0 / 58.44
        scen = [("O_other_salt_path_ZG_aw", dict(ion), "zg2012", tot / 2),
                ("E1_NaCl_equal_ion_count", None, None, tot / 2),
                ("E2_NaCl_equal_wt%", None, None, eq_wt),
                ("F_salt_ignored", {}, "shibue", 0.0)]
        for name, ions, rule, mn in scen:
            res, err = solve(r["T"], r["P"], r["comp"], "PRINTED_EQ", mn, ions=ions, aw_rule=rule)
            for g in r["obs"]:
                if not r["obs"][g]:
                    continue
                if err:
                    add(r["source"], r["point"], r["T"], r["P"], "NaCl+KCl+CaCl2 5 wt%", name, g, r["obs"][g], None, "failed:" + err.cls)
                else:
                    add(r["source"], r["point"], r["T"], r["P"], "NaCl+KCl+CaCl2 5 wt%", name, g, r["obs"][g], res["x"][g], "scored", flg(res))


def gao_scen(r):
    m = r["m_salt"]
    return [("E1_NaCl_equal_ion_count", None, None, m), ("E2_NaCl_equal_wt%", None, None, 5.0 / 95.0 * 1000 / 58.44),
            ("F_salt_ignored", None, None, 0.0)]


MWI = {"Cl-": 35.453, "Ca2+": 40.078, "Mg2+": 24.305, "Na+": 22.990, "K+": 39.098, "HCO3-": 61.017, "SO4^2-": 96.06, "CO3^2-": 60.009}


def tang_scen(r):
    tds = r["tds_mgkg"]
    pw = 1.0 / (1.0 - tds / 1e6)  # mol per kg solution -> per kg water
    mol = {k: (v or 0.0) / 1000.0 / MWI[k] * pw for k, v in r["mg"].items()}
    chl = {"Na": mol["Na+"], "K": mol["K+"], "Ca": mol["Ca2+"], "Mg": mol["Mg2+"], "Cl": mol["Cl-"]}
    allions = sum(mol.values())
    return [("O_chloride_set_only_ZG_aw", chl, "zg2012", sum(chl.values()) / 2),
            ("E1_NaCl_equal_ion_count", None, None, allions / 2),
            ("E2_NaCl_bank_TDS_as_NaCl", None, None, r["m_bank"]),
            ("F_salt_ignored", None, None, 0.0)]
