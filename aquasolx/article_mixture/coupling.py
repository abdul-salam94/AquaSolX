"""Article-only mixture coupling; internal dry-phase calculations support the article artifacts."""
import itertools
import math
import re
import os
import sys
import warnings

HERE = os.path.dirname(os.path.abspath(__file__)).replace("\\", "/")
VENDOR = HERE + "/vendor"

_LOADED = {}

# Bands (contract PB-24; ratchet down only)
BAND_INPUT_SUM = 1e-12
BAND_AW_REL = 1e-12
BAND_MASS_BALANCE = 1e-8
BAND_PHASE_SUM = 1e-12
BAND_CONVENTION = 1e-3
BAND_WATER_CLOSURE = 1e-8
BAND_COUPLED_GAS = 1e-10
BAND_COUPLED_WATER = 1e-8
N_W = 55.508

VAPOUR_LABELS = ("V", "gas", "II (CO2-rich)")
LIQUID_LABELS = ("L",)  # no imposed phase in the held rows is printed as a liquid; feed X is liquid-type


class MixtureFailure(Exception):
    def __init__(self, stage, cls, text, detail=None):
        super().__init__("%s/%s: %s" % (stage, cls, text))
        self.stage, self.cls, self.text, self.detail = stage, cls, text, detail or {}


def load():
    if not _LOADED:
        from .adapter import libraries
        _LOADED.update(libraries())
    return _LOADED


# Heavy gas-phase-only components for the article mixture calculation. No water-solubility parameters, so no Henry term and zero dissolved
# amount; they take part in the dry flash and in the gas-phase fugacity. Tc, Pc and omega are defined in vendor/components.py
# Tc, Pc, omega are as printed in Soreide and Whitson 1992 Table 3, p.224. C6+ is represented by n-hexane because
# neither Gao 1997 nor Tang 2011 prints properties of the plus fraction. Gas-water kij (non-aqueous) = 0.5, S&W p.236 rule.
INERT = {"ic4h10": "iC4H10", "c5h12": "C5H12", "ic5h12": "iC5H12", "c6h14": "C6H14"}
SW_T3 = {"ic4h10": (408.1, 36.5, 0.1770), "c5h12": (469.6, 33.7, 0.2486), "ic5h12": (460.4, 33.8, 0.2275),
         "c6h14": (507.4, 30.1, 0.3047)}  # Tc K, Pc bar, omega: S&W 1992 Table 3 as printed
KNA_HEAVY = 0.5  # S&W 1992 p.236: "0.5 ... for hydrocarbon/water binaries not listed in Table 5"


def _cp(g):
    L = load()
    if g in INERT:
        Tc, Pc, w = SW_T3[g]
        return L["preos"].PRComponent(name=g, Tc_K=Tc, Pc_Pa=Pc * 1e5, omega=w, Pc_bar=Pc)
    return L["model"]._load_critical_props(g)


EXT_NAME = {"co2": "CO2", "ch4": "CH4", "h2s": "H2S", "n2": "N2", "h2": "H2", "c2h6": "C2H6", "c3h8": "C3H8",
            "nc4h10": "C4H10", **INERT}


def _kmatrix(gases, pair_fn):
    L = load(); np = L["np"]
    n = len(gases)
    K = np.zeros((n, n))
    src = {}
    for i, j in itertools.combinations(range(n), 2):
        if gases[i] == gases[j]:
            v, s = 0.0, "same_gas"
        else:
            got = pair_fn(gases[i], gases[j])
            if got is None:
                raise MixtureFailure("INPUT", "COMPOSITION_BOUNDS", "PAIR_MISSING %s/%s" % (gases[i], gases[j]))
            v, s = got
        K[i, j] = K[j, i] = v
        src["%s-%s" % (gases[i], gases[j])] = s
    return K, src


def _ext_eos(gases, Kgg):
    L = load()
    comps = [_cp(g) for g in gases]
    return L["CubicEOS"](names=gases, Tc=[c.Tc_K for c in comps], Pc=[c.Pc_Pa * 1e-5 for c in comps],
                         w=[c.omega for c in comps], Mw=[L["EXT_PROPS"][EXT_NAME[g]]["Mw"] for g in gases],
                         alpha_func=L["alpha_soave"], alpha_params=[L["soave_kappa"](c.omega) for c in comps], kij=Kgg)


def _ext_flash(gases, z, T, P_Pa, Kgg, fault=None):
    """Their dry LV flash with this paper's constants. Returns a record; raises nothing on 'no split'."""
    L = load(); np = L["np"]; ps = L["ps"]
    eos = _ext_eos(gases, Kgg)
    P = P_Pa * 1e-5
    Z = np.array(z, float)
    K = ps.wilson_k(eos, T, P)
    xg, yg = Z / K, Z * K
    r = ps.flash(xg / xg.sum(), yg / yg.sum(), "LV", Z, T, P, eos)
    err = float(r.error)
    if fault == "flash_residual":
        err = 1e-6
    split = bool(math.isfinite(err) and 0.0 < float(r.beta) < 1.0)
    rec = {"split": split, "beta": float(r.beta), "residual": err, "X": [float(v) for v in r.X],
           "Y": [float(v) for v in r.Y]}
    try:
        unstable = bool(ps._feed_stability(eos, Z, T, P)[0])
    except ValueError:
        unstable = None
    rec["feed_unstable"] = unstable
    return rec


def _root_record(T, P_Pa, y, comps, K):
    """Which real root select_Z took, recomputed from the same a, b, mixing rule (read-only use)."""
    L = load(); preos = L["preos"]; conv = preos.PR_CANONICAL_CONVENTION
    a_list = [preos.a_i(T, c, conv) for c in comps]
    b_list = [preos.b_i(c, conv) for c in comps]
    a_mix, b_mix, _ = preos.mixing_rule(y, a_list, b_list, K)
    A = a_mix * P_Pa / (conv.R * T) ** 2
    B = b_mix * P_Pa / (conv.R * T)
    roots = preos._cubic_roots(A, B)
    Z = preos.select_Z(A, B)
    if len(roots) == 1:
        cls = "only"
    else:
        cls = "largest" if Z == roots[-1] else "smallest"
    return {"roots": [float(r) for r in roots], "Z": float(Z), "root_class": cls}


def _lnphi(T, P_Pa, y, comps, K):
    L = load(); preos = L["preos"]
    return preos.ln_phi_mixture(T, P_Pa, list(y), comps, K, preos.PR_CANONICAL_CONVENTION, root_selection="stable")


def _full_k(gases, Kgg):
    """(n+1)x(n+1) matrix: gas-gas block from the pair rule, gas-water from stage-1 kij."""
    L = load(); np = L["np"]
    n = len(gases)
    K = np.zeros((n + 1, n + 1))
    K[:n, :n] = Kgg
    for i, g in enumerate(gases):
        K[i, n] = K[n, i] = KNA_HEAVY if g in INERT else float(L["stage1"].load_stage1(g).kij)  # heavy: S&W 0.5 rule
    return K


def predicates(T, P_Pa, gases, m_nacl):
    L = load(); model = L["model"]; wp = L["waterprops"]
    ins = []
    for g in dict.fromkeys(gases):
        s = model._fwr_scope(g)
        ins.append(s["T_K"][0] <= T <= s["T_K"][1] and s["P_Pa"][0] <= P_Pa <= s["P_Pa"][1] and m_nacl <= s["m_nacl_max"])
    try:
        r1 = bool(wp._if97_in_region1(T, P_Pa))
    except Exception:
        r1 = None
    try:
        sh = bool(wp.shibue_in_range(T, m_nacl)) if m_nacl else ""
    except Exception:
        sh = None
    return {"fwr_in_scope": all(ins), "if97_in_region1": r1, "shibue_in_range": sh}


def door_all(T, P_Pa, gases, m_nacl, allow_extrapolation):
    L = load(); model = L["model"]
    salt = {"Na": m_nacl, "Cl": m_nacl} if m_nacl else None
    out = {}
    for g in dict.fromkeys(gases):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            out[g] = model.solve_single_gas(T, P_Pa, g, molality_salt=salt, engine=model.ENGINE_FWR,
                                            allow_extrapolation=allow_extrapolation)
    return out


def mixture_solve(T_K, P_Pa, gases, comp, comp_basis, phase_label, m_nacl, allow_extrapolation,
                  *, pair_fn=None, feed_side=None, fault=None, alt_phase=None, door=None):
    """Return the trial result for one state. Raises MixtureFailure(stage, class, text).

    gases: names in stage1.GASES (a gas may repeat, for the normalization gate); comp: water-free
    fractions in the same order; comp_basis: PRINTED_EQ, PRINTED_EQ_PAIRED, FEED_ONLY or PURE_GAS.
    feed_side: 'Y', 'X' or None (FEED_ONLY split: None -> both scenarios, no headline value).
    fault: gate-only injection ('no_z', 'no_gamma', 'no_aw', 'misorder_phi', 'yw_perturb', 'flash_residual').
    """
    L = load(); np = L["np"]; model = L["model"]; yw = L["yw"]; fwr = L["fwr_model"]
    res = {"trial_label": "a trial on top of the model, not the model as printed", "gases": list(gases)}
    # ---------------- INPUT
    if m_nacl is None or (isinstance(m_nacl, float) and not math.isfinite(m_nacl)):
        raise MixtureFailure("INPUT", "COMPOSITION_BOUNDS", "blank salt molality refused")
    if len(gases) != len(comp) or not gases:
        raise MixtureFailure("INPUT", "COMPOSITION_BOUNDS", "gases and composition differ in length")
    for g in gases:
        if g not in L["stage1"].GASES and g not in INERT:
            raise MixtureFailure("INPUT", "COMPOSITION_BOUNDS", "COMPONENT_NO_MODEL %s" % g)
    z = np.array(comp, float)
    if not np.all(np.isfinite(z)) or np.any(z < 0):
        raise MixtureFailure("INPUT", "COMPOSITION_BOUNDS", "composition not finite and nonnegative")
    z = z / z.sum()
    if abs(z.sum() - 1.0) > BAND_INPUT_SUM:
        raise MixtureFailure("INPUT", "COMPOSITION_BOUNDS", "composition sum off by %.3g" % abs(z.sum() - 1))
    if pair_fn is None:
        raise MixtureFailure("INPUT", "COMPOSITION_BOUNDS", "no pair rule supplied")
    Kgg, ksrc = _kmatrix(list(gases), pair_fn)
    res["k_source"] = ksrc
    # ---------------- PURE_GAS_DOOR
    try:
        sol = [g for g in gases if g not in INERT]
        d = door if door is not None else door_all(T_K, P_Pa, sol, m_nacl, allow_extrapolation)
    except ValueError as exc:
        txt = str(exc)
        scope = bool(re.search(r"(temperature|pressure|m_nacl) \S+ .*(above|below)|Shibue|envelope", txt))
        raise MixtureFailure("PURE_GAS_DOOR", "SCOPE_REFUSAL" if scope else "UNCLASSIFIED", txt[:300])
    except Exception as exc:  # noqa: BLE001  (classified, never swallowed)
        raise MixtureFailure("PURE_GAS_DOOR", "UNCLASSIFIED", "%s: %s" % (type(exc).__name__, str(exc)[:300]))
    aws = [d[g].yw_aw_factor for g in d]
    for g, r in d.items():
        for nm, v in (("k_H", r.k_H_gas_Pa), ("gamma", r.gamma_gas), ("a_w", r.yw_aw_factor)):
            if v is None or not math.isfinite(v) or v <= 0:
                raise MixtureFailure("PURE_GAS_DOOR", "NONFINITE", "%s %s = %r" % (g, nm, v))
    if max(aws) / min(aws) - 1.0 > BAND_AW_REL:
        raise MixtureFailure("PURE_GAS_DOOR", "NONFINITE", "a_w differs across gases")
    res["extrapolated"] = any(bool((r.provenance or {}).get("extrapolated")) for r in d.values())
    # ---------------- DRY_FLASH
    zstar = z.copy()
    res["dry_state"] = "pure"
    res["eos_phase_verdict"] = "single_gas"
    res["scenarios"] = None
    distinct = len(set(gases)) > 1
    flash_rec = None
    if distinct:
        try:
            # Stability trial vectors may include zero fractions. Those logarithms
            # are expected; convergence and phase acceptance are checked below.
            with np.errstate(divide="ignore", invalid="ignore"):
                flash_rec = _ext_flash(list(gases), z, T_K, P_Pa, Kgg, fault)
        except Exception as exc:  # noqa: BLE001
            if comp_basis == "FEED_ONLY":
                raise MixtureFailure("DRY_FLASH", "NONCONVERGENCE", "external flash raised %s: %s" % (type(exc).__name__, str(exc)[:200]))
            flash_rec = None
        if comp_basis in ("PRINTED_EQ", "PRINTED_EQ_PAIRED"):
            # diagnostic only: the printed composition is never replaced
            if flash_rec is None:
                res["eos_phase_verdict"] = "flash_failed"
            elif flash_rec["split"]:
                res["eos_phase_verdict"] = "would_split"
            elif flash_rec["feed_unstable"]:
                res["eos_phase_verdict"] = "flash_failed"
            else:
                res["eos_phase_verdict"] = "stable"
            res["dry_state"] = "imposed"
        elif comp_basis == "FEED_ONLY":
            if flash_rec["split"]:
                b, X, Y = flash_rec["beta"], np.array(flash_rec["X"]), np.array(flash_rec["Y"])
                if not (0.0 < b < 1.0):
                    raise MixtureFailure("DRY_FLASH", "NONCONVERGENCE", "beta outside (0,1)")
                if flash_rec["residual"] > L["ps"].FLASH_OK:
                    raise MixtureFailure("DRY_FLASH", "NONCONVERGENCE", "flash residual %.3g above FLASH_OK" % flash_rec["residual"])
                mb = float(np.max(np.abs(z - b * Y - (1 - b) * X)))
                if mb > BAND_MASS_BALANCE:
                    raise MixtureFailure("DRY_FLASH", "NONCONVERGENCE", "mass balance %.3g" % mb)
                if np.any(X < 0) or np.any(Y < 0) or abs(X.sum() - 1) > BAND_PHASE_SUM or abs(Y.sum() - 1) > BAND_PHASE_SUM:
                    raise MixtureFailure("DRY_FLASH", "COMPOSITION_BOUNDS", "phase composition out of bounds")
                # CONVENTION_COMPAT on our convention
                comps_g = [_cp(g) for g in gases]
                lx, ly = _lnphi(T_K, P_Pa, X, comps_g, Kgg), _lnphi(T_K, P_Pa, Y, comps_g, Kgg)
                gap = max(abs(math.log(X[i]) + lx[i] - math.log(Y[i]) - ly[i]) for i in range(len(gases)) if X[i] > 0 and Y[i] > 0)
                res["convention_gap"] = gap
                res["mass_balance"] = mb
                res["flash"] = flash_rec
                if gap > BAND_CONVENTION:
                    raise MixtureFailure("CONVENTION_COMPAT", "NONCONVERGENCE", "phase ln f gap %.3g on our convention" % gap)
                res["dry_state"] = "split"
                res["eos_phase_verdict"] = "split"
                sides = {"Y": Y, "X": X}
                if feed_side in sides:
                    zstar = sides[feed_side]; res["feed_side"] = feed_side
                else:
                    res["feed_side"] = "scenarios"
                    res["scenarios"] = {}
                    for side in ("Y", "X"):
                        sub = mixture_solve(T_K, P_Pa, gases, list(sides[side]), "PRINTED_EQ", "feed-" + side, m_nacl,
                                            allow_extrapolation, pair_fn=pair_fn, door=d)
                        res["scenarios"][side] = {"m": sub["m"], "x": sub["x"], "y_w": sub["y_w"]}
            else:
                if flash_rec["residual"] != float("inf") and flash_rec["residual"] > L["ps"].FLASH_OK and fault == "flash_residual":
                    raise MixtureFailure("DRY_FLASH", "NONCONVERGENCE", "forced flash residual %.3g" % flash_rec["residual"])
                if flash_rec["feed_unstable"]:
                    raise MixtureFailure("DRY_FLASH", "NONCONVERGENCE", "no accepted split, but the feed is unstable")
                res["dry_state"] = "single"
                res["eos_phase_verdict"] = "stable"
        if flash_rec is not None:
            res["flash"] = flash_rec
    res["z_star"] = [float(v) for v in zstar]
    # ---------------- gas fugacity, dry (water held at zero)
    water = model._load_critical_props("h2o")
    comps_g = [_cp(g) for g in gases]
    comps = comps_g + [water]
    K = _full_k(list(gases), Kgg)
    n = len(gases)
    try:
        lnphi = _lnphi(T_K, P_Pa, list(zstar) + [0.0], comps, K)
        dry_root = _root_record(T_K, P_Pa, list(zstar) + [0.0], comps, K)
    except Exception as exc:  # noqa: BLE001
        raise MixtureFailure("PURE_GAS_DOOR", "NONFINITE", "dry fugacity: %s" % str(exc)[:200])
    phi = [math.exp(v) for v in lnphi[:n]]
    if fault == "misorder_phi":
        phi = phi[::-1]
    if any((not math.isfinite(p)) or p <= 0 for p in phi):
        raise MixtureFailure("PURE_GAS_DOOR", "NONFINITE", "phi_i not finite and positive")
    res["phi"] = phi
    res["dry_root"] = dry_root
    B = []
    for i, g in enumerate(gases):
        if g in INERT:
            B.append(0.0)
            continue
        zi = 1.0 if fault == "no_z" else zstar[i]
        gam = 1.0 if fault == "no_gamma" else d[g].gamma_gas
        B.append(P_Pa * zi * phi[i] / d[g].k_H_gas_Pa / gam)
    Btot = sum(B)
    aw = 1.0 if fault == "no_aw" else d[sol[0]].yw_aw_factor
    try:
        terms = fwr._state_terms(T_K, P_Pa)
    except Exception as exc:  # noqa: BLE001
        raise MixtureFailure("WATER_CLOSURE", "WATER_REFERENCE", "state terms: %s" % str(exc)[:200])

    def mapping(y):
        y = float(y)
        yvec = [(1.0 - y) * float(v) for v in zstar] + [y]
        lp = _lnphi(T_K, P_Pa, yvec, comps, K)
        phi_w = math.exp(float(lp[n]))
        A = (terms["f0_water_bar"] * aw) / (phi_w * terms["P_bar"])
        return (1.0 - Btot) / (1.0 / A - Btot), phi_w

    try:
        loop = yw._run_d217_controlled_loop(mapping, max_cycles=yw._CONTROLLED_MAX_CYCLES,
                                            residual_rtol=yw._CONTROLLED_RESIDUAL_RTOL,
                                            aitken_rtol=yw._CONTROLLED_AITKEN_RTOL, aitken_atol=yw._CONTROLLED_AITKEN_ATOL)
    except Exception as exc:  # noqa: BLE001
        raise MixtureFailure("WATER_CLOSURE", "NONCONVERGENCE", "loop raised %s: %s" % (type(exc).__name__, str(exc)[:200]))
    if not loop.converged:
        raise MixtureFailure("WATER_CLOSURE", "NONCONVERGENCE", "controlled loop not converged")
    y_w = float(loop.y_w)
    if fault == "yw_perturb":
        y_w *= 1.0 + 1e-6
    if not (math.isfinite(y_w) and 0.0 < y_w < 1.0):
        raise MixtureFailure("FINAL_BOUNDS", "COMPOSITION_BOUNDS", "y_w = %r" % y_w)
    ymap, phi_w = mapping(y_w)
    wc = abs(y_w - ymap) / y_w
    res["water_closure"] = wc
    if wc > BAND_WATER_CLOSURE:
        raise MixtureFailure("WATER_CLOSURE", "NONCONVERGENCE", "|y_w - map(y_w)|/y_w = %.3g" % wc)
    wet_root = _root_record(T_K, P_Pa, [(1.0 - y_w) * float(v) for v in zstar] + [y_w], comps, K)
    res["wet_root"] = wet_root
    x = [B[i] * (1.0 - y_w) for i in range(n)]
    x_w = 1.0 - sum(x)
    # ---------------- COUPLED_EQ (recomputed after the loop)
    phi_chk = [math.exp(v) for v in _lnphi(T_K, P_Pa, list(zstar) + [0.0], comps, K)[:n]]
    gas_res = 0.0
    for i, g in enumerate(gases):
        if zstar[i] > 0 and g not in INERT:
            r = x[i] * d[g].k_H_gas_Pa * d[g].gamma_gas / ((1.0 - y_w) * zstar[i] * P_Pa * phi_chk[i]) - 1.0
            gas_res = max(gas_res, abs(r))
    lpw = _lnphi(T_K, P_Pa, [(1.0 - y_w) * float(v) for v in zstar] + [y_w], comps, K)
    wat_res = abs(y_w * math.exp(lpw[n]) * terms["P_bar"] / (x_w * terms["f0_water_bar"] * d[sol[0]].yw_aw_factor) - 1.0)
    res["coupled_gas"] = gas_res
    res["coupled_water"] = wat_res
    if not (gas_res <= BAND_COUPLED_GAS):
        raise MixtureFailure("COUPLED_EQ", "NONCONVERGENCE", "gas equation residual %.3g" % gas_res)
    if not (wat_res <= BAND_COUPLED_WATER):
        raise MixtureFailure("COUPLED_EQ", "NONCONVERGENCE", "water equation residual %.3g" % wat_res)
    # ---------------- FINAL_BOUNDS
    if not (x_w > 0) or any((not math.isfinite(v)) or v < 0 or v >= 1 for v in x):
        raise MixtureFailure("FINAL_BOUNDS", "COMPOSITION_BOUNDS", "x out of bounds")
    m = [N_W * v / x_w for v in x]
    for i in range(n):
        if not math.isfinite(m[i]) or (m[i] <= 0 and zstar[i] > 0 and gases[i] not in INERT):
            raise MixtureFailure("FINAL_BOUNDS", "NONFINITE", "m not finite and positive")
    xs, ms = {}, {}
    for i, g in enumerate(gases):
        xs[g] = xs.get(g, 0.0) + x[i]
        ms[g] = ms.get(g, 0.0) + m[i]
    res.update(x=xs, m=ms, y_w=y_w, x_w=x_w, phi_w=phi_w, stage="OK")
    # ---------------- flags
    lab = phase_label or ""
    flags = []
    if lab.startswith(VAPOUR_LABELS) or (res.get("feed_side") == "Y"):
        if dry_root["root_class"] == "smallest":
            flags.append("ROOT_LABEL_CONFLICT")
    if lab.startswith(LIQUID_LABELS) or res.get("feed_side") == "X":
        if dry_root["root_class"] == "largest":
            flags.append("ROOT_LABEL_CONFLICT")
    if wet_root["root_class"] != dry_root["root_class"]:
        flags.append("WET_ROOT_SWITCH")
    res["flags"] = flags
    # ---------------- alternate printed phase diagnostic
    if alt_phase:
        az = np.array([alt_phase["comp"].get(g, 0.0) for g in gases], float)
        la = _lnphi(T_K, P_Pa, list(az) + [0.0], comps, K)
        gaps = [abs(math.log(zstar[i]) + lnphi[i] - math.log(az[i]) - la[i]) for i in range(n) if zstar[i] > 0 and az[i] > 0]
        res["alt_phase_gap"] = max(gaps) if gaps else None
    return res
