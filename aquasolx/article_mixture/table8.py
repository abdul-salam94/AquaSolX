"""Article Table 8 from regenerated mixture calculation rows."""
import csv, sys, json, re, collections




def rd(p):
    f = open(p, encoding="utf8"); f.readline(); return list(csv.DictReader(f))


def make(MIX, BRI, FEE, OUT):
    M = rd(MIX); B = rd(BRI); FD = rd(FEE)
    
    
    def sig3(s):
        d = ("%.10g" % float(s)).replace(".", "").lstrip("0").rstrip("0"); return len(d) >= 3
    
    
    def year(s):
        m = re.search(r"(19|20)\d\d", s); return int(m.group()) if m else 0
    
    
    FEED_OK = {"chapoy2004_gasmixture_ch4"}
    
    
    def rel(x, yr=True):  # reliability filter without the box test (as the section-table builder)
        if x["status"] != "scored" or x["bank_printed_defect"]: return False
        if x["comp_basis"] != "PRINTED_EQ" and not (x["comp_basis"] == "FEED_ONLY" and x["source_id"] in FEED_OK): return False
        if (yr and year(x["source_id"]) < 1990) or not sig3(x["observed_value"]): return False
        if float(x["m_nacl"] or 0) != 0: return False
        c = json.loads(x["comp_values"]); return len(c) >= 2 and min(c.values()) > 0
    
    
    def inbox(x): return x["extrapolated"] == "False" and x["fwr_in_scope"] == "True"
    
    
    def fam(s): return re.sub(r"_(t\d(_\w+)?|table\w*)$", "", s)
    
    
    def key(x): return (fam(x["source_id"]), x["analyte"], tuple(sorted(json.loads(x["comp_values"]))))
    
    
    out = []
    
    
    def stat(rs):
        d = [abs(float(r)) for r in rs]; return (len(d), sum(d) / len(d) if d else None)
    
    
    def rng(v): return ("%g to %g" % (min(v), max(v)) if min(v) != max(v) else "%g" % min(v)) if v else ""
    
    
    def row(label, system, source, gas, medium, rows, ins, outs, extra=None):
        n1, a1 = stat(ins); n2, a2 = stat(outs); n3, a3 = stat(ins + outs)
        d = [float(x) for x in ins + outs]
        r = dict(row=label, system=system, source=source, dissolved_gas=gas, water_salt=medium,
                 T_K=rng([float(x["T_K"]) for x in rows]), P_MPa=rng([float(x["P_MPa"]) for x in rows]),
                 n_inside=n1, AARD_inside=a1, n_outside=n2, AARD_outside=a2, n_all=n3, AARD_all=a3,
                 bias_all=(sum(d) / len(d) if d else None), n_low_all=sum(v < 0 for v in d))
        if extra: r.update(extra)
        out.append(r)
    
    
    cand = collections.defaultdict(list)
    for x in M:
        if rel(x): cand[key(x)].append(x)
    PAN = [
        ("a", "N2 + CO2", "Liu et al. (2012)", "N2", "water", ("Liu", "n2", ("co2", "n2"))),
        ("b", "CH4 + C2H6 + n-C4H10 (feed-based)", "Chapoy et al. (2004)", "CH4", "water", ("chapoy2004_gasmixture_ch4", "ch4", None)),
        ("c", "CH4 + C2H6 (reservoir)", "Dhima et al. (1998)", "CH4", "water", ("dhima1998_ch4c2h6_mixture", "ch4", None)),
        ("d", "CH4 + n-C4H10 (reservoir)", "Dhima et al. (1998)", "CH4", "water", ("dhima1998_ch4c4_mixture", "ch4", None)),
        ("e", "CH4 + CO2", "Dhima et al. (1999)", "CH4", "water", ("dhima1999_ch4co2_mixture", "ch4", None)),
        ("f", "CH4 + CO2", "Hayashi et al. (2014)", "CH4", "water", ("hayashi2014", "ch4", None)),
        ("g", "CH4 + CO2", "Qin et al. (2008)", "CH4", "water", ("qin2008", "ch4", None)),
    ]
    for letter, system, source, gas, medium, (pre, an, gs) in PAN:
        ks = [k for k in cand if k[0].lower().startswith(pre.lower()) and k[1] == an and (gs is None or k[2] == gs)]
        allr = [x for k in ks for x in cand[k]]
        if letter == "d": allr = [x for x in allr if float(x["T_K"]) >= 323 and float(x["P_MPa"]) >= 10]
        if letter == "a": allr = [x for x in allr if x["source_id"].lower().startswith("liu-2012")]
        ins = [x for x in allr if inbox(x)]; outs = [x for x in allr if not inbox(x)]
        row(letter, system, source, gas, medium, allr, [x["dev_pct"] for x in ins], [x["dev_pct"] for x in outs])
    h = [x for x in B if x["source"] == "Liu2012-T2" and x["scenario"] == "O_other_salt_path_ZG_aw" and x["analyte"] == "n2" and x["status"] == "scored"]
    row("h", "N2 + CO2 (Table 2, mixed-salt brine)", "Liu et al. (2012)", "N2", "NaCl+KCl+CaCl2 5 wt%", h,
        [x["dev_pct"] for x in h if "extrapolated" not in x["flags"]], [x["dev_pct"] for x in h if "extrapolated" in x["flags"]])
    i = [x for x in B if x["source"].startswith("HP2019-S") and x["scenario"] == "a_salt_free" and x["analyte"] == "co2" and x["status"] == "scored" and abs(float(x["T_K"]) - 283.15) < 0.01]
    row("i", "N2 + CO2 (NaCl brine, salt-free basis)", "Hassanpouryouzband et al. (2019)", "CO2", "NaCl 5, 10, 15 wt%", i,
        [x["dev_pct"] for x in i if "extrapolated" not in x["flags"]], [x["dev_pct"] for x in i if "extrapolated" in x["flags"]])
    for lab, pre, scen, nm in [("Gao-NaCl", "Gao1997", "E2_NaCl_equal_wt%", "NaHCO3 water, as NaCl by weight"),
                               ("Gao-WS", "Gao1997", "S_orig", "NaHCO3 water, as equivalent NaCl (W&S)"),
                               ("Tang-NaCl", "Tang2011", "E2_NaCl_bank_TDS_as_NaCl", "formation water, TDS as NaCl"),
                               ("Tang-WS", "Tang2011", "S_orig", "formation water, as equivalent NaCl (W&S)")]:
        rs = [x for x in FD if x["source"].startswith(pre) and x["scenario"] == scen and x["mode"] == "R0_replenished" and x["analyte"] == "total" and not x["flags"].startswith("failed")]
        ex = lambda x: "extrapolated" in x["flags"]
        row(lab, "natural gas", "Gao et al. (1997)" if pre == "Gao1997" else "Tang et al. (2011)", "total gas", nm, rs,
            [x["dev_pct"] for x in rs if not ex(x)], [x["dev_pct"] for x in rs if ex(x)])
    
    # Additional published mixture data sets for Table 8 (Section 6.4), each with
    # the source-specific selection predicate below; scores are split by fitted range.
    sc = [x for x in M if x["status"] == "scored"]
    
    
    def rel_box(x): return rel(x, yr=False) and inbox(x)
    
    
    def resv(x): return float(x["T_K"]) >= 323 and float(x["P_MPa"]) >= 10
    
    
    ADD = [
        ("Kastanidis", "CH4 + CO2", "Kastanidis et al. (2017)", "CO2", "kastanidis2017", "co2", rel_box),
        ("Savary", "CO2 + H2S", "Savary et al. (2012)", "H2S", "savary2012_table4", "h2s", rel_box),
        ("Savary-nobox", "CO2 + H2S (box test dropped, builder rule)", "Savary et al. (2012)", "H2S", "savary2012_table4", "h2s", lambda x: rel(x, yr=False)),
        ("Huang", "CH4 + CO2 + H2S", "Huang et al. (1985)", "H2S", "huang1985", "h2s", lambda x: True),
        ("Dhima-C4-all", "CH4 + n-C4H10, all rows", "Dhima et al. (1998)", "CH4", "dhima1998_ch4c4", "ch4", rel_box),
        ("McKetta", "CH4 + n-C4H10", "McKetta and Katz (1948)", "CH4", "mckettakatz1948", "ch4", resv),
        ("Amirijafari-CH4", "CH4 + C2H6 + C3H8", "Amirijafari and Campbell (1972)", "CH4", "amirijafari1972", "ch4", resv),
        ("Amirijafari-C2H6", "CH4 + C2H6 + C3H8", "Amirijafari and Campbell (1972)", "C2H6", "amirijafari1972", "c2h6", resv),
        ("Amirijafari-C3H8", "CH4 + C2H6 + C3H8", "Amirijafari and Campbell (1972)", "C3H8", "amirijafari1972", "c3h8", resv),
    ]
    for lab, system, source, gas, pre, an, sel in ADD:
        rs = [x for x in sc if x["source_id"].startswith(pre) and x["analyte"] == an and sel(x)]
        row(lab, system, source, gas, "water", rs, [x["dev_pct"] for x in rs if inbox(x)], [x["dev_pct"] for x in rs if not inbox(x)])
    
    json.dump(out, open(OUT, "w", encoding="utf8"), indent=1)
    for r in out:
        print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in r.items() if k not in ("system", "source", "water_salt")})
    return out
