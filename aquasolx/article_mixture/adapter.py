"""Private adapters from the article calculation to AquaSolX's numerical kernels."""
from types import SimpleNamespace as NS
import numpy as np
from .. import equation_of_state as eos, freshwater_model as fw, parameters, salt_model as sm, water_properties as wp

COEFFICIENTS_DIR = None


def coefficients():
    return parameters.load_coefficients(COEFFICIENTS_DIR)


def component(g):
    return coefficients().components[parameters.WATER if g.lower() == "h2o" else parameters.gas_name(g)]


def scope(g):
    s = coefficients().limits[parameters.gas_name(g)]
    return {"T_K": [s.T_min_K, s.T_max_K], "P_Pa": [s.P_min_Pa, s.P_max_Pa], "m_nacl_max": s.m_NaCl_max}


def solve_single_gas(T, P, g, *, molality_salt=None, engine=None, allow_extrapolation=False):
    r = sm.solve(g, T, P, (molality_salt or {}).get("Na", 0),
                 coefficients_dir=COEFFICIENTS_DIR, allow_extrapolation=allow_extrapolation)
    return NS(k_H_gas_Pa=r.k_H_Pa, gamma_gas=r.gamma_gas, yw_aw_factor=r.water_activity,
              m_gas=r.m_gas, y_w=r.y_w, provenance={"extrapolated": r.extrapolated})


model = NS(_load_critical_props=component, _fwr_scope=scope, solve_single_gas=solve_single_gas, ENGINE_FWR="fwr")


def salt_vectors(g):
    s = coefficients().salt[parameters.gas_name(g)]
    return s.lambda_c, s.zeta_c


def ln_gamma_ions(T, P, ions, lam, zet):
    return sm.ln_gamma_chloride(T, P, ions, parameters.SaltCoefficients(0, tuple(lam), tuple(zet)))


def libraries():
    from .vendor import pr_solvers as ps
    from .vendor.pr_eos import CubicEOS
    from .vendor.alpha_functions import alpha_soave, soave_kappa
    from .vendor.components import PROPERTIES
    preos = NS(PR_CANONICAL_CONVENTION=NS(R=eos.R_J_PER_MOL_K),
               PRComponent=lambda name, Tc_K, Pc_Pa, omega, Pc_bar=None: eos.Component(name, Tc_K, Pc_Pa, omega),
               a_i=lambda T,c,conv: eos.attraction_parameter(T,c), b_i=lambda c,conv: eos.covolume(c),
               mixing_rule=eos.mixing_rule, _cubic_roots=eos._cubic_roots, select_Z=eos.stable_root,
               ln_phi_mixture=lambda T,P,y,c,K,conv,root_selection: eos.ln_phi_mixture(T,P,y,c,K,root=root_selection))
    yw = NS(_run_d217_controlled_loop=fw.solve_fixed_point, _CONTROLLED_MAX_CYCLES=fw.MAX_CYCLES,
            _CONTROLLED_RESIDUAL_RTOL=fw.RESIDUAL_RTOL, _CONTROLLED_AITKEN_RTOL=fw.AITKEN_RTOL,
            _CONTROLLED_AITKEN_ATOL=fw.AITKEN_ATOL)
    return dict(np=np, model=model, preos=preos, yw=yw,
                fwr_model=NS(_state_terms=lambda T,P: fw.water_terms(T,P,component("h2o"))),
                waterprops=NS(_if97_in_region1=wp.in_if97_region1, shibue_in_range=wp.shibue_in_range),
                stage1=NS(GASES=("h2","ch4","co2","n2","h2s","c2h6","c3h8","nc4h10"),
                          load_stage1=lambda g: coefficients().freshwater[parameters.gas_name(g)]),
                ps=ps, CubicEOS=CubicEOS, alpha_soave=alpha_soave, soave_kappa=soave_kappa, EXT_PROPS=PROPERTIES)
