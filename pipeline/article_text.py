"""Prose diagnostics, with fixed coefficients and no optimisation.

The R2.5 wet-gas instrument and its A-9 G4 rerun use group A only: all
freshwater and NaCl calibration solubility points, not water-content or
validation points. The consistent wet-fugacity loop stops below 1e-10
relative movement in y_w (50 cycles), then checks water/gas residuals at
1e-8/1e-10. Changes are 100*(m_consistent/m_base-1); the tail uses abs > 1.

The temperature trace points to n2_lambda.py (analytic shape-3 minimum)
and co2h2s_lambda.py (273.15 + 0.05*k, k=0..2999; P=0.1,10,50 MPa;
m=1,3,6 mol/kg). Only interior minima enter the range. The latter source
reports a range, with no scalar reduction rule. Preserve that range when
it does not collapse; do not manufacture a single representative T.
"""
from __future__ import annotations

import math
import numpy as np

from aquasolx import equation_of_state as eos, freshwater_model as fw
from aquasolx import parameters, salt_model as sm, scoring


def wet_changes(gas, coefficients_dir=None, data_dir=None):
    """Consistent wet-feed changes over this gas's calibration points; fail closed."""
    cs = parameters.load_coefficients(coefficients_dir)
    gc, wc, pair = cs.components[gas], cs.components[parameters.WATER], cs.freshwater[gas]
    kij = np.array([[0.0, pair.kij], [pair.kij, 0.0]])
    changes = []
    for medium in scoring.MEDIA:
        for row in scoring.calibration_rows(gas, medium, data_dir):
            T, P, m = row['T_K'], row['P_MPa'] * 1e6, row['m_NaCl_mol_per_kg']
            base = sm.solve(gas, T, P, m, coefficients_dir=coefficients_dir)
            cache = {(T, P): fw.water_terms(T, P, wc)}

            def phi(y):
                return math.exp(eos.ln_phi_mixture(T, P, [1-y, y], [gc, wc], kij, root='stable')[0])

            def water(B):
                return fw.solve_state(gc, wc, pair, T, P, fixed_B=B, root='stable',
                                      water_activity=base.water_activity, water_terms_cache=cache)[1]

            y = base.y_w
            for _ in range(50):
                B = (P * phi(y) / base.k_H_Pa) / base.gamma_gas
                new = water(B)
                if not math.isfinite(new) or not 0 < new < 1:
                    raise ValueError(f'{gas}: wet-feed y_w outside (0,1) at {T}, {P}, {m}')
                step = abs(new-y)/y
                y = new
                if step < 1e-10:
                    break
            else:
                raise ValueError(f'{gas}: wet-feed loop did not converge at {T}, {P}, {m}')
            phi_star = phi(y)
            B = (P * phi_star / base.k_H_Pa) / base.gamma_gas
            x = B * (1-y)
            water_res = abs(y-water(B))/y
            gas_res = abs(x*base.gamma_gas*base.k_H_Pa/((1-y)*P*phi_star)-1)
            if not (0 < x < 1 and water_res <= 1e-8 and gas_res <= 1e-10):
                raise ValueError(f'{gas}: wet-feed final check failed at {T}, {P}, {m}')
            wet = sm.MOL_WATER_PER_KG*x/(1-x)
            changes.append(100*(wet/base.m_gas-1))
    return changes


def temperature_minima(gas, salt):
    """Full-precision lower/upper interior minima under the original trace rule."""
    if gas == 'N2':
        T = math.sqrt(salt.lambda_c[2]/salt.lambda_c[1])
        return T, T
    grid = [273.15 + 0.05*k for k in range(3000)]
    minima = []
    for P in (0.1e6, 10e6, 50e6):
        for m in (1.0, 3.0, 6.0):
            i = min(range(len(grid)), key=lambda k: sm.ln_gamma_nacl(grid[k], P, m, salt))
            if 0 < i < len(grid)-1:
                minima.append(grid[i])
    if not minima:
        raise ValueError(f'{gas}: no interior salt-effect minimum on the trace grid')
    return min(minima), max(minima)
