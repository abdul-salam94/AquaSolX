"""Five prose results compared with the revised paper at its printed precision."""
import statistics

from aquasolx import parameters
from pipeline import article_text, shared


def run(ctx: dict):
    if ctx.get('quick'):
        return
    rows = []
    for trace, gas, paper in [('N-FR-003', 'N2', '340'), ('N-AC-003', 'H2S', '350'),
                              ('N-AC-004', 'CO2', '350-390')]:
        lo, hi = article_text.temperature_minima(gas, ctx['coefficients'].salt[gas])
        # Round to tens as in the trace. A range remains a range.
        printed = f'{round(lo, -1):.0f}'
        if hi != lo:
            printed += f'-{round(hi, -1):.0f}'
        rows.append([trace, '6.5', gas, f'{gas.lower()}_salt_effect_min_T_rounded_K', lo, hi,
                     'K', printed, paper, printed == paper,
                     'analytic shape-3 minimum' if gas == 'N2' else
                     'interior minima on original 0.05 K, 3 pressure x 3 molality grid; range retained'])
    changes = shared.run_tasks(article_text.wet_changes,
                               [(g, ctx['coefficients_dir'], ctx.get('data_dir')) for g in parameters.GASES],
                               shared.workers_of(ctx))
    absolute = [abs(x) for group in changes for x in group]
    method = f'R2.5 consistent wet loop, group A: {len(absolute)} calibration solubility points'
    for trace, quantity, value, printed, paper, unit in [
        ('N-S2F-p02-265', 'wet_median_abs_change_percent', statistics.median(absolute),
         f'{statistics.median(absolute):.3f}', '0.004', '%'),
        ('N-S2F-p02-266', 'n_over_1_percent', sum(x > 1 for x in absolute),
         str(sum(x > 1 for x in absolute)), '181', 'points'),
    ]:
        rows.append([trace, '2.3', 'all', quantity, value, value, unit, printed, paper, printed == paper, method])
    path = shared.write_table(ctx['out']/'tables/text_results.csv',
                              ['Trace', 'Paper section', 'Gas', 'Quantity', 'Value', 'Value upper', 'Unit',
                               'Value as printed', 'Paper value', 'Matches paper', 'Method'], rows)
    print(f'Prose diagnostics: {sum(r[9] for r in rows)}/5 match the paper; {path}')
    return ctx
