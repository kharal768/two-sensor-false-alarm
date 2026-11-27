"""Use the one-factor emission model and prescribed wider parameter grid. Write exact minimum and maximum scenario probabilities and null risks for Supplement Table S14."""

from fractions import Fraction as F
import json
import emission_sensitivity as base
from result_paths import results_directory
R = results_directory()

def run():
    scenarios = [('default', None, base.DEFAULT)] + [(name, F(k, 10), tuple((F(k, 10) if j == i else v for j, v in enumerate(base.DEFAULT)))) for i, name in enumerate(('p0', 'p1', 'f', 'e')) for k in range(1, 10)]
    rows = []
    for name, value, parameters in scenarios:
        for s, onset in [(s, None) for s in range(3)] + [(s, 30) for s in (1, 2)]:
            p = base.probability(parameters, s, onset)
            assert p == base.check(parameters, s, onset)
            rows.append(dict(parameter=name, value=str(value) if value is not None else None, parameters=list(map(str, parameters)), initial_sensor=s, onset=onset, rate='0', probability=dict(exact=str(p), decimal=float(p))))
    summaries = []
    for name in ('p0', 'p1', 'f', 'e'):
        xs = [x for x in rows if x['parameter'] in (name, 'default')]
        powers = [x for x in xs if x['onset'] == 30 and x['initial_sensor'] == 1]
        lo = min(powers, key=lambda x: F(x['probability']['exact']))
        hi = max(powers, key=lambda x: F(x['probability']['exact']))
        null = max((x for x in xs if x['onset'] is None), key=lambda x: F(x['probability']['exact']))
        span = 100 * (F(hi['probability']['exact']) - F(lo['probability']['exact']))
        summaries.append(dict(parameter=name, min_power=lo, max_power=hi, power_range_pp=dict(exact=str(span), decimal=float(span)), max_point_null=null))
    result = dict(rows=rows, summaries=summaries, convolution_matches=len(rows))
    (R / 'parameter_sensitivity.json').write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
    for x in summaries:
        print(x['parameter'], 'power range pp', x['power_range_pp']['decimal'], 'min/max power%', 100 * x['min_power']['probability']['decimal'], 100 * x['max_power']['probability']['decimal'], 'max null%', 100 * x['max_point_null']['probability']['decimal'])
if __name__ == '__main__':
    run()
