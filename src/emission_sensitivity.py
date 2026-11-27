"""Use the specified one-factor emission and noise settings and generated baseline results. Write the exact persistent-state outcomes in Supplement Table S13."""

from fractions import Fraction as F
from math import comb
import json
from result_paths import results_directory
R = results_directory()
DEFAULT = (F(1, 10), F(4, 5), F(7, 8), F(0))
SCENARIOS = [('default', DEFAULT)] + [(name, tuple((value if j == i else x for j, x in enumerate(DEFAULT)))) for name, i, value in [('p0_005', 0, F(1, 20)), ('p0_015', 0, F(3, 20)), ('p1_06', 1, F(3, 5)), ('p1_09', 1, F(9, 10)), ('fault_075', 2, F(3, 4)), ('fault_1', 2, F(1)), ('noise_005', 3, F(1, 20)), ('noise_01', 3, F(1, 10))]]

def probabilities(parameters, sensor, changed):
    p0, p1, flip, noise = parameters
    p = p1 if changed else p0
    return tuple((noise + (1 - 2 * noise) * (p + flip * (1 - 2 * p) if sensor == c + 1 else p) for c in (0, 1)))

def tail(n, p, lo, hi):
    return sum((F(comb(n, k)) * p ** k * (1 - p) ** (n - k) for k in range(lo, hi + 1)), F(0))

def probability(parameters, sensor, onset):
    pre = probabilities(parameters, sensor, False)
    post = probabilities(parameters, sensor, onset is not None)
    return sum((tail(14, pre[o], 13, 14) * tail(14, pre[1 - o], 0, 3) * tail(6, post[1 - o], 5, 6) * tail(6, post[o], 0, 3) for o in (0, 1)), F(0))

def convolution(n, p):
    d = [F(1)]
    for _ in range(n):
        nxt = [F(0)] * (len(d) + 1)
        for k, w in enumerate(d):
            nxt[k] += w * (1 - p)
            nxt[k + 1] += w * p
        d = nxt
    return d

def check(parameters, sensor, onset):
    pre = probabilities(parameters, sensor, False)
    post = probabilities(parameters, sensor, onset is not None)
    d = [convolution(n, p) for n, p in zip((14, 14, 6, 6), pre + post)]
    return sum((sum(d[o][13:]) * sum(d[1 - o][:4]) * sum(d[2 + 1 - o][5:]) * sum(d[2 + o][:4]) for o in (0, 1)), F(0))

def run():
    rows = []
    for name, parameters in SCENARIOS:
        for sensor, onset in [(s, None) for s in range(3)] + [(s, 30) for s in (1, 2)]:
            p = probability(parameters, sensor, onset)
            assert p == check(parameters, sensor, onset) and 0 <= p <= 1
            rows.append(dict(scenario=name, parameters=list(map(str, parameters)), rate='0', initial_sensor=sensor, onset=onset, alarm_probability=dict(exact=str(p), decimal=float(p))))
    baseline = json.loads((R / 'pair_comparators.json').read_text(encoding='utf-8'))['rows']
    for x in rows:
        if x['scenario'] == 'default':
            y = next((y for y in baseline if y['name'] == 'abc_h13' and y['rate'] == '0' and (y['initial_sensor'] == x['initial_sensor']) and (y['onset'] == x['onset'])))
            assert x['alarm_probability'] == y['alarm_probability']
        if x['scenario'].startswith('p1_') and x['onset'] is None:
            y = next((y for y in rows if y['scenario'] == 'default' and y['initial_sensor'] == x['initial_sensor'] and (y['onset'] is None)))
            assert x['alarm_probability'] == y['alarm_probability']
    result = dict(rows=rows, checks=dict(closed_form_convolution_matches=45, default_baseline_matches=5, null_invariance_checks=6))
    (R / 'emission_sensitivity.json').write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
    for name, _ in SCENARIOS:
        xs = [x for x in rows if x['scenario'] == name]
        risk = max((x['alarm_probability']['decimal'] for x in xs if x['onset'] is None))
        power = next((x['alarm_probability']['decimal'] for x in xs if x['initial_sensor'] == 1 and x['onset'] == 30))
        print(name, 'null%', 100 * risk, 'targetpower%', 100 * power)
if __name__ == '__main__':
    run()
