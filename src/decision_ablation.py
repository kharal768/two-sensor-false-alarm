"""Evaluate the eight decision-condition subsets at zero switching.

Use the specified emissions and compare common cases to the pair-comparator
grid. Write the exact probabilities for Table 4 and Supplement Table S9.
"""

from fractions import Fraction as F
from itertools import product
from math import comb
import json
import monitor_model as core
from result_paths import results_directory
ROOT = results_directory()

def count_distribution(channel, slots, sensor, onset):
    probs = [F(1)]
    for slot in slots:
        p = core.emission(sensor, onset is not None and slot >= onset)[channel]
        nxt = [F(0)] * (len(probs) + 1)
        for k, w in enumerate(probs):
            nxt[k] += w * (1 - p)
            nxt[k + 1] += w * p
        probs = nxt
    return probs

def distributions(sensor, onset):
    return [count_distribution(c, range(1 + c, 29, 2), sensor, onset) for c in (0, 1)] + [count_distribution(c, (30, 32, 34, 36, 38, 40), sensor, onset) for c in (0, 1)]

def rectangle(mask, orientation):
    a, b, c = mask
    bounds = [(0, 14), (0, 14), (0, 6), (0, 6)]
    if a:
        bounds[orientation] = (13, 14)
        bounds[1 - orientation] = (0, 3)
    if b:
        bounds[2 + 1 - orientation] = (5, 6)
    if c:
        bounds[2 + orientation] = (0, 3)
    return bounds

def probability(mask, ds):
    rects = [rectangle(mask, o) for o in (0, 1)]
    intersection = [(max(x[0], y[0]), min(x[1], y[1])) for x, y in zip(*rects)]

    def mass(rect):
        value = F(1)
        for d, (lo, hi) in zip(ds, rect):
            value *= sum(d[lo:hi + 1], F(0)) if lo <= hi else F(0)
        return value
    return mass(rects[0]) + mass(rects[1]) - mass(intersection)

def run():
    masks = list(product((0, 1), repeat=3))
    conditions = [(s, None) for s in range(3)] + [(s, v) for v in (1, 10, 20, 28, 30, 35, 40) for s in (1, 2)]
    rows = []
    for s, v in conditions:
        ds = distributions(s, v)
        for mask in masks:
            p = probability(mask, ds)
            assert 0 <= p <= 1
            rows.append(dict(components=''.join((n for n, b in zip('ABC', mask) if b)) or 'none', initial_sensor=s, onset=v, rate='0', alarm_probability=dict(exact=str(p), decimal=float(p)), expected_cost=40))
    # Enumerate the four block counts independently to check all component subsets.
    ds = distributions(1, 30)
    totals = {m: F(0) for m in masks}
    for counts in product(range(15), range(15), range(7), range(7)):
        w = F(1)
        for d, k in zip(ds, counts):
            w *= d[k]
        for mask in masks:
            accepted = any(((not mask[0] or (counts[o] >= 13 and counts[1 - o] <= 3)) and (not mask[1] or counts[2 + 1 - o] >= 5) and (not mask[2] or counts[2 + o] <= 3) for o in (0, 1)))
            if accepted:
                totals[mask] += w
    assert all((totals[m] == probability(m, ds) for m in masks))
    baseline = json.loads((ROOT / 'pair_comparators.json').read_text(encoding='utf-8'))['rows']
    matched = 0
    for row in rows:
        name = {'ABC': 'abc_h13', 'BC': 'post_only'}.get(row['components'])
        if name:
            other = next((x for x in baseline if x['name'] == name and x['rate'] == '0' and (x['initial_sensor'] == row['initial_sensor']) and (x['onset'] == row['onset'])))
            # The terminal event is unchanged by unneeded acquisitions under the fixed rule.
            assert row['alarm_probability']['exact'] == other['alarm_probability']['exact']
            matched += 1
    for s, v in conditions:
        ds = distributions(s, v)
        for m in masks:
            for i in range(3):
                if m[i]:
                    less = list(m)
                    less[i] = 0
                    assert probability(tuple(less), ds) >= probability(m, ds)
    result = dict(rows=rows, checks=dict(exhaustive_count_outcomes=15 * 15 * 7 * 7, all_eight_variants_crosschecked=True, baseline_rows_matched=matched, event_nesting_checked=True))
    (ROOT / 'decision_ablation.json').write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
    for m in masks:
        label = ''.join((n for n, b in zip('ABC', m) if b)) or 'none'
        selected = [x for x in rows if x['components'] == label]
        risk = max((F(x['alarm_probability']['exact']) for x in selected if x['onset'] is None))
        target = next((x for x in selected if x['onset'] == 30 and x['initial_sensor'] == 1))
        print(label, 'null%', float(100 * risk), 'power30%', 100 * target['alarm_probability']['decimal'])
    print('Passed: 136 rows, exhaustive 11025-count check, 34 baseline matches, event nesting.')
if __name__ == '__main__':
    run()
