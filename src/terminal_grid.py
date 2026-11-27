"""Evaluate terminal rules and altered emissions using the specified campaign.

Use the pair-comparator results to cross-check overlapping cases. Write
pointwise risks, powers and switch-count contributions for Tables 1, 5 and 6
and the sensitivity cases in Supplement S8.
"""

from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import product
from math import comb, lcm, prod
import json
import bernstein_certificate as cert
import monitor_model as core
from result_paths import results_directory
ROOT = results_directory()
RATES = (F(0), F(1, 100), F(3, 100), F(3, 50), F(1, 10), F(3, 20))
ONSETS = (1, 10, 20, 28, 30, 35, 40)
CAP = F(1, 200)
PAIRS = (30, 32, 34, 36, 38, 40)
DEFAULT_EMISSION = core.emission

def total_count(state, onset=None, rate=None, pair_history=False):
    """Distribution, or conditional distributions indexed by switch count."""
    masses = {(state, 0, 0): 1}
    denominator = 1
    for slot in range(1, 41):
        acquired = (0, 1) if slot in PAIRS else () if pair_history else (0,) if slot <= 28 and slot % 2 else (1,) if slot <= 28 else ()
        observations = {}
        for target in range(3):
            probs = DEFAULT_EMISSION(target, onset is not None and slot >= onset)
            observations[target] = [(int(bits == (1, 1)) if pair_history else sum(bits), prod((probs[c] if bit else 1 - probs[c] for c, bit in zip(acquired, bits)))) for bits in product((0, 1), repeat=len(acquired))]
        obsden = lcm(*(F(p).denominator for outcomes in observations.values() for _, p in outcomes))
        transden = 1 if slot == 1 else 2 if rate is None else lcm((1 - rate).denominator, (rate / 2).denominator)
        targets = {s: [(s, 0, 1)] if slot == 1 else [(z, int(z != s and rate is None), int(transden * (F(1) if z == s else F(1, 2)) if rate is None else transden * (1 - rate if z == s else rate / 2))) for z in range(3)] for s in range(3)}
        nxt = defaultdict(int)
        for (s, count, k), mass in masses.items():
            for z, inc, tw in targets[s]:
                if tw:
                    for bit, p in observations[z]:
                        index = 2 * count + bit if pair_history and acquired else count + bit
                        nxt[z, index, k + inc] += mass * tw * int(p * obsden)
        masses = nxt
        denominator *= obsden * transden
    result = defaultdict(F)
    for (_, count, k), mass in masses.items():
        result[count, k] += F(mass, denominator) * (F(1, comb(39, k)) if rate is None else 1)
    for k in range(40) if rate is None else (0,):
        assert sum((result[c, k] for c in range(64 if pair_history else 41))) == 1
    return result

def calibrate():
    laws = [total_count(s) for s in range(3)]
    for cutoff in range(42):
        bounds = [max(cert.restrict([sum((law[j, k] for j in range(cutoff, 41))) for k in range(40)], F(0), F(3, 20))) for law in laws]
        if max(bounds) <= CAP:
            for state, law in enumerate(laws):
                for rate in (F(0), F(3, 100), F(3, 20)):
                    exact = total_count(state, rate=rate)
                    assert all((cert.evaluate([law[j, k] for k in range(40)], rate) == exact[j, 0] for j in range(41)))
            return (cutoff, bounds, [[str(sum((law[j, k] for j in range(cutoff, 41)))) for k in range(40)] for law in laws])

def evaluate(args):
    rate, state, onset, cutoff = args
    config = dict(core.configuration(), pre_high=13)
    terminal_ab = core.probability(rate, state, onset, spec=dict(config, post_low=6))
    abc = core.probability(rate, state, onset, spec=config)
    total = total_count(state, onset, rate)
    comparator = sum((total[c, 0] for c in range(cutoff, 41)))
    assert abc <= terminal_ab
    return dict(rate=str(rate), state=state, onset=onset, ab=str(terminal_ab), abc=str(abc), total=str(comparator))

def stress(args):
    flip, noise, p1, pre_slots, rate, state, onset = args

    def emission(sensor, changed):
        p = p1 if changed else F(1, 10)
        return tuple((noise + (1 - 2 * noise) * (p + flip * (1 - 2 * p) if sensor == c + 1 else p) for c in range(2)))
    core.emission = emission
    try:
        spec = dict(core.configuration(), pre_slots=pre_slots, pair_slots=list(range(pre_slots + 2, 41, 2)))
        h = 11 if onset is None else 13
        nominal = core.probability(rate, state, onset, spec=dict(spec, pre_high=h))
        ab = core.probability(rate, state, onset, spec=dict(spec, pre_high=13, post_low=len(spec['pair_slots'])))
        return dict(flip=str(flip), noise=str(noise), p1=str(p1), pre_slots=pre_slots, rate=str(rate), state=state, onset=onset, nominal=str(nominal), ab=str(ab))
    finally:
        core.emission = DEFAULT_EMISSION

def run():
    cutoff, bounds, coefficients = calibrate()
    print('Total count threshold', cutoff, 'bounds', list(map(float, bounds)), flush=True)
    nominal = cert.bernstein_coefficients(1)
    r = F(3, 100)
    witness = [v * comb(39, k) * r ** k * (1 - r) ** (39 - k) for k, v in enumerate(nominal)]
    assert sum(witness) == core.probability(r, 1)
    defaults = (F(7, 8), F(0), F(4, 5), 28)
    scenarios = [defaults, (F(17, 20), *defaults[1:]), (F(9, 10), *defaults[1:]), (F(3, 4), *defaults[1:]), (*defaults[:3], 26)]
    stress_cases = [(*scenario, r, s, None) for scenario in scenarios for r in (F(0), F(3, 100), F(3, 20)) for s in range(3)]
    stress_cases += [(f, F(0), F(4, 5), 28, r, 1, None) for f in (F(37, 40), F(19, 20)) for r in (F(3, 100), F(1, 25), F(1, 20))]
    stress_cases += [(F(7, 8), e, p, 28, r, 1, 30) for e in (F(0), F(1, 20)) for p in (F(7, 10), F(4, 5)) for r in (F(0), F(3, 100))]
    with ProcessPoolExecutor(max_workers=5) as pool:
        grid = list(pool.map(evaluate, [(r, s, v, cutoff) for r in RATES for s in range(3) for v in (None, *ONSETS)]))
        stress_rows = list(pool.map(stress, stress_cases))
    ref = json.loads((ROOT / 'pair_comparators.json').read_text(encoding='utf-8'))['rows']
    lookup = {(x['rate'], x['initial_sensor'], x['onset']): x['alarm_probability']['exact'] for x in ref if x['name'] == 'abc_h13'}
    for row in grid:
        key = (row['rate'], row['state'], row['onset'])
        if key in lookup:
            assert F(lookup[key]) == F(row['abc'])
        if row['onset'] is None:
            assert F(row['total']) <= bounds[row['state']]
    data = dict(grid=grid, stress=stress_rows, total_cutoff=cutoff, total_bounds=list(map(str, bounds)), total_coefficients=coefficients, nominal_coefficients=list(map(str, nominal)), witness_switch_mass=list(map(str, witness)))
    (ROOT / 'terminal_grid.json').write_text(json.dumps(data, indent=2) + '\n', encoding='utf-8')
    print('Saved', len(grid), len(stress_rows), flush=True)
if __name__ == '__main__':
    run()
