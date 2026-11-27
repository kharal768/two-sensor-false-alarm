"""Compute risk bounds, switch paths, and the risk-matched power comparison.

Read the certificates, total-count masses, and pair calibration. Write the
exact brackets, path contributions, detection grid and rankings used in
Tables 1, 3, 5 and 6, Figure 1, and Supplement Tables S2 and S3.
"""

from fractions import Fraction as F
import heapq
import json
import terminal_grid as study
import switch_path_risk as timing
import pair_comparators as pair
import bernstein_certificate as cert
import monitor_model as core
from result_paths import results_directory
ROOT = results_directory()
HIGH = F(3, 20)
TOL = F(1, 10 ** 11)

def read(filename):
    return json.loads((ROOT / filename).read_text(encoding='utf-8'))

def bracket(coefficients):
    local = cert.restrict(coefficients, F(0), HIGH)
    attained, rate = max((local[0], F(0)), (local[-1], HIGH))
    queue = [(-max(local), F(0), HIGH, local)]
    splits = 0
    while -queue[0][0] - attained > TOL:
        _, a, b, arr = heapq.heappop(queue)
        left, right = cert.split(arr)
        mid = (a + b) / 2
        attained, rate = max((attained, rate), (left[-1], mid))
        heapq.heappush(queue, (-max(left), a, mid, left))
        heapq.heappush(queue, (-max(right), mid, b, right))
        splits += 1
    assert cert.evaluate(coefficients, rate) == attained
    intervals = sorted(queue, key=lambda entry: entry[1])
    assert intervals[0][1] == 0 and intervals[-1][2] == HIGH
    assert all(left[2] == right[1] for left, right in zip(intervals, intervals[1:]))
    leaves = [
        dict(low=str(a), high=str(b), upper=str(-bound))
        for bound, a, b, _ in intervals
    ]
    return dict(lower=str(attained), upper=str(-queue[0][0]),
                witness_rate=str(rate), splits=splits, leaves=leaves)

def timing_profile(pre_slots, pairs):
    rows = []
    for slot in range(2, 41):
        for dest in (0, 2):

            def probabilities(channel, slots):
                return [core.emission(1 if t < slot else dest, False)[channel] for t in slots]
            pre = [range(1, pre_slots + 1, 2), range(2, pre_slots + 1, 2)]
            value = sum((timing.tail(probabilities(c, pre[c]), 11, len(pre[c])) * timing.tail(probabilities(1 - c, pre[1 - c]), 0, 3) * timing.tail(probabilities(c, pairs), 0, 3) * timing.tail(probabilities(1 - c, pairs), 5, len(pairs)) for c in (0, 1)))
            joint = value * F(3, 200) * F(97, 100) ** 38
            rows.append(dict(slot=slot, dest=dest, risk=str(value), joint=str(joint)))
    return rows

def predecessor(kind, selected):
    values = {F(1)}
    candidates = set()
    for _ in range(6):
        values = {u for v in values for u in ([pair.recovery(v)] if kind == 'rde' and v < 1 else [pair.update(kind, v, z) for z in (0, 1)])}
        candidates.update(values)
    prior = max((v for v in candidates if 1 < v < selected))
    risk = pair.evaluate(dict(name=kind, threshold=prior), F(0), 1)['alarm_probability']
    assert risk > study.CAP
    return dict(kind=kind, threshold=str(prior), risk=str(risk))

def run():
    abc = read('abc_certificate.json')['cells']
    ab = read('ab_certificate.json')['states']
    brackets = {label: [bracket(list(map(F, row[key]))) for row in rows] for label, rows, key in [('abc', abc, 'global_bernstein_coefficients'), ('ab', ab, 'global_coefficients')]}
    lower = max((F(x['lower']) for x in brackets['ab']))
    upper = max((F(x['upper']) for x in brackets['ab']))
    assert upper - lower <= TOL
    pooled = read('pooled_counts.json')
    q25 = F(pooled['worst25'])
    q24 = F(pooled['fail24']) - q25
    gamma = (lower - q25) / q24
    assert 0 < gamma < 1
    policy_bounds = []
    for s in range(3):
        law = study.total_count(s)
        c = [sum((law[j, k] for j in range(25, 41))) + gamma * law[24, k] for k in range(40)]
        bound = max(cert.restrict(c, F(0), HIGH))
        assert bound <= lower
        if s in (1, 2):
            assert c[0] == lower
        policy_bounds.append(str(bound))
    rows = []
    for row in pooled['grid']:
        # The exact cutoff-boundary mass supplies the randomized contribution.
        mass = F(row['boundary_mass'])
        q = F(row['total'])
        rows.append({**{key: value for key, value in row.items() if key != 'boundary_mass'}, 'matched_pooled': str(q + gamma * mass)})
    wins_by_onset = {str(onset): [0, 0, 0] for onset in study.ONSETS}
    pooled_wins = 0
    for row in rows:
        if row['onset'] is None:
            continue
        ab_power = F(row['ab'])
        pooled_power = F(row['matched_pooled'])
        assert ab_power != pooled_power
        wins_by_onset[str(row['onset'])][row['state']] += ab_power > pooled_power
        pooled_wins += pooled_power > ab_power
    assert sum(map(sum, wins_by_onset.values())) + pooled_wins == len(study.ONSETS) * len(study.RATES) * 3
    nominal = cert.bernstein_coefficients(1)
    nominal_paths = timing_profile(28, study.PAIRS)
    alternate_paths = timing_profile(26, (28, 30, 32, 34, 36, 38, 40))
    assert nominal_paths == read('switch_paths.json')
    alternative = dict(core.configuration(), pre_slots=26, pair_slots=[28, 30, 32, 34, 36, 38, 40])
    alternative_coeff = cert.bernstein_coefficients(1, alternative)
    assert sum((F(x['risk']) for x in alternate_paths)) / 78 == alternative_coeff[1]
    pair_checks = [predecessor(x['kind'], F(x['threshold'])) for x in read('pair_calibration.json')]
    curves = [dict(rate=str(F(j, 800)), nominal=str(cert.evaluate(nominal, F(j, 800))), abc=str(cert.evaluate(list(map(F, abc[1]['global_bernstein_coefficients'])), F(j, 800))), ab=str(cert.evaluate(list(map(F, ab[1]['global_coefficients'])), F(j, 800)))) for j in range(121)]
    result = dict(brackets=brackets, tolerance=str(TOL), gamma=str(gamma), matched_pooled_bounds=policy_bounds, grid=rows, nominal_timing=nominal_paths, alternative_timing=alternate_paths, pair_predecessors=pair_checks, curves=curves)
    result.update(ab_wins_by_onset_and_initial_state=wins_by_onset,
                  pooled_wins=pooled_wins, pooled_tail=str(q25),
                  pooled_boundary_mass=str(q24), ab_risk_gap_upper=str(upper-lower))
    (ROOT / 'matched_comparison.json').write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
    print('ABC and AB bracket percent:', [(k, float(100 * max((F(x['lower']) for x in vs))), float(100 * max((F(x['upper']) for x in vs)))) for k, vs in brackets.items()])
    print('Tightly calibrated randomization:', float(gamma), 'predecessors:', [(x['kind'], float(F(x['risk']))) for x in pair_checks])
if __name__ == '__main__':
    run()
