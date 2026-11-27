"""Calibrate and evaluate pair comparators under the specified campaign model.

Use the prescribed rates, initial states, and onsets. Write exact risk,
power, reading cost, and delay for Supplement Tables S7 and S8.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import csv
import json
import math
import monitor_model as core
from result_paths import results_directory
ROOT = results_directory()
PAIR_SLOTS = (30, 32, 34, 36, 38, 40)
Q0, Q1, CAP = (F(2, 25), F(11, 50), F(1, 200))
LR = ((1 - Q1) / (1 - Q0), Q1 / Q0)

def tail(q, k):
    return sum((F(math.comb(6, j)) * q ** j * (1 - q) ** (6 - j) for j in range(k, 7)))

def update(kind, value, bit):
    return max(F(1) if kind == 'cusum' else F(1, 2), value * LR[bit])

def recovery(value):
    return min(F(1), 2 * value)

def envelope(kind, threshold, opportunities=6):
    """Adversarial conditional Bernoulli q in [0,q0], not an iid assumption."""

    @lru_cache(None)
    def visit(j, value):
        if value >= threshold:
            return F(1)
        if j == opportunities:
            return F(0)
        if kind == 'rde' and value < 1:
            return visit(j + 1, recovery(value))
        zero, one = (visit(j + 1, update(kind, value, z)) for z in (0, 1))
        return max(zero, (1 - Q0) * zero + Q0 * one)
    return visit(0, F(1))

def calibrate(kind):
    values, candidates = ({F(1)}, set())
    for _ in range(6):
        nxt = set()
        for value in values:
            if kind == 'rde' and value < 1:
                nxt.add(recovery(value))
            else:
                nxt.update((update(kind, value, z) for z in (0, 1)))
        candidates.update((v for v in nxt if v > 1))
        values = nxt
    examined = []
    for threshold in sorted(candidates):
        risk = envelope(kind, threshold)
        examined.append({'threshold': str(threshold), 'bound': str(risk)})
        if risk <= CAP:
            return (threshold, risk, examined)
    raise AssertionError('No feasible threshold found')

def designs():
    result = []
    for name in ('cusum', 'rde'):
        threshold, bound, grid = calibrate(name)
        result.append({'name': name, 'threshold': threshold, 'null_bound': bound, 'calibration': grid})
    k = next((k for k in range(7) if tail(Q0, k) <= CAP))
    assert k == 4
    boundary = k - 1
    rho = (CAP - tail(Q0, k)) / (tail(Q0, boundary) - tail(Q0, k))
    assert 0 <= rho <= 1
    result += [{'name': 'np_pair', 'k': k, 'rho': rho, 'null_bound': CAP}, {'name': 'simple_count', 'k': k, 'null_bound': tail(Q0, k)}, {'name': 'post_only'}, {'name': 'never', 'null_bound': F(0)}]
    return result

def terminal_accept(design, state):
    name = design['name']
    if name == 'np_pair':
        return F(1) if state >= design['k'] else design['rho'] if state == design['k'] - 1 else F(0)
    if name == 'simple_count':
        return F(state >= design['k'])
    if name == 'post_only':
        a, b = state
        return F(a >= 5 and b <= 3 or (b >= 5 and a <= 3))
    return F(0)

def initial(design):
    return F(1) if design['name'] in ('cusum', 'rde') else (0, 0) if design['name'] == 'post_only' else 0

def evaluate(design, rate, sensor, onset=None):
    """Actual hidden-chain recursion, including stopping, prealarms and cost."""
    name = design['name']
    states = {(sensor, initial(design), 0): F(1)}
    alarms = defaultdict(F)
    for slot in range(1, 41):
        nxt = defaultdict(F)
        for (s, value, cost), mass in states.items():
            transitions = [(s, F(1))] if slot == 1 else core.transition(s, F(rate))
            for z, trans in transitions:
                weight = mass * trans
                if not weight:
                    continue
                if slot not in PAIR_SLOTS or name == 'never':
                    nxt[z, value, cost] += weight
                    continue
                if name == 'rde' and value < 1:
                    nxt[z, recovery(value), cost] += weight
                    continue
                pa, pb = core.emission(z, onset is not None and slot >= onset)
                if name == 'post_only':
                    branches = [((value[0] + a, value[1] + b), (pa if a else 1 - pa) * (pb if b else 1 - pb)) for a, b in product((0, 1), repeat=2)]
                else:
                    q = pa * pb
                    branches = [(update(name, value, bit) if name in ('cusum', 'rde') else value + bit, q if bit else 1 - q) for bit in (0, 1)]
                for new_value, probability in branches:
                    new_cost = cost + 2
                    accept = F(new_value >= design['threshold']) if name in ('cusum', 'rde') else terminal_accept(design, new_value) if slot == 40 else F(0)
                    alarms[slot, new_cost] += weight * probability * accept
                    nxt[z, new_value, new_cost] += weight * probability * (1 - accept)
        states = {k: v for k, v in nxt.items() if v}
    alarm = sum(alarms.values(), F(0))
    miss = sum(states.values(), F(0))
    assert alarm + miss == 1
    prealarm = sum((v for (t, _), v in alarms.items() if onset is not None and t < onset), F(0))
    power = alarm - prealarm if onset is not None else None
    cost = sum((c * v for (_, _, c), v in states.items()), F(0)) + sum((c * v for (_, c), v in alarms.items()), F(0))
    delay = sum(((t - onset + 1) * v for (t, _), v in alarms.items() if t >= onset), F(0)) / power if power else None
    assert 0 <= cost <= 12
    if onset is not None:
        assert power + prealarm + miss == 1
    return {'alarm_probability': alarm, 'power': power, 'prealarm': prealarm, 'no_alarm': miss, 'expected_cost': cost, 'conditional_delay': delay}

def enumerate_iid(design, probabilities, onset=30):
    """Independent exhaustive 64-bit-path check for pair-indicator controllers."""
    totals = defaultdict(F)
    for bits in product((0, 1), repeat=6):
        mass = math.prod((q if bit else 1 - q for q, bit in zip(probabilities, bits)))
        value, cost, time = (initial(design), 0, None)
        for slot, bit in zip(PAIR_SLOTS, bits):
            if design['name'] == 'never':
                continue
            if design['name'] == 'rde' and value < 1:
                value = recovery(value)
                continue
            cost += 2
            value = update(design['name'], value, bit) if design['name'] in ('cusum', 'rde') else value + bit
            if design['name'] in ('cusum', 'rde') and value >= design['threshold']:
                time = slot
                break
        accept = F(1) if time is not None else terminal_accept(design, value)
        if accept and time is None:
            time = 40
        totals['alarm_probability'] += mass * accept
        totals['prealarm'] += mass * accept * int(time is not None and time < onset)
        totals['power'] += mass * accept * int(time is not None and time >= onset)
        totals['expected_cost'] += mass * cost
    return dict(totals)

def encoded(obj):
    if isinstance(obj, F):
        return {'exact': str(obj), 'decimal': float(obj)}
    if isinstance(obj, dict):
        return {k: encoded(v) for k, v in obj.items()}
    if isinstance(obj, (tuple, list)):
        return [encoded(v) for v in obj]
    return obj

def main():
    specs = designs()
    rows = []
    for design in specs:
        for rate in (F(0), F(3, 100), F(3, 20)):
            for sensor in range(3):
                values = evaluate(design, rate, sensor)
                if 'null_bound' in design:
                    assert values['alarm_probability'] <= design['null_bound'] <= CAP
                rows.append(dict(name=design['name'], rate=str(rate), initial_sensor=sensor, onset=None, **values))
        for onset in (1, 10, 20, 28, 30, 35, 40):
            for sensor in (1, 2):
                rows.append(dict(name=design['name'], rate='0', initial_sensor=sensor, onset=onset, **evaluate(design, 0, sensor, onset)))
        for sensor in range(3):
            rows.append(dict(name=design['name'], rate='3/20', initial_sensor=sensor, onset=30, **evaluate(design, F(3, 20), sensor, 30)))
        print('Completed', design['name'], flush=True)
    for threshold in (11, 13):
        spec = core.configuration()
        spec['pre_high'] = threshold
        conditions = [(rate, sensor, None) for rate in (F(0), F(3, 100), F(3, 20)) for sensor in range(3)]
        conditions += [(F(0), sensor, onset) for onset in (1, 10, 20, 28, 30, 35, 40) for sensor in (1, 2)]
        conditions += [(F(3, 20), sensor, 30) for sensor in range(3)]
        for rate, sensor, onset in conditions:
            probability = core.probability(rate, sensor, onset, spec=spec)
            rows.append(dict(name=f'abc_h{threshold}', rate=str(rate), initial_sensor=sensor, onset=onset, alarm_probability=probability, power=probability if onset is not None else None, prealarm=F(0), no_alarm=1 - probability, expected_cost=F(40), conditional_delay=F(41 - onset) if onset is not None and probability else None))
        print('Completed abc_h' + str(threshold), flush=True)
    result = dict(calibration=specs, pair_null_envelope=Q0, target_pair_probability=Q1, cap=CAP, rows=rows)
    (ROOT / 'pair_comparators.json').write_text(json.dumps(encoded(result), indent=2), encoding='utf-8')
    with (ROOT / 'pair_comparators.csv').open('w', newline='', encoding='utf-8') as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        for row in rows:
            writer.writerow({k: str(v) if isinstance(v, F) else v for k, v in row.items()})
    for design in specs:
        row = next((x for x in rows if x['name'] == design['name'] and x['rate'] == '0' and (x['initial_sensor'] == 1) and (x['onset'] == 30)))
        print(design['name'], 'bound', float(design.get('null_bound', F(-1))), 'power%', float(row['power'] * 100), 'cost', float(row['expected_cost']), flush=True)
if __name__ == '__main__':
    main()
