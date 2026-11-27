"""Compute conditional switch-count coefficients and certify risk bounds. Inputs are a starting sensor state, rule specification, and rate interval. Outputs are exact coefficients or covering enclosures for Tables 1 and 2."""

from fractions import Fraction as F
from collections import defaultdict
import math
import monitor_model as b

def bernstein_coefficients(initial_sensor, spec=None):
    spec = b.configuration() if spec is None else spec
    if spec['pre_high'] <= spec['pre_low']:
        raise ValueError('Directional events must be disjoint.')
    degree = spec['horizon'] - 1
    totals = [F(0)] * (degree + 1)
    for orientation in (0, 1):
        # Each switch adds one to the count and contributes a destination weight of one half.
        states = {(0, 0, initial_sensor, 0): F(1)}
        for slot in range(1, spec['horizon'] + 1):
            if slot == spec['pre_slots'] + 1:
                reset = defaultdict(F)
                for (hi, lo, s, k), w in states.items():
                    if hi == spec['pre_high']:
                        reset[0, 0, s, k] += w
                states = reset
            pre = slot <= spec['pre_slots']
            high_cap = spec['pre_high'] if pre else spec['post_high']
            low_cap = spec['pre_low'] if pre else spec['post_low']
            action = ((slot - 1) % 2,) if pre else (0, 1) if slot in spec['pair_slots'] else ()
            nxt = defaultdict(F)
            for (hi, lo, s, k), weight in states.items():
                options = [(s, k, F(1))] if slot == 1 else [(z, k + int(z != s), F(1) if z == s else F(1, 2)) for z in range(3)]
                for z, newk, tp in options:
                    probabilities = b.emission(z, False)
                    outcomes = [((), F(1))]
                    for channel in action:
                        p = probabilities[channel]
                        outcomes = [(bits + (bit,), mass * ep) for bits, mass in outcomes for bit, ep in ((0, 1 - p), (1, p))]
                    for bits, ep in outcomes:
                        high, low = (hi, lo)
                        for channel, bit in zip(action, bits):
                            high_channel = orientation if pre else 1 - orientation
                            if channel == high_channel:
                                high = min(high_cap, high + bit)
                            else:
                                low += bit
                        if low <= low_cap:
                            nxt[high, low, z, newk] += weight * tp * ep
            states = nxt
        for (hi, lo, s, k), weight in states.items():
            if hi == spec['post_high']:
                totals[k] += weight
    coefficients = [x / F(math.comb(degree, k)) for k, x in enumerate(totals)]
    if any((not 0 <= x <= 1 for x in coefficients)):
        raise ArithmeticError('Invalid conditional-event coefficient.')
    return coefficients

def evaluate(coefficients, rate):
    rate = F(rate)
    n = len(coefficients) - 1
    return sum((F(math.comb(n, k)) * rate ** k * (1 - rate) ** (n - k) * c for k, c in enumerate(coefficients)))

def split(coefficients, point=F(1, 2)):
    point = F(point)
    level = list(coefficients)
    left = [level[0]]
    right = [level[-1]]
    while len(level) > 1:
        level = [(1 - point) * a + point * b for a, b in zip(level, level[1:])]
        left.append(level[0])
        right.append(level[-1])
    return (left, right[::-1])

def restrict(coefficients, low, high):
    low, high = (F(low), F(high))
    if not 0 <= low <= high <= 1:
        raise ValueError('Rate interval outside [0,1].')
    if low == high:
        return [evaluate(coefficients, low)] * len(coefficients)
    left, _ = split(coefficients, high)
    _, middle = split(left, low / high)
    return middle

def certify(coefficients, low=F(0), high=F(3, 20), cap=F(1, 200), max_depth=16):
    work = [(F(low), F(high), restrict(coefficients, low, high), 0)]
    leaves = []
    while work:
        a, z, c, depth = work.pop()
        if max(c) <= cap:
            leaves.append(dict(low=str(a), high=str(z), upper=str(max(c)), coefficients=[str(x) for x in c]))
            continue
        mid = (a + z) / 2
        if evaluate(c, F(1, 2)) > cap:
            raise ValueError(f'Exact interior risk violation at {mid}')
        if depth >= max_depth:
            raise RuntimeError('Certificate unresolved at depth limit.')
        left, right = split(c)
        work.extend([(a, mid, left, depth + 1), (mid, z, right, depth + 1)])
    leaves.sort(key=lambda x: F(x['low']))
    assert F(leaves[0]['low']) == low and F(leaves[-1]['high']) == high
    assert all((x['high'] == y['low'] for x, y in zip(leaves, leaves[1:])))
    return leaves
