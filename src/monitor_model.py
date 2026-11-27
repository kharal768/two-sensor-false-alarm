"""Define the acquisition plan, fault transitions, and Bernoulli emissions. Use a rate, sensor state, and optional onset to return exact event probabilities for the paper."""

from fractions import Fraction as F
from collections import defaultdict
import math
H = 40
PRE_HIGH = 11
PRE_LOW = 3
POST_HIGH = 5
POST_LOW = 3

def emission(sensor, changed):
    p = F(4, 5) if changed else F(1, 10)
    return tuple((p + F(7, 8) * (1 - 2 * p) if sensor == i + 1 else p for i in range(2)))

def transition(state, rate):
    return [(s, 1 - rate if s == state else rate / 2) for s in range(3)]

def configuration():
    return dict(horizon=40, pre_slots=28, pair_slots=[30, 32, 34, 36, 38, 40], pre_high=PRE_HIGH, pre_low=PRE_LOW, post_high=POST_HIGH, post_low=POST_LOW)

def branch_probability(rate, initial_sensor, onset=None, orientation=0, exact=True, spec=None):
    """One directional event; the two preconditions are disjoint."""
    spec = configuration() if spec is None else spec
    pre_high, pre_low, post_high, post_low = (spec[k] for k in ('pre_high', 'pre_low', 'post_high', 'post_low'))
    one = F(1) if exact else 1.0
    rates = F(str(rate)) if exact else float(rate)
    # The designated high channel is indexed by the rule orientation.
    states = {(0, 0, initial_sensor): one}
    for slot in range(1, spec['pre_slots'] + 1):
        acquired = (slot - 1) % 2
        nxt = defaultdict(lambda: F(0) if exact else 0.0)
        for (high, low, sensor), weight in states.items():
            transitions = [(sensor, one)] if slot == 1 else transition(sensor, rates)
            for new_sensor, tp in transitions:
                p = emission(new_sensor, onset is not None and slot >= onset)[acquired]
                if not exact:
                    p = float(p)
                for bit, ep in ((0, 1 - p), (1, p)):
                    hi = min(pre_high, high + bit) if acquired == orientation else high
                    lo = low + bit if acquired != orientation else low
                    if lo <= pre_low:
                        nxt[hi, lo, new_sensor] += weight * tp * ep
        states = nxt
    terminal = defaultdict(lambda: F(0) if exact else 0.0)
    for (hi, lo, sensor), weight in states.items():
        if hi == pre_high:
            terminal[0, 0, sensor] += weight
    # The sensor chain advances during waiting slots as well as paired acquisitions.
    states = terminal
    for slot in range(spec['pre_slots'] + 1, spec['horizon'] + 1):
        nxt = defaultdict(lambda: F(0) if exact else 0.0)
        for (high, low, sensor), weight in states.items():
            for new_sensor, tp in transition(sensor, rates):
                if slot not in spec['pair_slots']:
                    nxt[high, low, new_sensor] += weight * tp
                    continue
                ps = emission(new_sensor, onset is not None and slot >= onset)
                if not exact:
                    ps = tuple((float(p) for p in ps))
                for a in (0, 1):
                    for b in (0, 1):
                        bits = (a, b)
                        hi = min(post_high, high + bits[1 - orientation])
                        lo = low + bits[orientation]
                        if lo > post_low:
                            continue
                        ep = math.prod((p if bit else 1 - p for p, bit in zip(ps, bits)))
                        nxt[hi, lo, new_sensor] += weight * tp * ep
        states = nxt
    return sum((weight for (hi, lo, s), weight in states.items() if hi == post_high))

def probability(rate, sensor, onset=None, exact=True, spec=None):
    spec = configuration() if spec is None else spec
    if spec['pre_high'] <= spec['pre_low']:
        raise ValueError('Directional preconditions must be disjoint.')
    return sum((branch_probability(rate, sensor, onset, o, exact, spec) for o in (0, 1)))

def binomial(n, p, low, high):
    return sum((F(math.comb(n, k)) * p ** k * (1 - p) ** (n - k) for k in range(low, high + 1)))
