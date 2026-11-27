"""Enumerate one-switch histories for the original acquisition schedule.

Use the modeled emissions and switch-count coefficients. Write conditional
and joint false-alarm probabilities for Table 3 and Supplement Table S3.
"""

from fractions import Fraction as F
import json
import monitor_model as core
from result_paths import results_directory

def tail(probs, low, high):
    counts = [F(1)]
    for p in probs:
        nxt = [F(0)] * (len(counts) + 1)
        for j, v in enumerate(counts):
            nxt[j] += v * (1 - p)
            nxt[j + 1] += v * p
        counts = nxt
    return sum(counts[low:high + 1])

def run():
    slots = [tuple(range(1, 29, 2)), tuple(range(2, 29, 2)), (30, 32, 34, 36, 38, 40)]
    rate = F(3, 100)
    rows = []
    for switch in range(2, 41):
        for dest in (0, 2):

            def readings(c, block):
                return [core.emission(1 if t < switch else dest, False)[c] for t in slots[2 if block else c]]
            accept = sum((tail(readings(c, 0), 11, 14) * tail(readings(1 - c, 0), 0, 3) * tail(readings(c, 1), 0, 3) * tail(readings(1 - c, 1), 5, 6) for c in (0, 1)))
            rows.append(dict(slot=switch, dest=dest, risk=str(accept), joint=str(accept * rate / 2 * (1 - rate) ** 38)))
    root = results_directory()
    results = json.loads((root / 'terminal_grid.json').read_text(encoding='utf-8'))
    assert sum((F(x['risk']) for x in rows)) / 78 == F(results['nominal_coefficients'][1])
    (root / 'switch_paths.json').write_text(json.dumps(rows, indent=2) + '\n', encoding='utf-8')
if __name__ == '__main__':
    run()
