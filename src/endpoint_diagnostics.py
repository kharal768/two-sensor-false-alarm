"""Evaluate endpoint risks and randomized-pooling derivative slopes.

Use the terminal stress grid and the matched pooling rule. Write the exact
values for Supplement Tables S1 and S12.
"""

from fractions import Fraction
import json
import terminal_grid as study
import bernstein_certificate as certificate
from result_paths import results_directory
ROOT = results_directory()
STATES = ('Intact', 'A faulty', 'B faulty')

def load(name):
    return json.loads((ROOT / name).read_text(encoding='utf-8'))

def run():
    gamma = Fraction(load('matched_comparison.json')['gamma'])
    derivative = []
    for state, label in enumerate(STATES):
        law = study.total_count(state)
        alarm = [sum((law[count, switches] for count in range(25, 41))) + gamma * law[24, switches] for switches in range(40)]
        differences = [39 * (right - left) for left, right in zip(alarm, alarm[1:])]
        local = certificate.restrict(differences, Fraction(0), Fraction(3, 20))
        pos, neg = (sum((x > 0 for x in local)), sum((x < 0 for x in local)))
        derivative.append(dict(state=label, positive=pos, negative=neg, left=str(local[0]), right=str(local[-1])))
    source = load('terminal_grid.json')['stress']
    endpoint = []
    for flip, first_block in [('7/8', 28), ('17/20', 28), ('7/8', 26)]:
        for state, label in enumerate(STATES):
            values = [Fraction(next((row['nominal'] for row in source if row['flip'] == flip and row['pre_slots'] == first_block and (row['rate'] == rate) and (row['state'] == state) and (row['onset'] is None)))) for rate in ('0', '3/20')]
            assert all((value <= study.CAP for value in values))
            endpoint.append(dict(flip=flip, first_block=first_block, state=label, risk_at_0=str(values[0]), risk_at_015=str(values[1])))
    (ROOT / 'endpoint_diagnostics.json').write_text(json.dumps(dict(gamma=str(gamma), derivative=derivative, endpoint=endpoint), indent=2) + '\n', encoding='utf-8')
if __name__ == '__main__':
    run()
