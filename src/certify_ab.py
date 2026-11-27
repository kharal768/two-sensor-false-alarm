"""Generate the exact AB certificate for Table 1 and Supplement S7.

Use the specified model and AB count rule. Write the statewise coefficients
and single-interval bounds, checked against direct recursion at exact nodes.
"""

from fractions import Fraction as F
import json
from concurrent.futures import ProcessPoolExecutor
import monitor_model as direct
import bernstein_certificate as certificate
from result_paths import results_directory
ROOT = results_directory()

def verify_state(state):
    spec = dict(direct.configuration(), pre_high=13, post_low=6)
    global_coefficients = certificate.bernstein_coefficients(state, spec)
    assert len(global_coefficients) == 40
    restricted = certificate.restrict(global_coefficients, F(0), F(3, 20))
    assert max(restricted) <= F(1, 200)
    for i in range(40):
        u = F(i, 39)
        rate = F(3, 20) * u
        assert certificate.evaluate(restricted, u) == certificate.evaluate(global_coefficients, rate) == direct.probability(rate, state, spec=spec)
    return dict(state=state, global_coefficients=list(map(str, global_coefficients)), restricted_coefficients=list(map(str, restricted)), bound=str(max(restricted)), bound_percent=float(100 * max(restricted)))
if __name__ == '__main__':
    with ProcessPoolExecutor(max_workers=3) as pool:
        states = list(pool.map(verify_state, range(3)))
    result = dict(states=states, exact_identity_checks=120)
    (ROOT / 'ab_certificate.json').write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
    print([x['bound_percent'] for x in states])
