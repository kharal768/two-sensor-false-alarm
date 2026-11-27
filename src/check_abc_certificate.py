"""Check the generated ABC certificate by direct recursion and convolution.

Read the statewise coefficients. Write the independent identity and coverage
check counts for Appendix A.1 and Supplement S4.
"""

from fractions import Fraction as F
import math, json
import monitor_model as b
from result_paths import results_directory

def evaluate(coefficients, x):
    n = len(coefficients) - 1
    return sum((F(math.comb(n, j)) * x ** j * (1 - x) ** (n - j) * c for j, c in enumerate(coefficients)))

def main():
    path = results_directory() / 'abc_certificate.json'
    c = json.loads(path.read_text())
    interval_low, interval_high = map(F, c['rate_interval'])
    spec = c['repaired_configuration']
    direct_checks = local_checks = 0
    for cell in c['cells']:
        coefficients = list(map(F, cell['global_bernstein_coefficients']))
        n = len(coefficients) - 1
        assert n == 39
        for j in range(n + 1):
            x = interval_low + (interval_high - interval_low) * F(j, n)
            assert evaluate(coefficients, x) == b.probability(x, cell['initial_sensor'], spec=spec)
            direct_checks += 1
        leaves = sorted(cell['interval_certificate'], key=lambda z: F(z['low']))
        assert F(leaves[0]['low']) == interval_low and F(leaves[-1]['high']) == interval_high
        assert all((F(a['high']) == F(z['low']) for a, z in zip(leaves, leaves[1:])))
        for leaf in leaves:
            low, high = (F(leaf['low']), F(leaf['high']))
            local = list(map(F, leaf['coefficients']))
            assert len(local) == len(coefficients) and low < high
            assert max(local) == F(leaf['upper']) <= F(1, 200)
            for j in range(n + 1):
                t = F(j, n)
                assert evaluate(local, t) == evaluate(coefficients, low + (high - low) * t)
                local_checks += 1
    for x in c['late_persistent_fault_power']:
        pre = b.emission(x['sensor'], False)
        post = b.emission(x['sensor'], True)
        independent = sum((b.binomial(14, pre[o], 13, 14) * b.binomial(14, pre[1 - o], 0, 3) * b.binomial(6, post[1 - o], 5, 6) * b.binomial(6, post[o], 0, 3) for o in (0, 1)))
        assert independent == F(x['exact_probability'])
    report = dict(direct_recursion_evaluations=direct_checks, local_polynomial_identity_evaluations=local_checks, power_binomial_crosschecks=2, interval_coverage_complete=True)
    (results_directory() / 'abc_certificate_checks.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    print(json.dumps(report, indent=2))
if __name__ == '__main__':
    main()
