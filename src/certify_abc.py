"""Generate the exact ABC certificate for Table 1 and Supplement S2.

Use the specified campaign model and threshold 13. Write the exact
coefficients, interval enclosures, interior witness, and target-onset power.
"""

from fractions import Fraction as F
import json, unittest
import monitor_model as b
import bernstein_certificate as p
from result_paths import results_directory

def main():
    tests = unittest.TextTestRunner(verbosity=1).run(unittest.defaultTestLoader.loadTestsFromName('test_bernstein_certificate'))
    if not tests.wasSuccessful():
        raise RuntimeError('Polynomial checks failed.')
    witness = b.probability(F(3, 100), 1)
    assert witness > F(1, 200)
    spec = b.configuration()
    spec['pre_high'] = 13
    cells = []
    for sensor in range(3):
        print('Computing exact risk polynomial, initial sensor', sensor, flush=True)
        coefficients = p.bernstein_coefficients(sensor, spec)
        for rate in (F(0), F(3, 100), F(3, 20)):
            assert p.evaluate(coefficients, rate) == b.probability(rate, sensor, spec=spec)
        leaves = p.certify(coefficients)
        for leaf in leaves:
            local = p.restrict(coefficients, F(leaf['low']), F(leaf['high']))
            assert local == [F(x) for x in leaf['coefficients']]
            assert max(local) == F(leaf['upper']) <= F(1, 200)
        upper = max((F(x['upper']) for x in leaves))
        cells.append(dict(initial_sensor=sensor, degree=len(coefficients) - 1, global_bernstein_coefficients=[str(x) for x in coefficients], interval_upper_exact=str(upper), interval_upper=float(upper), interval_certificate=leaves))
        print('Certified uniform upper:', float(upper), flush=True)
    power = [dict(sensor=s, exact_probability=str(b.probability(0, s, 30, spec=spec)), probability=float(b.probability(0, s, 30, spec=spec))) for s in (1, 2)]
    result = dict(rate_interval=['0', '3/20'], endpoint_rule_interior_witness=dict(rate='3/100', initial_sensor=1, risk_exact=str(witness), risk=float(witness)), repaired_configuration=spec, cells=cells, late_persistent_fault_power=power, uniform_risk_upper=max((x['interval_upper'] for x in cells)), verification=dict(short_model_tests=tests.testsRun, full_model_exact_recursion_crosschecks=9, all_partition_coefficients_reconstructed=True))
    (results_directory() / 'abc_certificate.json').write_text(json.dumps(result, indent=2), encoding='utf-8')
    print(json.dumps({'uniform_risk_upper': result['uniform_risk_upper'], 'power': power, 'original_interior_risk': float(witness)}, indent=2))
if __name__ == '__main__':
    main()
