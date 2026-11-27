"""Evaluate threshold 12 and the specified persistent and switching alternatives.

Use the campaign model and ABC certificate. Write the interior witness for
Table 1 and the exact detection probabilities for Supplement Tables S5 and S6.
"""

from fractions import Fraction as F
import json
import monitor_model as b
import bernstein_certificate as polynomial
from result_paths import results_directory

def pmf(probabilities):
    values = [F(1)]
    for p in probabilities:
        out = [F(0)] * (len(values) + 1)
        for j, mass in enumerate(values):
            out[j] += mass * (1 - p)
            out[j + 1] += mass * p
        values = out
    return values

def independent_power(sensor, onset, h):
    pre = [pmf([b.emission(sensor, t >= onset)[channel] for t in range(1, 29) if (t - 1) % 2 == channel]) for channel in (0, 1)]
    post = [pmf([b.emission(sensor, t >= onset)[channel] for t in (30, 32, 34, 36, 38, 40)]) for channel in (0, 1)]
    return sum((sum(pre[o][h:]) * sum(pre[1 - o][:4]) * sum(post[o][:4]) * sum(post[1 - o][5:]) for o in (0, 1)))

def main():
    spec = b.configuration()
    spec['pre_high'] = 12
    witness = b.probability(F(3, 100), 1, spec=spec)
    assert witness > F(1, 200)
    witness_coefficients = polynomial.bernstein_coefficients(1, spec)
    assert polynomial.evaluate(witness_coefficients, F(3, 100)) == witness
    nesting_checks = 0

    def accepted(h, ua, ub, va, vb):
        return ua >= h and ub <= 3 and (va <= 3) and (vb >= 5) or (ub >= h and ua <= 3 and (vb <= 3) and (va >= 5))
    for ua in range(15):
        for ub in range(15):
            for va in range(7):
                for vb in range(7):
                    for h in range(4, 14):
                        assert not accepted(h + 1, ua, ub, va, vb) or accepted(h, ua, ub, va, vb)
                        nesting_checks += 1
    rows = []
    for onset in (1, 10, 20, 28, 30, 35, 40):
        for sensor in (1, 2):
            for h in (11, 13):
                spec = b.configuration()
                spec['pre_high'] = h
                probability = b.probability(F(0), sensor, onset=onset, spec=spec)
                assert probability == independent_power(sensor, onset, h)
                rows.append(dict(onset=onset, initial_sensor=sensor, h=h, exact_probability=str(probability), probability=float(probability)))
    switched = []
    for sensor in range(3):
        spec = b.configuration()
        spec['pre_high'] = 13
        probability = b.probability(F(3, 20), sensor, onset=30, spec=spec)
        switched.append(dict(rate='3/20', onset=30, initial_sensor=sensor, exact_probability=str(probability), probability=float(probability)))
    certificate = results_directory() / 'abc_certificate.json'
    c = json.loads(certificate.read_text())
    assert c['repaired_configuration'] == spec
    assert all((F(leaf['upper']) <= F(1, 200) for cell in c['cells'] for leaf in cell['interval_certificate']))
    report = dict(threshold_family=list(range(4, 15)), h12_interior_witness=dict(rate='3/100', initial_sensor=1, exact_probability=str(witness), probability=float(witness)), h12_switch_count_coefficients=[str(x) for x in witness_coefficients], h12_independent_polynomial_crosscheck=True, exhaustive_count_event_nesting_checks=nesting_checks, smallest_valid_threshold_in_family=13, onset_sensitivity=rows, independent_poisson_binomial_checks=len(rows), switching_alternative_sensitivity=switched)
    (results_directory() / 'threshold_and_onset.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    print('h12 risk:', float(witness), 'independent sensitivity checks:', len(rows))
    for row in rows:
        if row['h'] == 13:
            print('h13 onset', row['onset'], 'sensor', row['initial_sensor'], 'power %', 100 * row['probability'])
    print('Switching alternative powers:', [100 * x['probability'] for x in switched])
if __name__ == '__main__':
    main()
