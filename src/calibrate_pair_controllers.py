"""Certify pair-controller thresholds under the specified hidden-state model.

Enumerate the six pair indicators. Write exact bounds and selected operating
points for Appendix A.2 and Supplement S6.
"""

from fractions import Fraction as F
import json
import terminal_grid as study
import pair_comparators as pair
import bernstein_certificate as cert
from result_paths import results_directory

def run():
    laws = [study.total_count(s, pair_history=True) for s in range(3)]
    result = []
    for kind in ('cusum', 'rde'):
        candidate_states = set()
        maxima = []
        for history in range(64):
            value = peak = F(1)
            for index in range(5, -1, -1):
                value = pair.recovery(value) if kind == 'rde' and value < 1 else pair.update(kind, value, history >> index & 1)
                candidate_states.add(value)
                peak = max(peak, value)
            maxima.append(peak)
        envelope_threshold, envelope_bound, _ = pair.calibrate(kind)
        for threshold in sorted((v for v in candidate_states if 1 < v <= envelope_threshold)):
            arrays = [[sum((law[j, k] for j in range(64) if maxima[j] >= threshold)) for k in range(40)] for law in laws]
            bounds = [max(cert.restrict(a, F(0), F(3, 20))) for a in arrays]
            if max(bounds) <= study.CAP:
                for state, a in enumerate(arrays):
                    for rate in (F(0), F(3, 100), F(3, 20)):
                        assert cert.evaluate(a, rate) == pair.evaluate(dict(name=kind, threshold=threshold), rate, state)['alarm_probability']
                selected = pair.evaluate(dict(name=kind, threshold=threshold), F(0), 1, 30)
                result.append(dict(kind=kind, envelope_threshold=str(envelope_threshold), envelope_bound=str(envelope_bound), threshold=str(threshold), bounds=list(map(str, bounds)), coefficients=[list(map(str, a)) for a in arrays], power=str(selected['power']), cost=str(selected['expected_cost'])))
                break
    assert len(result) == 2
    (results_directory() / 'pair_calibration.json').write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
    for row in result:
        print(row['kind'], row['threshold'], row['envelope_threshold'], [float(F(row[k])) for k in ('power', 'cost')])
if __name__ == '__main__':
    run()
