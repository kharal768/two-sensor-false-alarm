"""Evaluate terminal and slot-38 AB on the specified 26 conditions.

Read the comparator grid. Write exact power, prealarm probability, delay,
and expected readings for Appendix A.3 and Supplement Table S10.
"""

from fractions import Fraction
from collections import Counter
import json
import monitor_model as core
from result_paths import results_directory
ROOT = results_directory()

def run():
    baseline = json.loads((ROOT / 'pair_comparators.json').read_text(encoding='utf-8'))
    conditions = [row for row in baseline['rows'] if row['name'] == 'abc_h13']
    assert len(conditions) == 26
    terminal = dict(core.configuration(), pre_high=13, post_low=6)
    early = dict(terminal, horizon=38, pair_slots=[30, 32, 34, 36, 38])
    results = []
    for row in conditions:
        rate, state, onset = (Fraction(row['rate']), row['initial_sensor'], row['onset'])
        p_abc = Fraction(row['alarm_probability']['exact'])
        p_ab = core.probability(rate, state, onset, spec=terminal)
        p_38 = core.probability(rate, state, onset, spec=early)
        assert 0 <= p_38 <= p_ab <= 1 and p_abc <= p_ab
        prealarm = p_38 if onset is not None and onset > 38 else Fraction(0)
        if prealarm:
            assert prealarm == core.probability(rate, state, spec=early)
        power = p_ab - prealarm if onset is not None else None
        delay = ((39 - onset) * p_38 * (onset <= 38) + (41 - onset) * (p_ab - p_38)) / power if power else None
        results.append(dict(rate=str(rate), initial_sensor=state, onset=onset, abc=str(p_abc), ab=str(p_ab), alarm_at_38=str(p_38), early_prealarm=str(prealarm), early_power=str(power) if power is not None else None, early_delay=str(delay) if delay is not None else None, early_expected_reads=str(40 - 2 * p_38)))
    assert Counter((x['onset'] is None for x in results)) == {True: 9, False: 17}
    (ROOT / 'stopping_comparison.json').write_text(json.dumps(results, indent=2) + '\n', encoding='utf-8')
if __name__ == '__main__':
    run()
