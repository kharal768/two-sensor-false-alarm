"""Check pair calibration, likelihood ordering, path recursion, and the conditional null envelope with built-in exact inputs. Reports five test outcomes for Supplement S7."""

import itertools
import math
import unittest
from fractions import Fraction as F
import pair_comparators as x
import monitor_model as core

class BaselineChecks(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.specs = x.designs()

    def test_pair_probability_bounds_from_original_emissions(self):
        null = [math.prod(core.emission(s, False)) for s in range(3)]
        changed = [math.prod(core.emission(s, True)) for s in range(3)]
        self.assertEqual(max(null), F(2, 25))
        self.assertEqual(min(changed), F(11, 50))

    def test_randomized_np_matches_independent_likelihood_order_optimization(self):
        spec = next((s for s in self.specs if s['name'] == 'np_pair'))
        outcomes = []
        for bits in itertools.product((0, 1), repeat=6):
            k = sum(bits)
            null = x.Q0 ** k * (1 - x.Q0) ** (6 - k)
            alt = x.Q1 ** k * (1 - x.Q1) ** (6 - k)
            outcomes.append((alt / null, null, alt))
        remaining, optimum = (x.CAP, F(0))
        for _, null, alt in sorted(outcomes, reverse=True):
            reject = min(F(1), remaining / null)
            optimum += reject * alt
            remaining -= reject * null
        self.assertEqual(remaining, 0)
        self.assertEqual(x.enumerate_iid(spec, [x.Q0] * 6)['alarm_probability'], x.CAP)
        self.assertEqual(x.enumerate_iid(spec, [x.Q1] * 6)['power'], optimum)

    def test_actual_markov_recursion_matches_all_iid_onset_paths(self):
        for spec in self.specs:
            if spec['name'] == 'post_only':
                continue
            for onset in (1, 10, 20, 28, 30, 35, 40):
                qs = [x.Q1 if t >= onset else x.Q0 for t in x.PAIR_SLOTS]
                independent = x.enumerate_iid(spec, qs, onset)
                actual = x.evaluate(spec, 0, 1, onset)
                for key in ('alarm_probability', 'power', 'prealarm', 'expected_cost'):
                    self.assertEqual(actual[key], independent[key], (spec['name'], onset, key))

    def test_post_only_against_closed_form_and_infeasibility(self):
        spec = next((s for s in self.specs if s['name'] == 'post_only'))
        for changed in (False, True):
            a, b = core.emission(1, changed)
            expected = core.binomial(6, a, 5, 6) * core.binomial(6, b, 0, 3) + core.binomial(6, b, 5, 6) * core.binomial(6, a, 0, 3)
            actual = x.evaluate(spec, 0, 1, 30 if changed else None)
            self.assertEqual(actual['alarm_probability'], expected)
            self.assertEqual(actual['expected_cost'], 12)
        self.assertGreater(x.evaluate(spec, 0, 1)['alarm_probability'], x.CAP)

    def test_short_horizon_envelope_against_exhaustive_adversarial_policies(self):
        histories = [(), (0,), (1,)]
        for kind in ('cusum', 'rde'):
            for threshold in (x.LR[1], x.LR[1] ** 2, F(100)):
                risks = []
                for choices in itertools.product((F(0), x.Q0), repeat=3):
                    policy = dict(zip(histories, choices))
                    risk = F(0)
                    for bits in itertools.product((0, 1), repeat=2):
                        weight = F(1)
                        value = F(1)
                        alarm = False
                        for j, bit in enumerate(bits):
                            q = policy[bits[:j]]
                            weight *= q if bit else 1 - q
                            if alarm:
                                continue
                            if kind == 'rde' and value < 1:
                                value = min(F(1), 2 * value)
                            else:
                                value = max(F(1) if kind == 'cusum' else F(1, 2), value * (F(11, 4) if bit else F(39, 46)))
                                alarm = value >= threshold
                        if alarm:
                            risk += weight
                    risks.append(risk)
                self.assertEqual(x.envelope(kind, threshold, 2), max(risks))
if __name__ == '__main__':
    unittest.main()
