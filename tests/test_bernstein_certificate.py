"""Check Bernstein representation, restriction, and certification against exact small-model values. Uses built-in test inputs and reports test outcomes for the numerical methods in Section 4."""

from fractions import Fraction as F
import unittest
import monitor_model as b
import bernstein_certificate as p

class PolynomialChecks(unittest.TestCase):

    def test_short_model_polynomial_equals_direct_exact_recursion(self):
        spec = dict(horizon=4, pre_slots=2, pair_slots=[4], pre_high=1, pre_low=0, post_high=1, post_low=0)
        for sensor in range(3):
            coefficients = p.bernstein_coefficients(sensor, spec)
            self.assertEqual(len(coefficients), 4)
            for rate in (F(0), F(1, 3), F(2, 3), F(1)):
                self.assertEqual(p.evaluate(coefficients, rate), b.probability(rate, sensor, spec=spec))

    def test_restriction_against_known_polynomial(self):
        original = [F(0), F(0), F(1)]
        c = p.restrict(original, F(1, 10), F(3, 20))
        for t in (F(0), F(1, 3), F(1)):
            self.assertEqual(p.evaluate(c, t), (F(1, 10) + t / F(20)) ** 2)

    def test_exact_interval_cap_and_violation(self):
        leaves = p.certify([F(0), F(1)], F(0), F(1, 1000))
        self.assertTrue(all((F(x['upper']) <= F(1, 200) for x in leaves)))
        with self.assertRaises(ValueError):
            p.certify([F(0), F(1)], F(0), F(1, 10))
if __name__ == '__main__':
    unittest.main()
