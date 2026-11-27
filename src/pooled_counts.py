"""Calibrate deterministic pooling and compute derivative coefficient signs.

Use the generated terminal grid and certificates. Write exact cutoff risks,
boundary masses, and the nonrandomized derivative rows of Table 2 and
Supplement Table S1.
"""

from fractions import Fraction as F
import json
import terminal_grid as study
import bernstein_certificate as cert
import monitor_model as core
from result_paths import results_directory
ROOT = results_directory()

def read(name):
    return json.loads((ROOT / name).read_text(encoding='utf-8'))

def dump(name, data):
    (ROOT / name).write_text(json.dumps(data, indent=2) + '\n', encoding='utf-8')

def run():
    grid = read('terminal_grid.json')['grid']
    ab = read('ab_certificate.json')['states']
    null_laws = [study.total_count(s) for s in range(3)]
    interval = F(3, 20)
    full = []
    for law in null_laws:
        tail = [sum((law[j, k] for j in range(25, 41))) for k in range(40)]
        boundary = [law[24, k] for k in range(40)]
        full.append((tail, boundary, cert.restrict(tail, F(0), interval), cert.restrict(boundary, F(0), interval)))
    worst25 = max((max(x[2]) for x in full))
    assert all((full[s][0][0] == worst25 for s in (1, 2)))
    fail24 = full[1][0][0] + full[1][1][0]
    assert fail24 > study.CAP
    checks = 0
    for state, (tail, boundary, _, _) in enumerate(full):
        for j in range(40):
            rate = interval * F(j, 39)
            at = study.total_count(state, rate=rate)
            assert cert.evaluate(tail, rate) == sum((at[k, 0] for k in range(25, 41)))
            assert cert.evaluate(boundary, rate) == at[24, 0]
            checks += 1
    rows = []
    for x in grid:
        at = study.total_count(x['state'], x['onset'], F(x['rate']))
        assert F(x['total']) == sum((at[k, 0] for k in range(25, 41)))
        rows.append(dict(x, boundary_mass=str(at[24, 0])))
    diagnostic = []
    abc = read('abc_certificate.json')['cells']
    for label, arrays in (('nominal', [cert.bernstein_coefficients(s) for s in range(3)]), ('ABC', [list(map(F, x['global_bernstein_coefficients'])) for x in abc]), ('AB', [list(map(F, x['global_coefficients'])) for x in ab]), ('pooled', [x[0] for x in full])):
        for s, a in enumerate(arrays):
            diff = [39 * (v - u) for u, v in zip(a, a[1:])]
            local = cert.restrict(diff, F(0), interval)
            diagnostic.append(dict(rule=label, state=s, positive=sum((x > 0 for x in local)), negative=sum((x < 0 for x in local)), zero=sum((x == 0 for x in local)), left=str(local[0]), right=str(local[-1])))
    dump('pooled_counts.json', dict(worst25=str(worst25), fail24=str(fail24), direct_rate_checks=checks, diagnostic=diagnostic, grid=rows))
if __name__ == '__main__':
    run()
