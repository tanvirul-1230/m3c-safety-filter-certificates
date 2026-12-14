"""Smaller certificate tables: dispatch event bounds, reduced terminal cap, blocked converter horizons, and the
rounding constants of the delivered words.

These checks confirm the arithmetic that links each table to the numbers printed in the paper. They do not
recompute the inputs of the tables (the vertex graph search for the dispatch bounds, the slope enclosure for the
terminal cap, the record based interval checks for the blocked converter); README.md states this for each table.
"""
import csv
import json
import math
import random
from fractions import Fraction as F
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / 'data'


def dispatch():
    with open(DATA / 'dispatch' / 'event_bounds.csv', newline='') as f:
        rows = list(csv.DictReader(f))
    bins = sorted({int(r['bin_tenths']) for r in rows})
    hor = sorted({int(r['n']) for r in rows})
    assert bins == list(range(24, 37)) and hor == list(range(12, 65)) and len(rows) == 13 * 53 == 689
    for r in rows:
        n, V, P, E = (int(r[k]) for k in ('n', 'boundary_vertices', 'pivot_upper', 'event_upper'))
        assert 0 < V <= 8 + 6 * n + n * (n - 1)          # analytic vertex count of the cube arrangement
        assert P <= (n + 1) * V and P <= E <= P + n + 1   # pivots by departing vertices; caps and kinks add <= n+1
    P = max(int(r['pivot_upper']) for r in rows)
    E = max(int(r['event_upper']) for r in rows)
    arg = [(r['bin_tenths'], r['n']) for r in rows if int(r['event_upper']) == E]
    print(f'  {len(rows)} rows = 13 predictor inertia bins (2.4 to 3.6 s) x horizons 12 to 64; '
          f'largest pivot bound {P}, largest event bound {E} at (bin tenths, horizon) {arg}; '
          f'three solves per period give at most {3 * E} events')
    assert (P, E) == (266, 331)


def terminal():
    c = json.loads((DATA / 'terminal' / 'cap.json').read_text())
    r, L, q, lower = F(str(c['r'])), F(c['L']), F(str(c['q'])), F(c['comparison_invariant_lower'])
    assert r == F('0.097239093998') and q == F('0.999') and r < lower
    assert F('5.306235838202') >= L                     # printed slope bound rounds the stored value upward
    print(f'  radius {float(r)} below the comparison invariant bound {float(lower):.9f}; slope {float(L):.12f} '
          f'(printed upward as 5.306235838202); factor {float(q)}; saturated first move sign {c["first_sign"]} '
          f'at horizon {c["h"]}')


def block():
    h = json.loads((DATA / 'block' / 'snubber_horizons.json').read_text())
    tau, n = h['tau_s'], h['cells_per_arm']
    worst = 0.0
    for key, e in h['cases'].items():
        floors = h['floors_V'][key.split('_band')[0].split('_rated60')[0]]
        E = e['E_upper_V']
        for name, s0 in (('stack_margin_zero_s', floors['stack']), ('equal_division_floor_zero_s', n * floors['cell'])):
            t = tau * math.log(s0 / E)                    # T* = tau log(s0 / E), Supplement, Blocked network
            lo, hi = e[name]
            assert lo <= t * (1 + 1e-12) and t * (1 - 1e-12) <= hi, (key, name, t, lo, hi)
            worst = max(worst, abs(t - lo) / t)
    print(f'  {len(h["cases"])} horizon rows: T* = 5000 s x log(floor / E) recomputed for the stack floor and the equal '
          f'division floor; every value lies in its stored outward interval (largest relative gap {worst:.1e})')
    s = json.loads((DATA / 'block' / 'ideal_block_summary.json').read_text())
    for k, v in s.items():
        print(f'    record summary {k}: {v["admitted"]} of {v["count"]} samples admitted')


def delivered_words():
    u = F(1, 2 ** 53)
    gamma = F(13, 2 ** 53 - 13)
    assert gamma == 13 * u / (1 - 13 * u)
    vmax = 5404
    eta = 14 * vmax * gamma / (1 - gamma)
    print(f'  gamma = 13/(2^53 - 13) = {float(gamma):.6e}; eta = 14 v_max gamma/(1 - gamma) = {float(eta):.4e} V '
          f'for v_max = 5404 V (printed: below 1.2e-10 V): {eta < F(12, 10 ** 11)}')
    assert eta < F(12, 10 ** 11)
    # sampled sanity test (not a proof): left to right binary64 sums of 14 positive cell voltages
    rnd = random.Random(2026)
    worst = F(0)
    for _ in range(20000):
        v = [rnd.uniform(1.0, vmax) for _ in range(14)]
        acc = 0.0
        for x in v:
            acc += x
        err = abs(F(acc) - sum(F(x) for x in v))
        worst = max(worst, err / (14 * vmax * gamma))
    print(f'  sampled check: largest observed summation error / (14 v_max gamma) = {float(worst):.3f} (must be <= 1)')
    assert worst <= 1


def main():
    print('dispatch event bounds')
    dispatch()
    print('reduced terminal cap')
    terminal()
    print('blocked converter')
    block()
    print('delivered words')
    delivered_words()
    print('tables: all checks passed')


if __name__ == '__main__':
    main()
