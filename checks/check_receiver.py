"""Receiver polytope of the synchronization result: exact integer row tests.

Data (data/receiver):
  normals_trim09.json   204 receiving normals, binary64, coordinates (psi, 100 e, 100 z, Pe - tau, Uold - tau)
  support_rows.i64      81576 x 5 little endian int64, billionths: columns (a, d9, k, r, m)
  trim_rows.i64         81576 x 2 little endian int64, billionths: columns (d0, l)
  fixed_trim_audit.json stored results of the fixed trim test
  trim_family.json      stored results of the moving trim test

A row asks, for a source scaled by s and a block with slot budget W and swing remainder rho,
    a s + d + k W + r rho + m + l <= s          (all row terms in units of 10^-9)
with d = d9 at trim 0.9 and d = (1 - tau/0.9) d0 + (tau/0.9) d9 at trim tau, l = 0 for a constant trim and
l = column l for a ramping trim, and s = min(1, tau/0.3). Every quantity below is computed exactly: each test is
an integer over a common denominator, and a floating point screen only preselects candidates for an exact
minimum. Stored results are read only for the final comparison.
"""
import json
import math
from fractions import Fraction as F
from pathlib import Path

import numpy as np

D = Path(__file__).resolve().parents[1] / 'data' / 'receiver'
B = 10 ** 9
RHO = F('0.00014601')
W_DESIGN = F('0.060442')
U, Q = F('0.948141'), F('0.998002')
N_ROWS = 206 * 3 * 2 * 6 * 11
NINE_TENTHS, THREE_TENTHS = F(9, 10), F(3, 10)


def rows():
    s = np.fromfile(D / 'support_rows.i64', dtype='<i8')
    t = np.fromfile(D / 'trim_rows.i64', dtype='<i8')
    assert s.size == 5 * N_ROWS and t.size == 2 * N_ROWS, 'unexpected array sizes'
    s, t = s.reshape(-1, 5), t.reshape(-1, 2)
    return [tuple(int(v) for v in a) + tuple(int(v) for v in b) for a, b in zip(s, t)]


def _int(x, M):
    y = x * M
    assert y.denominator == 1
    return y.numerator


def slack_ints(R, tau, s, W, ramp):
    """Return (M, [V_i]) with V_i / (B M) = s - (a s + d(tau) + k W + r rho + m + l) / B exactly."""
    t9 = tau / NINE_TENTHS
    M = math.lcm(s.denominator, t9.denominator, W.denominator, RHO.denominator)
    sM, tM, WM, rM = _int(s, M), _int(t9, M), _int(W, M), _int(RHO, M)
    out = [sM * B - a * sM - (d0 * (M - tM) + d9 * tM) - k * WM - r * rM - m * M - (l * M if ramp else 0)
           for a, d9, k, r, m, d0, l in R]
    return M, out


def exact_extreme(values_float, exact_of, largest=False):
    """Exact min (or max) of exact_of(i), screened by the float values (relative margin 1e-9)."""
    v = values_float
    ext = max(v) if largest else min(v)
    tol = abs(ext) * 1e-9 + 1e-300
    cand = [i for i, x in enumerate(v) if (x >= ext - tol if largest else x <= ext + tol)]
    ex = [exact_of(i) for i in cand]
    return max(ex) if largest else min(ex)


def least_slack(R, tau, s, W, ramp=False):
    M, V = slack_ints(R, tau, s, W, ramp)
    return F(min(V), B * M)


def cap(R, tau, s, ramp):
    """Largest W with every row satisfied at trim tau (every k is positive)."""
    M, V = slack_ints(R, tau, s, F(0), ramp)
    ks = [r[2] for r in R]
    return exact_extreme([v / k for v, k in zip(V, ks)], lambda i: F(V[i], ks[i] * M))


def scale(tau):
    return min(F(1), tau / THREE_TENTHS)


def min_trim(R, W, ramp):
    """Smallest tau in [0, 0.9] such that every trim in [tau, 0.9] passes all rows at budget W.

    The scale is tau/0.3 on [0, 0.3] and 1 on [0.3, 0.9]; each row is affine in tau on each piece, so each
    piece contributes an exact interval of passing trims."""
    pieces = []
    for lo, hi in ((F(0), THREE_TENTHS), (THREE_TENTHS, NINE_TENTHS)):
        M0, G0 = slack_ints(R, lo, scale(lo), W, ramp)
        M1, G1 = slack_ints(R, hi, scale(hi), W, ramp)
        if any(g0 < 0 and g1 < 0 for g0, g1 in zip(G0, G1)):
            pieces.append(None)
            continue
        low = [i for i, (g0, g1) in enumerate(zip(G0, G1)) if g0 < 0 <= g1]
        up = [i for i, (g0, g1) in enumerate(zip(G0, G1)) if g1 < 0 <= g0]

        def root(i):
            a, b = G0[i] * M1, G1[i] * M0
            return lo + (hi - lo) * F(a, a - b)

        def rootf(i):
            a, b = G0[i] / M0, G1[i] / M1
            return float(lo) + float(hi - lo) * a / (a - b)

        L = max(lo, exact_extreme([rootf(i) for i in low], lambda j: root(low[j]), largest=True)) if low else lo
        H = min(hi, exact_extreme([rootf(i) for i in up], lambda j: root(up[j]))) if up else hi
        pieces.append((L, H) if L <= H else None)
    p1, p2 = pieces
    assert p2 is not None and p2[1] == NINE_TENTHS, 'the top trim fails'
    if p2[0] > THREE_TENTHS:
        return p2[0]
    assert p1 is not None and p1[1] == THREE_TENTHS, 'gap below 0.3'
    return p1[0]


def main():
    R = rows()
    normals = json.loads((D / 'normals_trim09.json').read_text())
    assert len(normals) == 204 and all(len(n) == 5 for n in normals)
    print(f'rows: {len(R)} = 206 x 3 x 2 x 6 x 11; normals: {len(normals)} (+2 register rows +-e5/0.30)')
    assert all(r[0] >= 0 and r[2] > 0 for r in R), 'a must be nonnegative and k positive'
    one = F(1)

    # 1. inclusion at trim 0.9 and the largest certified budget
    audit = json.loads((D / 'fixed_trim_audit.json').read_text())
    main_case = audit['cases'][2]
    W_max = F(main_case['budget_1e8'], 10 ** 8)
    sl = least_slack(R, NINE_TENTHS, one, W_max)
    print(f'inclusion, trim 0.9, W = {float(W_max)}: least slack {sl} = {float(sl):.6e}; '
          f'equal to stored {main_case["min_slack"]}: {sl == F(main_case["min_slack"])}')
    assert sl > 0 and sl == F(main_case['min_slack'])
    sd = least_slack(R, NINE_TENTHS, one, W_DESIGN)
    print(f'inclusion, trim 0.9, design budget W = 0.060442: least slack {float(sd):.6e} > 0')
    assert sd > 0

    # 2. contraction of the excess over U with factor Q at the design budget
    mU = least_slack(R, NINE_TENTHS, U, W_DESIGN)                 # U - rhs(U)
    m1 = U + Q * (1 - U) - 1 + sd                                   # U + Q(1 - U) - rhs(1)
    st = [F(x) for x in main_case['endpoint_margins']]
    print(f'excess contraction, U = 0.948141, q = 0.998002: margin at t = U {float(mU):.6e}, '
          f'at t = 1 {float(m1):.6e}; equal to stored margins: {[mU, m1] == st}')
    assert mU > 0 and m1 > 0 and [mU, m1] == st
    amax = max(r[0] for r in R)
    print(f'largest homogeneous coefficient a = {amax} x 1e-9 <= 0.998002: {F(amax, B) <= Q}')
    assert F(amax, B) <= Q

    # 3. trim family: exact caps for constant and ramping trims
    fam = json.loads((D / 'trim_family.json').read_text())
    n = 0
    for key, e in fam['per_trim'].items():
        if 'flat_cap_exact' not in e:
            continue
        tau = F(key)
        s = scale(tau)
        assert s == F(e['scale_exact'])
        cf, cr = cap(R, tau, s, False), cap(R, tau, s, True)
        assert cf == F(e['flat_cap_exact']) and cr == F(e['ramp_cap_exact']), key
        assert math.floor(cf * 10 ** 8) == round(e['flat_W'] * 10 ** 8)
        assert math.floor(cr * 10 ** 8) == round(e['ramp_W'] * 10 ** 8)
        n += 1
    print(f'trim family: constant and ramp caps recomputed for {n} recorded trims; all equal the stored exact caps')

    # 4. smallest admissible trims at each budget
    for kind, ramp in (('flat', False), ('ramp', True)):
        for wkey, stored in fam['uniform_minimum_trim_by_W'][kind].items():
            t = min_trim(R, F(wkey), ramp)
            print(f'  {kind:4s} W = {float(F(wkey)):.6f}: smallest trim {float(t):.9f}; equal to stored: {t == F(stored)}')
            assert t == F(stored)
    print('receiver: all checks passed')


if __name__ == '__main__':
    main()
