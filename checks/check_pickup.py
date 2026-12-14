"""Certified pickup optimum: exact checks of the piece ledger, the delivery age family and the radius front.

Data (data/pickup):
  piece_ledger.json          six slices (fault angle, inward dose cells); every excluded pickup piece above the
                             optimum with its failing row, and the winning piece with all seven row values
  delivery_age_family.json   the same slices over guard delivery ages, with the union optimum
  delivery_age_grid.csv      exact slacks of the seven rows at pickup 1.22 pu, every slice, ages 1 to 27 us
  radius_front.json          largest healthy radius and slow half width that keep pickup 1.22 pu certified

The seven rows (Supplement, Pickup pieces, age, and radii), with reserve eps = 1e-4 and pickup p:
  rate >= eps,  pre_zero <= 0.24 - eps,  opposite <= p - eps,  granted_zero >= -0.24 + eps,
  other_granted <= p - eps,  other_plain <= p - eps,  ceiling >= p + eps.
On a piece (L, R] of the pickup axis every row value is constant. The row values are outputs of the panel and
kernel enclosures of the reduced fault model; this script takes them as given and checks everything that follows
from them in exact rational arithmetic.
"""
import csv
import json
from fractions import Fraction as F
from pathlib import Path

D = Path(__file__).resolve().parents[1] / 'data' / 'pickup'
EPS, GATE, TOP = F(1, 10000), F(6, 25), F(13, 10)
ROWS = ('rate', 'pre_zero', 'opposite', 'granted_zero', 'other_granted', 'other_plain', 'ceiling')

# Exact maxima printed in the supplement (numerator, denominator), keyed by (angle, cells).
DEN_30_2 = int('67399866667876599486667537717549076684092861056' '351431202759025623040000000000')
PRINTED = {
    (31.0, 2): F(2755809827443889, 2251799813685248),
    (31.0, 6): F(2755809827443889, 2251799813685248),
    (30.0, 2): F(int('84022050893971586897833560921613957337268843173' '960274077592031530276290248517'), DEN_30_2),
    (30.0, 6): F(int('42023763875008476785474291719410721330093584922' '036524767228969746490682699571'),
                 int('33699933333938299743333768858774538342046430528' '175715601379512811520000000000')),
    (28.5, 2): F(int('83947729571699699479087149696397096684041826823' '131707476393438059974795886017'), DEN_30_2),
    (28.5, 6): F(int('10497502864945978791042335042732055198976968812' '071219000567588991506683608799'),
                 int('84249833334845749358334422146936345855116076320' '43928900344878202880000000000')),
}
PRINTED_PIECES = {(31.0, 2): 4531, (31.0, 6): 4531, (30.0, 2): 2500, (30.0, 6): 2483, (28.5, 2): 2423, (28.5, 6): 2402}
GATE_SLACK_31 = F(3393250184061, 703687441776640000)
NEXT_SLACK_31 = F(-187357189576899, 11258999068426240000)


def slack(row, v, p):
    """Exact slack of one row at pickup p (nonnegative means the row passes)."""
    if row == 'rate':
        return v - EPS
    if row == 'pre_zero':
        return GATE - EPS - v
    if row == 'granted_zero':
        return v + GATE - EPS
    if row == 'ceiling':
        return v - EPS - p
    assert row in ('opposite', 'other_granted', 'other_plain'), row
    return p - EPS - v


def fails_on_piece(e):
    """True if the recorded row fails for every p in the piece (L, R]."""
    row, L, R = e['row'], F(e['left']), F(e['right'])
    if row == 'panel':
        # window validity: exclusive end b = (lower first hit) + 1600 post delivery + 216 delivery + 2 guard
        # panels must satisfy b < 12000; the ledger also records the (negative) gate slack as a second witness
        b = int(e['value'])
        gate_witness = GATE - EPS - F(e['pre_zero_value'])
        return (b == int(e['last']) + 1600 + 216 + 2 and 11999 - b == int(e['slack_bound']) < 0
                and gate_witness == F(e['pre_zero_slack']) < 0)
    v = F(e['value'])
    if row in ('rate', 'pre_zero', 'granted_zero'):
        return slack(row, v, None) < 0
    if row == 'ceiling':                 # v - eps - p < 0 for all p > L  iff  v - eps <= L
        return v - EPS <= L
    return R - EPS - v < 0               # p - eps - v < 0 for all p <= R


def ledger():
    j = json.loads((D / 'piece_ledger.json').read_text())
    assert F(j['top']) == TOP and F(j['gate']) == GATE and F(j['reserve']) == EPS
    out = {}
    for s in j['slices']:
        key = (s['angle_deg'], s['cells'])
        hp = s['higher_pieces_descending']
        wp = s['winning_piece']
        L, R = F(wp['left']), F(wp['right'])
        vals = {r: F(wp['rows'][r]) for r in ROWS}
        # optimum inside the winning piece: the only upper limits on p are R and the ceiling row
        p_star = min(R, vals['ceiling'] - EPS)
        assert L < p_star <= R
        at_opt = {r: slack(r, vals[r], p_star) for r in ROWS}
        assert all(x >= 0 for x in at_opt.values()), (key, at_opt)
        assert all(at_opt[r] == F(s['slacks_at_optimum'][r]) for r in ROWS), key
        # every higher piece fails, and the pieces tile (R, 1.30] without gaps
        tops = [F(e['right']) for e in hp]
        lefts = [F(e['left']) for e in hp]
        assert tops[0] == TOP and lefts[-1] == R
        assert all(lefts[i] == tops[i + 1] for i in range(len(hp) - 1))
        assert all(F(e['left']) < F(e['right']) for e in hp)
        nfail = sum(fails_on_piece(e) for e in hp)
        assert nfail == len(hp), (key, nfail, len(hp))
        same = sum(F(e['slack_bound']) == slack(e['row'], F(e['value']), None) for e in hp if e['row'] == 'pre_zero')
        n_pre = sum(e['row'] == 'pre_zero' for e in hp)
        assert same == n_pre
        assert p_star == F(s['p_star']) == PRINTED[key] == F(s['independent_scan_p_star'])
        assert s['pieces_examined'] == len(hp) + 1 == PRINTED_PIECES[key]
        rows_used = sorted(set(e['row'] for e in hp))
        print(f'  {key[0]:4.1f} deg, {key[1]} cells: optimum {float(p_star):.9f} pu = printed rational; '
              f'{len(hp)} higher pieces all fail (rows {", ".join(rows_used)}), tiling to 1.30 complete; '
              f'{s["pieces_examined"]} pieces examined; binding row(s) at optimum: '
              f'{", ".join(r for r in ROWS if at_opt[r] == 0) or "none (piece end)"}')
        out[key] = (p_star, at_opt, hp)
    # the two numbers printed for the 31 degree slice
    _, at31, hp31 = out[(31.0, 2)]
    nxt = hp31[-1]
    print(f'  31 deg winning gate slack {at31["pre_zero"]} (printed value equal: {at31["pre_zero"] == GATE_SLACK_31}); '
          f'next piece {nxt["row"]} slack {slack(nxt["row"], F(nxt["value"]), None)} '
          f'(printed value equal: {slack(nxt["row"], F(nxt["value"]), None) == NEXT_SLACK_31})')
    assert at31['pre_zero'] == GATE_SLACK_31 and slack(nxt['row'], F(nxt['value']), None) == NEXT_SLACK_31
    return out


def delivery_age(led):
    fam = json.loads((D / 'delivery_age_family.json').read_text())
    union = min(led[k][0] for k in led if k[1] == 2)
    assert union == F(fam['full_union_p_star']) == PRINTED[(31.0, 2)]
    print(f'  union of the three fault boxes, two cells: {union} = {float(union):.9f} pu (stored union equal)')
    for b in fam['boxes']:
        assert F(b['p_star']) == led[(b['angle_deg'], b['cells'])][0]
    groups = {}
    with open(D / 'delivery_age_grid.csv', newline='') as f:
        for r in csv.DictReader(f):
            groups.setdefault((float(r['angle_deg']), int(r['cells'])), []).append(r)
    total = 0
    for key, g in sorted(groups.items()):
        g.sort(key=lambda r: int(r['age_ns']))
        assert all(F(r['pickup']) == F(61, 50) for r in g)
        ages = [int(r['age_ns']) for r in g]
        inc = 0
        smallest = None
        for c in ROWS:
            v = [F(r[c]) for r in g]
            assert min(v) > 0, (key, c)
            inc += sum(b > a for a, b in zip(v, v[1:]))
            m = min(v)
            smallest = (c, m) if smallest is None or m < smallest[1] else smallest
        total += len(g)
        print(f'  {key[0]:4.1f} deg, {key[1]} cells: ages {ages[0]} to {ages[-1]} ns ({len(g)} grid ages), all seven slacks '
              f'positive at 1.22 pu, increases with age: {inc}; smallest slack {smallest[0]} {float(smallest[1]):.3e}')
        assert inc == 0
    assert total == fam['grid_rows']


def front():
    j = json.loads((D / 'radius_front.json').read_text())
    printed_rho = {(28.5, 2): 28.207907, (28.5, 6): 46.586274, (30.0, 2): 37.349025, (30.0, 6): 37.349025,
                   (31.0, 2): 30.592019, (31.0, 6): 30.592019}
    printed_sigma = {28.5: 0.022089564, 30.0: 0.010633749, 31.0: 0.003549735}
    for b in j['boxes']:
        key = (b['angle_deg'], b['cells'])
        for name, unit, printed, digits in (('rho_max', 1e6, printed_rho[key], 6), ('sigma_max', 1, printed_sigma[key[0]], 9)):
            e = b[name]
            sup = F(e['supremum'])
            assert abs(float(sup) * unit - printed) <= 0.5 * 10 ** -digits, (key, name, float(sup))
            ps = [F(x) for x in e['pass_slacks'].values()]
            fs = [F(x) for x in e['fail_slacks'].values()]
            assert min(fs) < 0 and F(e['fail_radius']) > F(e['pass_radius'])
            if e['attained']:
                assert F(e['pass_radius']) == sup and min(ps) >= 0
            print(f'  {key[0]:4.1f} deg, {key[1]} cells: {name} = {float(sup) * unit:.9g}'
                  f'{" x 1e-6" if unit == 1e6 else " pu"} (printed {printed}); attained {e["attained"]}; '
                  f'passing radius has all slacks >= 0, failing radius has a negative slack')
    pc = j['physical_conversion']
    ph = [F(x) for x in pc['max_phase_per_rho']]
    cl = [F(x) for x in pc['clarke_vector_norm_per_rho']]
    assert ph[1] <= F('2.49917600548204') and cl[1] <= F('2.04050132526022')
    need = F('0.0716') / cl[1]
    print(f'  supports per unit radius: phase <= {float(ph[1]):.14f}, Clarke <= {float(cl[1]):.14f}; '
          f'covering a 0.0716 pu magnitude deviation needs radius >= {float(need):.6f}')
    best = max(F(b['rho_max']['supremum']) for b in j['boxes'])
    assert need > best
    print(f'  largest healthy radius in any slice {float(best):.3e} < {float(need):.5f}: no certified pickup covers that deviation')


def main():
    print('piece ledger')
    led = ledger()
    print('delivery age family')
    delivery_age(led)
    print('radius front')
    front()
    print('pickup: all checks passed')


if __name__ == '__main__':
    main()
