# Finite certificates for a layered sampled-data safety filter

This repository holds the data and the checking code for the finite certificates used in the paper

> *A Layered Sampled-Data Safety Filter for Grid-Forming Modular Multilevel Matrix Converters: Current Limiting,
> Resynchronization and Certified Pickup Design* (manuscript under review).

Several results in that paper rest on finite computations: a receiving polytope with 81576 row inequalities, an
exact search over pickup pieces, tables of event bounds and time horizons. The supplement of the paper lists the
files by SHA-256 digest. This repository supplies those files and short programs that repeat the checks, so a
reader can confirm each inequality without access to the authors' working environment.

## Running the checks

Requirements: Python 3.9 or later and NumPy. No other package is used.

```bash
pip install numpy
python run_all.py
```

`run_all.py` first compares every data file with `SHA256SUMS`, then runs the three checks in `checks/`. The run
takes one to two minutes; the receiver check is the slowest part because it evaluates every row in exact integer
arithmetic. The last line is `== all checks passed`; any failed comparison stops the run with an assertion error.
`expected_output.txt` holds the complete output of a passing run. Each check can also be run on its own, for
example `python checks/check_pickup.py`.

## What each check establishes

| Result in the paper | Data | Check | Recomputed exactly from the data | Taken as given |
| --- | --- | --- | --- | --- |
| Theorem 4 (terminal set, identified channel), trim 0.9 pu | `receiver/normals_trim09.json`, `receiver/support_rows.i64`, `receiver/fixed_trim_audit.json` | `check_receiver.py`, parts 1 and 2 | Inclusion of the receiving set in itself at budget W = 0.06501733 pu and at the design budget 0.060442 pu, with least slack 189948499/6250000000000000; contraction of the gauge excess over u = 0.948141 with factor 0.998002, by the two endpoint tests at t = u and t = 1 | The five support coefficients of each row (directed enclosures of the period maps over the lifted source points, the bias and slot terms, the swing remainder norms and the interpolation allowance) |
| Moving trim set of Theorem 4 | `receiver/trim_rows.i64`, `receiver/trim_family.json` | `check_receiver.py`, parts 3 and 4 | For 713 recorded trims, the largest constant and ramp budgets W; for five budgets, the smallest admissible trim, including 0.084082251 pu at W = 0 and 0.361421563 pu at W = 0.060442 pu for a ramping trim | The zero trim supports d0 and the moving trim allowances l |
| Theorem 5 (certified optimum) | `pickup/piece_ledger.json` | `check_pickup.py`, piece ledger | In each of the six slices: the optimum inside the winning piece from its seven row values, all seven slacks at the optimum, failure of every one of the higher pieces, gapless tiling of the pickup axis up to 1.30 pu, the piece counts 4531, 4531, 2500, 2483, 2423 and 2402, and equality with the six rationals printed in the supplement (1.223825 pu at 31 degrees) | The row values of each piece, which come from the padded panel and kernel enclosures of the reduced fault model |
| Theorem 5, delivery age | `pickup/delivery_age_family.json`, `pickup/delivery_age_grid.csv` | `check_pickup.py`, delivery age family | The union optimum over the three fault boxes; positivity of all seven slacks at pickup 1.22 pu for every slice and every grid age from 1 to 27 microseconds, and that no slack increases with age | The slack values on the age grid (same enclosures) |
| Theorem 5, radius front | `pickup/radius_front.json` | `check_pickup.py`, radius front | The twelve intercepts printed in the supplement; for each intercept, a passing radius with all slacks nonnegative and a larger failing radius with a negative slack; the phase and Clarke supports per unit radius and the exclusion of a 0.0716 pu magnitude deviation | Slack values at the passing and failing radii |
| Planner termination (Section IV and supplement) | `dispatch/event_bounds.csv` | `check_tables.py`, dispatch | Coverage of all 13 predictor inertia bins and horizons 12 to 64; the analytic vertex count; the maxima of 266 pivots and 331 events, hence at most 993 events for three solves | The per row bounds from the vertex graph search |
| Theorem 3 (reduced terminal cap) | `terminal/cap.json` | `check_tables.py`, terminal cap | That the radius 0.097239093998 lies below the stored comparison bound and that the printed slope 5.306235838202 rounds the stored value upward | The slope enclosure and the saturated first move |
| Proposition 1 (blocked converter) | `block/snubber_horizons.json`, `block/ideal_block_summary.json` | `check_tables.py`, blocked converter | Every horizon T = 5000 s x log(floor / E) for the stack floor and the equal division floor, against its stored outward interval | The pair ceilings E and the record summaries, which are computed from simulated records that are not part of this repository |
| Theorem 2 (delivered words) | none | `check_tables.py`, delivered words | gamma = 13/(2^53 - 13) and eta below 1.2e-10 V for v_max = 5404 V; a sampled test of binary64 summation against the bound, which illustrates but does not prove it | |

The proofs in the paper are conditional on the enclosures named in the last column, and the paper says so. These
programs confirm the finite arithmetic that turns those enclosures into the stated inequalities. They do not
regenerate the enclosures, the identified channel, or the switched converter simulations.

## Data formats

All exact numbers are stored as decimal strings or as rational strings `p/q`.

**Receiver rows.** `support_rows.i64` holds 81576 rows of five signed little endian 64 bit integers in units of
10^-9, columns (a, d9, k, r, m). Each row belongs to one receiving row (204 normals in `normals_trim09.json`,
coordinates (psi, 100 e, 100 z, Pe - tau, Uold - tau), plus the two register rows +-e5/0.30), one success block
length (3), one gain endpoint (2), one rate node (6) and one delay node (11): 206 x 3 x 2 x 6 x 11 = 81576. The
checks do not depend on the row order. For a source scaled by t, the upper support of the receiving row at the end
of the block is a t + d + k W + r rho + m, where a bounds the homogeneous map, d the constant forcing maximized over
the two biases, k the two residual slots, r the swing remainder with rho = 0.00014601, and m encloses the rate and
delay interpolation error. `trim_rows.i64` holds two more columns per row in the same order and units: d0, the
constant forcing at zero trim, and l, the allowance for a ramping trim. At trim tau the forcing is
d = (1 - tau/0.9) d0 + (tau/0.9) d9 and the destination scale is s = min(1, tau/0.3); the row test is
a s + d + k W + r rho + m + l <= s, with l = 0 for a constant trim.

**Pickup ledger.** For each slice (fault angle 28.5, 30 or 31 degrees; inward dose of two or six cells) the ledger
lists the winning piece (L, R] with its seven row values and, for every piece above it in descending order, the
first failing row with its value. Rows `rate`, `pre_zero` and `granted_zero` do not depend on the pickup p; rows
`opposite`, `other_granted`, `other_plain` and `ceiling` do. A row named `panel` marks a piece whose post delivery
window would leave the 12000 panel array; it also records the negative gate slack of that piece.

**Delivery age grid.** One line per slice and guard delivery age (1000 to 27000 ns in steps of 125 ns), with the
exact slacks of the seven rows at pickup 61/50 pu, net of the reserve 10^-4.

**Radius front.** For each slice, the largest healthy radius (`rho_max`) and slow half width (`sigma_max`) at
pickup 1.22 pu, each with a passing and a failing radius and the slacks at both, and the joint frontier.

**Event bounds.** One line per predictor inertia bin (in tenths of a second) and horizon n, with the number of
boundary vertices of the dual arrangement, and the pivot and event bounds per winding.

**Blocked converter.** `snubber_horizons.json` lists, for the rated case and two fault histories, the pair ceiling
E and outward intervals for the times at which the decayed stack floor and the equal division floor reach E.
`ideal_block_summary.json` summarizes the record based admission test for two reference models and three block
delays.

## Provenance of the files

The supplement of the paper lists twelve certificate files. Six of them are published here byte for byte:
`cap.json`, `fixed_trim_audit.json`, `event_bounds.csv`, `normals_trim09.json`, `support_rows.i64` and
`trim_rows.i64`. In the other six JSON files, fields that only recorded digests and paths of private working files
were removed and internal labels were renamed (for example the two fault histories are now `history_1` and
`history_2`). `snubber_horizons.json` also carries the stack and cell floors that its horizon formula uses, taken
from the same records. No number was changed. `delivery_age_grid.csv` is added; its digest is the one stored in
`delivery_age_family.json`. `SHA256SUMS` gives the digests of all files as published here.

## License

Code (`run_all.py`, `checks/`): MIT License, see `LICENSE`. Data (`data/`): Creative Commons Attribution 4.0
International (CC BY 4.0), see `LICENSE-DATA`.
