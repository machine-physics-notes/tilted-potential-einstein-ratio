"""Ten narrow wells of unequal width and depth: conjecture (i) fails at a barrier of 9.50 kT, and lower.

The comb of comb.py has ten EQUAL narrow wells; the lowest violating barrier found for it is 9.90 kT.  The shape below was found on 25 December 2026
by GPT-6 (OpenAI, in Codex), an AI model, when asked whether the comb is the best shape for ten wells: a plateau of height H = 9.50 with
five notches of unequal width, depth and spacing on each half period, then two ramps down to a flat main well.  GPT-6 reported
R between 0.99487181468323725 and 0.99487181468323726 at F = 15.14142619, from an interval computation of its own.

This program (written by Claude Fable 5.2, Anthropic, also an AI model)
  1. certifies that value with dmu.py (ball arithmetic) and recomputes it with transfer_matrix.py (another formula, intervals);
  2. does the same for the comb with ten wells stored in comb_certify.json, as a control of both programs;
  3. compares the mobility of dmu.py with a difference quotient of its own certified velocity (a check of that program against
     itself, not a third method; the printed radius does not include the error of the finite step);
  4. lowers the height of the same shape in steps of 0.05 kT, tuning only the force, and certifies each height at which R < 1.
     The shape itself is not improved again at the lower heights, so the last height is not a limit of anything;
  5. scans the force from 0.1 to 60 at the heights 9.50, 9.25 and 9.20 and reports where R < 1 (ordinary numerics on a grid of
     0.05, edges refined by bisection; not certified).

Run:  python ten_wells.py        (needs python-flint and mpmath; under a minute; writes ten_wells.out.txt)
"""
import json
import os
import sys
from decimal import Decimal
from fractions import Fraction

import mpmath as mp
from flint import arb

import dmu
import transfer_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
# half period: positions x, and the potential as a multiple of the height (1 where nothing else is given)
XS = ('0 .008830495 .026897923 .046075759 .063635958 .080515255 .101148 .119123656 .134421789 .155997834 .174797903 '
      '.189827454 .215779542 .235618847 .248366076 .249051089 .291641229 .301888108 .463457985 .470995463 .5').split()
LOW = dict(zip([2, 5, 8, 11, 14, 17, 18, 19, 20], '.10582708 .10725256 .10772171 .11763624 .03240216 .7421112 .27999701 0 0'.split()))
FORCE = '15.14142619'
REPORTED = ('0.99487181468323725', '0.99487181468323726')


def period(height):
    """Exact nodes on [0, 1] for the shape at the given height (a decimal string)."""
    half = [(Fraction(Decimal(x)), Fraction(Decimal(height) * Decimal(LOW.get(i, '1')))) for i, x in enumerate(XS)]
    return half + [(1 - x, val) for x, val in reversed(half[:-1])]


def describe(nodes):
    """Height, number of wells per period (runs of equal values lower than both neighbours), exact mirror symmetry."""
    vals = [val for _, val in nodes]
    n = len(nodes) - 1
    runs, i = [], 0
    while i < n:
        j = i
        while j + 1 < n and vals[j + 1] == vals[i]:
            j += 1
        runs.append(vals[i])
        i = j + 1
    wells = sum(runs[k] < runs[k - 1] and runs[k] < runs[(k + 1) % len(runs)] for k in range(len(runs)))
    symmetric = all(nodes[k][1] == nodes[n - k][1] and nodes[k][0] == 1 - nodes[n - k][0] for k in range(n + 1))
    return max(vals) - min(vals), wells, symmetric


def ball(nodes, force, prec=900):
    return dmu.solve([(str(x), str(val)) for x, val in nodes], str(force), prec=prec)


def interval(nodes, force, dps=70):
    mp.iv.dps = dps

    def num(q):
        return mp.iv.mpf(q.numerator) / mp.iv.mpf(q.denominator)
    return transfer_matrix.solve([(num(x), num(val)) for x, val in nodes], num(Fraction(Decimal(str(force)))), dps=dps, interval=True)


def ends(x):
    """Lower and upper end of a ball as mpmath numbers (the midpoint is read from 110 digits; 1e-105 is added for that)."""
    mp.mp.dps = 130
    mid, rad = mp.mpf(x.mid().str(110, radius=False)), mp.mpf(x.rad().str(10, radius=False))
    return mid - 2 * rad - mp.mpf(10) ** -105, mid + 2 * rad + mp.mpf(10) ** -105


def number(x):
    return float(x.mid().str(25, radius=False))


def both(name, nodes, force, say):
    height, wells, symmetric = describe(nodes)
    say('')
    say('== ' + name)
    say('nodes on the period: %d | height: %s = %.4f | wells per period: %d, one of them the wide main well | exactly mirror-symmetric: %s'
        % (len(nodes), height, float(height), wells, symmetric))
    r1, r2 = ball(nodes, force), interval(nodes, force)
    mp.mp.dps = 130                    # the ends of the interval are printed and compared at full length, not as rounded doubles
    say('dmu.py (balls):               R = %s' % r1['R'].str(30))
    say('                              v = %s   mu = %s   D = %s' % (r1['v'].str(18), r1['mu'].str(18), r1['D'].str(18)))
    say('transfer_matrix.py (interval): R in [%s, %s]' % (mp.nstr(mp.mpf(r2['R'].a), 30), mp.nstr(mp.mpf(r2['R'].b), 30)))
    lo, hi = ends(r1['R'])
    overlap = not (hi < mp.mpf(r2['R'].a) or lo > mp.mpf(r2['R'].b))
    below = bool(r1['R'] < 1) and mp.mpf(r2['R'].b) < 1
    step = Fraction(1, 10 ** 12)
    f = Fraction(Decimal(str(force)))
    slope = (ball(nodes, f + step)['v'] - ball(nodes, f - step)['v']) * arb(10 ** 12) / 2
    rel = abs(number((slope - r1['mu']) / r1['mu']))
    say('the two enclosures overlap: %s | both give R < 1 with certainty: %s | dmu.py against itself: (v(F + 1e-12) - v(F - 1e-12)) / 2e-12 = %s, relative difference from mu %.1e'
        % (overlap, below, slope.str(18), rel))
    return r1, lo, hi, overlap and below and symmetric and rel < 1e-9, height, wells


def best_force(height, start):
    """Force that makes R smallest near the given start: three passes over a grid (8 percent either side, then 12 and 144 times
    finer), double-precision view of the balls.  A local search; windows() looks at all forces from 0.1 to 60."""
    nodes = period(height)
    centre, width = float(start), 0.08
    for _ in range(3):
        grid = [centre * (1 + width * (k - 20) / 20) for k in range(41)]
        vals = [number(ball(nodes, '%.10f' % g, prec=300)['R']) for g in grid]
        centre = grid[vals.index(min(vals))]
        width /= 12
    return '%.6f' % centre


def windows(height, say):
    """Where is R < 1?  Grid of 0.05 in F from 0.1 to 60, then each edge by bisection.  Numerical, not certified."""
    nodes = period(height)

    def r(force):
        return number(ball(nodes, '%.9f' % force, prec=300)['R'])
    grid = [round(0.1 + 0.05 * k, 2) for k in range(1199)]
    vals = [r(f) for f in grid]
    low = min(vals)
    edges = [k for k in range(1, len(grid)) if (vals[k - 1] < 1) != (vals[k] < 1)]
    if vals[0] < 1 or vals[-1] < 1 or len(edges) not in (0, 2):
        say('height %s: R < 1 on %d separate stretches of the grid: not a single window' % (height, (len(edges) + 1) // 2))
        return False
    if not edges:
        say('height %s: no force from 0.1 to 60 with R < 1; smallest R on the grid %.6f at F = %.2f' % (height, low, grid[vals.index(low)]))
        return True
    found = []
    for k in edges:
        a, b = grid[k - 1], grid[k]
        inside_left = vals[k - 1] < 1
        for _ in range(40):
            mid = (a + b) / 2
            if (r(mid) < 1) == inside_left:
                a = mid
            else:
                b = mid
        found.append((a + b) / 2)
    width = 100 * (found[1] - found[0]) / ((found[0] + found[1]) / 2)
    say('height %s: R < 1 for F between %.4f and %.4f, one window, %.1f percent of its centre; smallest R on the grid %.6f at F = %.2f'
        % (height, found[0], found[1], width, low, grid[vals.index(low)]))
    return True


def main():
    out = []

    def say(line):
        out.append(line)
        print(line, flush=True)
    say('Ten wells per period: the shape found by GPT-6 against the comb, Python %s, mpmath %s' % (sys.version.split()[0], mp.__version__))
    ok = True
    name = os.path.join(HERE, 'comb_certify.json')
    if os.path.exists(name):
        entry = [e for e in json.load(open(name, encoding='utf-8-sig')) if str(e['m']) == '10'][0]
        half = [(Fraction(a), Fraction(b)) for a, b in entry['half']]
        comb = half + [(1 - x, val) for x, val in reversed(half[:-1])]
        r, lo, hi, good, height, wells = both('control: the comb with ten equal wells, height %s, F = %s' % (entry['H'], entry['F']), comb, entry['F'], say)
        stored = mp.mpf(entry['R'].split()[0])
        same = abs(mp.mpf(r['R'].mid().str(40, radius=False)) - stored) < mp.mpf('1e-11')
        say('equal to the value stored in comb_certify.json (%s): %s' % (entry['R'].split()[0], same))
        ok &= good and same and wells == 11
    else:
        say('(comb_certify.json is not beside this program: control skipped)')
    r, lo, hi, good, height, wells = both('the shape with ten unequal wells, height 9.5, F = %s' % FORCE, period('9.5'), FORCE, say)
    inside = lo <= mp.mpf(REPORTED[1]) and hi >= mp.mpf(REPORTED[0])
    say('the interval reported by GPT-6 (%s, %s) meets our ball: %s' % (REPORTED[0], REPORTED[1], inside))
    ok &= good and inside and height == Fraction(19, 2) and wells == 11
    say('')
    say('== the same shape at lower heights, only the force tuned again (R certified with dmu.py)')
    force, lowest = FORCE, None
    for k in range(0, 40):
        height = str(Decimal('9.50') - Decimal('0.05') * k)
        force = best_force(height, force)
        rr = ball(period(height), force)['R']
        sure_below, sure_above = bool(rr < 1), bool(rr > 1)
        say('height %s  F = %s  R = %s  %s' % (height, force, rr.str(16), 'R < 1 certified' if sure_below else ('R > 1 at the best force found' if sure_above else 'undecided')))
        if not sure_below:
            break
        lowest = (height, force, rr.str(16))
    say('lowest height of this shape with a certified violation, in steps of 0.05: %s kT (F = %s, R = %s)' % lowest)
    ok &= lowest is not None
    say('')
    say('== where R < 1: forces from 0.1 to 60 in steps of 0.05 (numerical, not certified)')
    for height in ('9.50', '9.25', '9.20'):
        ok &= windows(height, say)
    say('')
    say('ALL CHECKS HOLD: %s' % ok)
    with open(os.path.join(HERE, 'ten_wells.out.txt'), 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(out) + '\n')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
