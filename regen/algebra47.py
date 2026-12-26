"""algebra47.py -- exact linear algebra on the rebuilt operator matrices (OUTDIR/REBUILD.json).

Builds S (Swap-odd functions), E (vertex differences), N = E^{perp_w} in S and N+/N- (iota), then computes: the ranks
of Phi(p) = T(P) - T(P') on N+ -> N- and N- -> N+ (p = 13, 19, 41, 47); joint kernels after 13; 13, 19; 13, 19, 41;
13, 19, 47 and other combinations; the ranks of Delta = e13 Phi(13) + 3 e19 Phi(19) + 9 e Phi(41) for all eight label
choices (each e = +1 or -1), and the same with 47 in place of 41; the values of both rulings at 47 and of
B7, B11, T61, tau3, tau5 on the line L = ker Delta_+; and two broken controls at 47 (a wrong local label on the flags
of one class; one missing plane), which must be detected.  Exact rational arithmetic throughout.
Writes OUTDIR/ALGEBRA47.json; exit status 0 iff every expected value holds.

usage: python -I -B algebra47.py OUTDIR
"""
import json
import sys
import time
from fractions import Fraction
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent


def apply(op, f):
    return [sum(m * f[y] for y, m in row) if row else Fraction(0) for row in op]


def rref(rows):
    """Reduced row echelon form of a list of rows (Fractions); returns (rows, pivot columns)."""
    A = [list(r) for r in rows]
    piv = []
    r = 0
    ncol = len(A[0]) if A else 0
    for c in range(ncol):
        q = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if q is None:
            continue
        A[r], A[q] = A[q], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                fct = A[i][c]
                A[i] = [x - fct * y for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    return A[:r], piv


def rank(rows):
    if not rows:
        return 0
    return len(rref(rows)[1])


def kernel(rows, ncol):
    """Basis of {x : rows x = 0} (column vectors as lists)."""
    if not rows:
        return [[Fraction(int(i == j)) for i in range(ncol)] for j in range(ncol)]
    R, piv = rref(rows)
    out = []
    for fc in [c for c in range(ncol) if c not in piv]:
        v = [Fraction(0)] * ncol
        v[fc] = Fraction(1)
        for row, c in zip(R, piv):
            v[c] = -row[fc]
        out.append(v)
    return out


class Space(object):
    """A subspace of functions on flags with a basis (list of vectors) and fast coordinates."""

    def __init__(self, basis):
        self.basis = basis
        self.dim = len(basis)
        n = len(basis[0]) if basis else 0
        cols = [list(x) for x in zip(*basis)] if basis else []      # n rows, dim columns
        R, piv = rref([list(b) for b in basis])                    # pivot coordinates of the row space
        self.piv = piv
        sub = [[basis[k][c] for k in range(self.dim)] for c in piv]   # dim x dim, invertible
        self.inv = inverse(sub)
        del cols, R, n

    def coords(self, f, check=True):
        y = [f[c] for c in self.piv]
        x = [sum(a * b for a, b in zip(row, y)) for row in self.inv]
        if check:
            g = [sum(x[k] * self.basis[k][i] for k in range(self.dim)) for i in range(len(f))]
            if g != list(f):
                raise ValueError('vector not in the space')
        return x


def inverse(M):
    n = len(M)
    A = [list(map(Fraction, row)) + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        pv = A[c][c]
        A[c] = [x / pv for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                fct = A[r][c]
                A[r] = [x - fct * y for x, y in zip(A[r], A[c])]
    return [row[n:] for row in A]


def block(op, src, tgt):
    """Matrix (rows = tgt coordinates, columns = src basis) of op restricted src -> tgt."""
    cols = [tgt.coords(apply(op, b)) for b in src.basis]
    return [list(r) for r in zip(*cols)]


def build_spaces(ops, ids, w):
    n = len(ids)
    SW, IO = ops['swap'], ops['iota']
    wt = [Fraction(x) for x in w]
    # S+-: projections of point masses onto Swap = -1, iota = +-1
    Sb = {1: [], -1: []}
    for eps in (1, -1):
        seen = set()
        for x in range(n):
            orb = {x, SW[x], IO[x], SW[IO[x]]}
            key = min(orb)
            if key in seen:
                continue
            seen.add(key)
            f = [Fraction(0)] * n
            for g, chi in ((x, 1), (SW[x], -1), (IO[x], eps), (SW[IO[x]], -eps)):
                f[g] += chi
            if any(f):
                Sb[eps].append(f)
    # vertex differences: g = indicator of a proper vertex class; d_g(x) = g(v(x)) - g(v(Swap x))
    verts = sorted({(j, s) for (j, s, r) in ids})
    vpos = {v: k for k, v in enumerate(verts)}
    vx = [vpos[(j, s)] for (j, s, r) in ids]
    Eb = {1: [], -1: []}
    for k in range(len(verts)):
        d = [Fraction((vx[x] == k) - (vx[SW[x]] == k)) for x in range(n)]
        for eps in (1, -1):
            e = [d[x] + eps * d[IO[x]] for x in range(n)]
            if any(e):
                Eb[eps].append(e)
    out = {}
    for eps in (1, -1):
        S = Sb[eps]
        Er, _ = rref(Eb[eps])
        Mrows = [[sum(wt[x] * e[x] * s[x] for x in range(n)) for s in S] for e in Er]
        K = kernel(Mrows, len(S))
        Nb = [[sum(k[a] * S[a][x] for a in range(len(S))) for x in range(n)] for k in K]
        out[eps] = {'S': len(S), 'E': len(Er), 'N': Space(Nb)}
    return out


def diff_op(A, B, c=1):
    rows = []
    for ra, rb in zip(A, B):
        d = {}
        for y, m in ra:
            d[y] = d.get(y, 0) + c * m
        for y, m in rb:
            d[y] = d.get(y, 0) - c * m
        rows.append(sorted([y, m] for y, m in d.items() if m))
    return rows


def lin_comb(terms):
    rows = None
    for c, op in terms:
        if rows is None:
            rows = [dict() for _ in op]
        for d, row in zip(rows, op):
            for y, m in row:
                d[y] = d.get(y, 0) + c * m
    return [sorted([y, m] for y, m in d.items() if m) for d in rows]


def main():
    t0 = time.time()
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    outdir = Path(sys.argv[1])
    src = outdir / 'REBUILD.json'
    reb = json.loads(src.read_bytes())
    ops = reb['operators']['conductor15']
    ids = [tuple(x) for x in reb['ids']['conductor15']]
    w = reb['weights']['conductor15']
    sp = build_spaces(ops, ids, w)
    Np, Nm = sp[1]['N'], sp[-1]['N']
    res = {'source': str(src.name), 'dims': {'S': [sp[1]['S'], sp[-1]['S']], 'E': [sp[1]['E'], sp[-1]['E']],
                                             'N': [Np.dim, Nm.dim]}}
    print('spaces', json.dumps(res['dims'], sort_keys=True), flush=True)
    PHI = {p: diff_op(ops['TP%d' % p], ops['TPp%d' % p]) for p in (13, 19, 41, 47)}
    blocks = {p: (block(PHI[p], Np, Nm), block(PHI[p], Nm, Np)) for p in PHI}   # (N+ -> N-, N- -> N+)
    res['rank_phi'] = {str(p): [rank(blocks[p][0]), rank(blocks[p][1])] for p in PHI}
    print('ranks', json.dumps(res['rank_phi'], sort_keys=True), flush=True)

    def joint(primes):
        plus = [r for p in primes for r in blocks[p][0]]
        minus = [r for p in primes for r in blocks[p][1]]
        return [Np.dim - rank(plus), Nm.dim - rank(minus)]

    res['joint_kernels'] = {','.join(map(str, P)): joint(P) for P in
                            [(13,), (13, 19), (13, 19, 41), (13, 19, 47), (13, 19, 41, 47), (13, 41), (19, 41),
                             (13, 47), (19, 47)]}
    print('joint', json.dumps(res['joint_kernels'], sort_keys=True), flush=True)

    # Phi(47) on the joint kernel of 13 and 19 (2 + 1): its rank there (1 + 1) leaves (1, 0)
    Kp = kernel([r for p in (13, 19) for r in blocks[p][0]], Np.dim)
    Km = kernel([r for p in (13, 19) for r in blocks[p][1]], Nm.dim)
    def rank_on(blk, K, dim):
        return rank([[sum(row[a] * k[a] for a in range(dim)) for k in K] for row in blk])

    res['phi47_on_K1319'] = [rank_on(blocks[47][0], Kp, Np.dim), rank_on(blocks[47][1], Km, Nm.dim)]
    res['phi41_on_K1319'] = [rank_on(blocks[41][0], Kp, Np.dim), rank_on(blocks[41][1], Km, Nm.dim)]
    res['dim_K1319'] = [len(Kp), len(Km)]

    # label changes: all sign patterns of Delta = e13 Phi13 + 3 e19 Phi19 + 9 e Phi(41 or 47)
    res['delta_ranks'] = {}
    for third in (41, 47):
        for e in product((1, -1), repeat=3):
            Dp = [[e[0] * a + 3 * e[1] * b + 9 * e[2] * c for a, b, c in zip(r1, r2, r3)]
                  for r1, r2, r3 in zip(blocks[13][0], blocks[19][0], blocks[third][0])]
            Dm = [[e[0] * a + 3 * e[1] * b + 9 * e[2] * c for a, b, c in zip(r1, r2, r3)]
                  for r1, r2, r3 in zip(blocks[13][1], blocks[19][1], blocks[third][1])]
            res['delta_ranks']['%d:%+d%+d%+d' % (third, *e)] = [rank(Dp), rank(Dm)]
    print('delta', json.dumps(res['delta_ranks'], sort_keys=True), flush=True)

    # the line L = ker Delta_+ (Delta with 41) and the values of both rulings at 47 on it
    Dp = [[a + 3 * b + 9 * c for a, b, c in zip(r1, r2, r3)]
          for r1, r2, r3 in zip(blocks[13][0], blocks[19][0], blocks[41][0])]
    Lk = kernel(Dp, Np.dim)
    res['dim_L'] = len(Lk)
    v = [sum(Lk[0][a] * Np.basis[a][x] for a in range(Np.dim)) for x in range(len(ids))]
    vals = {}
    for name in ('TP13', 'TPp13', 'TP19', 'TPp19', 'TP41', 'TPp41', 'TP47', 'TPp47', 'B7', 'B11', 'T61', 'tau3',
                 'tau5'):
        g = apply(ops[name], v)
        k = next(x for x in range(len(v)) if v[x] != 0)
        lam = g[k] / v[k]
        vals[name] = str(lam) if all(g[x] == lam * v[x] for x in range(len(v))) else 'NOT_EIGEN'
    res['values_on_L'] = vals

    # broken controls at 47 (each must change a checked quantity)
    def controls():
        out = {}
        TP, TPp = ops['TP47'], ops['TPp47']
        cls0 = [x for x, (j, s, r) in enumerate(ids) if j == 0]
        # (a) wrong local label on the flags of class 0: their two rows exchanged
        TPa = [TPp[x] if x in cls0 else TP[x] for x in range(len(ids))]
        TPpa = [TP[x] if x in cls0 else TPp[x] for x in range(len(ids))]
        wt = [Fraction(x) for x in w]

        def balanced(op):
            d = [{y: m for y, m in row} for row in op]
            return all(wt[x] * m == wt[y] * d[y].get(x, 0) for x, row in enumerate(op) for y, m in row)

        def iota_conj(a, b):
            IO = ops['iota']
            return all(sorted([IO[y], m] for y, m in a[IO[x]]) == b[x] for x in range(len(ids)))

        out['wrong_label_class0'] = {'balance_TP': balanced(TPa), 'iota_conjugates': iota_conj(TPa, TPpa),
                                     'equal_to_rebuilt': TPa == TP}
        Pa = diff_op(TPa, TPpa)
        try:
            ba = (block(Pa, Np, Nm), block(Pa, Nm, Np))
            out['wrong_label_class0']['preserves_N'] = True
            out['wrong_label_class0']['rank'] = [rank(ba[0]), rank(ba[1])]
        except ValueError:
            out['wrong_label_class0']['preserves_N'] = False
        # (b) a missing contribution: one plane of class 0 dropped (first entry of the first row of class 0)
        x0 = cls0[0]
        row = [list(t) for t in TP[x0]]
        row[0][1] -= 1
        row = [t for t in row if t[1]]
        TPb = [row if x == x0 else TP[x] for x in range(len(ids))]
        out['missing_plane_class0'] = {'row_sums_p_plus_1': all(sum(m for _, m in r) == 48 for r in TPb),
                                       'balance_TP': balanced(TPb)}
        out['rebuilt_reference'] = {'balance_TP': balanced(TP), 'iota_conjugates': iota_conj(TP, TPp),
                                    'row_sums_p_plus_1': all(sum(m for _, m in r) == 48 for r in TP)}
        return out

    res['controls_47'] = controls()
    exp = {'dims_N': res['dims']['N'] == [39, 38], 'rank_phi47_36_36': res['rank_phi']['47'] == [36, 36],
           'joint_13_19_47_is_1_0': res['joint_kernels']['13,19,47'] == [1, 0],
           'joint_13_19_41_is_1_0': res['joint_kernels']['13,19,41'] == [1, 0],
           'joint_13_is_11_10': res['joint_kernels']['13'] == [11, 10],
           'joint_13_19_is_2_1': res['joint_kernels']['13,19'] == [2, 1],
           'delta_41_printed_38_38': res['delta_ranks']['41:+1+1+1'] == [38, 38],
           'L_line': res['dim_L'] == 1,
           'rulings_47_on_L_0_0': vals['TP47'] == '0' and vals['TPp47'] == '0',
           'controls_detected': (not res['controls_47']['wrong_label_class0']['balance_TP']
                                 or not res['controls_47']['wrong_label_class0']['iota_conjugates'])
           and not res['controls_47']['missing_plane_class0']['row_sums_p_plus_1']
           and all(res['controls_47']['rebuilt_reference'].values())}
    res['expected'] = exp
    res['all_expected'] = all(exp.values())
    (outdir / 'ALGEBRA47.json').write_text(json.dumps(res, indent=1, sort_keys=True) + '\n', encoding='ascii', newline='\n')
    print('expected values all hold:', res['all_expected'])
    sys.exit(0 if res['all_expected'] else 1)


if __name__ == '__main__':
    main()
