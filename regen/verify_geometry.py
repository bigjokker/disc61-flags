"""verify_geometry.py -- check the geometric layer of the article from the Gram matrices.  Standard library only;
it does not import rebuild.py, native.py or lat4.py.

Part CLASS (a small bounded enumeration): for every class of both levels, the five marks, the full group O(L)
(enumerated from short vectors), chirality, SO-orbits and weights; pairwise non-isometry of the representatives
(invariants, then an exhaustive isometry test for the few ties); the sums of 1/|O(L)| (44/3 and 11/6).
Part OPERATORS (no search): every local lattice of every operator is certified by its witness record
[i, key, j, C, marks] from OUTDIR/WITNESS_*.json: C is an integer matrix with C^T G_j C = m G_i for the right
multiplier m; the local lattice N is recovered from C alone; the program checks that N is the claimed kind of
lattice (ruling plane with label, Kneser neighbour, 61-sublattice, partial dual, overlattice or sublattice at 3),
that the records of one class give all such lattices exactly once, and recomputes the carried marks and the
orientation sign det C.  Swap records are checked against the 2-neighbour recomputed from the mark.  It then
assembles the operator matrices and compares them with the data files.  Writes OUTDIR/VERIFY_GEOMETRY.json.

usage: python -I -B verify_geometry.py OUTDIR [--data DATADIR]   (DATADIR defaults to ../data next to this folder)
"""
import json
import math
import sys
import time
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path


class CheckFailed(Exception):
    """Raised when a check fails (never skipped, also under python -O)."""


def require(cond, msg):
    if not cond:
        raise CheckFailed(msg)


# ------------------------------------------------------------------ exact arithmetic (independent small helpers)
def mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def tr(A):
    return [list(r) for r in zip(*A)]


def det(M):
    n = len(M)
    A = [[Fraction(x) for x in r] for r in M]
    d = Fraction(1)
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c]), None)
        if p is None:
            return 0
        if p != c:
            A[c], A[p] = A[p], A[c]
            d = -d
        d *= A[c][c]
        for r in range(c + 1, n):
            f = A[r][c] / A[c][c]
            A[r] = [a - f * b for a, b in zip(A[r], A[c])]
    return int(d)


def adj(M):
    """Adjugate of a 4x4 integer matrix (integer), so M adj(M) = det(M) I."""
    n = len(M)
    out = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            minor = [[M[r][c] for c in range(n) if c != j] for r in range(n) if r != i]
            out[j][i] = (-1) ** (i + j) * det(minor)
    return out


def rref_mod(rows, p):
    R = [[x % p for x in r] for r in rows]
    n = len(R[0]) if R else 0
    r = 0
    for c in range(n):
        q = next((i for i in range(r, len(R)) if R[i][c]), None)
        if q is None:
            continue
        R[r], R[q] = R[q], R[r]
        iv = pow(R[r][c], -1, p)
        R[r] = [x * iv % p for x in R[r]]
        for i in range(len(R)):
            if i != r and R[i][c]:
                f = R[i][c]
                R[i] = [(x - f * y) % p for x, y in zip(R[i], R[r])]
        r += 1
    return tuple(tuple(x) for x in R[:r])


def col_space_mod(M, p):
    """Row-echelon key of the column space of M mod p."""
    return rref_mod(tr(M), p)


def qform(G, x):
    return sum(x[a] * G[a][b] * x[b] for a in range(len(x)) for b in range(len(x)))


# ------------------------------------------------------------------ part CLASS
def short_vectors(G, bound):
    n = len(G)
    q = [[Fraction(G[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            q[j][i] = q[i][j]
            q[i][j] = q[i][j] / q[i][i]
        for k in range(i + 1, n):
            for l in range(k, n):
                q[k][l] -= q[k][i] * q[i][l]
    out = []
    x = [0] * n

    def rec(i, rem):
        c = -sum(q[i][j] * x[j] for j in range(i + 1, n))
        r = math.isqrt(int(rem / q[i][i])) + 2
        base = math.floor(c)
        for v in range(base - r, base + r + 2):
            t = q[i][i] * (v - c) ** 2
            if t > rem:
                continue
            x[i] = v
            if i == 0:
                if any(x):
                    out.append(tuple(x))
            else:
                rec(i - 1, rem - t)
        x[i] = 0

    rec(n - 1, Fraction(bound))
    return out


def isometries(A, G, first=False):
    """All X with X^T G X = A (columns = images of the basis of A), by images of the four basis vectors."""
    cand = {}
    vecs = short_vectors(G, max(A[i][i] for i in range(4)))
    for v in vecs:
        cand.setdefault(qform(G, v), []).append(v)
    Gv = {v: [sum(G[a][b] * v[b] for b in range(4)) for a in range(4)] for v in vecs}
    out = []

    def ip(u, v):
        return sum(a * b for a, b in zip(u, Gv[v]))

    def rec(k, chosen):
        if k == 4:
            out.append(tr([list(c) for c in chosen]))
            return first
        for v in cand.get(A[k][k], []):
            if all(ip(chosen[i], v) == A[i][k] for i in range(k)):
                if rec(k + 1, chosen + [v]):
                    return True
        return False

    rec(0, [])
    return out


def reduce_gram(G):
    """A crude exact reduction (pairwise size reduction and sorting), enough to keep the search small."""
    n = len(G)
    B = [[int(i == j) for j in range(n)] for i in range(n)]
    changed = True
    while changed:
        changed = False
        Gc = mul(mul(B, G), tr(B))
        for i in range(n):
            for j in range(n):
                if i != j and Gc[j][j] and 2 * abs(Gc[i][j]) > Gc[j][j]:
                    f = round(Fraction(Gc[i][j], Gc[j][j]))
                    B[i] = [a - f * b for a, b in zip(B[i], B[j])]
                    changed = True
                    Gc = mul(mul(B, G), tr(B))
        order = sorted(range(n), key=lambda i: Gc[i][i])
        if order != list(range(n)):
            B = [B[i] for i in order]
            changed = True
    return B, mul(mul(B, G), tr(B))


def class_data(G):
    pts = sorted(v for v in product(range(2), repeat=4) if any(v) and qform(G, v) % 4 == 0)
    require(len(pts) == 5, 'failed: len(pts) == 5')
    idx = {v: i for i, v in enumerate(pts)}
    B, R = reduce_gram(G)                     # rows of B = reduced basis in old coordinates
    Bt = tr(B)
    Bt_inv_num = adj(Bt)
    dB = det(Bt)
    auts = []
    for Y in isometries(R, R):
        X = [[Fraction(x, dB) for x in row] for row in mul(mul(Bt, Y), Bt_inv_num)]
        X = [[int(x) for x in row] for row in X]
        require(mul(mul(tr(X), G), X) == G, 'failed: mul(mul(tr(X), G), X) == G')
        auts.append(X)
    acts = [(tuple(idx[tuple(sum(X[r][c] * v[c] for c in range(4)) % 2 for r in range(4))] for v in pts), det(X))
            for X in auts]
    so = [p for p, d in acts if d == 1]
    imp = sorted(p for p, d in acts if d == -1)
    rep = [min(pp[a] for pp in so) for a in range(5)]
    size = [len({pp[a] for pp in so}) for a in range(5)]
    return {'pts': pts, 'idx': idx, 'rep': rep, 'size': size, 'chiral': not imp, 'tau': imp[0] if imp else None,
            'o': len(auts), 'so': len(so), 'R': R}


def theta(G, bound):
    c = Counter(qform(G, v) for v in short_vectors(G, bound))
    return tuple(c.get(m, 0) for m in range(2, bound + 1, 2))


def check_classes(grams, tag, report):
    cds = [class_data(g) for g in grams]
    inv = {}
    for j, (g, c) in enumerate(zip(grams, cds)):
        inv.setdefault((c['o'], theta(c['R'], 30)), []).append(j)
    ties = [v for v in inv.values() if len(v) > 1]
    noniso = True
    for grp in ties:
        for a in range(len(grp)):
            for b in range(a + 1, len(grp)):
                if isometries(cds[grp[a]]['R'], cds[grp[b]]['R'], first=True):
                    noniso = False
    report[tag + '.classes'] = len(grams)
    report[tag + '.invariant_ties'] = [list(t) for t in ties]
    report[tag + '.pairwise_non_isometric'] = noniso
    report[tag + '.sum_1_over_O'] = str(sum(Fraction(1, c['o']) for c in cds))
    return cds


def flags(cds):
    ids = [(j, s, r) for j, c in enumerate(cds) for s in ((1, -1) if c['chiral'] else (1,))
           for r in sorted(set(c['rep']))]

    def fid(j, s, a):
        if not cds[j]['chiral'] and s == -1:
            a, s = cds[j]['tau'][a], 1
        return (j, s, cds[j]['rep'][a])
    return ids, {x: k for k, x in enumerate(ids)}, fid


# ------------------------------------------------------------------ part OPERATORS (no search)
def lattice_from_C(C, m):
    """N = m C^-1 Z^4 as an integer basis matrix (columns) when it is integral; None otherwise."""
    A = adj(C)
    d = det(C)
    cols = [[Fraction(m * A[r][c], d) for c in range(4)] for r in range(4)]
    if any(x.denominator != 1 for row in cols for x in row):
        return None
    return [[int(x) for x in row] for row in cols]


def carried_marks(C, src, tgt):
    return [tgt['idx'][tuple(sum(C[r][c] * v[c] for c in range(4)) % 2 for r in range(4))] for v in src['pts']]


def plane_label(G, W, p, root_det, s):
    E = [list(w) for w in W]
    M = [[sum(G[a][b] * e[b] for b in range(4)) % p for a in range(4)] for e in E]
    # f_j with M f_j = delta_j: search the 2 x 4 system by elimination
    sol = []
    for j in range(2):
        aug = [M[0] + [int(j == 0)], M[1] + [int(j == 1)]]
        R = list(rref_mod(aug, p))
        f = [0, 0, 0, 0]
        for row in R:
            c = next(k for k in range(5) if row[k])
            require(c < 4, 'failed: c < 4')
            f[c] = row[4]
        sol.append(f)
    require(all(sum(M[i][a] * sol[j][a] for a in range(4)) % p == int(i == j) for i in range(2) for j in range(2)), 'failed: all(sum(M[i][a] * sol[j][a] for a in range(4)) % p == int(i == j) for i in range(2) for j ')
    d = det(E + sol) * root_det * s % p
    require(d in (1, p - 1), 'failed: d in (1, p - 1)')
    return 1 if d == 1 else -1


def radical_mod(G, p):
    """Echelon key of the radical {v : G v = 0 mod p}, by elimination (kernel of G mod p)."""
    R = [list(r) for r in rref_mod(G, p)]
    piv = [next(c for c in range(4) if row[c]) for row in R]
    basis = []
    for fc in [c for c in range(4) if c not in piv]:
        v = [0, 0, 0, 0]
        v[fc] = 1
        for row, c in zip(R, piv):
            v[c] = (-row[fc]) % p
        require(all(sum(G[a][b] * v[b] for b in range(4)) % p == 0 for a in range(4)), 'failed: all(sum(G[a][b] * v[b] for b in range(4)) % p == 0 for a in range(4))')
        basis.append(v)
    return rref_mod(basis, p) if basis else ()


def in_span(key, v, p):
    return len(rref_mod([list(r) for r in key] + [list(v)], p)) == len(key)


# multiplier m of C^T G_j C = m G_i, the scalar c with N = c C^-1 Z^4, and |det C|, per kind
KIND = {'ruling': lambda p: (p, p, p * p), 'kneser': lambda p: (p * p, p, p ** 4), 'ram61': lambda p: (61, 61, 61 ** 2),
        'dual': lambda p: (p, p, p * p), 'over3': lambda p: (1, 3, 3), 'sub3': lambda p: (3, 3, 27)}


def check_family(kind, recs, gs, gt, cs, ct, p=None, root_det=None, s=None):
    """Certify every record of one operator family (no search); return {i: (list of (j, sign, marks, key),
    number of distinct local lattices)}."""
    by = {}
    for i, key, j, C, marks in recs:
        by.setdefault(i, []).append((key, j, C, marks))
    mult, cN, idx = KIND[kind](p)
    out = {}
    for i in range(len(gs)):
        G = gs[i]
        res, keys = [], set()
        rad = radical_mod(G, p if kind not in ('ram61', 'over3', 'sub3') else (61 if kind == 'ram61' else 3)) \
            if kind in ('ram61', 'dual', 'over3', 'sub3') else None
        for key, j, C, marks in by.get(i, []):
            require(mul(mul(tr(C), gt[j]), C) == [[mult * x for x in row] for row in G], (kind, i, 'similitude'))
            dC = det(C)
            require(abs(dC) == idx, (kind, i, 'index'))
            N = lattice_from_C(C, cN)                     # columns: a basis of N = cN C^-1 Z^4 in L_i coordinates
            if kind != 'kneser':                          # a Kneser neighbour is not inside L (checked below)
                require(N is not None, (kind, i, 'N not inside L'))
            if kind == 'ruling':
                Wk = col_space_mod(N, p)                  # N / pL = W, a plane
                require(len(Wk) == 2, 'failed: len(Wk) == 2')
                require(all(sum(a[x] * G[x][y] * b[y] for x in range(4) for y in range(4)) % p == 0 for a in Wk for b in Wk), (kind, i, 'W not isotropic'))
                require(plane_label(G, Wk, p, root_det, s) == key, (kind, i, 'label'))
                keys.add(Wk)
            elif kind == 'kneser':
                Ck = rref_mod(C, p)                       # L cap N = ker(C mod p); its annihilator, a line
                require(len(Ck) == 1, (kind, i, 'L cap N not of index p'))
                keys.add(Ck)
            elif kind == 'ram61':
                Wk = col_space_mod(N, 61)                 # N / 61L: a plane containing the radical line
                require(len(Wk) == 2 and len(rad) == 1 and in_span(Wk, rad[0], 61), 'failed: len(Wk) == 2 and len(rad) == 1 and in_span(Wk, rad[0], 61)')
                require(all(sum(a[x] * G[x][y] * b[y] for x in range(4) for y in range(4)) % 61 == 0 for a in Wk for b in Wk), (kind, i, 'not isotropic mod 61'))
                keys.add(Wk)
            elif kind == 'dual':
                require(col_space_mod(N, p) == rad, (kind, i, 'N/pL is not the radical'))
                keys.add(rad)
            elif kind == 'over3':
                Xk = col_space_mod(N, 3)                  # 3L' / 3M: the line x, inside the radical mod 3
                require(len(Xk) == 1 and in_span(rad, Xk[0], 3), 'failed: len(Xk) == 1 and in_span(rad, Xk[0], 3)')
                keys.add(Xk)
            elif kind == 'sub3':
                Kk = col_space_mod(N, 3)                  # K / 3M: radical + <u>, three-dimensional
                require(len(Kk) == 3 and all(in_span(Kk, r, 3) for r in rad), 'failed: len(Kk) == 3 and all(in_span(Kk, r, 3) for r in rad)')
                keys.add(Kk)
            require(carried_marks(C, cs[i], ct[j]) == marks, (kind, i, 'marks'))
            res.append((j, 1 if dC > 0 else -1, marks, key))
        out[i] = (res, len(keys))
    return out


def two_neighbour(G, v):
    c = [sum(G[a][b] * v[b] for b in range(4)) % 2 for a in range(4)]
    k = next(a for a in range(4) if c[a])
    vv = list(v)
    vv[k] += 2 * ((qform(G, v) // 4) % 2)
    gens = [[4 * int(a == k) for a in range(4)]]
    gens += [[2 * int(a == m) - (2 * c[m] if a == k else 0) for a in range(4)] for m in range(4) if m != k]
    gens.append(vv)
    return gens, k


def hnf_key(rows):
    """Canonical key of the Z-span of integer rows: the reduced echelon form over Q of the lattice is not enough,
    so use the Hermite normal form computed by a simple gcd elimination."""
    A = [list(r) for r in rows]
    m, n, r = len(A), len(A[0]), 0
    for c in range(n):
        while True:
            nz = [i for i in range(r, m) if A[i][c]]
            if not nz:
                break
            pv = min(nz, key=lambda i: abs(A[i][c]))
            A[r], A[pv] = A[pv], A[r]
            done = True
            for i in range(r + 1, m):
                if A[i][c]:
                    q = A[i][c] // A[r][c]
                    A[i] = [a - q * b for a, b in zip(A[i], A[r])]
                    done = done and not A[i][c]
            if done:
                break
        if r < m and A[r][c]:
            if A[r][c] < 0:
                A[r] = [-a for a in A[r]]
            for i in range(r):
                q = A[i][c] // A[r][c]
                A[i] = [a - q * b for a, b in zip(A[i], A[r])]
            r += 1
    return tuple(tuple(x) for x in A[:r])


def check_swap(recs, gs, cs, ids, pos, fid):
    """Swap witnesses [i, 0, j, T, H, a2]: H spans the 2-neighbour along the mark (recomputed), T^T G_j T = H G H^T/4,
    and the back vector 2 e_k is carried to mark a2."""
    by = {}
    for i, _, j, T, H, a2 in recs:
        by.setdefault(i, []).append((j, T, H, a2))
    img = {}
    for i, G in enumerate(gs):
        rows = by[i]
        require(len(rows) == 5, 'failed: len(rows) == 5')
        for a, v in enumerate(cs[i]['pts']):
            j, T, H, a2 = rows[a]
            gens, k = two_neighbour(G, v)
            require(hnf_key(gens) == hnf_key(H), ('swap', i, a, 'not the 2-neighbour'))
            A = mul(mul(H, G), tr(H))
            require(all(x % 4 == 0 for row in A for x in row), 'failed: all(x % 4 == 0 for row in A for x in row)')
            require(mul(mul(tr(T), gs[j]), T) == [[x // 4 for x in row] for row in A], ('swap', i, a, 'isometry'))
            dH = det(H)
            AH = adj(H)
            Hinv_row_k = [Fraction(4 * AH[k][b], dH) for b in range(4)]       # 4 e_k H^-1 = row k of 4 H^-1
            require(all(x.denominator == 1 for x in Hinv_row_k), 'failed: all(x.denominator == 1 for x in Hinv_row_k)')
            w = [sum(T[r][b] * int(Hinv_row_k[b]) for b in range(4)) for r in range(4)]
            require(cs[j]['idx'][tuple(x % 2 for x in w)] == a2, ('swap', i, a, 'back mark'))
            img[(i, a)] = (j, 1 if det(T) > 0 else -1, a2)
    return [pos[fid(img[(i, r)][0], s * img[(i, r)][1], img[(i, r)][2])] for (i, s, r) in ids]


def assemble(src_ids, src_cds, tgt_pos, tgt_fid, fam, which=None):
    rows = []
    for (i, s, r) in src_ids:
        cnt = Counter()
        for j, sg, marks, key in fam[i][0]:
            if which is not None and s * key != which:
                continue
            cnt[tgt_pos[tgt_fid(j, s * sg, marks[r])]] += 1
        rows.append(sorted([y, m] for y, m in cnt.items()))
    return rows


def main():
    if len(sys.argv) < 2 or sys.argv[1].startswith('--'):
        raise SystemExit(__doc__)
    wdir = Path(sys.argv[1])
    ddir = Path(sys.argv[sys.argv.index('--data') + 1]) if '--data' in sys.argv else \
        Path(__file__).resolve().parent.parent / 'data'
    report = {}
    t0 = time.time()

    def tick(msg):
        print('done', msg, flush=True)
    g15 = json.loads((ddir / 'ENDPOINTS.json').read_bytes())['grams']
    g5 = json.loads((ddir / 'FLAGS5.json').read_bytes())['grams']
    c15 = check_classes(g15, 'conductor15', report)
    c5 = check_classes(g5, 'conductor5', report)
    tick('classes')
    ids15, pos15, fid15 = flags(c15)
    ids5, pos5, fid5 = flags(c5)
    w15 = [str(Fraction(c15[j]['size'][r], c15[j]['so'])) for (j, s, r) in ids15]
    w5 = [str(Fraction(c5[j]['size'][r], c5[j]['so'])) for (j, s, r) in ids5]

    def W(name):
        return json.loads((wdir / ('WITNESS_%s.json' % name)).read_bytes())

    sw15 = check_swap(W('conductor15_swap'), g15, c15, ids15, pos15, fid15)
    sw5 = check_swap(W('conductor5_swap'), g5, c5, ids5, pos5, fid5)
    io15 = [pos15[fid15(i, -s, r)] for (i, s, r) in ids15]
    io5 = [pos5[fid5(i, -s, r)] for (i, s, r) in ids5]
    tick('swap')
    SQ = {3: 1, 13: 3, 19: 2, 41: 15, 47: 22}
    expect = {'ruling': lambda p: 2 * (p + 1), 'ram61': lambda p: 62, 'dual': lambda p: 1,
              'over3': lambda p: 2, 'sub3': lambda p: 2}
    mats = {}
    for lev, gs, cs, ids, pos, fid, rd, primes, duals, kn in (
            ('conductor15', g15, c15, ids15, pos15, fid15, 15, (13, 19, 41, 47), (3, 5), (7, 11)),
            ('conductor5', g5, c5, ids5, pos5, fid5, 5, (3, 13, 19, 41, 47), (5,), (3, 7, 11))):
        for p in primes:
            fam = check_family('ruling', W('%s_R%d' % (lev, p)), gs, gs, cs, cs, p, rd, SQ[p])
            report['%s.R%d.all_planes_once' % (lev, p)] = all(
                len(v[0]) == expect['ruling'](p) and v[1] == expect['ruling'](p) for v in fam.values())
            mats['%s.TP%d' % (lev, p)] = assemble(ids, cs, pos, fid, fam, -1)
            mats['%s.TPp%d' % (lev, p)] = assemble(ids, cs, pos, fid, fam, 1)
            tick('%s rulings %d' % (lev, p))
        for l in duals:
            fam = check_family('dual', W('%s_tau%d' % (lev, l)), gs, gs, cs, cs, l)
            report['%s.tau%d.one_each' % (lev, l)] = all(len(v[0]) == 1 for v in fam.values())
            mats['%s.tau%d' % (lev, l)] = assemble(ids, cs, pos, fid, fam)
        fam = check_family('ram61', W('%s_T61' % lev), gs, gs, cs, cs, 61)
        report['%s.T61.all_62_once' % lev] = all(len(v[0]) == 62 and v[1] == 62 for v in fam.values())
        mats['%s.T61' % lev] = assemble(ids, cs, pos, fid, fam)
        tick('%s T61' % lev)
        for p in kn:
            fam = check_family('kneser', W('%s_B%d' % (lev, p)), gs, gs, cs, cs, p)
            n_expect = (p + 1) ** 2 if p == 3 else p * p + 1
            report['%s.B%d.distinct_neighbours' % (lev, p)] = all(len(v[0]) == n_expect and v[1] == n_expect
                                                                   for v in fam.values())
            mats['%s.B%d' % (lev, p)] = assemble(ids, cs, pos, fid, fam)
            tick('%s B%d' % (lev, p))
    for name, kind in (('alpha', 'over3'), ('beta', 'sub3')):
        fam = check_family(kind, W('maps_' + name), g15, g5, c15, c5)
        report['maps.%s.two_distinct' % name] = all(len(v[0]) == 2 and v[1] == 2 for v in fam.values())
        mats['maps.' + name] = assemble(ids15, c15, pos5, fid5, fam)

    # comparison with the archived matrices
    def load(n):
        return json.loads((ddir / n).read_bytes())
    o13, o19, o41, i47, o5, mp = (load('OPS13.json'), load('OPS19.json'), load('OPS41_LIGHT.json'),
                                  load('INDEPENDENT47.json'), load('OPS5.json'), load('MAPS_R179.json'))
    cmp = {
        'ids15': [list(x) for x in ids15] == o13['ids'], 'ids5': [list(x) for x in ids5] == o5['ids'],
        'weights15': w15 == o13['weights'], 'weights5': w5 == o5['weights'],
        'TP13': mats['conductor15.TP13'] == o13['TP'], 'TPp13': mats['conductor15.TPp13'] == o13['TPprime'],
        'TP19': mats['conductor15.TP19'] == o19['TQ'], 'TPp19': mats['conductor15.TPp19'] == o19['TQprime'],
        'TP41': mats['conductor15.TP41'] == o41['TQ'], 'TPp41': mats['conductor15.TPp41'] == o41['TQprime'],
        'TP47': mats['conductor15.TP47'] == i47['TQ'], 'TPp47': mats['conductor15.TPp47'] == i47['TQprime'],
        'B7': mats['conductor15.B7'] == o13['B7'], 'B11': mats['conductor15.B11'] == o13['B11'],
        'T61': mats['conductor15.T61'] == o13['T61'],
        'tau3': mats['conductor15.tau3'] == [[[y, 1]] for y in mp['tau3']],
        'tau5': mats['conductor15.tau5'] == [[[y, 1]] for y in mp['tau5']],
        'alpha': mats['maps.alpha'] == mp['A'], 'beta': mats['maps.beta'] == mp['B'],
    }
    f177, f5 = load('FLAGS177.json'), load('FLAGS5.json')
    cmp.update({'swap15': sw15 == f177['swap'], 'iota15': io15 == f177['iota'], 'ids15_FLAGS177': [list(x) for x in ids15] == f177['ids'],
                'swap5': sw5 == f5['swap'], 'iota5': io5 == f5['iota'], 'ids5_FLAGS5': [list(x) for x in ids5] == f5['ids']})
    for k in ('B3', 'B7', 'B11', 'T61', 'tau5', 'TP3', 'TPp3', 'TP13', 'TPp13', 'TP19', 'TPp19'):
        cmp['c5.' + k] = mats['conductor5.' + k] == o5['ops'][k]
    report['comparisons'] = cmp
    report['all_geometry_checks'] = all(v for k, v in report.items() if isinstance(v, bool))
    report['all_comparisons_equal'] = all(cmp.values())
    (wdir / 'VERIFY_GEOMETRY.json').write_text(json.dumps(report, indent=1, sort_keys=True) + '\n', encoding='ascii', newline='\n')
    print('geometry checks all true:', report['all_geometry_checks'])
    print('comparisons with the data files: %d of %d equal' % (sum(cmp.values()), len(cmp)))
    sys.exit(0 if report['all_geometry_checks'] and report['all_comparisons_equal'] else 1)


if __name__ == '__main__':
    main()
