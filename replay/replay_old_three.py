"""Replay of the old-level maps at 3 (Section 6), from the verifier of the first construction, with only its input
and output paths changed to the package's data/ folder and an output argument.

Reads data/MAPS_R179.json, data/OPS5.json, data/OPS13.json and data/OPS19.json.
Checks, all exact (integers and Fractions):
  R1  A, B row sums 2; tau3 A = B and tau3 B = A (beta = alpha after the partial dual at 3).
  R2  X15 A = A X5 and X15 B = B X5 for B7, B11, T61, T_P and T_P' at 13 and 19, B13, Swap, iota, tau5.
  R3  adjoints (weights 1/|Stab|): A*A = B*B = 16 + B3, A*B = B*A = 4 (T_P3 + T_P3').
  R4  each doubled system, each orientation: alpha f, beta f are endpoint-odd, new (orthogonal to the vertex
      differences), of the stated orientation, in the J-eigenspace, independent; tau3 = +1 on alpha f + beta f and -1
      on alpha f - beta f; tau5 scalar; Phi_p^2 (p = 13, 19) acts on both copies by the level-5 scalar.
  R6  weights: Swap, iota, tau3, tau5 preserve them; B7, B11, T61, each ruling at 13 and 19 and B13 are balanced.
  R5  controls: the 30a line (new, even, J-eigen, killed by A* and B*, tau3 = tau5 = -1, both rulings 2 at 13);
      the 15a old line (killed by A* and B*, tau3 = tau5 = +1); the kernel vector (1, -1): A 1 = B 1 = 2.
Usage: python -I -B replay/replay_old_three.py OUT.json
"""
import hashlib
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
W7 = Path(__file__).resolve().parents[1]
FILES = {'MAPS': 'data/MAPS_R179.json', 'OPS5': 'data/OPS5.json',
         'OPS13': 'data/OPS13.json', 'OPS19': 'data/OPS19.json'}


def load(rel):
    return json.loads((W7 / rel).read_bytes())


def sp(rows):
    return [{int(b): int(m) for b, m in r} for r in rows]


def perm(lst):
    return [{int(t): 1} for t in lst]


def mv(M, v):
    return [sum(m * v[b] for b, m in r.items()) for r in M]


def mm(X, Y):
    out = []
    for r in X:
        acc = {}
        for b, m in r.items():
            for c, k in Y[b].items():
                acc[c] = acc.get(c, 0) + m * k
        out.append({c: x for c, x in acc.items() if x})
    return out


def eq(X, Y):
    return all({k: v for k, v in a.items() if v} == {k: v for k, v in b.items() if v} for a, b in zip(X, Y))


def add(X, Y, s=1):
    out = []
    for a, b in zip(X, Y):
        r = dict(a)
        for k, v in b.items():
            r[k] = r.get(k, 0) + s * v
        out.append({k: v for k, v in r.items() if v})
    return out


def scal(c, X):
    return [{k: c * v for k, v in r.items()} for r in X]


def ident(n, c=1):
    return [{a: c} for a in range(n)]


def adjoint(M, w_src, w_tgt):
    """M: rows indexed by source flags (len w_src), columns by target flags; adjoint = W_tgt^-1 M^T W_src."""
    out = [dict() for _ in w_tgt]
    for a, r in enumerate(M):
        for b, m in r.items():
            out[b][a] = out[b].get(a, 0) + Fraction(m) * w_src[a] / w_tgt[b]
    return out


def is_scalar(M, v):
    k = next(a for a in range(len(v)) if v[a])
    Mv = mv(M, v)
    c = Fraction(Mv[k]) / v[k]
    return c if all(Mv[a] == c * v[a] for a in range(len(v))) else None


def proportional(u, v):
    k = next(a for a in range(len(v)) if v[a])
    c = Fraction(u[k]) / v[k]
    return all(u[a] == c * v[a] for a in range(len(v)))


def main():
    t0 = time.time()
    mp, o5, o13, o19 = (load(FILES[k]) for k in ('MAPS', 'OPS5', 'OPS13', 'OPS19'))
    n15, n5 = len(mp['ids15']), len(mp['ids5'])
    if not (mp['ids15'] == o13['ids'] and mp['ids5'] == o5['ids']):
        raise RuntimeError('class coordinates of the maps differ from the operator files')
    w15 = [Fraction(x) for x in mp['weights15']]
    w5 = [Fraction(x) for x in mp['weights5']]
    A, B = sp(mp['A']), sp(mp['B'])
    P3, P5 = perm(mp['tau3']), perm(mp['tau5'])
    X15 = {'B7': sp(o13['B7']), 'B11': sp(o13['B11']), 'T61': sp(o13['T61']), 'TP13': sp(o13['TP']),
           'TPp13': sp(o13['TPprime']), 'B13': sp(o13['B13']), 'TP19': sp(o19['TQ']), 'TPp19': sp(o19['TQprime']),
           'Swap': perm(o13['swap']), 'iota': perm(o13['iota']), 'tau5': P5}
    X5 = {k: sp(v) for k, v in o5['ops'].items()}
    X5['Swap'], X5['iota'] = perm(o5['swap']), perm(o5['iota'])
    C = {}
    C['R1_row_sums_2'] = all(sum(r.values()) == 2 for r in A) and all(sum(r.values()) == 2 for r in B)
    C['R1_tau3_A_eq_B'] = eq(mm(P3, A), B) and eq(mm(P3, B), A)
    for k in ('B7', 'B11', 'T61', 'TP13', 'TPp13', 'B13', 'TP19', 'TPp19', 'Swap', 'iota', 'tau5'):
        C['R2_' + k] = eq(mm(X15[k], A), mm(A, X5[k])) and eq(mm(X15[k], B), mm(B, X5[k]))
    As, Bs = adjoint(A, w15, w5), adjoint(B, w15, w5)
    R3 = add(X5['TP3'], X5['TPp3'])
    C['R3_AsA'] = eq(mm(As, A), add(ident(n5, 16), X5['B3']))
    C['R3_BsB'] = eq(mm(Bs, B), add(ident(n5, 16), X5['B3']))
    C['R3_AsB'] = eq(mm(As, B), scal(4, R3)) and eq(mm(Bs, A), scal(4, R3))

    # vertex differences (old): (D phi)(flag) = phi(vertex) - phi(vertex of the swapped flag)
    ids = [tuple(x) for x in o13['ids']]
    verts = sorted({(j, s) for j, s, r in ids})
    vp = {k: a for a, k in enumerate(verts)}

    def orth_old(v):
        """D^T W v = 0: weighted orthogonality to every vertex difference."""
        acc = [Fraction(0)] * len(verts)
        for a, (j, s, r) in enumerate(ids):
            if v[a]:
                acc[vp[(j, s)]] += w15[a] * v[a]
                acc[vp[ids[o13['swap'][a]][:2]]] -= w15[a] * v[a]
        return all(x == 0 for x in acc)

    def J(X):
        return add(add(X['B7'], scal(83, X['B11'])), scal(83 ** 2, X['T61']))

    J15 = J(X15)
    Phi = {p: add(X15['TP%d' % p], X15['TPp%d' % p], -1) for p in (13, 19)}
    Phi2 = {p: mm(Phi[p], Phi[p]) for p in (13, 19)}
    for s_ in mp['systems']:
        t = s_['triple']
        jt = t[0] + 83 * t[1] + 83 ** 2 * t[2]
        val = s_['values']
        ok = True
        for e, sign in (('even', 1), ('odd', -1)):
            f = s_[e]['f5']
            Af, Bf = mv(A, f), mv(B, f)
            plus = [x + y for x, y in zip(Af, Bf)]
            minus = [x - y for x, y in zip(Af, Bf)]
            ok &= proportional(Af, s_[e]['alpha_f']) and proportional(Bf, s_[e]['beta_f'])
            ok &= not proportional(Af, Bf)
            for v in (Af, Bf):
                ok &= is_scalar(X15['Swap'], v) == -1 and is_scalar(X15['iota'], v) == sign
                ok &= is_scalar(J15, v) == jt and orth_old(v)
            ok &= is_scalar(P3, plus) == 1 and is_scalar(P3, minus) == -1
            ok &= is_scalar(P5, plus) == val['tau5_level5'] and is_scalar(P5, minus) == val['tau5_level5']
            for p in (13, 19):
                c = val['Phi%d_sq_level5' % p]
                ok &= is_scalar(Phi2[p], plus) == c and is_scalar(Phi2[p], minus) == c
        C['R4_system_%d_%d_%d' % tuple(t)] = ok
    v30 = mp['controls']['line30a']
    j30 = 2 + 83 * (-22) + 83 ** 2 * (-10)
    C['R5_line30a'] = (is_scalar(J15, v30) == j30 and is_scalar(X15['iota'], v30) == 1 and
                       is_scalar(X15['Swap'], v30) == -1 and orth_old(v30) and all(x == 0 for x in mv(As, v30)) and
                       all(x == 0 for x in mv(Bs, v30)) and is_scalar(P3, v30) == -1 and is_scalar(P5, v30) == -1 and
                       is_scalar(X15['TP13'], v30) == 2 and is_scalar(X15['TPp13'], v30) == 2)
    v15 = mp['controls']['old15a']
    j15 = -14 + 83 * (-6) + 83 ** 2 * (-2)
    C['R5_old15a'] = (is_scalar(J15, v15) == j15 and is_scalar(X15['iota'], v15) == 1 and
                      is_scalar(X15['Swap'], v15) == -1 and all(x == 0 for x in mv(As, v15)) and
                      all(x == 0 for x in mv(Bs, v15)) and is_scalar(P3, v15) == 1 and is_scalar(P5, v15) == 1)
    perms15 = {'Swap': o13['swap'], 'iota': o13['iota'], 'tau3': mp['tau3'], 'tau5': mp['tau5']}
    C['R6_permutations_preserve_weights'] = all(w15[int(lst[a])] == w15[a] for lst in perms15.values()
                                                for a in range(n15))

    def balanced(M, w):
        return all(w[a] * m == w[b] * M[b].get(a, 0) for a, r in enumerate(M) for b, m in r.items())
    C['R6_balance_level15'] = all(balanced(X15[k], w15) for k in ('B7', 'B11', 'T61', 'TP13', 'TPp13', 'TP19',
                                                                    'TPp19', 'B13'))
    one = [1] * n5
    C['R5_kernel_constants'] = mv(A, one) == [2] * n15 and mv(B, one) == [2] * n15
    try:
        import ctypes
        cw = int(ctypes.windll.kernel32.GetConsoleWindow())
    except Exception:
        cw = 'unavailable'
    res = {'inputs_sha256': {v: hashlib.sha256((W7 / v).read_bytes()).hexdigest() for v in FILES.values()},
           'checks': C, 'all_hold': all(C.values()), 'console_window': cw, 'seconds': round(time.time() - t0, 2)}
    out = Path(sys.argv[1])
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1) + '\n', encoding='ascii')
    print(json.dumps(res, indent=1))
    sys.exit(0 if res['all_hold'] else 1)


if __name__ == '__main__':
    main()
