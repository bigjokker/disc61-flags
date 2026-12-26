"""Replay of the finite intertwiner theorem (Theorem A) on the 320 flags.

An independent implementation written from the definitions. Standard library only, exact rational arithmetic.
Inputs (read only): data/OPS13.json, OPS19.json, OPS41_LIGHT.json and data/PLACE3.json, PLACE5.json, PLACE13.json,
PLACE47.json. The new quotient N is rebuilt from its definition: endpoint-odd (swap-odd) functions in the
+-1 eigenspaces of iota, weighted-orthogonal to the functions pulled back from the vertices.

usage: python -I -B replay/replay_intertwiner.py OUT.json [--control none|wrong-weight|basis-change]
"""
import json, sys, time, ctypes, argparse
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from qlib import nullspace

ap = argparse.ArgumentParser()
ap.add_argument('out', type=Path)
ap.add_argument('--control', default='none', choices=['none', 'wrong-weight', 'basis-change'])
args = ap.parse_args()
t0 = time.time()
nat = ast = Path(__file__).resolve().parents[1] / 'data'
d13 = json.loads((nat / 'OPS13.json').read_bytes())
d19 = json.loads((nat / 'OPS19.json').read_bytes())
d41 = json.loads((nat / 'OPS41_LIGHT.json').read_bytes())
n = len(d13['ids'])
ids = [tuple(v) for v in d13['ids']]
sw, io = d13['swap'], d13['iota']
w = [F(x) for x in d13['weights']]
res = {'control': args.control, 'checks': {}}
ok = res['checks']


def record(name, cond, detail=None):
    ok[name] = {'pass': bool(cond)}
    if detail is not None:
        ok[name]['detail'] = detail


def sparse(rows):
    """list of dict rows: M[i] = {j: v} meaning (M f)(i) = sum_j v f(j)."""
    return [{j: v for j, v in row} for row in rows]


def local(p, key):
    return sparse(json.loads((ast / f'PLACE{p}.json').read_bytes())['operators'][key])


ops = {'B7': sparse(d13['B7']), 'B11': sparse(d13['B11']), 'T61': sparse(d13['T61']),
       'tau3': local(3, '0'), 'tau5': local(5, '0')}
pairs = {13: (sparse(d13['TP']), sparse(d13['TPprime'])), 19: (sparse(d19['TQ']), sparse(d19['TQprime'])),
         41: (sparse(d41['TQ']), sparse(d41['TQprime'])), 47: (local(47, '-1'), local(47, '1'))}
record('PLACE13_equals_LFable_TP_TPprime', (local(13, '-1'), local(13, '1')) == pairs[13])
if args.control == 'wrong-weight':
    w[5] = w[5] * 2


def apply(M, f):
    return [sum(v * f[j] for j, v in row.items()) for row in M]


def perm_apply(p, f):
    return [f[p[i]] for i in range(n)]


def add(M, N_, s=1):
    out = []
    for r1, r2 in zip(M, N_):
        r = dict(r1)
        for j, v in r2.items():
            r[j] = r.get(j, 0) + s * v
        out.append({j: v for j, v in r.items() if v})
    return out


def dense(M):
    return [[M[i].get(j, 0) for j in range(n)] for i in range(n)]


def is_selfadjoint(M):
    # w_i M_ij = M_ji w_j
    return all(w[i] * v == w[j] * M[j].get(i, 0) for i in range(n) for j, v in M[i].items()) and \
        all(w[j] * v == w[i] * M[i].get(j, 0) for j in range(n) for i, v in M[j].items())


def spmul(M, N_):
    out = []
    for row in M:
        acc = {}
        for k, v in row.items():
            for j, u in N_[k].items():
                acc[j] = acc.get(j, 0) + v * u
        out.append({j: x for j, x in acc.items() if x})
    return out


def commutes(M, N_):
    return spmul(M, N_) == spmul(N_, M)


plus = dict(ops)
anti = {}
for p, (u, v) in pairs.items():
    plus[f'R{p}'] = add(u, v)
    anti[p] = add(u, v, -1)
# basic structure: swap and iota are involutions; operators commute with swap, are w-self-adjoint, (anti)commute with iota
record('swap_iota_involutions', all(sw[sw[i]] == i and io[io[i]] == i for i in range(n)))
iota_ok = True
for name, M in list(plus.items()) + [(f'Phi{p}', A) for p, A in anti.items()]:
    sgn = 1 if name in plus else -1
    for i in range(n):
        # (iota M iota)(i, j) = M(iota i, iota j)
        if {io[j]: v for j, v in M[io[i]].items()} != {j: sgn * v for j, v in M[i].items()}:
            iota_ok = False
record('plus_ops_commute_with_iota_anti_ops_anticommute', iota_ok)
swap_ok = all({sw[j]: v for j, v in M[sw[i]].items()} == M[i] for M in list(plus.values()) + list(anti.values())
              for i in range(n))
record('all_ops_commute_with_swap', swap_ok)
record('all_ops_weighted_selfadjoint', all(is_selfadjoint(M) for M in list(plus.values()) + list(anti.values())))
record('row_sums_p_plus_1_for_each_ruling', all(sum(r.values()) == p + 1 for p, (u, v) in pairs.items()
                                                    for M in (u, v) for r in M))
allm = list(plus.items()) + [(f'Phi{p}', A) for p, A in anti.items()]
comm_ok = all(commutes(allm[i][1], allm[j][1]) for i in range(len(allm)) for j in range(i + 1, len(allm)))
record('all_ops_commute_pairwise', comm_ok)

# ---- N = endpoint-odd, iota = +-1, w-orthogonal to vertex pullbacks ----
vertices = sorted({(j, s) for (j, s, r) in ids})
vp = {x: k for k, x in enumerate(vertices)}


def vertex_pullback(k):
    f = [F(0)] * n
    for i, (j, s, r) in enumerate(ids):
        f[i] += 1 if vp[(j, s)] == k else 0
        f[i] -= 1 if vp[ids[sw[i]][:2]] == k else 0
    return f


basis = {}
for sign in (1, -1):
    # spanning set of {f : swap f = -f, iota f = sign f}: (1 + sign iota)(1 - swap) e_i
    span = []
    seen = set()
    for i in range(n):
        f = [F(0)] * n
        for (x, c) in ((i, 1), (sw[i], -1)):
            f[x] += c
            f[io[x]] += sign * c
        key = tuple(f)
        if any(f) and key not in seen and tuple(-x for x in f) not in seen:
            seen.add(key)
            span.append(f)
    # reduce to a basis
    from qlib import lattice_basis
    Vb = [r for r in lattice_basis(span)]
    olds = []
    for k in range(len(vertices)):
        g = vertex_pullback(k)
        g = [g[i] + sign * g[io[i]] for i in range(n)]
        if any(g):
            olds.append(g)
    # coefficients c with sum_m c_m Vb_m  w-orthogonal to every old g
    rows = [[sum(w[i] * Vb[m][i] * g[i] for i in range(n)) for m in range(len(Vb))] for g in olds]
    cs = nullspace(rows, len(Vb))
    basis[sign] = [[sum(c[m] * Vb[m][i] for m in range(len(Vb))) for i in range(n)] for c in cs]
    res[f'dim_endpoint_odd_{sign:+d}'] = len(Vb)
res['dims'] = [len(basis[1]), len(basis[-1])]
record('dims_39_38', res['dims'] == [39, 38])
if args.control == 'basis-change':
    # an invertible rational change of basis inside each N^{+-}
    for s in (1, -1):
        B = basis[s]
        basis[s] = [B[0]] + [[x + 3 * y for x, y in zip(B[k], B[k - 1])] for k in range(1, len(B))]


_solver = {}


def _prepare(sign):
    B = basis[sign]
    m = len(B)
    # choose m pivot rows (flags) where the n x m matrix [B_k(i)] has full rank, by elimination on columns
    rows_used, R = [], []
    for i in range(n):
        v = [B[k][i] for k in range(m)]
        # reduce v against current echelon rows
        for (pc, er) in R:
            if v[pc] != 0:
                t = v[pc]
                v = [a - t * b for a, b in zip(v, er)]
        pc = next((c for c in range(m) if v[c] != 0), None)
        if pc is None:
            continue
        pv = v[pc]
        v = [x / pv for x in v]
        R = [(c_, [a - r_[pc] * b for a, b in zip(r_, v)]) for (c_, r_) in R]
        R.append((pc, v))
        rows_used.append(i)
        if len(rows_used) == m:
            break
    if len(rows_used) != m:
        raise RuntimeError('basis rows not found')
    from qlib import inv
    S = [[B[k][i] for k in range(m)] for i in rows_used]
    _solver[sign] = (rows_used, inv(S))


def coords(sign, f):
    """Exact coordinates of f in basis[sign], asserting membership."""
    if sign not in _solver:
        _prepare(sign)
    rows_used, Si = _solver[sign]
    B = basis[sign]
    m = len(B)
    rhs = [f[i] for i in rows_used]
    c = [sum(Si[k][t] * rhs[t] for t in range(m)) for k in range(m)]
    if not all(sum(c[k] * B[k][i] for k in range(m)) == f[i] for i in range(n)):
        raise RuntimeError('not in span')
    return c


def restrict(M, s_from, s_to):
    """Matrix (columns = images of basis[s_from]) in basis[s_to] coordinates."""
    cols = [coords(s_to, apply(M, b)) for b in basis[s_from]]
    return [list(r) for r in zip(*cols)]


def rank(A):
    if not A or not A[0]:
        return 0
    return len(A[0]) - len(nullspace(A, len(A[0])))


def kernel(A, ncols):
    return nullspace(A, ncols)


cross = {s: {p: restrict(anti[p], s, -s) for p in anti} for s in (1, -1)}
joint = {}
for P in ([13], [13, 19], [13, 19, 41]):
    joint[','.join(map(str, P))] = [len(kernel(sum((cross[s][p] for p in P), []), len(basis[s]))) for s in (1, -1)]
res['joint_kernels'] = joint
record('joint_kernels_11_10__2_1__1_0', joint == {'13': [11, 10], '13,19': [2, 1], '13,19,41': [1, 0]})


def lin(s, coeffs):
    ms = [cross[s][p] for p in (13, 19, 41)]
    return [[sum(c * m[i][j] for c, m in zip(coeffs, ms)) for j in range(len(ms[0][0]))] for i in range(len(ms[0]))]


Dp, Dm = lin(1, (1, 3, 9)), lin(-1, (1, 3, 9))   # Dp: N+ -> N-, Dm: N- -> N+
res['rank_D_even_to_odd'] = rank(Dp)
res['rank_D_odd_to_even'] = rank(Dm)
record('D_ranks_38_38', res['rank_D_even_to_odd'] == 38 and res['rank_D_odd_to_even'] == 38)
Lk = kernel(Dp, 39)
record('kernel_L_one_dimensional', len(Lk) == 1)
Lvec = [sum(Lk[0][k] * basis[1][k][i] for k in range(39)) for i in range(n)]
# L equals the joint kernel of the three differences on N+
record('L_is_joint_kernel_13_19_41',
       all(all(x == 0 for x in apply(anti[p], Lvec)) for p in (13, 19, 41)))


def eig(M, v):
    Mv = apply(M, v)
    k = next(i for i in range(n) if v[i] != 0)
    lam = Mv[k] / v[k]
    return lam if all(Mv[i] == lam * v[i] for i in range(n)) else None


vals = {name: eig(M, Lvec) for name, M in plus.items()}
vals.update({f'T{p}_rulings': [eig(pairs[p][0], Lvec), eig(pairs[p][1], Lvec)] for p in pairs})
res['L_eigenvalues'] = {k: (str(v) if not isinstance(v, list) else [str(x) for x in v]) for k, v in vals.items()}
record('L_values_B7_2_B11_m22_T61_m10_tau3_m1_tau5_m1',
       (vals['B7'], vals['B11'], vals['T61'], vals['tau3'], vals['tau5']) == (2, -22, -10, -1, -1))
record('L_rulings_13_19_41_47_equal_2_m4_m6_0',
       [vals[f'T{p}_rulings'] for p in (13, 19, 41, 47)] == [[2, 2], [-4, -4], [-6, -6], [0, 0]])
# self-adjointness of D gives im(D_-) = L^perp in N+: check orthogonality and dimension count
imDm = [[sum(Dm[k][c] * basis[1][k][i] for k in range(39)) for i in range(n)] for c in range(38)]
record('image_D_odd_to_even_orthogonal_to_L',
       all(sum(w[i] * f[i] * Lvec[i] for i in range(n)) == 0 for f in imDm))
# intertwining: every plus-operator commutes with D on N (checked on restricted matrices)
act = {s: {k: restrict(M, s, s) for k, M in plus.items()} for s in (1, -1)}


def mm(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


record('plus_ops_intertwined_by_D_odd_to_even', all(mm(act[1][k], Dm) == mm(Dm, act[-1][k]) for k in plus))
record('plus_ops_intertwined_by_D_even_to_odd', all(mm(act[-1][k], Dp) == mm(Dp, act[1][k]) for k in plus))
res['all_pass'] = all(v['pass'] for v in ok.values())
res['seconds'] = round(time.time() - t0, 3)
try:
    res['GetConsoleWindow_is_0'] = ctypes.windll.kernel32.GetConsoleWindow() == 0
except Exception:
    res['GetConsoleWindow_is_0'] = None
args.out.parent.mkdir(parents=True, exist_ok=True)
args.out.write_text(json.dumps(res, indent=1) + '\n', encoding='ascii')
failed = [k for k, v in ok.items() if not v['pass']]
print('PASS' if not failed else 'FAIL', 'control=' + args.control, 'failed=' + ','.join(failed), res['seconds'])
sys.exit(0 if not failed else 1)
