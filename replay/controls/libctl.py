"""Shared exact helpers for the three controls of Sections 6 and 7 (standard library only).

The loader maps every input path to the package's data/ folder (same file names, byte-identical copies, see
data/PROVENANCE.json).

Sparse matrices are lists of rows; a row is a dict {column: integer}. Convention of the native files:
(M f)(x) = sum_y M[x, y] f(y). Vectors are lists of Fractions or ints.
"""
import json
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
class _DataRoot:
    """ROOT / "any/project/path/NAME.json" -> <repo>/data/NAME.json."""
    def __truediv__(self, rel):
        return HERE.parents[1] / "data" / Path(rel).name


ROOT = _DataRoot()
PRIME = 2_147_483_647  # modulus for nullity upper bounds (rank mod p <= rank over Q)


def load(rel):
    return json.loads((ROOT / rel).read_text(encoding="utf-8"))


def sparse(rows):
    """Native [[col, mult], ...] rows -> list of dicts."""
    out = []
    for r in rows:
        d = {}
        for c, m in r:
            d[c] = d.get(c, 0) + m
        out.append({c: m for c, m in d.items() if m})
    return out


def perm(p):
    return [{q: 1} for q in p]


def identity(n):
    return [{i: 1} for i in range(n)]


def mul(X, Y):
    """X (a x b) times Y (b x c)."""
    out = []
    for r in X:
        d = {}
        for y, m in r.items():
            for z, k in Y[y].items():
                d[z] = d.get(z, 0) + m * k
        out.append({z: v for z, v in d.items() if v})
    return out


def lin(*terms):
    """Linear combination sum c_i X_i of same-shape sparse matrices."""
    n = len(terms[0][1])
    out = [dict() for _ in range(n)]
    for c, X in terms:
        for i, r in enumerate(X):
            o = out[i]
            for z, v in r.items():
                o[z] = o.get(z, 0) + c * v
    return [{z: v for z, v in o.items() if v} for o in out]


def equal(X, Y):
    return len(X) == len(Y) and all(a == b for a, b in zip(X, Y))


def apply(X, v):
    return [sum(m * v[y] for y, m in r.items()) for r in X]


def transpose(X, ncols):
    out = [dict() for _ in range(ncols)]
    for i, r in enumerate(X):
        for j, m in r.items():
            out[j][i] = m
    return out


def is_multiple(u, v):
    """Return c with u = c v (v nonzero), else None."""
    k = next((i for i, x in enumerate(v) if x != 0), None)
    if k is None:
        return None
    c = Fraction(u[k]) / Fraction(v[k])
    return c if all(Fraction(a) == c * b for a, b in zip(u, v)) else None


# ---------- endpoint-odd / orientation parametrization ----------

def parametrize(swap, iota, eps):
    """Basis of S^eps = {v : v(swap x) = -v(x), v(iota x) = eps v(x)} by orbit representatives.

    Returns (reps, coord) where coord[x] = (index of rep, sign) or None (orbit forced to zero).
    v(x) = sign * c[index]."""
    n = len(swap)
    seen = [False] * n
    reps, coord = [], [None] * n
    for x in range(n):
        if seen[x]:
            continue
        # orbit with characters: swap -> -1, iota -> eps
        orb = {}
        stack = [(x, 1)]
        dead = False
        while stack:
            y, s = stack.pop()
            if y in orb:
                if orb[y] != s:
                    dead = True
                continue
            orb[y] = s
            stack.append((swap[y], -s))
            stack.append((iota[y], eps * s))
        for y in orb:
            seen[y] = True
        if dead:
            continue
        idx = len(reps)
        reps.append(x)
        for y, s in orb.items():
            coord[y] = (idx, s)
    return reps, coord


def embed(coord, c, n):
    v = [0] * n
    for x in range(n):
        if coord[x] is not None:
            i, s = coord[x]
            v[x] = s * c[i]
    return v


def op_rows_in_params(X, reps, coord, lam=0):
    """Rows (at representatives) of (X - lam) restricted to S^eps, in parameter coordinates."""
    rows = []
    for idx, r in enumerate(reps):
        d = {}
        for y, m in X[r].items():
            if coord[y] is not None:
                i, s = coord[y]
                d[i] = d.get(i, 0) + s * m
        if lam:
            d[idx] = d.get(idx, 0) - lam
        rows.append({i: v for i, v in d.items() if v})
    return rows


def cross_matrix(X, reps_src, coord_src, reps_dst):
    """Dense matrix of X from S^src (params) to S^dst (values at dst reps)."""
    k = len(reps_src)
    out = []
    for r in reps_dst:
        row = [0] * k
        for y, m in X[r].items():
            if coord_src[y] is not None:
                i, s = coord_src[y]
                row[i] += s * m
        out.append(row)
    return out


# ---------- linear algebra ----------

def rank_mod(rows, ncols, p=PRIME):
    """Rank mod p of a list of sparse (dict) or dense (list) rows."""
    dense = []
    for r in rows:
        if isinstance(r, dict):
            v = [0] * ncols
            for j, m in r.items():
                v[j] = m % p
        else:
            v = [int(x.numerator * pow(x.denominator, -1, p)) % p if isinstance(x, Fraction) else x % p for x in r]
        dense.append(v)
    rank = 0
    piv_rows = []
    for col in range(ncols):
        piv = next((i for i in range(rank, len(dense)) if dense[i][col]), None)
        if piv is None:
            continue
        dense[rank], dense[piv] = dense[piv], dense[rank]
        inv = pow(dense[rank][col], -1, p)
        pr = [(x * inv) % p for x in dense[rank]]
        dense[rank] = pr
        for i in range(len(dense)):
            if i != rank and dense[i][col]:
                f = dense[i][col]
                dense[i] = [(a - f * b) % p for a, b in zip(dense[i], pr)]
        rank += 1
        if rank == len(dense):
            break
    return rank


def rref(rows, ncols):
    """Exact RREF over Q of dense rows; returns (reduced rows, pivot columns)."""
    M = [[Fraction(x) for x in r] for r in rows]
    piv = []
    r = 0
    for c in range(ncols):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = 1 / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        piv.append(c)
        r += 1
        if r == len(M):
            break
    return M[:r], piv


def nullspace(rows, ncols):
    """Exact basis of {x : rows x = 0} over Q."""
    R, piv = rref(rows, ncols)
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        x = [Fraction(0)] * ncols
        x[f] = Fraction(1)
        for i, pc in enumerate(piv):
            x[pc] = -R[i][f]
        basis.append(x)
    return basis


def solve(columns, target):
    """Exact x with sum x_i columns[i] = target, or None."""
    k = len(columns)
    n = len(target)
    rows = [[columns[i][j] for i in range(k)] + [target[j]] for j in range(n)]
    R, piv = rref(rows, k + 1)
    if k in piv:
        return None
    x = [Fraction(0)] * k
    for i, pc in enumerate(piv):
        x[pc] = R[i][k]
    return x


def primitive(v):
    """Scale a rational vector to a primitive integer vector with positive first nonzero entry."""
    from math import gcd
    den = 1
    for x in v:
        den = den * Fraction(x).denominator // gcd(den, Fraction(x).denominator)
    w = [int(Fraction(x) * den) for x in v]
    g = 0
    for x in w:
        g = gcd(g, x)
    w = [x // g for x in w]
    k = next(i for i, x in enumerate(w) if x)
    return [-x for x in w] if w[k] < 0 else w


# ---------- vertex differences (old subspace) ----------

def vertex_data(ids, swap):
    verts = sorted({(j, s) for j, s, _ in ids})
    vp = {v: i for i, v in enumerate(verts)}
    head = [vp[(ids[x][0], ids[x][1])] for x in range(len(ids))]
    tail = [head[swap[x]] for x in range(len(ids))]
    return verts, head, tail


def is_vertex_difference(w, head, tail, nverts):
    """Is w = D g for some g, where (D g)(x) = g(head x) - g(tail x)?  Exact potential propagation."""
    adj = [[] for _ in range(nverts)]
    for x, val in enumerate(w):
        adj[tail[x]].append((head[x], Fraction(val)))   # g(head) = g(tail) + w(x)
        adj[head[x]].append((tail[x], -Fraction(val)))
    g = [None] * nverts
    for root in range(nverts):
        if g[root] is not None:
            continue
        g[root] = Fraction(0)
        stack = [root]
        while stack:
            a = stack.pop()
            for b, d in adj[a]:
                if g[b] is None:
                    g[b] = g[a] + d
                    stack.append(b)
                elif g[b] != g[a] + d:
                    return False
    return True


def old_orthogonality_rows(head, tail, weights, nverts, reps, coord):
    """Rows of D^T W v = 0 in parameter coordinates (v in S^eps)."""
    rows = [dict() for _ in range(nverts)]
    for x in range(len(head)):
        if coord[x] is None:
            continue
        i, s = coord[x]
        w = weights[x]
        for vtx, sg in ((head[x], 1), (tail[x], -1)):
            rows[vtx][i] = rows[vtx].get(i, 0) + sg * s * w
    return [{i: v for i, v in r.items() if v} for r in rows]


def frac_rows_to_int(rows):
    """Clear denominators row by row (sparse dict rows with Fraction values)."""
    from math import lcm
    out = []
    for r in rows:
        den = 1
        for v in r.values():
            den = lcm(den, Fraction(v).denominator)
        out.append({i: int(Fraction(v) * den) for i, v in r.items()})
    return out


# ---------- the field F = Q[t]/(P) ----------

def pmod(a, P):
    a = [Fraction(x) for x in a]
    d = len(P) - 1
    while len(a) > d:
        lead = a[-1] / P[-1]
        sh = len(a) - 1 - d
        for i in range(d + 1):
            a[sh + i] -= lead * P[i]
        a.pop()
    while len(a) < d:
        a.append(Fraction(0))
    return a


def pmul(a, b, P):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += Fraction(x) * Fraction(y)
    return pmod(out, P)


def mult_matrix(a, P):
    """Matrix (columns = images of 1, t, ..., t^{d-1}) of multiplication by a in Q[t]/(P)."""
    d = len(P) - 1
    cols = []
    for k in range(d):
        e = [0] * d
        e[k] = 1
        cols.append(pmul(a, e, P))
    return [[cols[j][i] for j in range(d)] for i in range(d)]


def charpoly(M):
    """Faddeev-LeVerrier, exact; returns coefficients low -> high (monic)."""
    n = len(M)
    I = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    c = [Fraction(0)] * (n + 1)
    c[n] = Fraction(1)
    Mk = [[Fraction(0)] * n for _ in range(n)]
    for k in range(1, n + 1):
        A = [[sum(M[i][l] * Mk[l][j] for l in range(n)) + c[n - k + 1] * I[i][j] for j in range(n)] for i in range(n)]
        Mk = A
        AM = [[sum(M[i][l] * Mk[l][j] for l in range(n)) for j in range(n)] for i in range(n)]
        c[n - k] = -sum(AM[i][i] for i in range(n)) / k
    return c


def pinv(a, P):
    """Inverse of a in Q[t]/(P) by solving the multiplication matrix."""
    M = mult_matrix(a, P)
    d = len(M)
    cols = [[M[i][j] for i in range(d)] for j in range(d)]
    return solve(cols, [1] + [0] * (d - 1))


def peval_operator(poly, X, v):
    """poly(X) v for sparse X, poly low -> high (Fractions allowed)."""
    out = [Fraction(0)] * len(v)
    w = list(v)
    for k, a in enumerate(poly):
        if a:
            out = [o + Fraction(a) * x for o, x in zip(out, w)]
        if k + 1 < len(poly):
            w = apply(X, w)
    return out
