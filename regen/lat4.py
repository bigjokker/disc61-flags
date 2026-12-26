"""lat4.py -- standard-library tools for positive definite integral lattices of rank 4.

Conventions.  A lattice is an integral Gram matrix G (list of lists) in a fixed basis.  Vectors are coordinate
tuples (columns); B(x, y) = x^T G y.  An isometry from (Z^n, A) to (Z^n, G) is an integer matrix T with
T^T G T = A; it sends coordinates x to T x.  Everything is exact (int and Fraction).  Floats are used only to prune
the short-vector enumeration, with a safety margin, and every vector returned is checked exactly.
"""
from fractions import Fraction
import math


class CheckFailed(Exception):
    """Raised when an internal consistency check fails (never skipped, also under python -O)."""


def require(cond, msg):
    if not cond:
        raise CheckFailed(msg)


# ----------------------------------------------------------------------------------------------- matrices
def identity(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def transpose(A):
    return [list(r) for r in zip(*A)]


def mat_mul(A, B):
    Bt = list(zip(*B))
    return [[sum(a * b for a, b in zip(row, col)) for col in Bt] for row in A]


def mat_vec(A, v):
    return [sum(a * b for a, b in zip(row, v)) for row in A]


def bil(G, x, y):
    return sum(x[i] * sum(G[i][j] * y[j] for j in range(len(y))) for i in range(len(x)))


def det(M):
    """Exact determinant (Fraction Gaussian elimination); returns int when M is integral."""
    n = len(M)
    A = [[Fraction(x) for x in row] for row in M]
    d = Fraction(1)
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c] != 0), None)
        if p is None:
            return 0
        if p != c:
            A[c], A[p] = A[p], A[c]
            d = -d
        d *= A[c][c]
        for r in range(c + 1, n):
            if A[r][c]:
                f = A[r][c] / A[c][c]
                A[r] = [a - f * b for a, b in zip(A[r], A[c])]
    return int(d) if d.denominator == 1 else d


def inverse(M):
    """Exact inverse over Q (Fractions)."""
    n = len(M)
    A = [[Fraction(x) for x in row] + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        pv = A[c][c]
        A[c] = [a / pv for a in A[c]]
        for r in range(n):
            if r != c and A[r][c]:
                f = A[r][c]
                A[r] = [a - f * b for a, b in zip(A[r], A[c])]
    return [row[n:] for row in A]


def is_integral(M):
    return all(Fraction(x).denominator == 1 for row in M for x in row)


def to_int(M):
    out = []
    for row in M:
        r = []
        for x in row:
            x = Fraction(x)
            if x.denominator != 1:
                raise ValueError('matrix is not integral')
            r.append(int(x))
        out.append(r)
    return out


def hnf_rows(rows):
    """Hermite normal form of the Z-span of integer row vectors: upper triangular rows, positive pivots, entries
    above a pivot reduced to [0, pivot).  Returns the nonzero rows (a basis of the row lattice)."""
    A = [list(map(int, r)) for r in rows]
    m = len(A)
    n = len(A[0])
    r = 0
    for c in range(n):
        if r >= m:
            break
        while True:
            nz = [i for i in range(r, m) if A[i][c] != 0]
            if not nz:
                break
            piv = min(nz, key=lambda i: abs(A[i][c]))
            A[r], A[piv] = A[piv], A[r]
            clean = True
            for i in range(r + 1, m):
                if A[i][c]:
                    q = A[i][c] // A[r][c]
                    A[i] = [a - q * b for a, b in zip(A[i], A[r])]
                    if A[i][c]:
                        clean = False
            if clean:
                break
        if A[r][c] != 0:
            if A[r][c] < 0:
                A[r] = [-a for a in A[r]]
            for i in range(r):
                q = A[i][c] // A[r][c]
                if q:
                    A[i] = [a - q * b for a, b in zip(A[i], A[r])]
            r += 1
    return A[:r]


def scaled_gram(H, G, scale):
    """Gram H G H^T / scale of the lattice with basis rows H; raises if it is not integral."""
    A = mat_mul(mat_mul(H, G), transpose(H))
    out = []
    for row in A:
        r = []
        for x in row:
            if x % scale:
                raise ValueError('scaled Gram is not integral')
            r.append(x // scale)
        out.append(r)
    return out


# ----------------------------------------------------------------------------------------------- reduction
def _gso(Gc):
    n = len(Gc)
    mu = [[Fraction(0)] * n for _ in range(n)]
    bs = [Fraction(0)] * n
    for i in range(n):
        for j in range(i):
            mu[i][j] = (Fraction(Gc[i][j]) - sum(mu[j][k] * mu[i][k] * bs[k] for k in range(j))) / bs[j]
        bs[i] = Fraction(Gc[i][i]) - sum(mu[i][k] * mu[i][k] * bs[k] for k in range(i))
    return mu, bs


def lll_gram(G, delta=Fraction(99, 100)):
    """LLL reduction of a positive definite integral Gram G.  Returns (U, R): U unimodular integer matrix whose
    COLUMNS are the reduced basis in the old coordinates, R = U^T G U."""
    n = len(G)
    B = identity(n)                      # rows = basis vectors in old coordinates

    def gram():
        return mat_mul(mat_mul(B, G), transpose(B))

    Gc = gram()
    k = 1
    while k < n:
        mu, bs = _gso(Gc)
        for j in range(k - 1, -1, -1):
            q = round(mu[k][j])
            if q:
                B[k] = [a - q * b for a, b in zip(B[k], B[j])]
                Gc = gram()
                mu, bs = _gso(Gc)
        if bs[k] >= (delta - mu[k][k - 1] ** 2) * bs[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            Gc = gram()
            k = max(k - 1, 1)
    U = transpose(B)
    return U, Gc


# ----------------------------------------------------------------------------------------------- short vectors
def short_vectors(Q, bound):
    """All nonzero integer x (both signs) with x^T Q x <= bound, as a list of (norm, x)."""
    n = len(Q)
    q = [[Fraction(Q[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            q[j][i] = q[i][j]
            q[i][j] = q[i][j] / q[i][i]
        for k in range(i + 1, n):
            for l in range(k, n):
                q[k][l] -= q[k][i] * q[i][l]
    qf = [[float(q[i][j]) for j in range(n)] for i in range(n)]
    out = []
    x = [0] * n
    eps = 1e-7 * (1 + abs(bound))

    def rec(i, rem):
        c = -sum(qf[i][j] * x[j] for j in range(i + 1, n))
        r = math.sqrt(max(rem, 0.0) / qf[i][i]) if rem > 0 else 0.0
        lo = math.ceil(c - r - 1e-9)
        hi = math.floor(c + r + 1e-9)
        for v in range(lo, hi + 1):
            x[i] = v
            t = qf[i][i] * (v - c) ** 2
            if t > rem + eps:
                continue
            if i == 0:
                if any(x):
                    nv = sum(x[a] * Q[a][b] * x[b] for a in range(n) for b in range(n))
                    if nv <= bound:
                        out.append((nv, tuple(x)))
            else:
                rec(i - 1, rem - t)
        x[i] = 0

    rec(n - 1, float(bound) + eps)
    return out


class VectorCache(object):
    """Short vectors of a fixed Gram Q, grouped by norm, enumerated lazily up to a growing bound."""

    def __init__(self, Q):
        self.Q = Q
        self.bound = -1
        self.by_norm = {}

    def upto(self, bound):
        if bound > self.bound:
            self.by_norm = {}
            for nv, v in short_vectors(self.Q, bound):
                Qv = tuple(sum(self.Q[a][b] * v[b] for b in range(len(v))) for a in range(len(v)))
                self.by_norm.setdefault(nv, []).append((v, Qv))
            self.bound = bound
        return self.by_norm

    def norm(self, a):
        return self.upto(max(a, self.bound)).get(a, [])

    def theta(self, bound):
        bn = self.upto(max(bound, self.bound))
        return tuple(len(bn.get(m, [])) for m in range(1, bound + 1))


# ----------------------------------------------------------------------------------------------- isometries
def _isqrt_fraction(f):
    if f < 0:
        return None
    a, b = f.numerator, f.denominator
    ra, rb = math.isqrt(a), math.isqrt(b)
    if ra * ra == a and rb * rb == b:
        return Fraction(ra, rb)
    return None


def _solve_last(rows, rhs, Q, target_norm):
    """Integer x with rows[i] . x = rhs[i] (three independent equations, four unknowns) and x^T Q x = target_norm."""
    n = len(Q)
    A = [[Fraction(v) for v in r] + [Fraction(b)] for r, b in zip(rows, rhs)]
    piv = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        pv = A[r][c]
        A[r] = [a / pv for a in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[r])]
        piv.append(c)
        r += 1
    if r != len(rows):
        return []
    free = [c for c in range(n) if c not in piv]
    if len(free) != 1:
        return []
    fc = free[0]
    p0 = [Fraction(0)] * n
    kv = [Fraction(0)] * n
    kv[fc] = Fraction(1)
    for i, c in enumerate(piv):
        p0[c] = A[i][n]
        kv[c] = -A[i][fc]
    den = 1
    for t in kv:
        den = den * t.denominator // math.gcd(den, t.denominator)
    kv = [t * den for t in kv]
    al = sum(kv[a] * Q[a][b] * kv[b] for a in range(n) for b in range(n))
    be = sum(p0[a] * Q[a][b] * kv[b] for a in range(n) for b in range(n))
    ga = sum(p0[a] * Q[a][b] * p0[b] for a in range(n) for b in range(n)) - target_norm
    disc = be * be - al * ga
    s = _isqrt_fraction(disc)
    if s is None:
        return []
    sols = []
    for t in {(-be + s) / al, (-be - s) / al}:
        x = [p0[a] + t * kv[a] for a in range(n)]
        if all(v.denominator == 1 for v in x):
            sols.append(tuple(int(v) for v in x))
    return sols


def isometries(A, cache, first_only=False):
    """All integer X (columns = images of the basis of (Z^4, A)) with X^T Q X = A, Q = cache.Q (rank 4).
    A should be reduced, so that its first three diagonal entries are small."""
    n = len(A)
    require(n == 4, 'failed: n == 4')
    Q = cache.Q
    cache.upto(max(A[0][0], A[1][1], A[2][2]))
    c0 = cache.norm(A[0][0])
    c1 = cache.norm(A[1][1])
    c2 = cache.norm(A[2][2])
    out = []
    for x0, g0 in c0:
        for x1, g1 in c1:
            if sum(a * b for a, b in zip(x1, g0)) != A[0][1]:
                continue
            for x2, g2 in c2:
                if sum(a * b for a, b in zip(x2, g0)) != A[0][2] or sum(a * b for a, b in zip(x2, g1)) != A[1][2]:
                    continue
                for x3 in _solve_last([g0, g1, g2], [A[0][3], A[1][3], A[2][3]], Q, A[3][3]):
                    X = transpose([list(x0), list(x1), list(x2), list(x3)])
                    out.append(X)
                    if first_only:
                        return out
    return out


class Classifier(object):
    """Identify a lattice (Gram A) among fixed class representatives G_j, with an explicit isometry."""

    def __init__(self, grams, fp_bound=24):
        self.G = [[list(map(int, r)) for r in g] for g in grams]
        self.fp_bound = fp_bound
        self.U = []
        self.R = []
        self.cache = []
        self.fp = {}
        for j, g in enumerate(self.G):
            U, R = lll_gram(g)
            self.U.append(U)
            self.R.append(R)
            c = VectorCache(R)
            self.cache.append(c)
            self.fp.setdefault(c.theta(fp_bound), []).append(j)
        self.calls = 0

    def classify(self, A):
        """Return (j, T) with T^T G_j T = A (T an integer matrix), or raise."""
        UA, RA = lll_gram(A)
        fpa = VectorCache(RA).theta(self.fp_bound)
        UAinv = to_int(inverse(UA))
        for j in self.fp.get(fpa, []):
            sol = isometries(RA, self.cache[j], first_only=True)
            if sol:
                Y = sol[0]
                T = mat_mul(mat_mul(self.U[j], Y), UAinv)
                if mat_mul(mat_mul(transpose(T), self.G[j]), T) != [list(r) for r in A]:
                    raise RuntimeError('isometry check failed')
                self.calls += 1
                return j, T
        raise RuntimeError('lattice not found among the classes')


def automorphisms(G):
    """All X with X^T G X = G (the full orthogonal group, -1 included), in the coordinates of G."""
    U, R = lll_gram(G)
    Uinv = to_int(inverse(U))
    out = []
    for Y in isometries(R, VectorCache(R)):
        X = mat_mul(mat_mul(U, Y), Uinv)
        require(mat_mul(mat_mul(transpose(X), G), X) == [list(r) for r in G], 'failed: mat_mul(mat_mul(transpose(X), G), X) == [list(r) for r in G]')
        out.append(X)
    return out
