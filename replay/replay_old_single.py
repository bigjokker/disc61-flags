"""Sections 9 and 10 from the shipped operator matrices: the doubled planes at 3 and the single-copy factors.

usage: python -I -B replay/replay_old_single.py OUT.json

Reads only data/ of the package: OPS13, OPS19, OPS41_LIGHT, OPS5, MAPS_R179, FLAG_ALGEBRA (its 27 factor polynomials
are a claimed input, verified here), and PLACE47 (read only after the values at 13, 19, 41 are frozen). Every
computation is exact (integers and fractions); ranks modulo a prime are used only as lower bounds. No assert: each
check is an explicit comparison recorded in "checks". Exit 0 when every check holds, 1 when one fails, 2 on wrong
usage, an existing OUT, python -O, or an input whose SHA-256 differs from data/PROVENANCE.json.

Conventions (paper, Sections 2, 9, 10): S^e = {Swap f = -f, iota f = e f}; the old part is spanned by the vertex
differences [head = v] - [tail = v] with head(j, s, r) = (j, s) and tail(x) = head(Swap x); N^e is its w-orthogonal
complement in S^e, at level 15 (320 flags) and at level 5 (46 flags). J = B7 + 83 B11 + 83^2 T61. Phi(p) = T(P) - T(P'),
c_p = the action of Phi(p)^2. alpha = MAPS_R179 "A", beta = "B"; alpha* = W5^-1 alpha^T W15.

Checks (names in OUT "checks"):
  A1_level5_new_3_3_lines        dim N5^+- = 3, 3; each triple t is a line f_t^e in N5^e
  A2_level5_c13_c19              c13 = 64, 9, 0 and c19 = 64, 144, 64 on f_t^+ and f_t^- (systems 1, 2, 3)
  A3_thm95_square_witnesses      c13 = 8^2, 3^2 (systems 1, 2), c19 = 8^2 (system 3): nonzero rational squares
  A4_level5_TP13_trace_det       T(P13) on span(f_t^+, f_t^-): (trace, det) = (0,-16), (-5,4), (-4,4); -2 I on system 3
  A5_level15_planes_dim2         alpha f, beta f independent in N^e, J-eigen; the t-eigenspace in N^e has dim 2
  A6_level15_c13_c19_c41         on alpha f and beta f, both e: c13 = 64,9,0; c19 = 64,144,64; c41 = 16,36,0
  A7_zero_cases                  Phi(13), Phi(41) vanish on both copies of system 3
  A8_prop92_4                    the six images are independent; alpha*, beta* map N^e into N5^e;
                                 dim(N^e cap ker alpha* cap ker beta*) = 33, 32
  A9_prop92_5                    (alpha | beta) has rank 91 and (1, -1) spans its kernel; the multiplicities of the
                                 eigenvalues +-4 of T(P3), T(P3') on the 46 level-5 functions are reported
  A10_tau_signs                  tau3 exchanges alpha f and beta f; tau5 = -1, -1, +1 on both copies (and on f_t^e)
  B1_factor_claims_certified     the 27 claimed J-factors are monic, integral, distinct and irreducible (certificates)
  B2_factor_dimensions           dim ker f_i(J) on N^- = deg * mult, sum 38 (18 + 5*2 + 4 + 3*2); N^+: same plus L
  B3_fitted_classes              classes d_W from 13, 19, 41: 13 rational with d = 1, five with 17, 3, 15, 3, 31;
                                 quadratic and quartic: each c_p a square in F (exact roots)
  B4_examples                    the printed values of Section 10 (68, 68, 272; 36; 0 and (7 + t/2)^2; 9; 9; 4;
                                 the quartic: P, c13 = s^2, charpoly of s, N(c13) = 2904^2, no rational c_p)
  B5_commutation_S2              c_p0 c_q = e^2 with e = Phi(p0)Phi(q) on W^+ in F, on every single-copy factor
  B6_tau3_simple_spectrum        tau3 commutes with B7, B11, T61; it is +-1 on every single-copy factor of N^-
                                 and has eigenvalues +1, -1 on each doubled plane; L's J-value does not occur on
                                 N^- (S1 fails there); with B1, B2 this gives 38 distinct eigenvalues of 10J + tau3
  B7_charpoly_10J_tau3           the 38 x 38 matrix of 10J + tau3 on N^- (exact, basis reconstruction verified):
                                 its characteristic polynomial modulo two primes has degree 38, is squarefree
                                 (gcd with the derivative is 1, which proves squarefree over Q), and equals the
                                 product predicted by the factor table and the tau3 signs
  C0_fitted_frozen               the fitted values were hashed before PLACE47 was read, and unchanged afterwards
  C1_heldout47_doubled           c47 = 4, 9, 16 on both copies and orientations of the doubled planes
  C2_heldout47_classes           every c47 is 0 or in the class fitted at 13, 19, 41; counts 4 + 15 + 2 on the
                                 21 rational factors, zeros at (2,-14,6), (-8,-4,-14) with Phi(47) = 0 there;
                                 quadratic and quartic: squares in F; B7^2 = 132: c47 = 144; quartic: not rational
  D1_flag_mass                   sum of the 320 flag weights = 440/3
"""
import hashlib
import json
import sys
import time
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path

if not __debug__:
    sys.stderr.write("Assertions are required; run Python without -O.\n")
    raise SystemExit(2)

T0 = time.perf_counter()
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
PRIME = 1000003
CHECKS, VALUES, INFO, INPUTS = {}, {}, {}, {}


class Integrity(Exception):
    pass


def check(name, ok, detail=None):
    CHECKS[name] = bool(ok)
    if detail is not None:
        VALUES[name] = detail
    print(("ok   " if ok else "FAIL ") + name, flush=True)


def load(name):
    prov = json.loads((DATA / "PROVENANCE.json").read_bytes())
    want = {e["file"]: e["sha256"] for e in prov["files"]}
    raw = (DATA / name).read_bytes()
    h = hashlib.sha256(raw).hexdigest()
    if want.get("data/" + name) != h:
        raise Integrity("data/" + name + " differs from data/PROVENANCE.json")
    INPUTS["data/" + name] = h
    return json.loads(raw)


# ---------------------------------------------------------------- exact linear algebra
def F(x):
    return x if isinstance(x, Fraction) else Fraction(x)


def sparse(rows):
    return [{int(y): int(c) for y, c in r} for r in rows]


def columns(M, n):
    cols = [dict() for _ in range(n)]
    for x, r in enumerate(M):
        for y, c in r.items():
            cols[y][x] = c
    return cols


def lin(*terms):
    n = len(terms[0][1])
    out = [dict() for _ in range(n)]
    for a, M in terms:
        for x, r in enumerate(M):
            o = out[x]
            for y, c in r.items():
                o[y] = o.get(y, 0) + a * c
    return [{y: c for y, c in o.items() if c} for o in out]


def apply(M, f):
    return [sum(c * f[y] for y, c in r.items()) for r in M]


def same_sparse(M1, M2):
    return len(M1) == len(M2) and all({y: c for y, c in a.items() if c} == {y: c for y, c in b.items() if c}
                                      for a, b in zip(M1, M2))


def conj_perm(M, p):
    """p M p for the permutation operator (p f)(x) = f(p[x]) (p an involution): rows and columns relabelled."""
    return [{p[y]: c for y, c in M[p[x]].items()} for x in range(len(M))]


def mul_sparse(M1, M2):
    out = []
    for r in M1:
        o = {}
        for y, c in r.items():
            for z, d in M2[y].items():
                o[z] = o.get(z, 0) + c * d
        out.append({z: c for z, c in o.items() if c})
    return out


def rref(rows, ncols):
    A = [[F(x) for x in r] for r in rows]
    piv, r = [], 0
    for c in range(ncols):
        p = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = 1 / A[r][c]
        A[r] = [x * inv for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    return A[:r], piv


def nullspace(rows, ncols):
    A, piv = rref(rows, ncols)
    pset = set(piv)
    basis = []
    for fc in (c for c in range(ncols) if c not in pset):
        v = [Fraction(0)] * ncols
        v[fc] = Fraction(1)
        for i, pc in enumerate(piv):
            v[pc] = -A[i][fc]
        basis.append(v)
    return basis


def rank_exact(rows, ncols):
    return len(rref(rows, ncols)[1])


def rank_mod(rows, ncols, p=PRIME):
    A = []
    for r in rows:
        A.append([(F(x).numerator * pow(F(x).denominator, -1, p)) % p for x in r])
    rk = 0
    for c in range(ncols):
        piv = next((i for i in range(rk, len(A)) if A[i][c]), None)
        if piv is None:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        inv = pow(A[rk][c], -1, p)
        A[rk] = [(x * inv) % p for x in A[rk]]
        for i in range(rk + 1, len(A)):
            if A[i][c]:
                f = A[i][c]
                A[i] = [(a - f * b) % p for a, b in zip(A[i], A[rk])]
        rk += 1
    return rk


def primitive(v):
    v = [F(x) for x in v]
    den = 1
    for x in v:
        den = den * x.denominator // gcd(den, x.denominator)
    w = [int(x * den) for x in v]
    g = 0
    for x in w:
        g = gcd(g, x)
    if g == 0:
        return w
    w = [x // g for x in w]
    first = next(x for x in w if x)
    return [-x for x in w] if first < 0 else w


def scalar_of(u, v):
    """c with u = c v (v nonzero), or None."""
    k = next(i for i, x in enumerate(v) if x != 0)
    c = F(u[k]) / F(v[k])
    return c if all(F(a) == c * F(b) for a, b in zip(u, v)) else None


def solve_combination(cols, target):
    """g with target = sum_k g_k cols[k] exactly, or None (cols independent)."""
    m = len(target)
    rows = [[F(col[i]) for col in cols] + [F(target[i])] for i in range(m)]
    A, piv = rref(rows, len(cols) + 1)
    if len(cols) in piv or len(piv) != len(cols):
        return None
    g = [Fraction(0)] * len(cols)
    for i, pc in enumerate(piv):
        g[pc] = A[i][len(cols)]
    back = [sum(g[k] * F(cols[k][i]) for k in range(len(cols))) for i in range(m)]
    return g if back == [F(x) for x in target] else None


# ---------------------------------------------------------------- polynomials (lists low -> high)
def ptrim(a):
    a = [F(x) for x in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def pmulq(a, b):
    if not a or not b:
        return []
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += F(x) * F(y)
    return ptrim(out)


def pdivmod(a, m):
    a, m = ptrim(a), ptrim(m)
    q = [Fraction(0)] * max(len(a) - len(m) + 1, 1)
    while len(a) >= len(m) and a:
        f = a[-1] / m[-1]
        d = len(a) - len(m)
        q[d] = f
        for i, y in enumerate(m):
            a[i + d] -= f * y
        a = ptrim(a)
    return ptrim(q), a


def pmod(a, m):
    return pdivmod(a, m)[1]


def fmul(a, b, m):
    return pmod(pmulq(a, b), m)


def finv(a, m):
    r0, r1, s0, s1 = ptrim(m), ptrim(a), [], [Fraction(1)]
    while r1:
        q, r = pdivmod(r0, r1)
        r0, r1 = r1, r
        s0, s1 = s1, ptrim([x - y for x, y in zip(s0 + [Fraction(0)] * len(pmulq(q, s1)),
                                                  pmulq(q, s1) + [Fraction(0)] * len(s0))])
    if len(r0) != 1:
        raise ValueError("not invertible")
    return pmod([x / r0[0] for x in s0], m)


def mult_matrix(a, m):
    d = len(ptrim(m)) - 1
    cols = []
    for k in range(d):
        e = [Fraction(0)] * k + [Fraction(1)]
        c = fmul(a, e, m)
        cols.append(c + [Fraction(0)] * (d - len(c)))
    return [[cols[j][i] for j in range(d)] for i in range(d)]


def charpoly(M):
    """Faddeev-LeVerrier: monic characteristic polynomial, low -> high."""
    n = len(M)
    I = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    coeffs = [Fraction(0)] * (n + 1)
    coeffs[n] = Fraction(1)
    Mk = [row[:] for row in I]
    AM = None
    for k in range(1, n + 1):
        AM = [[sum(M[i][l] * Mk[l][j] for l in range(n)) for j in range(n)] for i in range(n)]
        ck = -sum(AM[i][i] for i in range(n)) / k
        coeffs[n - k] = ck
        Mk = [[AM[i][j] + (ck if i == j else 0) for j in range(n)] for i in range(n)]
    return coeffs


def det(M):
    A = [[F(x) for x in r] for r in M]
    n, d = len(A), Fraction(1)
    for c in range(n):
        p = next((i for i in range(c, n) if A[i][c] != 0), None)
        if p is None:
            return Fraction(0)
        if p != c:
            A[c], A[p] = A[p], A[c]
            d = -d
        d *= A[c][c]
        for i in range(c + 1, n):
            if A[i][c] != 0:
                f = A[i][c] / A[c][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[c])]
    return d


def polymod_q(a, q):
    a = [int(x) % q for x in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def pdivmod_q(a, m, q):
    a = a[:]
    inv = pow(m[-1], -1, q)
    while len(a) >= len(m):
        f = (a[-1] * inv) % q
        d = len(a) - len(m)
        for i, y in enumerate(m):
            a[i + d] = (a[i + d] - f * y) % q
        while a and a[-1] == 0:
            a.pop()
    return a


def pmul_q(a, b, m, q):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] = (out[i + j] + x * y) % q
    while out and out[-1] == 0:
        out.pop()
    return pdivmod_q(out, m, q)


def xpow_q(e, m, q):
    result, base = [1], pdivmod_q([0, 1], m, q)
    while e:
        if e & 1:
            result = pmul_q(result, base, m, q)
        base = pmul_q(base, base, m, q)
        e >>= 1
    return result


def pgcd_q(a, b, q):
    while b:
        a, b = b, pdivmod_q(a, b, q)
    return a


def irreducible_mod(f, q):
    """f monic integral of degree <= 4: irreducible modulo q (no roots and, for degree 4, no quadratic factor)."""
    m = polymod_q(f, q)
    if len(m) != len(f):
        return False
    d = len(m) - 1
    for k in range(1, d // 2 + 1):
        xq = xpow_q(q ** k, m, q)
        diff = [(xq[i] if i < len(xq) else 0) - (1 if i == 1 else 0) for i in range(max(len(xq), 2))]
        diff = polymod_q(diff, q)
        if len(pgcd_q(m, diff, q)) > 1:
            return False
    return True


def squarefree_part(c):
    c = F(c)
    n = abs(c.numerator * c.denominator)
    s, k = 1, 2
    while k * k <= n:
        e = 0
        while n % k == 0:
            n //= k
            e += 1
        if e % 2:
            s *= k
        k += 1
    return (s * n) * (1 if c > 0 else -1)


def is_rat_square(c):
    c = F(c)
    return c >= 0 and isqrt(c.numerator) ** 2 == c.numerator and isqrt(c.denominator) ** 2 == c.denominator


def rat_sqrt(c):
    c = F(c)
    return Fraction(isqrt(c.numerator), isqrt(c.denominator))


def pstr(a):
    return [str(F(x)) for x in a]


# ---------------------------------------------------------------- flag spaces
class Level:
    def __init__(self, name, ids, swap, iota, weights):
        self.name, self.n = name, len(ids)
        self.ids, self.swap, self.iota = [tuple(x) for x in ids], list(swap), list(iota)
        self.w = [Fraction(x) for x in weights]
        self.head = [(j, s) for j, s, _ in self.ids]
        self.tail = [self.head[self.swap[x]] for x in range(self.n)]
        self.verts = sorted(set(self.head))
        self.param, self.N = {}, {}

    def commuting_involutions(self):
        s, i = self.swap, self.iota
        return all(s[s[x]] == x and i[i[x]] == x and s[i[x]] == i[s[x]] for x in range(self.n))

    def parametrize(self, e):
        """Basis of S^e (Swap = -1, iota = e) indexed by orbit representatives; coordinate = value at the rep."""
        seen, reps, basis = [False] * self.n, [], []
        for x in range(self.n):
            if seen[x]:
                continue
            vals, ok = {}, True
            for y, c in ((x, 1), (self.swap[x], -1), (self.iota[x], e), (self.swap[self.iota[x]], -e)):
                seen[y] = True
                if y in vals and vals[y] != c:
                    ok = False
                vals[y] = c
            if ok:
                reps.append(x)
                basis.append(vals)
        self.param[e] = (reps, basis)
        return reps, basis

    def full(self, coords, e):
        reps, basis = self.param[e]
        f = [Fraction(0)] * self.n
        for a, b in zip(coords, basis):
            if a:
                for y, c in b.items():
                    f[y] += a * c
        return f

    def coords(self, f, e):
        reps, _ = self.param[e]
        c = [F(f[r]) for r in reps]
        return c if self.full(c, e) == [F(x) for x in f] else None

    def op(self, M, e_src, e_tgt):
        """Matrix (rows = target coords) of M from S^e_src to S^e_tgt; None if M does not map S^e_src into S^e_tgt."""
        cols_M = columns(M, self.n)
        reps_s, basis_s = self.param[e_src]
        cols = []
        for b in basis_s:
            u = [0] * self.n
            for y, c in b.items():
                for x, m in cols_M[y].items():
                    u[x] += c * m
            cc = self.coords(u, e_tgt)
            if cc is None:
                return None
            cols.append(cc)
        k_t = len(self.param[e_tgt][0])
        return [[cols[j][i] for j in range(len(cols))] for i in range(k_t)]

    def orth_rows(self, e):
        reps, basis = self.param[e]
        rows = []
        for v in self.verts:
            row = []
            for b in basis:
                row.append(sum(self.w[x] * c * ((self.head[x] == v) - (self.tail[x] == v)) for x, c in b.items()))
            rows.append(row)
        return rows

    def new_part(self, e):
        reps, _ = self.param[e]
        basis = nullspace(self.orth_rows(e), len(reps))
        self.N[e] = [primitive(v) for v in basis]
        return self.N[e]

    def in_new(self, f, e):
        c = self.coords(f, e)
        if c is None:
            return False
        return all(sum(a * b for a, b in zip(row, c)) == 0 for row in self.orth_rows(e))


def charpoly_mod(M, q):
    """Faddeev-LeVerrier modulo a prime q > n: monic characteristic polynomial, low -> high."""
    n = len(M)
    coeffs = [0] * (n + 1)
    coeffs[n] = 1
    Mk = [[int(i == j) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        AM = [[sum(M[i][l] * Mk[l][j] for l in range(n)) % q for j in range(n)] for i in range(n)]
        ck = (-sum(AM[i][i] for i in range(n)) * pow(k, -1, q)) % q
        coeffs[n - k] = ck
        Mk = [[(AM[i][j] + (ck if i == j else 0)) % q for j in range(n)] for i in range(n)]
    return coeffs


def pmul_plain_q(a, b, q):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] = (out[i + j] + x * y) % q
    return out


def matmul(A, B):
    Bt = list(zip(*B))
    return [[sum(a * b for a, b in zip(r, c) if a) for c in Bt] for r in A]


def eigen_rows(level, ops_param, e, triple):
    k = len(level.param[e][0])
    rows = [r[:] for r in level.orth_rows(e)]
    for M, lam in zip(ops_param, triple):
        rows += [[M[i][j] - (lam if i == j else 0) for j in range(k)] for i in range(k)]
    return rows


def main(argv):
    try:
        return run(argv)
    except Integrity:
        raise
    except Exception as exc:  # a mathematical inconsistency that breaks the computation is a failure, not a crash
        CHECKS["Z_completed_without_exception"] = False
        INFO["exception"] = repr(exc)
        out = Path(argv[0]).resolve() if len(argv) == 1 else None
        if out is not None and not out.exists():
            out.write_text(json.dumps({"program": "replay_old_single", "all_pass": False, "checks": CHECKS,
                                       "values": VALUES, "info": INFO, "inputs_sha256": INPUTS},
                                      indent=1, sort_keys=True, default=str) + "\n", encoding="utf-8", newline="\n")
        print("FAIL replay_old_single (exception: " + repr(exc) + ")")
        return 1


def run(argv):
    if len(argv) != 1 or argv[0].startswith("-"):
        sys.stderr.write("usage: python -I -B replay/replay_old_single.py OUT.json\n")
        return 2
    out = Path(argv[0]).resolve()
    if out.exists():
        sys.stderr.write("OUT must not exist\n")
        return 2
    if out == ROOT or ROOT in out.parents:
        sys.stderr.write("OUT must lie outside the package\n")
        return 2
    try:
        o13, o19, o41 = load("OPS13.json"), load("OPS19.json"), load("OPS41_LIGHT.json")
        o5, mp, fa = load("OPS5.json"), load("MAPS_R179.json"), load("FLAG_ALGEBRA.json")
    except Integrity as exc:
        sys.stderr.write("INTEGRITY_FAIL " + str(exc) + "\n")
        return 2

    L15 = Level("15", o13["ids"], o13["swap"], o13["iota"], o13["weights"])
    L5 = Level("5", o5["ids"], o5["swap"], o5["iota"], o5["weights"])
    coords_ok = ([tuple(x) for x in mp["ids15"]] == L15.ids and [tuple(x) for x in mp["ids5"]] == L5.ids
                 and [Fraction(x) for x in mp["weights15"]] == L15.w and [Fraction(x) for x in mp["weights5"]] == L5.w)
    INFO["coordinates_shared"] = coords_ok
    INFO["involutions_commute"] = [L15.commuting_involutions(), L5.commuting_involutions()]
    X15 = {"B7": sparse(o13["B7"]), "B11": sparse(o13["B11"]), "T61": sparse(o13["T61"])}
    TP = {"13": (sparse(o13["TP"]), sparse(o13["TPprime"])), "19": (sparse(o19["TQ"]), sparse(o19["TQprime"])),
          "41": (sparse(o41["TQ"]), sparse(o41["TQprime"]))}
    ops5 = o5["ops"]
    X5 = {k: sparse(ops5[k]) for k in ("B7", "B11", "T61")}
    TP5 = {p: (sparse(ops5["TP" + p]), sparse(ops5["TPp" + p])) for p in ("13", "19")}
    PHI = {p: lin((1, a), (-1, b)) for p, (a, b) in TP.items()}
    PHI5 = {p: lin((1, a), (-1, b)) for p, (a, b) in TP5.items()}
    A, B = sparse(mp["A"]), sparse(mp["B"])
    prereq = {"iota_TP_iota_eq_TPprime": {p: same_sparse(conj_perm(a, L15.iota), b) for p, (a, b) in TP.items()},
              "swap_commutes_Phi": {p: same_sparse(conj_perm(M, L15.swap), M) for p, M in PHI.items()},
              "level5_iota_TP_iota": {p: same_sparse(conj_perm(a, L5.iota), b) for p, (a, b) in TP5.items()}}
    INFO["prerequisites"] = prereq
    pre_ok = coords_ok and all(INFO["involutions_commute"]) and all(all(v.values()) for v in prereq.values())

    for lv in (L15, L5):
        for e in (1, -1):
            lv.parametrize(e)
            lv.new_part(e)
    ops_ok = all(L15.op(X15[k], e, e) is not None for k in X15 for e in (1, -1)) and \
        all(L15.op(M, e, -e) is not None for M in PHI.values() for e in (1, -1)) and \
        all(L5.op(X5[k], e, e) is not None for k in X5 for e in (1, -1))
    check("A0_prerequisites", pre_ok and ops_ok, INFO["prerequisites"])
    dims = {"15": [len(L15.N[1]), len(L15.N[-1])], "5": [len(L5.N[1]), len(L5.N[-1])],
            "S15": [len(L15.param[1][0]), len(L15.param[-1][0])], "S5": [len(L5.param[1][0]), len(L5.param[-1][0])]}
    INFO["dims"] = dims
    TRIPLES = [(-6, -10, 6), (-6, 5, 1), (2, -10, -2)]

    # ------------------------------------------------------------ Section 9: level 5
    X5p = {e: [L5.op(X5[k], e, e) for k in ("B7", "B11", "T61")] for e in (1, -1)}
    f5, lines_ok = {}, True
    for e in (1, -1):
        for t in TRIPLES:
            ns = nullspace(eigen_rows(L5, X5p[e], e, t), len(L5.param[e][0]))
            lines_ok &= len(ns) == 1
            f5[(t, e)] = primitive(L5.full(ns[0], e)) if ns else None
    check("A1_level5_new_3_3_lines", dims["5"] == [3, 3] and lines_ok and pre_ok, {"N5": dims["5"]})
    c5 = {}
    for t in TRIPLES:
        for e in (1, -1):
            f = f5[(t, e)]
            for p in ("13", "19"):
                c5[(t, e, p)] = scalar_of(apply(PHI5[p], apply(PHI5[p], f)), f)
    want13, want19 = [64, 9, 0], [64, 144, 64]
    a2 = all(c5[(t, e, "13")] == want13[i] and c5[(t, e, "19")] == want19[i] for i, t in enumerate(TRIPLES)
             for e in (1, -1))
    check("A2_level5_c13_c19", a2, {f"{t}": {f"{e:+d}": [str(c5[(t, e, '13')]), str(c5[(t, e, '19')])]
                                               for e in (1, -1)} for t in TRIPLES})
    wit = [(TRIPLES[0], "13", 8), (TRIPLES[1], "13", 3), (TRIPLES[2], "19", 8)]
    check("A3_thm95_square_witnesses", all(c5[(t, 1, p)] == r * r and r != 0 for t, p, r in wit))
    td, a4 = {}, True
    for i, t in enumerate(TRIPLES):
        fp, fm = f5[(t, 1)], f5[(t, -1)]
        T = TP5["13"][0]
        g1 = solve_combination([fp, fm], apply(T, fp))
        g2 = solve_combination([fp, fm], apply(T, fm))
        if g1 is None or g2 is None:
            a4 = False
            continue
        tr, dt = g1[0] + g2[1], g1[0] * g2[1] - g2[0] * g1[1]
        td[str(t)] = [str(tr), str(dt)]
        a4 &= (tr, dt) == [(0, -16), (-5, 4), (-4, 4)][i]
        if i == 2:
            a4 &= g1 == [-2, 0] and g2 == [0, -2]
    check("A4_level5_TP13_trace_det", a4, td)

    # ------------------------------------------------------------ Section 9: level 15 planes
    X15p = {e: [L15.op(X15[k], e, e) for k in ("B7", "B11", "T61")] for e in (1, -1)}
    planes, a5, c15 = {}, True, {}
    for e in (1, -1):
        for t in TRIPLES:
            f = f5[(t, e)]
            af, bf = apply(A, f), apply(B, f)
            ok = any(af) and any(bf) and L15.in_new(af, e) and L15.in_new(bf, e) and scalar_of(af, bf) is None
            for k, lam in zip(("B7", "B11", "T61"), t):
                ok &= scalar_of(apply(X15[k], af), af) == lam and scalar_of(apply(X15[k], bf), bf) == lam
            k_e = len(L15.param[e][0])
            bound = k_e - rank_mod(eigen_rows(L15, X15p[e], e, t), k_e)
            ok &= bound == 2
            a5 &= ok
            planes[(t, e)] = (af, bf)
            for p in ("13", "19", "41"):
                c15[(t, e, p)] = [scalar_of(apply(PHI[p], apply(PHI[p], v)), v) for v in (af, bf)]
    check("A5_level15_planes_dim2", a5 and dims["15"] == [39, 38])
    want41 = [16, 36, 0]
    a6 = all(c15[(t, e, "13")] == [want13[i]] * 2 and c15[(t, e, "19")] == [want19[i]] * 2
             and c15[(t, e, "41")] == [want41[i]] * 2 for i, t in enumerate(TRIPLES) for e in (1, -1))
    check("A6_level15_c13_c19_c41", a6, {f"{t}": {f"{e:+d}": {p: [str(x) for x in c15[(t, e, p)]]
                                                               for p in ("13", "19", "41")} for e in (1, -1)}
                                          for t in TRIPLES})
    t3 = TRIPLES[2]
    check("A7_zero_cases", all(not any(apply(PHI[p], v)) for p in ("13", "41") for e in (1, -1)
                               for v in planes[(t3, e)]))
    # Prop 9.2(4)
    a8, a8v = True, {}
    for e in (1, -1):
        imgs = [v for t in TRIPLES for v in planes[(t, e)]]
        rk6 = rank_mod(imgs, L15.n)
        rows, into_new = [], True
        for c in L15.N[e]:
            v = L15.full(c, e)
            wv = [L15.w[x] * v[x] for x in range(L15.n)]
            sa = [Fraction(0)] * L5.n
            sb = [Fraction(0)] * L5.n
            for x in range(L15.n):
                if wv[x]:
                    for y, m in A[x].items():
                        sa[y] += m * wv[x]
                    for y, m in B[x].items():
                        sb[y] += m * wv[x]
            sa = [sa[y] / L5.w[y] for y in range(L5.n)]
            sb = [sb[y] / L5.w[y] for y in range(L5.n)]
            into_new &= L5.in_new(sa, e) and L5.in_new(sb, e)
            rows.append(sa + sb)
        rk = rank_exact(rows, 2 * L5.n)
        a8v[f"{e:+d}"] = {"rank_images": rk6, "rank_adjoint_pair_on_N": rk, "dim_N": len(L15.N[e]),
                          "dim_complement": len(L15.N[e]) - rk, "adjoints_into_N5": into_new}
        a8 &= rk6 == 6 and rk == 6 and into_new
    a8 &= a8v["+1"]["dim_complement"] == 33 and a8v["-1"]["dim_complement"] == 32
    check("A8_prop92_4", a8, a8v)
    rows_ab = [[A[x].get(y, 0) for y in range(L5.n)] + [B[x].get(y, 0) for y in range(L5.n)] for x in range(L15.n)]
    rk_ab = rank_mod(rows_ab, 2 * L5.n)
    kern_ab = all(sum(r[:L5.n]) - sum(r[L5.n:]) == 0 for r in rows_ab)
    TP3 = (sparse(ops5["TP3"]), sparse(ops5["TPp3"]))

    def kerdim(M, lam):
        return len(nullspace([[M[x].get(y, 0) - (lam if x == y else 0) for y in range(L5.n)] for x in range(L5.n)],
                             L5.n))
    e4 = {f"{nm} {lam:+d}": kerdim(M, lam) for nm, M in (("T(P3)", TP3[0]), ("T(P3')", TP3[1])) for lam in (4, -4)}
    check("A9_prop92_5", rk_ab == 91 and kern_ab, {"rank_alpha_beta": rk_ab, "eigenvalue_pm4_multiplicities": e4})
    tau3, tau5 = [int(x) for x in mp["tau3"]], [int(x) for x in mp["tau5"]]
    tau5_5 = sparse(ops5["tau5"])
    want_t5, a10 = [-1, -1, 1], True
    for i, t in enumerate(TRIPLES):
        for e in (1, -1):
            af, bf = planes[(t, e)]
            a10 &= [af[tau3[x]] for x in range(L15.n)] == bf and [bf[tau3[x]] for x in range(L15.n)] == af
            a10 &= scalar_of([af[tau5[x]] for x in range(L15.n)], af) == want_t5[i]
            a10 &= scalar_of([bf[tau5[x]] for x in range(L15.n)], bf) == want_t5[i]
            a10 &= scalar_of(apply(tau5_5, f5[(t, e)]), f5[(t, e)]) == want_t5[i]
    check("A10_tau_signs", a10)

    # ------------------------------------------------------------ Section 10: factor table on N^- and N^+
    claims = fa["factors"]
    polys = [[int(x) for x in c["mixed_factor"]] for c in claims]
    mults = [int(c["multiplicity"]) for c in claims]
    cert = []
    for f in polys:
        d = len(f) - 1
        if f[-1] != 1:
            cert.append("not monic")
        elif d == 1:
            cert.append("degree 1")
        elif d == 2:
            disc = f[1] * f[1] - 4 * f[0]
            cert.append("disc nonsquare" if disc < 0 or isqrt(disc) ** 2 != disc else "FAIL")
        else:
            q = next((q for q in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 43, 47, 53) if irreducible_mod(f, q)), None)
            cert.append(f"irreducible mod {q}" if q else "FAIL")
    distinct = len({tuple(f) for f in polys}) == len(polys)
    check("B1_factor_claims_certified", distinct and all(c != "FAIL" and c != "not monic" for c in cert),
          {"certificates": cert})

    def J_param(e):
        Bm, Bn, Tm = X15p[e]
        k = len(Bm)
        return [[Bm[i][j] + 83 * Bn[i][j] + 6889 * Tm[i][j] for j in range(k)] for i in range(k)]

    def factor_kernels(e, extra=()):
        Jp = J_param(e)
        BN = [list(col) for col in zip(*L15.N[e])]          # k x n, integer
        Y = [BN]
        for _ in range(4):
            Y.append(matmul(Jp, Y[-1]))
        n = len(L15.N[e])
        res = []
        for f in list(polys) + list(extra):
            M = [[sum(f[d] * Y[d][i][j] for d in range(len(f))) for j in range(n)] for i in range(len(BN))]
            ker = nullspace(M, n)
            vecs = [primitive(L15.full([sum(F(BN[i][j]) * y[j] for j in range(n)) for i in range(len(BN))], e))
                    for y in ker]
            res.append(vecs)
        return res

    jL = 2 + 83 * (-22) + 6889 * (-10)
    kerm = factor_kernels(-1, extra=([-jL, 1],))
    dim_L_minus = len(kerm.pop())
    dm = [len(v) for v in kerm]
    degs = [len(f) - 1 for f in polys]
    kerp = factor_kernels(1, extra=([-jL, 1],))
    dp = [len(v) for v in kerp]
    counts = {"rational_simple": sum(1 for d, m in zip(degs, mults) if d == 1 and m == 1),
              "quadratic": sum(1 for d in degs if d == 2), "quartic": sum(1 for d in degs if d == 4),
              "rational_double": sum(1 for d, m in zip(degs, mults) if d == 1 and m == 2)}
    b2 = (all(dm[i] == degs[i] * mults[i] for i in range(len(polys))) and sum(dm) == 38
          and counts == {"rational_simple": 18, "quadratic": 5, "quartic": 1, "rational_double": 3}
          and dp[:len(polys)] == dm and dp[-1] == 1 and sum(dp) == 39)
    check("B2_factor_dimensions", b2, {"dims_N_minus": dm, "dims_N_plus": dp, "counts": counts})

    # ------------------------------------------------------------ Section 10: single-copy factors, fitted primes
    GEN = {"B7": X15["B7"], "B11": X15["B11"], "T61": X15["T61"]}
    P_QUARTIC = [-352, 452, -44, -10, 1]
    S_ROOT = [Fraction(-814, 137), Fraction(-197, 137), Fraction(19, 137), Fraction(2, 137)]
    C13_Q = [Fraction(7172, 137), Fraction(-360, 137), Fraction(-23, 137), Fraction(12, 137)]
    PRINTED_ROOTS = {("B7", (-132, 0, 1)): ("19", [Fraction(7), Fraction(1, 2)]),
                     ("B7", tuple(P_QUARTIC)): ("13", S_ROOT)}
    singles = []
    for i, f in enumerate(polys):
        if mults[i] != 1 or len(kerm[i]) != degs[i]:
            continue
        v = kerm[i][0]
        d = degs[i]
        rec = {"index": i, "degree": d, "factor": [str(x) for x in f]}
        if d == 1:
            rec["triple"] = [int(scalar_of(apply(X15[k], v), v)) for k in ("B7", "B11", "T61")]
            gen, mX, kry = None, [Fraction(0), Fraction(1)], [v]
        else:
            gen = mX = kry = None
            for name in ("B7", "B11", "T61"):
                K = [v]
                for _ in range(d - 1):
                    K.append(apply(GEN[name], K[-1]))
                if rank_mod(K, L15.n) == d:
                    g = solve_combination(K, apply(GEN[name], K[-1]))
                    if g is not None:
                        gen, kry, mX = name, K, [-x for x in g] + [Fraction(1)]
                        break
            if gen is None:
                raise ValueError(f"no generator found on factor {i}")
            rec["generator"], rec["field_poly"] = gen, pstr(mX)
            claim = claims[i].get("coefficient_field", {})
            rec["field_matches_claim"] = (claim.get("generator") == gen
                                          and [Fraction(x) for x in claim.get("polynomial", [])] == mX)
        rec["v"], rec["kry"], rec["mX"] = v, kry, mX
        singles.append(rec)

    def element_on(vec_list, w):
        """g with w = sum g_k vec_list[k], as a field element (list)."""
        g = solve_combination(vec_list, w)
        return None if g is None else ptrim(g)

    def c_of(rec, phi):
        w = apply(phi, apply(phi, rec["v"]))
        return element_on(rec["kry"], w)

    def gen_apply(rec, u):
        K = [u]
        for _ in range(rec["degree"] - 1):
            K.append(apply(GEN[rec["generator"]], K[-1]))
        return K

    def e_of(rec, p0, q, phis):
        u0 = apply(phis[p0], rec["v"])
        Ku = gen_apply(rec, u0) if rec["degree"] > 1 else [u0]
        return element_on(Ku, apply(phis[p0], apply(phis[q], u0)))

    fitted, b5 = {}, True
    for rec in singles:
        cs = {p: c_of(rec, PHI[p]) for p in ("13", "19", "41")}
        rec["c"] = cs
        zero_ok = all((cs[p] == []) == (not any(apply(PHI[p], rec["v"]))) for p in cs)
        key = (rec.get("generator"), tuple(int(x) for x in rec["mX"])) if rec["degree"] > 1 else None
        if rec["degree"] == 1:
            nz = [p for p in cs if cs[p]]
            cls = {p: squarefree_part(cs[p][0]) for p in nz}
            rec["class"] = cls[nz[0]] if nz and len(set(cls.values())) == 1 else None
            rec["p0"] = nz[0] if nz else None
            rec["r0"] = None
        else:
            nzr = [p for p in cs if len(cs[p]) == 1 and is_rat_square(cs[p][0])]
            if nzr:
                rec["p0"], rec["r0"] = nzr[0], [rat_sqrt(cs[nzr[0]][0])]
            elif key in PRINTED_ROOTS:
                rec["p0"], rec["r0"] = PRINTED_ROOTS[key][0], PRINTED_ROOTS[key][1]
            else:
                rec["p0"], rec["r0"] = None, None
            rec["class"] = 1 if rec["r0"] is not None and fmul(rec["r0"], rec["r0"], rec["mX"]) == cs[rec["p0"]] \
                else None
        roots, s2 = {}, True
        if rec["p0"] is not None:
            for q in ("13", "19", "41"):
                e = e_of(rec, rec["p0"], q, PHI)
                if e is None:
                    s2 = False
                    continue
                s2 &= fmul(cs[rec["p0"]], cs[q], rec["mX"]) == fmul(e, e, rec["mX"])
                if rec["degree"] > 1 and rec["r0"] is not None:
                    r = fmul(e, finv(rec["r0"], rec["mX"]), rec["mX"])
                    s2 &= fmul(r, r, rec["mX"]) == cs[q]
                    roots[q] = pstr(r)
        rec["roots"] = roots
        b5 &= s2 and zero_ok
        fitted[str(rec["index"])] = {"c": {p: pstr(cs[p]) for p in cs}, "class": rec["class"],
                                      "p0": rec["p0"], "triple": rec.get("triple"),
                                      "generator": rec.get("generator"), "field_poly": rec.get("field_poly"),
                                      "roots": roots}
    rat = [r for r in singles if r["degree"] == 1]
    nonsq = sorted((tuple(r["triple"]), r["class"]) for r in rat if r["class"] not in (1, None))
    want_nonsq = sorted([((-4, 4, 10), 17), ((-12, 16, 2), 3), ((0, -4, -10), 15), ((-4, -16, -10), 3),
                         ((-8, -4, -14), 31)])
    irr = [r for r in singles if r["degree"] > 1]
    b3 = (len(rat) == 18 and sum(1 for r in rat if r["class"] == 1) == 13 and nonsq == want_nonsq
          and all(r["class"] == 1 for r in irr) and all(r.get("field_matches_claim") for r in irr)
          and all(all(x >= 0 for x in [F(c[0]) for c in r["c"].values() if c]) for r in rat))
    check("B3_fitted_classes", b3, {"nonsquare_rational": [[list(t), c] for t, c in nonsq],
                                    "d1_rational": sum(1 for r in rat if r["class"] == 1)})
    check("B5_commutation_S2", b5)
    T3 = [{tau3[x]: 1} for x in range(L15.n)]
    comm3 = all(same_sparse(mul_sparse(T3, X15[k]), mul_sparse(X15[k], T3)) for k in X15)
    t3s = {str(r["index"]): scalar_of([r["v"][tau3[x]] for x in range(L15.n)], r["v"]) for r in singles}
    claim_t3 = {str(r["index"]): [str(x) for x in claims[r["index"]]["polys"]["tau3"]] for r in singles}
    t3_claim_ok = all(Fraction(claim_t3[k][0]) == (-t3s[k]) ** len(claim_t3[k][:-1]) for k in t3s if t3s[k] in (1, -1))
    b6 = comm3 and all(v in (1, -1) for v in t3s.values()) and a10 and dim_L_minus == 0 and t3_claim_ok
    # B7: characteristic polynomial of 10J + tau3 on N^-
    kS = len(L15.param[-1][0])
    Ared, pivs = rref(L15.orth_rows(-1), kS)
    freec = [c for c in range(kS) if c not in set(pivs)]
    nb = nullspace(L15.orth_rows(-1), kS)
    JS, T3S = J_param(-1), L15.op(T3, -1, -1)
    rec_ok, cols38 = T3S is not None and len(nb) == 38, []
    if rec_ok:
        for b in nb:
            u = [10 * sum(JS[i][j] * b[j] for j in range(kS)) + sum(T3S[i][j] * b[j] for j in range(kS))
                 for i in range(kS)]
            x = [u[c] for c in freec]
            rec_ok &= [sum(x[m] * nb[m][i] for m in range(len(nb))) for i in range(kS)] == u
            cols38.append(x)
    M38 = [[cols38[j][i] for j in range(len(cols38))] for i in range(len(cols38))]
    b7 = {}
    for q in (1000003, 998244353):
        Mq = [[(F(a).numerator * pow(F(a).denominator, -1, q)) % q for a in row] for row in M38]
        f = charpoly_mod(Mq, q)
        df = polymod_q([(i * f[i]) % q for i in range(1, len(f))], q)
        sqfree = len(pgcd_q(polymod_q(f, q), df, q)) == 1
        pred = [1]
        for i, fi in enumerate(polys):
            d = len(fi) - 1
            if mults[i] == 1:
                eps = int(t3s[str(i)])
                g = [0]
                for kk, ck in enumerate(fi):
                    term = [ck * pow(10, d - kk, q) % q]
                    for _ in range(kk):
                        term = pmul_plain_q(term, [(-eps) % q, 1], q)
                    g = [((g[m] if m < len(g) else 0) + (term[m] if m < len(term) else 0)) % q
                         for m in range(max(len(g), len(term)))]
                pred = pmul_plain_q(pred, g, q)
            else:
                lam = -fi[0]
                pred = pmul_plain_q(pred, [(-(10 * lam + 1)) % q, 1], q)
                pred = pmul_plain_q(pred, [(-(10 * lam - 1)) % q, 1], q)
        b7[str(q)] = {"degree": len(f) - 1, "squarefree": sqfree, "equals_predicted_product": f == pred}
    check("B7_charpoly_10J_tau3", rec_ok and len(M38) == 38 and all(v["degree"] == 38 and v["squarefree"]
                                                                       and v["equals_predicted_product"]
                                                                       for v in b7.values()), b7)
    check("B6_tau3_simple_spectrum", b6, {"tau3_on_single_factors": {k: str(v) for k, v in t3s.items()},
                                          "dim_ker_J_minus_jL_on_N_minus": dim_L_minus,
                                          "distinct_eigenvalues_10J_tau3_on_N_minus": sum(degs[i] for i in range(len(polys))
                                                                                        if mults[i] == 1) + 6})

    def find(gen, mx):
        return next((r for r in irr if r["generator"] == gen and [int(x) for x in r["mX"]] == mx), None)

    ex = {}
    r1 = next((r for r in rat if r["triple"] == [-4, 4, 10]), None)
    ex["(-4,4,10)"] = r1 is not None and [r1["c"][p] for p in ("13", "19", "41")] == [[68], [68], [272]]
    rB = find("B11", [64, 17, 1])
    ex["B7=8,B11 gen: c19=36"] = rB is not None and rB["c"]["19"] == [36] and \
        scalar_of(apply(X15["B7"], rB["v"]), rB["v"]) == 8
    rZ = find("B7", [-132, 0, 1])
    ex["B7^2=132: c13=0, c19=(7+t/2)^2"] = rZ is not None and rZ["c"]["13"] == [] and \
        rZ["c"]["19"] == fmul([7, Fraction(1, 2)], [7, Fraction(1, 2)], rZ["mX"])
    for mx, p, val in (([6, 6, 1], "13", 9), ([74, 18, 1], "13", 9), ([-32, 10, 1], "19", 4)):
        r = find("B7", mx)
        ex[f"B7 poly {mx}: c{p}={val}"] = r is not None and r["c"][p] == [val]
    rQ = find("B7", P_QUARTIC)
    if rQ is not None:
        ms = mult_matrix(S_ROOT, P_QUARTIC)
        ex["quartic: c13 printed"] = rQ["c"]["13"] == C13_Q
        ex["quartic: s^2 = c13"] = fmul(S_ROOT, S_ROOT, P_QUARTIC) == C13_Q
        ex["quartic: charpoly(s) = x^4-2x^3-116x^2+44x+2904"] = charpoly(ms) == [2904, 44, -116, -2, 1]
        ex["quartic: N(c13) = 2904^2"] = det(mult_matrix(C13_Q, P_QUARTIC)) == 2904 ** 2
        ex["quartic: no rational c at 13,19,41"] = all(len(rQ["c"][p]) > 1 for p in ("13", "19", "41"))
        eprint = [Fraction(-7150, 137), Fraction(332, 137), Fraction(178, 137), Fraction(-13, 274)]
        e1319 = e_of(rQ, "13", "19", PHI)
        ex["quartic: e(13,19) = +- printed"] = e1319 is not None and (e1319 == eprint or e1319 == [-x for x in eprint])
    else:
        ex["quartic found"] = False
    check("B4_examples", all(ex.values()), ex)

    # ------------------------------------------------------------ freeze the fitted values, then read 47
    doubled_fit = {str(t): {f"{e:+d}": {p: [str(x) for x in c15[(t, e, p)]] for p in ("13", "19", "41")}
                            for e in (1, -1)} for t in TRIPLES}
    frozen = json.dumps({"singles": fitted, "doubled": doubled_fit}, sort_keys=True)
    h_fit = hashlib.sha256(frozen.encode()).hexdigest()
    print("fitted values frozen, sha256", h_fit, flush=True)
    try:
        p47 = load("PLACE47.json")
    except Integrity as exc:
        sys.stderr.write("INTEGRITY_FAIL " + str(exc) + "\n")
        return 2
    T47 = (sparse(p47["operators"]["-1"]), sparse(p47["operators"]["1"]))
    PHI["47"] = lin((1, T47[0]), (-1, T47[1]))
    pre47 = same_sparse(conj_perm(T47[0], L15.iota), T47[1]) and same_sparse(conj_perm(PHI["47"], L15.swap), PHI["47"])
    want47 = [4, 9, 16]
    c47d = {(t, e): [scalar_of(apply(PHI["47"], apply(PHI["47"], v)), v) for v in planes[(t, e)]]
            for t in TRIPLES for e in (1, -1)}
    check("C1_heldout47_doubled", pre47 and all(c47d[(t, e)] == [want47[i]] * 2 for i, t in enumerate(TRIPLES)
                                                for e in (1, -1)),
          {f"{t}": {f"{e:+d}": [str(x) for x in c47d[(t, e)]] for e in (1, -1)} for t in TRIPLES})
    held, ok47 = {}, pre47
    zeros, nonsq47, squares47 = [], [], 0
    for rec in singles:
        c = c_of(rec, PHI["47"])
        out47 = {"c47": pstr(c)}
        if rec["degree"] == 1:
            if not c:
                zeros.append(tuple(rec["triple"]))
                out47["outcome"] = "zero"
                ok47 &= not any(apply(PHI["47"], rec["v"]))
            else:
                k = squarefree_part(c[0])
                out47["class"] = k
                out47["outcome"] = "in fitted class" if k == rec["class"] else "OUTSIDE fitted class"
                ok47 &= k == rec["class"] and c[0] > 0
                if k == 1:
                    squares47 += 1
                else:
                    nonsq47.append(k)
        else:
            e = e_of(rec, rec["p0"], "47", PHI)
            r = fmul(e, finv(rec["r0"], rec["mX"]), rec["mX"]) if e is not None else None
            sq = r is not None and fmul(r, r, rec["mX"]) == c
            out47["root"] = pstr(r) if r is not None else None
            out47["outcome"] = "square in F" if sq else "NOT a square in F"
            ok47 &= sq
        held[str(rec["index"])] = out47
        rec["c"]["47"] = c
    squares47_total = squares47 + sum(1 for t in TRIPLES if c47d[(t, 1)][0] and is_rat_square(c47d[(t, 1)][0]))
    rZ47 = rZ["c"].get("47") if rZ else None
    rQ47 = rQ["c"].get("47") if rQ else None
    c2 = (ok47 and sorted(nonsq47) == [3, 3, 15, 17] and squares47 == 12 and squares47_total == 15
          and sorted(zeros) == sorted([(2, -14, 6), (-8, -4, -14)]) and rZ47 == [144]
          and rQ47 is not None and len(rQ47) > 1)
    check("C2_heldout47_classes", c2, {"nonsquare_classes": sorted(nonsq47), "squares_single": squares47,
                                       "squares_with_doubled": squares47_total, "zeros": [list(z) for z in zeros],
                                       "per_factor": held})
    frozen2 = json.dumps({"singles": fitted, "doubled": doubled_fit}, sort_keys=True)
    check("C0_fitted_frozen", hashlib.sha256(frozen2.encode()).hexdigest() == h_fit, {"fitted_sha256": h_fit})
    check("D1_flag_mass", sum(L15.w) == Fraction(440, 3), {"sum_w": str(sum(L15.w))})

    INFO["fitted"] = fitted
    INFO["seconds"] = round(time.perf_counter() - T0, 1)
    all_pass = bool(CHECKS) and all(CHECKS.values())
    doc = {"program": "replay_old_single", "all_pass": all_pass, "checks": CHECKS, "values": VALUES, "info": INFO,
           "inputs_sha256": INPUTS}
    out.write_text(json.dumps(doc, indent=1, sort_keys=True, default=str) + "\n", encoding="utf-8", newline="\n")
    print(("PASS" if all_pass else "FAIL") + f" replay_old_single ({len(CHECKS)} checks, {INFO['seconds']} s)")
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
