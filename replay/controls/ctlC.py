"""Control C: arithmetic of the quartic field and a falsifying control for the single-copy argument.

  C1  P(t) = t^4 - 10 t^3 - 44 t^2 + 452 t - 352 is irreducible over Q (no rational root, no integral quadratic
      factorization; Gauss), totally real (four sign changes), discriminant factored, 137^2 | disc.
  C2  split primes of Q(sqrt 61) below 100 (Legendre symbols); the exceptional split primes are 3 and 5.
  C3  falsifier: Phi'(19) = Phi(19) o iota (labels crossed on the odd orientation only). On the quartic factor it
      anticommutes with Phi(13); its ratio to Phi(13) differs in sign between the orientations; its square is -c19,
      totally negative, hence not a square in the totally real field F.
Native Python. Writes the output file given as argument. Exit 0 iff every check holds.
"""
import ctypes
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

T0 = time.time()
sys.path.insert(0, str(Path(__file__).resolve().parent))
from libctl import (load, sparse, perm, lin, mul, apply, parametrize, embed, op_rows_in_params, nullspace, primitive,
                    vertex_data, old_orthogonality_rows, frac_rows_to_int, solve, pmul, mult_matrix, charpoly,
                    peval_operator)

HERE = Path(__file__).resolve().parent
OUT = Path(sys.argv[1]).resolve()  # repository copy: output path argument (was data/CTLC.json)
CHECKS, INFO = {}, {}


def check(name, ok, detail=None):
    CHECKS[name] = bool(ok)
    if detail is not None:
        INFO[name] = detail
    print(("ok   " if ok else "FAIL ") + name, flush=True)


try:
    INFO["console_window_is_null"] = ctypes.windll.kernel32.GetConsoleWindow() == 0
except Exception as exc:
    INFO["console_window_is_null"] = f"n/a ({exc})"

P = [-352, 452, -44, -10, 1]


def ev(t):
    return sum(c * t ** i for i, c in enumerate(P))


divs = [d for d in range(1, 353) if 352 % d == 0]
no_root = all(ev(s * d) != 0 for d in divs for s in (1, -1))
quad = []
for b in [s * d for d in divs for s in (1, -1)]:
    d_ = -352 // b
    for a in range(-400, 401):
        c = -10 - a
        if b + d_ + a * c == -44 and a * d_ + b * c == 452:
            quad.append((a, b, c, d_))
signs = [(t, ev(t)) for t in range(-8, 14)]
changes = sum(1 for (t1, v1), (t2, v2) in zip(signs, signs[1:]) if v1 * v2 < 0)


def disc():
    # discriminant of a monic quartic via the resultant with its derivative (exact Sylvester determinant)
    a = [Fraction(x) for x in P][::-1]
    dp = [Fraction(4 - i) * a[i] for i in range(4)]
    N = 7
    M = [[Fraction(0)] * i + a + [Fraction(0)] * (N - i - 5) for i in range(3)]
    M += [[Fraction(0)] * i + dp + [Fraction(0)] * (N - i - 4) for i in range(4)]
    det = Fraction(1)
    for col in range(N):
        p = next(i for i in range(col, N) if M[i][col] != 0)
        if p != col:
            M[col], M[p] = M[p], M[col]
            det = -det
        det *= M[col][col]
        for i in range(col + 1, N):
            f = M[i][col] / M[col][col]
            M[i] = [x - f * y for x, y in zip(M[i], M[col])]
    return int(det)  # (-1)^(4*3/2) = +1


D = disc()
fac, x, q = {}, abs(D), 2
while q * q <= x:
    while x % q == 0:
        fac[q] = fac.get(q, 0) + 1
        x //= q
    q += 1
if x > 1:
    fac[x] = fac.get(x, 0) + 1
check("C1_irreducible_totally_real", no_root and not quad and changes == 4,
      {"rational_root": not no_root, "integral_quadratic_factorizations": quad, "real_roots_by_sign_change": changes})
check("C1_discriminant", D % (137 * 137) == 0, {"disc": D, "factorization": {str(k): v for k, v in fac.items()}})


def legendre(a, p):
    r = pow(a % p, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


primes = [p for p in range(2, 100) if all(p % d for d in range(2, int(p ** 0.5) + 1))]
split = [p for p in primes if p != 2 and p != 61 and legendre(61, p) == 1]
check("C2_split_primes", split[:4] == [3, 5, 13, 19] and 2 not in split and 7 not in split and 11 not in split,
      {"split_below_100": split, "two_is_inert": 61 % 8 == 5})

# ---------------- C3 falsifier on the quartic factor ----------------
o13 = load("data/OPS13.json")
o19 = load("data/OPS19.json")
ids = [tuple(v) for v in o13["ids"]]
n = len(ids)
W = [Fraction(w) for w in o13["weights"]]
B7 = sparse(o13["B7"])
iota = perm(o13["iota"])
PHI13 = lin((1, sparse(o13["TP"])), (-1, sparse(o13["TPprime"])))
PHI19 = lin((1, sparse(o19["TQ"])), (-1, sparse(o19["TQprime"])))
PHI19x = mul(PHI19, iota)          # labels crossed on the odd orientation only
verts, head, tail = vertex_data(ids, o13["swap"])


def matmul(A, B):
    return [[sum(a * B[l][j] for l, a in enumerate(r) if a) for j in range(len(B[0]))] for r in A]


reps, coord = parametrize(o13["swap"], o13["iota"], -1)
k = len(reps)
MB7 = [[r.get(i, 0) for i in range(k)] for r in op_rows_in_params(B7, reps, coord)]
PM = [[0] * k for _ in range(k)]
Pk = [[int(i == j) for j in range(k)] for i in range(k)]
for d, a in enumerate(P):
    for i in range(k):
        for j in range(k):
            PM[i][j] += a * Pk[i][j]
    if d < 4:
        Pk = matmul(Pk, MB7)
orth = [[r.get(i, 0) for i in range(k)] for r in
        frac_rows_to_int(old_orthogonality_rows(head, tail, W, len(verts), reps, coord))]
ns = nullspace(orth + PM, k)
v = [Fraction(x) for x in primitive(embed(coord, ns[0], n))]
Kv = [v]
for _ in range(3):
    Kv.append([Fraction(x) for x in apply(B7, Kv[-1])])
u = [Fraction(x) for x in apply(PHI13, v)]
Ku = [u]
for _ in range(3):
    Ku.append([Fraction(x) for x in apply(B7, Ku[-1])])
c13 = solve(Kv, apply(PHI13, u))
c19 = solve(Kv, apply(PHI19, apply(PHI19, v)))
cx = solve(Kv, apply(PHI19x, apply(PHI19x, v)))
rho_odd = solve(Ku, apply(PHI19x, v))
g = solve(Kv, apply(PHI19x, u))
# rho_even = g / c13
from libctl import pinv
rho_even = pmul(g, pinv(c13, P), P)
anti = all(apply(PHI19x, apply(PHI13, w)) == [-x for x in apply(PHI13, apply(PHI19x, w))] for w in Kv + Ku)
cp_x = charpoly(mult_matrix(cx, P))
res = {"dim_odd_factor": len(ns), "c19": [str(x) for x in c19], "c19_crossed": [str(x) for x in cx],
       "crossed_is_minus_c19": all(a == -b for a, b in zip(cx, c19)),
       "anticommutes_with_Phi13_on_factor": anti,
       "ratio_odd": [str(x) for x in rho_odd], "ratio_even": [str(x) for x in rho_even],
       "ratios_opposite": all(a == -b for a, b in zip(rho_odd, rho_even)),
       "charpoly_crossed_square": [str(x) for x in cp_x],
       "charpoly_all_coefficients_positive": all(x > 0 for x in cp_x)}
check("C3_crossed_one_orientation_falsified", len(ns) == 4 and res["crossed_is_minus_c19"] and anti
      and res["ratios_opposite"] and res["charpoly_all_coefficients_positive"], res)

INFO["seconds"] = round(time.time() - T0, 2)
OUT.write_text(json.dumps({"checks": CHECKS, "all_hold": all(CHECKS.values()), "info": INFO}, indent=1) + "\n",
               encoding="utf-8")
print("all_hold", all(CHECKS.values()), "seconds", INFO["seconds"])
sys.exit(0 if all(CHECKS.values()) else 1)
