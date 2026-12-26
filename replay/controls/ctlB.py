"""Control B: the single-copy square-class argument, checked on the actual restricted operators.

Factors (on the weighted new complement of the endpoint-odd flags, each orientation):
  Q4: the quartic factor, B7 polynomial P(t) = t^4 - 10 t^3 - 44 t^2 + 452 t - 352 (claimed root s at 13);
  Z2: the quadratic factor t^2 - 132 (B11 = 2, T61 = -2), where Phi(13) vanishes (zero case);
  N1: the rational factor (B7, B11, T61) = (-4, 4, 10), squared difference 68 (nonsquare rational class 17);
  Z1: the rational factor (0, -4, -10), Phi(13) = 0 there, class 15 at 19 and 41.
For each: exact basis (own nullspace), a primitive integral cyclic vector, the coefficient field model g(B7) v,
Phi(q)^2 as an element of the field, the ratio Phi(13)^-1 Phi(q) on each orientation, the identity
c_p c_q = (Phi_p Phi_q)^2, and the eigenlines of Phi(13) with every stored ruling acting by a field element.
Native Python, standard library only. Writes the output file given as argument. Exit 0 iff every check holds.
"""
import ctypes
import hashlib
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

T0 = time.time()
sys.path.insert(0, str(Path(__file__).resolve().parent))
from libctl import (ROOT, load, sparse, perm, lin, apply, is_multiple, parametrize, embed, op_rows_in_params,
                    rank_mod, nullspace, primitive, vertex_data, old_orthogonality_rows, frac_rows_to_int, solve,
                    pmod, pmul, mult_matrix, charpoly, pinv, peval_operator)

HERE = Path(__file__).resolve().parent
OUT = Path(sys.argv[1]).resolve()  # repository copy: output path argument (was data/CTLB.json)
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

P13 = "data/OPS13.json"
P19 = "data/OPS19.json"
P41 = "data/OPS41_LIGHT.json"
PFA = "data/FLAG_ALGEBRA.json"
o13, o19, o41, fa = (load(p) for p in (P13, P19, P41, PFA))
INFO["inputs_sha256"] = {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in (P13, P19, P41, PFA)}
ids = [tuple(x) for x in o13["ids"]]
n = len(ids)
W = [Fraction(w) for w in o13["weights"]]
X = {"B7": sparse(o13["B7"]), "B11": sparse(o13["B11"]), "T61": sparse(o13["T61"]),
     "TP13": sparse(o13["TP"]), "TPp13": sparse(o13["TPprime"]),
     "TP19": sparse(o19["TQ"]), "TPp19": sparse(o19["TQprime"]),
     "TP41": sparse(o41["TQ"]), "TPp41": sparse(o41["TQprime"]),
     "swap": perm(o13["swap"]), "iota": perm(o13["iota"])}
PR = ("13", "19", "41")
PHI = {p: lin((1, X["TP" + p]), (-1, X["TPp" + p])) for p in PR}
RR = {p: lin((1, X["TP" + p]), (1, X["TPp" + p])) for p in PR}
verts, head, tail = vertex_data(ids, o13["swap"])
nv = len(verts)


def fr(v):
    return [Fraction(x) for x in v]


def dense_params(rows, k):
    return [[r.get(i, 0) for i in range(k)] for r in rows]


def matmul(A, B):
    return [[sum(a * B[l][j] for l, a in enumerate(r) if a) for j in range(len(B[0]))] for r in A]


def poly_matrix_rows(coeffs, M):
    """coeffs(M) for a dense square integer matrix M, coeffs low -> high (integers)."""
    k = len(M)
    out = [[0] * k for _ in range(k)]
    Pk = [[int(i == j) for j in range(k)] for i in range(k)]
    for d, a in enumerate(coeffs):
        if a:
            for i in range(k):
                for j in range(k):
                    out[i][j] += a * Pk[i][j]
        if d + 1 < len(coeffs):
            Pk = matmul(Pk, M)
    return out


SETUP = {}
for eps in (1, -1):
    reps, coord = parametrize(o13["swap"], o13["iota"], eps)
    k = len(reps)
    MB7 = dense_params(op_rows_in_params(X["B7"], reps, coord), k)
    orth = dense_params(frac_rows_to_int(old_orthogonality_rows(head, tail, W, nv, reps, coord)), k)
    SETUP[eps] = (reps, coord, k, MB7, orth)


def factor_space(eps, b7poly, fixed):
    """Exact basis (vectors in Q^n) of {v in S^eps : b7poly(B7) v = 0, X v = lam v for fixed, v orth old}."""
    reps, coord, k, MB7, orth = SETUP[eps]
    rows = [r[:] for r in orth]
    rows += poly_matrix_rows(b7poly, MB7)
    for name, lam in fixed:
        rows += dense_params(op_rows_in_params(X[name], reps, coord, lam), k)
    ub = k - rank_mod(rows, k)
    ns = nullspace(rows, k)
    return [embed(coord, c, n) for c in ns], ub


def krylov(v, d):
    out = [fr(v)]
    for _ in range(d - 1):
        out.append(fr(apply(X["B7"], out[-1])))
    return out


def in_F(basis, w):
    """Coefficients g with w = sum g_i B7^i v (basis = Krylov basis), or None."""
    return solve(basis, fr(w))


def fs(a):
    return [str(x) for x in a]


def same(a, b):
    return all(Fraction(x) == Fraction(y) for x, y in zip(a, b))


def neg(a):
    return [-Fraction(x) for x in a]


def analyse(name, eps_dims, b7poly, fixed, field_poly):
    """Full single-copy analysis of one factor. field_poly: minimal polynomial of B7 on the factor (low->high)."""
    rec = {}
    d = len(field_poly) - 1
    spaces = {}
    for eps in (1, -1):
        basis, ub = factor_space(eps, b7poly, fixed)
        spaces[eps] = basis
        rec[f"dim_{eps}"] = [len(basis), ub]
    rec["single_copy_dims_ok"] = all(rec[f"dim_{e}"] == [d, d] for e in (1, -1))
    v = primitive(spaces[-1][0])                 # primitive integral cyclic vector, odd orientation
    Kv = krylov(v, d)
    rec["cyclic_vector_support"] = sum(1 for x in v if x)
    rec["cyclic_vector_max_abs"] = max(abs(x) for x in v)
    rec["cyclic"] = solve(Kv, fr(spaces[-1][1])) is not None if d > 1 else True
    # minimal polynomial of B7 on the factor = field_poly
    top = fr(apply(X["B7"], Kv[-1]))
    coeffs = solve(Kv, top)
    rec["b7_minpoly_on_factor"] = fs(neg(coeffs) + [1]) if coeffs is not None else None
    rec["b7_minpoly_ok"] = coeffs is not None and same(neg(coeffs) + [1], field_poly)
    # spaces span check: Krylov basis spans the odd factor
    rec["krylov_spans_odd"] = all(solve(Kv, fr(w)) is not None for w in spaces[-1])
    out = {}
    base = None
    for p in PR:
        u = fr(apply(PHI[p], v))                    # odd -> even
        if not any(u):
            # zero case: Phi_p vanishes on the whole factor (check both orientations, every basis vector)
            out[p] = {"zero": True,
                      "vanishes_on_factor": all(not any(apply(PHI[p], w)) for e in (1, -1) for w in spaces[e])}
            continue
        Ku = krylov(u, d)
        c = in_F(Kv, apply(PHI[p], u))             # Phi_p^2 v = c(B7) v
        rec_p = {"zero": False, "c": fs(c),
                 "u_in_even_factor": all(solve(Ku, fr(w)) is not None for w in spaces[1])}
        # Phi_p^2 = c(B7) on every basis vector of both orientations (the actual restricted operator)
        rec_p["Phi2_equals_c_on_both_orientations"] = all(
            apply(PHI[p], apply(PHI[p], w)) == peval_operator(c, X["B7"], fr(w)) for e in (1, -1) for w in spaces[e])
        cp = charpoly(mult_matrix(c, field_poly))
        rec_p["charpoly_c"] = fs(cp)
        rec_p["c_algebraic_integer"] = all(x.denominator == 1 for x in cp)
        out[p] = rec_p
        if base is None:
            base = (p, u, Ku, c)
    rec["primes"] = out
    if base is None:
        rec["all_zero"] = True
        return rec, spaces, v, Kv
    q, uq, Kq, cq = base
    rec["base_prime"] = q
    for p in PR:
        if p == q or out[p]["zero"]:
            continue
        # ratio on the odd orientation: Phi_p v = rho_minus(B7) Phi_q v
        rho_m = solve(Kq, fr(apply(PHI[p], v)))
        # ratio on the even orientation: Phi_p (Phi_q v) = rho_plus(B7) Phi_q (Phi_q v) = rho_plus c_q (B7) v
        g = in_F(Kv, apply(PHI[p], uq))
        rho_p = pmul(g, pinv(cq, field_poly), field_poly)
        cp_ = [Fraction(x) for x in out[p]["c"]]
        e = in_F(Kv, apply(PHI[q], apply(PHI[p], v)))  # (Phi_q Phi_p) on the odd line
        out[p]["ratio_odd"] = fs(rho_m)
        out[p]["ratio_even"] = fs(rho_p)
        out[p]["ratio_same_on_both_orientations"] = same(rho_m, rho_p)
        out[p]["c_p_equals_ratio_sq_times_c_q"] = same(cp_, pmul(pmul(rho_m, rho_m, field_poly), cq, field_poly))
        out[p]["c_p_c_q_equals_e_sq"] = same(pmul(cp_, cq, field_poly), pmul(e, e, field_poly))
        out[p]["e_Phi_q_Phi_p"] = fs(e)
    return rec, spaces, v, Kv


results = {}
# ---------------- Q4: the quartic factor ----------------
PQ = [-352, 452, -44, -10, 1]
S_CLAIM = [Fraction(-814, 137), Fraction(-197, 137), Fraction(19, 137), Fraction(2, 137)]
rec, spaces, v, Kv = analyse("Q4", None, PQ, [], [Fraction(x) for x in PQ])
c13 = [Fraction(x) for x in rec["primes"]["13"]["c"]]
fa4 = next(r for r in fa["factors"] if r["factor_degree"] == 4)
astra = {p: ([Fraction(x) for x in fa4["invariant_field_square_tests"][p]["coefficients"]],
             [Fraction(x) for x in fa4["invariant_field_square_tests"][p]["sqrt_coefficients"]]) for p in PR}
rec["c13_equals_astra"] = same(c13, astra["13"][0])
rec["claimed_root_squares_to_c13"] = same(pmul(S_CLAIM, S_CLAIM, PQ), c13)
# the actual restricted operator: Phi13^2 = s(B7)^2 on each basis vector, both orientations
s2 = pmul(S_CLAIM, S_CLAIM, PQ)
rec["Phi13_sq_equals_s_of_B7_sq_on_operator"] = all(
    apply(PHI["13"], apply(PHI["13"], w)) == peval_operator(s2, X["B7"], fr(w)) for e in (1, -1) for w in spaces[e])
# eigenlines of Phi13: e_pm = Phi13 v +- s(B7) v
u13 = fr(apply(PHI["13"], v))
sv = peval_operator(S_CLAIM, X["B7"], fr(v))
lines = {}
for sg in (1, -1):
    e_ = [a + sg * b for a, b in zip(u13, sv)]
    lines[sg] = e_
    lines_ok = apply(PHI["13"], e_) == peval_operator([sg * x for x in S_CLAIM], X["B7"], e_)
    rec[f"Phi13_eigenline_{sg}"] = lines_ok
rec["s_nonzero_so_eigenvalues_distinct"] = any(S_CLAIM)
s_cp = charpoly(mult_matrix(S_CLAIM, PQ))
rec["charpoly_s"] = fs(s_cp)
rec["s_algebraic_integer"] = all(x.denominator == 1 for x in s_cp)
rec["c13_in_Q"] = all(x == 0 for x in c13[1:])
# every stored good operator acts on each eigenline by a field element (commutant F x F)
act = {}
for sg in (1, -1):
    for name in ("B11", "T61", "TP13", "TPp13", "TP19", "TPp19", "TP41", "TPp41"):
        img = apply(X[name], lines[sg])
        # find g with img = g(B7) e: express via the odd parts (g(B7) acts on odd and even parts separately)
        od = lambda w: [Fraction(a - b, 2) for a, b in zip(w, apply(X["iota"], w))]
        g = in_F(Kv, od(img)) if any(od(lines[sg])) else None
        # odd part of the line is sg * s(B7) v, so img_odd = val(B7) sg s(B7) v and val = g / (sg s)
        val = pmul(g, pinv([sg * x for x in S_CLAIM], PQ), PQ) if g is not None else None
        ok = val is not None and img == peval_operator(val, X["B7"], lines[sg])
        act[f"{sg}:{name}"] = {"value": fs(val) if val else None, "ok": ok}
        if name.startswith("TP"):
            act[f"{sg}:{name}"]["charpoly"] = fs(charpoly(mult_matrix(val, PQ))) if val else None
            act[f"{sg}:{name}"]["integral"] = bool(val) and all(
                Fraction(x).denominator == 1 for x in charpoly(mult_matrix(val, PQ)))
rec["eigenline_actions"] = act
rec["all_good_ops_act_by_F_on_eigenlines"] = all(a["ok"] for a in act.values())
rec["ruling_eigenvalues_integral"] = all(a.get("integral", True) for a in act.values())
# iota exchanges the eigenlines and the labels: T_P on line + equals T_P' on line -
rec["iota_exchanges_labels"] = all(same(act[f"1:TP{p}"]["value"], act[f"-1:TPp{p}"]["value"]) for p in PR)
# square roots at 19, 41 from the ratio; compare with the stored roots up to sign
for p in ("19", "41"):
    rho = [Fraction(x) for x in rec["primes"][p]["ratio_odd"]]
    root = pmul(rho, S_CLAIM, PQ)
    rec["primes"][p]["root_from_ratio"] = fs(root)
    rec["primes"][p]["root_matches_astra_up_to_sign"] = same(root, astra[p][1]) or same(root, neg(astra[p][1]))
    rec["primes"][p]["c_matches_astra"] = same([Fraction(x) for x in rec["primes"][p]["c"]], astra[p][0])
    rec["primes"][p]["c_not_rational"] = any(Fraction(x) != 0 for x in rec["primes"][p]["c"][1:])
# discriminant of P and the index: 137 divides the index of Z[t]
def disc4(P):
    # discriminant via resultant of P and P' (Sylvester determinant, exact)
    import itertools
    a = [Fraction(x) for x in P][::-1]
    dp = [Fraction(len(P) - 1 - i) * a[i] for i in range(len(a) - 1)]
    m_, n_ = len(a) - 1, len(dp) - 1
    N = m_ + n_
    S = []
    for i in range(n_):
        S.append([Fraction(0)] * i + a + [Fraction(0)] * (N - i - len(a)))
    for i in range(m_):
        S.append([Fraction(0)] * i + dp + [Fraction(0)] * (N - i - len(dp)))
    # determinant by elimination
    M = [r[:] for r in S]
    det = Fraction(1)
    for c in range(N):
        p = next((i for i in range(c, N) if M[i][c] != 0), None)
        if p is None:
            return 0
        if p != c:
            M[c], M[p] = M[p], M[c]
            det = -det
        det *= M[c][c]
        for i in range(c + 1, N):
            f = M[i][c] / M[c][c]
            if f:
                M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    res = det
    deg = len(P) - 1
    return int(res * (-1) ** (deg * (deg - 1) // 2))
dP = disc4(PQ)
rec["disc_P"] = dP
rec["disc_P_div_137_sq"] = dP % (137 * 137) == 0
results["Q4"] = rec
check("B_Q4_single_copy_and_cyclic", rec["single_copy_dims_ok"] and rec["cyclic"] and rec["b7_minpoly_ok"]
      and rec["krylov_spans_odd"], {k: rec[k] for k in ("dim_1", "dim_-1", "b7_minpoly_on_factor")})
check("B_Q4_c13_equals_Astra_and_claimed_root", rec["c13_equals_astra"] and rec["claimed_root_squares_to_c13"])
check("B_Q4_Phi13_sq_equals_s_sq_on_restricted_operator", rec["Phi13_sq_equals_s_of_B7_sq_on_operator"]
      and all(rec["primes"][p]["Phi2_equals_c_on_both_orientations"] for p in PR))
check("B_Q4_eigenlines_pm_s", rec["Phi13_eigenline_1"] and rec["Phi13_eigenline_-1"] and rec["s_nonzero_so_eigenvalues_distinct"])
check("B_Q4_s_and_c_algebraic_integers", rec["s_algebraic_integer"] and all(rec["primes"][p]["c_algebraic_integer"] for p in PR))
check("B_Q4_ratio_in_F_same_both_orientations", all(rec["primes"][p]["ratio_same_on_both_orientations"]
                                                    and rec["primes"][p]["c_p_equals_ratio_sq_times_c_q"]
                                                    and rec["primes"][p]["c_p_c_q_equals_e_sq"] for p in ("19", "41")))
check("B_Q4_roots_19_41_match_Astra", all(rec["primes"][p]["root_matches_astra_up_to_sign"]
                                          and rec["primes"][p]["c_matches_astra"] for p in ("19", "41")))
check("B_Q4_commutant_FxF_rulings_integral", rec["all_good_ops_act_by_F_on_eigenlines"]
      and rec["ruling_eigenvalues_integral"] and rec["iota_exchanges_labels"])
check("B_Q4_c_not_rational", not rec["c13_in_Q"] and all(rec["primes"][p]["c_not_rational"] for p in ("19", "41")))

# ---------------- Z2: quadratic factor t^2 - 132, zero at 13 ----------------
PZ = [-132, 0, 1]
rec, spaces, v, Kv = analyse("Z2", None, PZ, [("B11", 2), ("T61", -2)], [Fraction(x) for x in PZ])
z = rec["primes"]
rec["c19_is_square_7_plus_t_over_2"] = same([Fraction(x) for x in z["19"]["c"]],
                                            pmul([7, Fraction(1, 2)], [7, Fraction(1, 2)], PZ))
results["Z2"] = rec
check("B_Z2_zero_case", rec["single_copy_dims_ok"] and z["13"]["zero"] and z["13"]["vanishes_on_factor"]
      and rec["base_prime"] == "19" and z["41"]["ratio_same_on_both_orientations"]
      and z["41"]["c_p_c_q_equals_e_sq"] and rec["c19_is_square_7_plus_t_over_2"],
      {"c19": z["19"]["c"], "c41": z["41"]["c"]})

# ---------------- rational single-copy factors ----------------
for tag, trip in (("N1", (-4, 4, 10)), ("Z1", (0, -4, -10))):
    rec, spaces, v, Kv = analyse(tag, None, [-trip[0], 1], [("B11", trip[1]), ("T61", trip[2])], [-trip[0], 1])
    results[tag] = rec
    pr = rec["primes"]
    nz = [p for p in PR if not pr[p]["zero"]]
    vals = {p: Fraction(pr[p]["c"][0]) for p in nz}
    def sqf(x):
        x = int(x)
        s_, f_ = 1, 2
        while f_ * f_ <= x:
            while x % (f_ * f_) == 0:
                x //= f_ * f_
            f_ += 1
        return x
    rec["squarefree"] = {p: sqf(vals[p]) for p in nz}
    rec["values"] = {p: str(vals[p]) for p in nz}
    check(f"B_{tag}_rational_constant_class", rec["single_copy_dims_ok"]
          and len(set(rec["squarefree"].values())) == 1
          and all(pr[p]["c_p_c_q_equals_e_sq"] and pr[p]["ratio_same_on_both_orientations"]
                  for p in nz if p != rec["base_prime"])
          and all(pr[p]["vanishes_on_factor"] for p in PR if pr[p]["zero"]),
          {"values": rec["values"], "squarefree": rec["squarefree"], "base": rec["base_prime"]})

INFO["results"] = results
INFO["seconds"] = round(time.time() - T0, 2)
OUT.write_text(json.dumps({"checks": CHECKS, "all_hold": all(CHECKS.values()), "info": INFO}, indent=1,
                          default=str) + "\n", encoding="utf-8")
print("all_hold", all(CHECKS.values()), "seconds", INFO["seconds"])
sys.exit(0 if all(CHECKS.values()) else 1)
