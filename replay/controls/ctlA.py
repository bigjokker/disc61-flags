"""Control A: the doubled factors (Theorem 6.4) checked from the stored native operators.

Independent of the first construction's code: the conductor-5 eigenlines are recomputed here from OPS5 by exact
nullspaces; the maps A (alpha), B (beta), tau3 and tau5 are read from MAPS_R179.json; the conductor-15 operators
from OPS13/19/41.
Tests (all exact):
  C1  intertwining of A and B with every stored good operator, labels uncrossed; crossed labels fail;
  C2  the label-free identity Phi_p^2 = R_p^2 - 4 B_p (T_P T_P' = T_P' T_P = B_p) at both levels, p = 13, 19;
  C3  weighted self-adjointness of each ruling (used for the zero case);
  C4  reversed transport A o iota_5: labels cross, Phi anticommutes, Phi^2 still commutes;
  C5  twisted transports (orientation error on one class; sign twist on one class): falsified;
  C6  quotient: A, B map vertex differences to vertex differences; A*, B* map them back (weighted complement);
  C7  conductor-5 new quotient 3 + 3, each triple a line per orientation (own nullspaces);
  C8  conductor-15 J-eigenspaces on the weighted complement = span(A f, B f) (dimension 2 by a mod-p bound plus
      two exact solutions); the equal-squares scalars at 13, 19 (both levels) and 41 (conductor 15, both copies);
      the zero case; tau3 is not scalar on a plane (prime 3 is exceptional); the 30a line.
Native Python, standard library only. Writes the output file given as argument. Exit 0 iff every check holds.
"""
import ctypes
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

T0 = time.time()
sys.path.insert(0, str(Path(__file__).resolve().parent))
from libctl import (ROOT, load, sparse, perm, mul, lin, equal, apply, transpose, is_multiple, parametrize, embed,
                    op_rows_in_params, rank_mod, nullspace, primitive, vertex_data, is_vertex_difference,
                    old_orthogonality_rows, frac_rows_to_int)

HERE = Path(__file__).resolve().parent
OUT = Path(sys.argv[1]).resolve()  # repository copy: output path argument (was data/CTLA.json)
CHECKS, INFO = {}, {}


def check(name, ok, detail=None):
    CHECKS[name] = bool(ok)
    if detail is not None:
        INFO[name] = detail
    print(("ok   " if ok else "FAIL ") + name, flush=True)


try:
    INFO["console_window_is_null"] = ctypes.windll.kernel32.GetConsoleWindow() == 0
except Exception as exc:  # not Windows
    INFO["console_window_is_null"] = f"n/a ({exc})"

P13 = "data/OPS13.json"
P19 = "data/OPS19.json"
P41 = "data/OPS41_LIGHT.json"
P5 = "data/OPS5.json"
PM = "data/MAPS_R179.json"
o13, o19, o41, o5, mp = (load(p) for p in (P13, P19, P41, P5, PM))
import hashlib
INFO["inputs_sha256"] = {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in (P13, P19, P41, P5, PM)}

ids15 = [tuple(x) for x in o13["ids"]]
ids5 = [tuple(x) for x in o5["ids"]]
n, m = len(ids15), len(ids5)
check("ids_match_maps", ids15 == [tuple(x) for x in mp["ids15"]] and ids5 == [tuple(x) for x in mp["ids5"]],
      [n, m])
W15 = [Fraction(w) for w in o13["weights"]]
W5 = [Fraction(w) for w in o5["weights"]]
check("weights_match_maps", W15 == [Fraction(w) for w in mp["weights15"]] and W5 == [Fraction(w) for w in mp["weights5"]])

X15 = {"B7": sparse(o13["B7"]), "B11": sparse(o13["B11"]), "T61": sparse(o13["T61"]),
       "TP13": sparse(o13["TP"]), "TPp13": sparse(o13["TPprime"]), "B13": sparse(o13["B13"]),
       "TP19": sparse(o19["TQ"]), "TPp19": sparse(o19["TQprime"]), "B19": sparse(o19["BQ"]),
       "swap": perm(o13["swap"]), "iota": perm(o13["iota"]), "tau5": perm(mp["tau5"])}
T41, Tp41 = sparse(o41["TQ"]), sparse(o41["TQprime"])
ops5 = o5["ops"]
X5 = {k: sparse(ops5[k]) for k in ("B7", "B11", "T61", "TP13", "TPp13", "B13", "TP19", "TPp19", "B19", "tau5")}
X5["swap"], X5["iota"] = perm(o5["swap"]), perm(o5["iota"])
A, B = sparse(mp["A"]), sparse(mp["B"])
tau3 = perm(mp["tau3"])

# ---------------- C1: intertwining ----------------
inter = {}
for k in X15:
    inter[k] = [equal(mul(X15[k], A), mul(A, X5[k])), equal(mul(X15[k], B), mul(B, X5[k]))]
check("C1_intertwine_all_stored_good_operators", all(all(v) for v in inter.values()), inter)
crossed = {p: [equal(mul(X15["TP" + p], A), mul(A, X5["TPp" + p])),
               equal(mul(X15["TP" + p], B), mul(B, X5["TPp" + p]))] for p in ("13", "19")}
check("C1_crossed_labels_fail", not any(any(v) for v in crossed.values()), crossed)
check("C1_tau3_exchanges_copies", equal(mul(tau3, A), B) and equal(mul(tau3, B), A))
check("C1_row_sums_two", all(sum(r.values()) == 2 for r in A) and all(sum(r.values()) == 2 for r in B))

# ---------------- C2: label-free identity ----------------
def phi(X, p):
    return lin((1, X["TP" + p]), (-1, X["TPp" + p]))


def rr(X, p):
    return lin((1, X["TP" + p]), (1, X["TPp" + p]))


lf = {}
for lvl, X in (("15", X15), ("5", X5)):
    for p in ("13", "19"):
        TP, TPp, Bp = X["TP" + p], X["TPp" + p], X["B" + p]
        prod1, prod2 = mul(TP, TPp), mul(TPp, TP)
        F, R = phi(X, p), rr(X, p)
        lf[f"{lvl}:{p}"] = {"TP_TPp_eq_B": equal(prod1, Bp), "TPp_TP_eq_B": equal(prod2, Bp),
                            "Phi2_eq_R2_minus_4B": equal(mul(F, F), lin((1, mul(R, R)), (-4, Bp)))}
check("C2_label_free_Phi2_identity", all(all(v.values()) for v in lf.values()), lf)
phi15 = {p: phi(X15, p) for p in ("13", "19")}
phi15["41"] = lin((1, T41), (-1, Tp41))
phi5 = {p: phi(X5, p) for p in ("13", "19")}
sq_inter = {p: [equal(mul(mul(phi15[p], phi15[p]), M), mul(M, mul(phi5[p], phi5[p]))) for M in (A, B)]
            for p in ("13", "19")}
check("C2_Phi2_intertwines_both_maps", all(all(v) for v in sq_inter.values()), sq_inter)
check("C2_41_rulings_commute", equal(mul(T41, Tp41), mul(Tp41, T41)))

# ---------------- C3: self-adjointness ----------------
def balanced(X, w):
    return all(w[x] * v == w[y] * X[y].get(x, 0) for x, r in enumerate(X) for y, v in r.items())


sa = {"15:" + k: balanced(M, W15) for k, M in (("TP13", X15["TP13"]), ("TPp13", X15["TPp13"]), ("TP19", X15["TP19"]),
                                               ("TPp19", X15["TPp19"]), ("TP41", T41), ("TPp41", Tp41))}
sa.update({"5:" + k: balanced(X5[k], W5) for k in ("TP13", "TPp13", "TP19", "TPp19")})
check("C3_rulings_self_adjoint_weighted", all(sa.values()), sa)

# ---------------- C4: reversed transport ----------------
Arev = mul(A, X5["iota"])
rev = {}
for p in ("13", "19"):
    rev[p] = {"labels_cross": equal(mul(X15["TP" + p], Arev), mul(Arev, X5["TPp" + p])),
              "uncrossed_fails": not equal(mul(X15["TP" + p], Arev), mul(Arev, X5["TP" + p])),
              "Phi_anticommutes": equal(mul(phi15[p], Arev), lin((-1, mul(Arev, phi5[p])))),
              "Phi2_commutes": equal(mul(mul(phi15[p], phi15[p]), Arev), mul(Arev, mul(phi5[p], phi5[p])))}
check("C4_reversed_transport_squares_survive_labels_cross", all(all(v.values()) for v in rev.values()), rev)

# ---------------- C5: twisted transports (falsifying controls) ----------------
# A class with an improper automorphism (iota fixes its flags) makes an orientation error invisible, so the
# orientation-error control uses the first class on which iota acts without fixed points.
fixed_classes = sorted({ids15[x][0] for x in range(n) if o13["iota"][x] == x})
cls1 = next(ids15[x][0] for x in range(n) if o13["iota"][x] != x)
INFO["C5_classes"] = {"iota_fixed_flag_classes": fixed_classes, "orientation_error_class": cls1,
                      "sign_twist_class": ids15[0][0]}
Atw = [Arev[x] if ids15[x][0] == cls1 else A[x] for x in range(n)]          # orientation error on one class
Atw0 = [Arev[x] if ids15[x][0] == ids15[0][0] else A[x] for x in range(n)]  # same error on class 0 (invisible)
INFO["C5_orientation_error_on_iota_fixed_class0_is_invisible"] = equal(Atw0, A)
Achi = [{y: -v for y, v in A[x].items()} if ids15[x][0] == ids15[0][0] else A[x] for x in range(n)]  # sign twist
tw = {}
for name, M in (("orientation_error_one_class", Atw), ("sign_twist_class0", Achi)):
    tw[name] = {k: equal(mul(X15[k], M), mul(M, X5[k])) for k in ("B7", "B11", "T61", "B13", "swap", "iota")}
    tw[name]["Phi13_sq"] = equal(mul(mul(phi15["13"], phi15["13"]), M), mul(M, mul(phi5["13"], phi5["13"])))
    tw[name]["Phi19_sq"] = equal(mul(mul(phi15["19"], phi15["19"]), M), mul(M, mul(phi5["19"], phi5["19"])))
INFO["C5_twisted_identities"] = tw
check("C5_twisted_transports_fail_Phi2_and_B7",
      all(not tw[k]["Phi13_sq"] and not tw[k]["Phi19_sq"] and not tw[k]["B7"] for k in tw))

# ---------------- C6: quotient and weighted complement ----------------
verts15, head15, tail15 = vertex_data(ids15, o13["swap"])
verts5, head5, tail5 = vertex_data(ids5, o5["swap"])
nv15, nv5 = len(verts15), len(verts5)
INFO["vertices"] = [nv15, nv5]


def dcol(head, tail, nflags, v):
    return [(1 if head[x] == v else 0) - (1 if tail[x] == v else 0) for x in range(nflags)]


AT, BT = transpose(A, m), transpose(B, m)


def adjoint(MT, u):  # M* u = W5^-1 M^T W15 u
    wu = [W15[x] * u[x] for x in range(n)]
    return [apply([MT[y]], wu)[0] / W5[y] for y in range(m)]


q = {"A_old_to_old": all(is_vertex_difference(apply(A, dcol(head5, tail5, m, v)), head15, tail15, nv15)
                         for v in range(nv5)),
     "B_old_to_old": all(is_vertex_difference(apply(B, dcol(head5, tail5, m, v)), head15, tail15, nv15)
                         for v in range(nv5)),
     "Astar_old_to_old": all(is_vertex_difference(adjoint(AT, dcol(head15, tail15, n, v)), head5, tail5, nv5)
                             for v in range(nv15)),
     "Bstar_old_to_old": all(is_vertex_difference(adjoint(BT, dcol(head15, tail15, n, v)), head5, tail5, nv5)
                             for v in range(nv15)),
     "negative_control_basis_vector_rejected": not is_vertex_difference([1] + [0] * (n - 1), head15, tail15, nv15)}
check("C6_quotient_and_complement_preserved", all(q.values()), q)
check("C6_A_commutes_with_swap_and_iota", inter["swap"] == [True, True] and inter["iota"] == [True, True])

# ---------------- C7: conductor-5 lines ----------------
TRIPLES = [(-6, -10, 6), (-6, 5, 1), (2, -10, -2)]
f5 = {}
dims5 = {}
for eps in (1, -1):
    reps, coord = parametrize(o5["swap"], o5["iota"], eps)
    orth = frac_rows_to_int(old_orthogonality_rows(head5, tail5, W5, nv5, reps, coord))
    k = len(reps)
    dense = lambda rows: [[r.get(i, 0) for i in range(k)] for r in rows]
    newdim = len(nullspace(dense(orth), k))
    dims5[eps] = {"endpoint_odd": k, "new": newdim}
    for t in TRIPLES:
        rows = orth[:]
        for name, lam in zip(("B7", "B11", "T61"), t):
            rows += op_rows_in_params(X5[name], reps, coord, lam)
        ns = nullspace(dense(rows), k)
        f5[(t, eps)] = [primitive(embed(coord, c, m)) for c in ns]
check("C7_conductor5_new_is_3_plus_3", dims5[1]["new"] == 3 and dims5[-1]["new"] == 3, dims5)
check("C7_each_triple_one_line_per_orientation", all(len(v) == 1 for v in f5.values()),
      {f"{t}:{e}": len(v) for (t, e), v in f5.items()})
agree = {}
for s in mp["systems"]:
    t = tuple(s["triple"])
    for eps, key in ((1, "even"), (-1, "odd")):
        agree[f"{t}:{key}"] = is_multiple(s[key]["f5"], f5[(t, eps)][0]) is not None
check("C7_lines_agree_with_LFable_vectors_up_to_scalar", all(agree.values()), agree)

# ---------------- C8: conductor-15 planes and Theorem D ----------------
plane = {}
for eps in (1, -1):
    reps, coord = parametrize(o13["swap"], o13["iota"], eps)
    k = len(reps)
    orth = frac_rows_to_int(old_orthogonality_rows(head15, tail15, W15, nv15, reps, coord))
    INFO[f"C8_endpoint_odd_dim_{eps}"] = k
    INFO[f"C8_new_dim_upper_bound_mod_p_{eps}"] = k - rank_mod(orth, k)
    for t in TRIPLES:
        rows = orth[:]
        for name, lam in zip(("B7", "B11", "T61"), t):
            rows += op_rows_in_params(X15[name], reps, coord, lam)
        plane[(t, eps)] = k - rank_mod(rows, k)


def inner_old(v):  # D^T W v
    out = [Fraction(0)] * nv15
    for x in range(n):
        out[head15[x]] += W15[x] * v[x]
        out[tail15[x]] -= W15[x] * v[x]
    return out


thmD = {}
ok_all = True
for t in TRIPLES:
    for eps in (1, -1):
        f = f5[(t, eps)][0]
        af, bf = apply(A, f), apply(B, f)
        rec = {"nullity_mod_p": plane[(t, eps)]}
        eig = all(apply(X15[nm], af) == [lam * x for x in af] and apply(X15[nm], bf) == [lam * x for x in bf]
                  for nm, lam in zip(("B7", "B11", "T61"), t))
        sym = (apply(X15["swap"], af) == [-x for x in af] and apply(X15["iota"], af) == [eps * x for x in af]
               and apply(X15["swap"], bf) == [-x for x in bf] and apply(X15["iota"], bf) == [eps * x for x in bf])
        orth = all(x == 0 for x in inner_old(af)) and all(x == 0 for x in inner_old(bf))
        indep = is_multiple(af, bf) is None and any(af) and any(bf)
        rec["exact_solutions_independent"] = eig and sym and orth and indep
        rec["plane_equals_eigenspace"] = rec["exact_solutions_independent"] and plane[(t, eps)] == 2
        # Theorem D scalars
        for p in ("13", "19"):
            c5 = is_multiple(apply(phi5[p], apply(phi5[p], f)), f)
            ca = is_multiple(apply(phi15[p], apply(phi15[p], af)), af)
            cb = is_multiple(apply(phi15[p], apply(phi15[p], bf)), bf)
            r5 = is_multiple(apply(rr(X5, p), f), f)
            ra = is_multiple(apply(rr(X15, p), af), af)
            rb = is_multiple(apply(rr(X15, p), bf), bf)
            rec[f"c{p}"] = [str(c5), str(ca), str(cb)]
            rec[f"R{p}"] = [str(r5), str(ra), str(rb)]
            rec[f"D{p}"] = c5 is not None and c5 == ca == cb and r5 is not None and r5 == ra == rb
        c41a = is_multiple(apply(phi15["41"], apply(phi15["41"], af)), af)
        c41b = is_multiple(apply(phi15["41"], apply(phi15["41"], bf)), bf)
        R41 = lin((1, T41), (1, Tp41))
        r41a, r41b = is_multiple(apply(R41, af), af), is_multiple(apply(R41, bf), bf)
        rec["c41_both_copies"] = [str(c41a), str(c41b)]
        rec["R41_both_copies"] = [str(r41a), str(r41b)]
        rec["D41"] = c41a is not None and c41a == c41b and r41a is not None and r41a == r41b
        rec["tau3_swaps_copies_not_scalar"] = apply(tau3, af) == bf and is_multiple(apply(tau3, af), af) is None
        rec["tau5_scalar"] = [str(is_multiple(apply(X15["tau5"], af), af)), str(is_multiple(apply(X5["tau5"], f), f))]
        # zero case: Phi vanishes outright when its square does (self-adjointness)
        rec["zero_cases"] = {}
        for p, F in (("13", phi15["13"]), ("19", phi15["19"]), ("41", phi15["41"])):
            sqv = rec["c41_both_copies"][0] if p == "41" else rec[f"c{p}"][1]
            if sqv == "0":
                rec["zero_cases"][p] = not any(apply(F, af)) and not any(apply(F, bf))
        thmD[f"{t}:{'even' if eps == 1 else 'odd'}"] = rec
        ok_all &= (rec["plane_equals_eigenspace"] and rec["D13"] and rec["D19"] and rec["D41"]
                   and rec["tau3_swaps_copies_not_scalar"] and all(rec["zero_cases"].values()))
check("C8_planes_and_TheoremD_13_19_41", ok_all, thmD)
# the same scalar on both orientations
same = all(thmD[f"{t}:even"][f"c{p}"] == thmD[f"{t}:odd"][f"c{p}"] for t in TRIPLES for p in ("13", "19")) and \
    all(thmD[f"{t}:even"]["c41_both_copies"] == thmD[f"{t}:odd"]["c41_both_copies"] for t in TRIPLES)
check("C8_same_square_both_orientations", same)

# simultaneous ruling eigenvalues on the conductor-5 pair space
pair = {}
for t in TRIPLES:
    fp, fm = f5[(t, 1)][0], f5[(t, -1)][0]
    for p in ("13", "19"):
        TP = X5["TP" + p]
        u, v = apply(TP, fp), apply(TP, fm)
        # coefficients: TP fp = a11 fp + a21 fm ; TP fm = a12 fp + a22 fm  (fp, fm have disjoint iota-parity)
        def coeffs(w):
            ev = [Fraction(x + y, 2) for x, y in zip(w, apply(X5["iota"], w))]
            od = [Fraction(x - y, 2) for x, y in zip(w, apply(X5["iota"], w))]
            return is_multiple(ev, fp) if any(ev) else Fraction(0), is_multiple(od, fm) if any(od) else Fraction(0)
        a11, a21 = coeffs(u)
        a12, a22 = coeffs(v)
        disc = (a11 - a22) ** 2 + 4 * a12 * a21
        c = Fraction(thmD[f"{t}:even"][f"c{p}"][0])
        phi_zero = a12 == 0 and a21 == 0
        pair[f"{t}:{p}"] = {"T_P_matrix": [[str(a11), str(a12)], [str(a21), str(a22)]],
                            "diag_equal": a11 == a22, "Phi_zero": phi_zero,
                            "c": str(c), "eigen_gap_sq": str(disc),
                            "holds": (a11 == a22 and disc == c) or (phi_zero and c == 0)}
check("C8_c_equals_simultaneous_eigenvalue_gap", all(v["holds"] for v in pair.values()), pair)

# 30a line control
v30 = [Fraction(x) for x in mp["controls"]["line30a"]]
ctl30 = {"Phi_zero": {p: not any(apply(phi15[p], v30)) for p in ("13", "19", "41")},
         "Astar_zero": not any(adjoint(AT, v30)), "Bstar_zero": not any(adjoint(BT, v30)),
         "joint_eigen": [str(is_multiple(apply(X15[k], v30), v30)) for k in ("B7", "B11", "T61")],
         "tau3": str(is_multiple(apply(tau3, v30), v30)), "tau5": str(is_multiple(apply(X15["tau5"], v30), v30))}
check("C8_30a_line_Phi_zero_and_3_new", all(ctl30["Phi_zero"].values()) and ctl30["Astar_zero"] and ctl30["Bstar_zero"],
      ctl30)

INFO["seconds"] = round(time.time() - T0, 2)
OUT.write_text(json.dumps({"checks": CHECKS, "all_hold": all(CHECKS.values()), "info": INFO}, indent=1,
                          default=str) + "\n", encoding="utf-8")
print("all_hold", all(CHECKS.values()), "seconds", INFO["seconds"])
sys.exit(0 if all(CHECKS.values()) else 1)
