"""Replay of the exceptional flag line and of the old 15a control line.

Standard library only, exact rational arithmetic. Inputs (read only, package data/): OPS13.json, OPS19.json,
OPS41_LIGHT.json, PLACE3.json, PLACE5.json, PLACE47.json, FLAGS177.json.

Checks:
  E1  the Frobenius traces of 30a1 and 15a1 by point counting, with their discriminant supports;
  E2  E0 = {f : Swap f = -f, B7 f = 2 f, B11 f = -22 f} is a line over Q;
  E3  every operator acts on E0 by the value fixed by 30a (a_p^2 - 2p at inert p, a_p on each ruling at split p,
      a_61 at 61, -a_3 for tau3, a_5 for tau5), and iota acts by +1;
  E4  E0 is weighted-orthogonal to the pullbacks of vertex functions (so it lies in the new quotient N);
  E5  the archived 116-value vector, extended by f(Swap x) = -f(x), spans E0;
  E6  the same for the 15a line {Swap f = -f, B7 f = -14 f, B11 f = -6 f} (a line, values fixed by 15a, iota +1),
      which is NOT orthogonal to the vertex pullbacks (it is old).
usage: python -I -B replay/replay_flag_line.py OUT.json
"""
import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from qlib import nullspace  # noqa: E402

T0 = time.time()
DATA = Path(__file__).resolve().parents[1] / "data"
out_path = Path(sys.argv[1])


def load(name):
    return json.loads((DATA / name).read_bytes())


d13, d19, d41 = load("OPS13.json"), load("OPS19.json"), load("OPS41_LIGHT.json")
ids = [tuple(v) for v in d13["ids"]]
n = len(ids)
sw, io = d13["swap"], d13["iota"]
w = [F(x) for x in d13["weights"]]


def sparse(rows):
    return [{j: v for j, v in row} for row in rows]


def local(p, key):
    return sparse(load(f"PLACE{p}.json")["operators"][key])


ops = {"B7": sparse(d13["B7"]), "B11": sparse(d13["B11"]), "T61": sparse(d13["T61"]),
       "tau3": local(3, "0"), "tau5": local(5, "0"),
       "T13P": sparse(d13["TP"]), "T13P'": sparse(d13["TPprime"]),
       "T19P": sparse(d19["TQ"]), "T19P'": sparse(d19["TQprime"]),
       "T41P": sparse(d41["TQ"]), "T41P'": sparse(d41["TQprime"]),
       "T47-": local(47, "-1"), "T47+": local(47, "1")}
checks, info = {}, {}


def apply(M, f):
    return [sum(v * f[j] for j, v in row.items()) for row in M]


def eig(M, v):
    Mv = apply(M, v)
    k = next(i for i in range(n) if v[i] != 0)
    lam = Mv[k] / v[k]
    return lam if all(Mv[i] == lam * v[i] for i in range(n)) else None


# ---- E1: Frobenius traces by point counting on the minimal models ----
CURVES = {"15a1": [1, 1, 1, -10, -10], "30a1": [1, 0, 1, 1, 2]}


def disc(a):
    a1, a2, a3, a4, a6 = a
    b2, b4, b6 = a1 * a1 + 4 * a2, 2 * a4 + a1 * a3, a3 * a3 + 4 * a6
    b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
    return -b2 * b2 * b8 - 8 * b4 ** 3 - 27 * b6 * b6 + 9 * b2 * b4 * b6


def support(N):
    N, ps, p = abs(N), [], 2
    while p * p <= N:
        if N % p == 0:
            ps.append(p)
            while N % p == 0:
                N //= p
        p += 1
    return ps + ([N] if N > 1 else [])


def ap(a, p):
    a1, a2, a3, a4, a6 = a
    cnt = sum(1 for x in range(p) for y in range(p)
              if (y * y + a1 * x * y + a3 * y - x ** 3 - a2 * x * x - a4 * x - a6) % p == 0)
    return p - cnt


PR = [2, 3, 5, 7, 11, 13, 17, 19, 41, 47, 61]
AP = {c: {p: ap(a, p) for p in PR} for c, a in CURVES.items()}
info["a_p"] = AP
checks["E1_disc_supports"] = support(disc(CURVES["30a1"])) == [2, 3, 5] and support(disc(CURVES["15a1"])) == [3, 5]
checks["E1_30a_table"] = [AP["30a1"][p] for p in PR] == [-1, 1, -1, -4, 0, 2, 6, -4, -6, 0, -10]


def predicted(c):
    a = AP[c]
    e = {"B7": a[7] ** 2 - 14, "B11": a[11] ** 2 - 22, "T61": a[61], "tau3": -a[3], "tau5": a[5]}
    for p in (13, 19, 41):
        e[f"T{p}P"] = e[f"T{p}P'"] = a[p]
    e["T47-"] = e["T47+"] = a[47]
    return e


# ---- Swap-odd coordinates ----
reps = [i for i in range(n) if i < sw[i]]
info["swap_fixed_points"] = sum(1 for i in range(n) if sw[i] == i)
info["swap_orbits_of_size_two"] = len(reps)


def basis_vec(i):
    f = [F(0)] * n
    f[i], f[sw[i]] = F(1), F(-1)
    return f


B = [basis_vec(i) for i in reps]
vertices = sorted({(j, s) for (j, s, r) in ids})
vp = {x: k for k, x in enumerate(vertices)}


def vertex_pullback(k):
    f = [F(0)] * n
    for i, (j, s, r) in enumerate(ids):
        f[i] += 1 if vp[(j, s)] == k else 0
        f[i] -= 1 if vp[ids[sw[i]][:2]] == k else 0
    return f


olds = [vertex_pullback(k) for k in range(len(vertices))]


def line(b7, b11):
    cols = []
    for b in B:
        r7 = apply(ops["B7"], b)
        r11 = apply(ops["B11"], b)
        cols.append([x - b7 * y for x, y in zip(r7, b)] + [x - b11 * y for x, y in zip(r11, b)])
    rows = [list(r) for r in zip(*cols)]
    ker = nullspace(rows, len(B))
    vecs = [[sum(c[k] * B[k][i] for k in range(len(B))) for i in range(n)] for c in ker]
    return vecs


def values(v):
    vals = {k: eig(M, v) for k, M in ops.items()}
    vals["swap"] = -1 if [v[sw[i]] for i in range(n)] == [-x for x in v] else None
    vals["iota"] = 1 if [v[io[i]] for i in range(n)] == v else (-1 if [v[io[i]] for i in range(n)] == [-x for x in v] else None)
    return vals


def orth_old(v):
    return all(sum(w[i] * v[i] * g[i] for i in range(n)) == 0 for g in olds)


for tag, curve, (b7, b11), want_new in (("E", "30a1", (2, -22), True), ("C", "15a1", (-14, -6), False)):
    vecs = line(b7, b11)
    checks[f"{tag}2_line_over_Q_{curve}"] = len(vecs) == 1
    v = vecs[0]
    vals = values(v)
    info[f"values_{curve}"] = {k: (None if x is None else str(x)) for k, x in vals.items()}
    exp = predicted(curve)
    checks[f"{tag}3_values_fixed_by_{curve}"] = all(vals[k] == exp[k] for k in exp) and vals["iota"] == 1 and vals["swap"] == -1
    checks[f"{tag}4_{'orthogonal' if want_new else 'not_orthogonal'}_to_vertex_pullbacks"] = orth_old(v) == want_new
    if tag == "E":
        E0 = v

# ---- E5: the archived vector ----
arch = load("FLAGS177.json")["line_30a_vector_on_representatives"]
where = {v: i for i, v in enumerate(ids)}
vec = [None] * n
conflict = 0
for key, val in arch:
    x = where[tuple(key)]
    for y, s in ((x, 1), (sw[x], -1)):
        z = s * F(val)
        conflict += vec[y] is not None and vec[y] != z
        vec[y] = z
vec = [F(0) if a is None else a for a in vec]
info["archived_values"] = len(arch)
info["archived_support_after_extension"] = sum(1 for a in vec if a)
k = next(i for i in range(n) if E0[i] != 0)
ratio = vec[k] / E0[k]
checks["E5_archived_vector_spans_E0"] = conflict == 0 and ratio != 0 and all(vec[i] == ratio * E0[i] for i in range(n))
res = {"checks": checks, "all_pass": all(checks.values()), "info": info, "seconds": round(time.time() - T0, 3)}
out_path.parent.mkdir(parents=True, exist_ok=True)
out_path.write_text(json.dumps(res, indent=1) + "\n", encoding="ascii")
print("PASS" if res["all_pass"] else "FAIL", {k: v for k, v in checks.items()})
sys.exit(0 if res["all_pass"] else 1)
