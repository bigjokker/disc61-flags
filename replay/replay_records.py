"""Binding checks for the four data files that no other replay reads, and for the shared flag coordinates.

Standard library only, exact arithmetic. Inputs (read only, package data/): ENDPOINTS.json, FLAGS5.json, FLAGS177.json,
OPS5.json, OPS13.json, MAPS_R179.json, OLD_THREE.json, ALG179.json.
Checks:
  K1  FLAGS177 and OPS13 list the same 320 flag ids, Swap and iota (the operator files use the flag coordinates of the
      flag construction);
  K2  FLAGS5 and OPS5 list the same 46 conductor-5 flag ids, Swap and iota;
  K3  ENDPOINTS: 60 integral symmetric positive definite 4 x 4 Gram matrices, each of determinant 13,725 and even
      diagonal; 126 edges; the vertex classes used in the flag ids of OPS13 are exactly 0..59;
  K4  OLD_THREE (summary of the second construction of the maps at 3) agrees with the counts of the first
      construction: 60 and 13 classes, 320 source and 46 target flags, and the ranks 46, 46, 91 of alpha, beta and
      (alpha | beta) recomputed here from MAPS_R179 (a rank modulo a prime is a lower bound; the upper bounds are the
      46 columns and the kernel vector (1, -1), since alpha 1 = beta 1);
  K5  ALG179 is a computation record: it is read, its 109 boolean checks are counted and reported, and it is not used
      as evidence for any theorem.
usage: python -I -B replay/replay_records.py OUT.json
"""
import json
import sys
from fractions import Fraction
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
PRIME = 1000003


def load(name):
    return json.loads((DATA / name).read_bytes())


res = {"checks": {}}


def record(name, cond, detail=None):
    res["checks"][name] = {"pass": bool(cond)}
    if detail is not None:
        res["checks"][name]["detail"] = detail


def det(m):
    a = [[Fraction(x) for x in row] for row in m]
    n, d = len(a), Fraction(1)
    for k in range(n):
        p = next((i for i in range(k, n) if a[i][k] != 0), None)
        if p is None:
            return Fraction(0)
        if p != k:
            a[k], a[p] = a[p], a[k]
            d = -d
        d *= a[k][k]
        for i in range(k + 1, n):
            c = a[i][k] / a[k][k]
            if c:
                a[i] = [x - c * y for x, y in zip(a[i], a[k])]
    return d


def rank_mod(rows, p=PRIME):
    a = [[x % p for x in r] for r in rows]
    r = 0
    ncol = len(a[0]) if a else 0
    for c in range(ncol):
        piv = next((i for i in range(r, len(a)) if a[i][c]), None)
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        inv = pow(a[r][c], -1, p)
        a[r] = [x * inv % p for x in a[r]]
        for i in range(len(a)):
            if i != r and a[i][c]:
                f = a[i][c]
                a[i] = [(x - f * y) % p for x, y in zip(a[i], a[r])]
        r += 1
    return r


def dense(sp, ncols):
    """Rows given as dicts or [col, val] lists -> dense integer rows."""
    out = []
    for row in sp:
        d = [0] * ncols
        items = row.items() if isinstance(row, dict) else row
        for c, v in items:
            d[int(c)] += int(v)
        out.append(d)
    return out


def main():
    out = Path(sys.argv[1])
    f177, o13 = load("FLAGS177.json"), load("OPS13.json")
    record("K1_flag_coordinates_shared", all(f177[k] == o13[k] for k in ("ids", "swap", "iota"))
           and len(o13["ids"]) == 320)
    f5, o5 = load("FLAGS5.json"), load("OPS5.json")
    record("K2_conductor5_coordinates_shared", all(f5[k] == o5[k] for k in ("ids", "swap", "iota"))
           and len(o5["ids"]) == 46)
    e = load("ENDPOINTS.json")
    grams = e["grams"]
    ok_g = (len(grams) == 60 and all(len(g) == 4 and all(len(r) == 4 for r in g) for g in grams)
            and all(g[i][j] == g[j][i] and isinstance(g[i][j], int) for g in grams for i in range(4) for j in range(4))
            and all(g[i][i] % 2 == 0 for g in grams for i in range(4)))
    dets = sorted({int(det(g)) for g in grams}) if ok_g else []
    pd = ok_g and all(det([r[:k] for r in g[:k]]) > 0 for g in grams for k in range(1, 5))
    js = sorted({t[0] for t in o13["ids"]})
    record("K3_vertex_grams", ok_g and dets == [13725] and pd and e["edge_count"] == 126 == len(e["endpoints"])
           and e["vertex_count"] == 60 and js == list(range(60)),
           {"determinants": dets, "positive_definite": pd, "edges": len(e["endpoints"]), "vertex_classes_in_ids": len(js)})
    mp, old = load("MAPS_R179.json"), load("OLD_THREE.json")
    A, B = dense(mp["A"], 46), dense(mp["B"], 46)
    ra, rb = rank_mod(A), rank_mod(B)
    rab = rank_mod([a + b for a, b in zip(A, B)])
    ones_equal = all(sum(a) == sum(b) for a, b in zip(A, B))
    record("K4_second_construction_counts", old["classes"] == [60, 13] and old["source_flags"] == 320 == len(A)
           and old["target_flags"] == 46 and old["native_rows_matched"] == [320, 320]
           and old["ranks"] == [ra, rb, rab] == [46, 46, 91] and ones_equal,
           {"ranks_mod_p": [ra, rb, rab], "alpha_1_equals_beta_1": ones_equal})
    alg = load("ALG179.json")
    bc = alg.get("boolean_checks")
    n_bool = bc if isinstance(bc, int) else (len(bc) if hasattr(bc, "__len__") else None)
    record("K5_record_read", n_bool == 109 and alg.get("all_boolean_checks_hold") is True,
           {"boolean_checks": n_bool, "used_as_evidence": False})
    res["all_pass"] = all(v["pass"] for v in res["checks"].values())
    out.write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8")
    print("all_pass", res["all_pass"])
    return 0 if res["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
