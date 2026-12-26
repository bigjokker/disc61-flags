"""Replay of the agreement between the two constructions of the local operators on the 320 flags (Section 2.4).

Standard library only. Compares, entry by entry:
  P1  the rulings at 13 of the second construction (PLACE13) with those of the first (OPS13: TP, TPprime);
  P2  the hyperbolic-frame and point/plane constructions at 19, 41 and 47, reporting the label match;
  P3  the partial duals tau3, tau5 of the second construction (PLACE3, PLACE5) with the first (MAPS_R179: tau3,
      tau5);
  P4  for every split prime 13, 19, 41, 47: the two rulings are distinct, have row sums p + 1, and iota conjugates
      one into the other.
usage: python -I -B replay/replay_places.py OUT.json
"""
import json
import sys
import time
from pathlib import Path

T0 = time.time()
DATA = Path(__file__).resolve().parents[1] / "data"


def load(name):
    return json.loads((DATA / name).read_bytes())


def norm(rows):
    return [sorted((int(j), int(v)) for j, v in r) for r in rows]


d13, d19, d41 = load("OPS13.json"), load("OPS19.json"), load("OPS41_LIGHT.json")
io = d13["iota"]
n = len(io)
maps = load("MAPS_R179.json")
checks, info = {}, {}
lf = {13: (norm(d13["TP"]), norm(d13["TPprime"])), 19: (norm(d19["TQ"]), norm(d19["TQprime"])),
      41: (norm(d41["TQ"]), norm(d41["TQprime"]))}
second47 = load("INDEPENDENT47.json")
lf[47] = norm(second47["TQ"]), norm(second47["TQprime"])
ast = {p: (norm(load(f"PLACE{p}.json")["operators"]["-1"]), norm(load(f"PLACE{p}.json")["operators"]["1"]))
       for p in (13, 19, 41, 47)}
checks["P1_rulings_13_equal_entrywise"] = ast[13] == lf[13]
for p in (19, 41, 47):
    a_minus, a_plus = ast[p]
    l_p, l_pp = lf[p]
    if (a_minus, a_plus) == (l_p, l_pp):
        info[f"label_match_{p}"] = "PLACE '-1' = saved P, '1' = saved P'"
        checks[f"P2_rulings_{p}_equal_entrywise"] = True
    elif (a_minus, a_plus) == (l_pp, l_p):
        info[f"label_match_{p}"] = "PLACE '-1' = saved P', '1' = saved P (labels exchanged)"
        checks[f"P2_rulings_{p}_equal_entrywise"] = True
    else:
        checks[f"P2_rulings_{p}_equal_entrywise"] = False


def perm_rows(perm):
    return [[(int(t), 1)] for t in perm]


checks["P3_tau3_two_constructions"] = norm(load("PLACE3.json")["operators"]["0"]) == norm(perm_rows(maps["tau3"])) \
    if isinstance(maps["tau3"][0], int) else norm(load("PLACE3.json")["operators"]["0"]) == norm(maps["tau3"])
checks["P3_tau5_two_constructions"] = norm(load("PLACE5.json")["operators"]["0"]) == norm(perm_rows(maps["tau5"])) \
    if isinstance(maps["tau5"][0], int) else norm(load("PLACE5.json")["operators"]["0"]) == norm(maps["tau5"])


def conj(rows):
    # (iota M iota)(i) = M(iota i) with columns relabelled by iota
    return [sorted((io[j], v) for j, v in rows[io[i]]) for i in range(n)]


for p in (13, 19, 41, 47):
    u, v = ast[p]
    checks[f"P4_{p}_distinct_rowsums_iota_conjugate"] = (u != v and all(sum(x for _, x in r) == p + 1 for r in u + v)
                                                        and conj(u) == v and conj(v) == u)
res = {"checks": checks, "all_pass": all(checks.values()), "info": info, "seconds": round(time.time() - T0, 3)}
out = Path(sys.argv[1])
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(res, indent=1) + "\n", encoding="ascii")
print("PASS" if res["all_pass"] else "FAIL", checks, info)
sys.exit(0 if res["all_pass"] else 1)
