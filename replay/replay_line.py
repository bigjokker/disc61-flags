"""Replay of Theorem B: {f : B7 f = 2 f, B11 f = -22 f} is a line in all 320 flag functions, inside N+, equal to L.

Standard library only, exact integer arithmetic (and one rank modulo a prime, which is a lower bound for the rational
rank). Inputs (read only, package data/): OPS13.json (ids, Swap, iota, weights, B7, B11), FLAGS177.json (archived vector),
OPS19.json, OPS41_LIGHT.json (rulings for Delta).
Checks:
  B1  the archived 116 values, extended by f(Swap x) = -f(x), give a nonzero integer vector l without conflicts;
  B2  B7 l = 2 l and B11 l = -22 l exactly;
  B3  Swap l = -l, iota l = l, and l is w-orthogonal to every vertex difference (so l lies in N+);
  B4  for t = 1, 2, 3 the matrix (B7 - 2) + t (B11 + 22) has rank 319 modulo the prime 1000003 for at least one t, so
      its rational kernel, which contains {B7 = 2, B11 = -22}, is the line spanned by l;
  B5  Delta l = 0 for Delta = Phi(13) + 3 Phi(19) + 9 Phi(41), so the line lies in L (and equals it, L being a line).
usage: python -I -B replay/replay_line.py OUT.json
"""
import json
import sys
from fractions import Fraction
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
PRIME = 1000003


def load(name):
    return json.loads((DATA / name).read_bytes())


def dense(rows, n):
    out = []
    for row in rows:
        d = [0] * n
        for c, v in row:
            d[c] += v
        out.append(d)
    return out


def apply(M, f):
    return [sum(a * b for a, b in zip(r, f) if a) for r in M]


def rank_mod(rows, p=PRIME):
    a = [[x % p for x in r] for r in rows]
    r, ncol = 0, len(a[0])
    for c in range(ncol):
        piv = next((i for i in range(r, len(a)) if a[i][c]), None)
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        inv = pow(a[r][c], -1, p)
        a[r] = [x * inv % p for x in a[r]]
        for i in range(r + 1, len(a)):
            if a[i][c]:
                f = a[i][c]
                a[i] = [(x - f * y) % p for x, y in zip(a[i], a[r])]
        r += 1
    return r


def main():
    out = Path(sys.argv[1])
    checks = {}
    o13 = load("OPS13.json")
    ids = [tuple(t) for t in o13["ids"]]
    n = len(ids)
    sw, io = o13["swap"], o13["iota"]
    w = [Fraction(x) for x in o13["weights"]]
    B7, B11 = dense(o13["B7"], n), dense(o13["B11"], n)
    arch = load("FLAGS177.json")["line_30a_vector_on_representatives"]
    where = {v: i for i, v in enumerate(ids)}
    vec, conflict = [None] * n, 0
    for key, val in arch:
        x = where[tuple(key)]
        for y, sgn in ((x, 1), (sw[x], -1)):
            z = sgn * Fraction(val)
            conflict += vec[y] is not None and vec[y] != z
            vec[y] = z
    ell = [0 if a is None else a for a in vec]
    integral = all(a.denominator == 1 for a in ell if a)
    ell = [int(a) for a in ell]
    checks["B1_archived_vector_extends"] = conflict == 0 and integral and any(ell) and len(arch) == 116 \
        and sum(1 for a in ell if a) == 232
    checks["B2_eigenvector_B7_2_B11_m22"] = apply(B7, ell) == [2 * a for a in ell] and \
        apply(B11, ell) == [-22 * a for a in ell]
    vertices = sorted({x[:2] for x in ids})
    ortho = True
    for vx in vertices:
        # vertex difference of the indicator of vx: +1 at flags with first end vx, -1 at flags whose Swap has it
        dot = sum(w[i] * ell[i] * ((1 if ids[i][:2] == vx else 0) - (1 if ids[sw[i]][:2] == vx else 0)) for i in range(n))
        ortho = ortho and dot == 0
    checks["B3_in_N_plus"] = all(ell[sw[i]] == -ell[i] for i in range(n)) and \
        all(ell[io[i]] == ell[i] for i in range(n)) and ortho
    ranks = {}
    for t in (1, 2, 3):
        M = [[B7[i][k] - (2 if i == k else 0) + t * (B11[i][k] + (22 if i == k else 0)) for k in range(n)]
             for i in range(n)]
        ranks[t] = rank_mod(M)
        if ranks[t] == n - 1:
            break
    checks["B4_joint_eigenspace_is_a_line"] = any(r == n - 1 for r in ranks.values())
    phi = {}
    for p, f, a, b in ((13, "OPS13.json", "TP", "TPprime"), (19, "OPS19.json", "TQ", "TQprime"),
                       (41, "OPS41_LIGHT.json", "TQ", "TQprime")):
        d = o13 if p == 13 else load(f)
        phi[p] = [[x - y for x, y in zip(r1, r2)] for r1, r2 in zip(dense(d[a], n), dense(d[b], n))]
    D = [[phi[13][i][k] + 3 * phi[19][i][k] + 9 * phi[41][i][k] for k in range(n)] for i in range(n)]
    checks["B5_in_kernel_of_Delta"] = not any(apply(D, ell))
    res = {"checks": {k: {"pass": bool(v)} for k, v in checks.items()},
           "info": {"ranks_mod_p": {str(t): r for t, r in ranks.items()}, "support": sum(1 for a in ell if a)}}
    res["all_pass"] = all(checks.values())
    out.write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8")
    print("all_pass", res["all_pass"])
    return 0 if res["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
