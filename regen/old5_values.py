"""Conductor-5 values of the doubled systems at 13, 19, 41 and 47, from a rebuild folder (Section 9).

usage: python -I -B regen/old5_values.py OUT.json REBUILD_DIR

REBUILD_DIR is the output folder of `python -I -B regen/rebuild.py REBUILD_DIR` (the full rebuild, not --quick).
Reads only REBUILD_DIR/REBUILD.json, whose SHA-256 must be the value printed in regen/README.md (31ed5425...),
so the operators are those rebuilt from the 60 + 13 Gram matrices. Standard library only, exact. Exit 0 when every
check holds, 1 when one fails, 2 on wrong usage, an existing OUT, python -O or a REBUILD.json with another digest.

Conventions as in the paper: S^e = {Swap f = -f, iota f = e f}; N^e = w-orthogonal complement in S^e of the vertex
differences [head = v] - [tail = v], head(j, s, r) = (j, s), tail(x) = head(Swap x); Phi(p) = T(P) - T(P') with
T(P) = TP<p>, T(P') = TPp<p> of the rebuild; c_p = the scalar of Phi(p)^2 on the line f_t^e.
Checks:
  R0_rebuild_digest         REBUILD.json is the documented rebuild (sha256 31ed5425...)
  R1_level5_new_3_3_lines   dim N5^+- = 3, 3; each triple (-6,-10,6), (-6,5,1), (2,-10,-2) is a line in N5^e
  R2_level5_c_values        on f_t^+ and f_t^-: c13 = 64, 9, 0; c19 = 64, 144, 64; c41 = 16, 36, 0; c47 = 4, 9, 16
  R3_zero_cases             Phi(13) and Phi(41) vanish on the lines of the third system
"""
import hashlib
import json
import sys
from fractions import Fraction
from math import gcd
from pathlib import Path

if not __debug__:
    sys.stderr.write("Assertions are required; run Python without -O.\n")
    raise SystemExit(2)

REBUILD_SHA256 = "31ed5425c92201740382e00d27b08d60febe7b2d0b34825efac495f0f4d0c1bb"
ROOT = Path(__file__).resolve().parents[1]
CHECKS, VALUES = {}, {}


def check(name, ok, detail=None):
    CHECKS[name] = bool(ok)
    if detail is not None:
        VALUES[name] = detail
    print(("ok   " if ok else "FAIL ") + name, flush=True)


def sparse(rows):
    return [{int(y): int(c) for y, c in r if int(c)} for r in rows]


def apply(M, f):
    return [sum(c * f[y] for y, c in r.items()) for r in M]


def nullspace(rows, ncols):
    A = [[Fraction(x) for x in r] for r in rows]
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
    out = []
    for fc in (c for c in range(ncols) if c not in set(piv)):
        v = [Fraction(0)] * ncols
        v[fc] = Fraction(1)
        for i, pc in enumerate(piv):
            v[pc] = -A[i][fc]
        out.append(v)
    return out


def scalar_of(u, v):
    k = next(i for i, x in enumerate(v) if x != 0)
    c = Fraction(u[k]) / Fraction(v[k])
    return c if all(Fraction(a) == c * Fraction(b) for a, b in zip(u, v)) else None


def main(argv):
    if len(argv) != 2 or argv[0].startswith("-"):
        sys.stderr.write("usage: python -I -B regen/old5_values.py OUT.json REBUILD_DIR\n")
        return 2
    out, rdir = Path(argv[0]).resolve(), Path(argv[1]).resolve()
    if out.exists():
        sys.stderr.write("OUT must not exist\n")
        return 2
    if out == ROOT or ROOT in out.parents:
        sys.stderr.write("OUT must lie outside the package\n")
        return 2
    raw = (rdir / "REBUILD.json").read_bytes() if (rdir / "REBUILD.json").is_file() else b""
    digest = hashlib.sha256(raw).hexdigest()
    if digest != REBUILD_SHA256:
        sys.stderr.write("INTEGRITY_FAIL REBUILD.json is not the documented rebuild (" + digest + ")\n")
        return 2
    check("R0_rebuild_digest", True, {"sha256": digest})
    reb = json.loads(raw)
    ops = reb["operators"]["conductor5"]
    ids = [tuple(x) for x in reb["ids"]["conductor5"]]
    w = [Fraction(x) for x in reb["weights"]["conductor5"]]
    swap, iota = [int(x) for x in ops["swap"]], [int(x) for x in ops["iota"]]
    n = len(ids)
    X = {k: sparse(ops[k]) for k in ("B7", "B11", "T61")}
    PHI = {}
    for p in (13, 19, 41, 47):
        a, b = sparse(ops["TP%d" % p]), sparse(ops["TPp%d" % p])
        PHI[p] = [{y: a[x].get(y, 0) - b[x].get(y, 0) for y in set(a[x]) | set(b[x])
                   if a[x].get(y, 0) != b[x].get(y, 0)} for x in range(n)]
    head = [(j, s) for j, s, _ in ids]
    tail = [head[swap[x]] for x in range(n)]
    verts = sorted(set(head))
    TRIPLES = [(-6, -10, 6), (-6, 5, 1), (2, -10, -2)]
    lines, dims, ok1 = {}, {}, n == 46 and all(swap[iota[x]] == iota[swap[x]] for x in range(n))
    for e in (1, -1):
        seen, reps, basis = [False] * n, [], []
        for x in range(n):
            if seen[x]:
                continue
            vals, good = {}, True
            for y, c in ((x, 1), (swap[x], -1), (iota[x], e), (swap[iota[x]], -e)):
                seen[y] = True
                if y in vals and vals[y] != c:
                    good = False
                vals[y] = c
            if good:
                reps.append(x)
                basis.append(vals)
        k = len(reps)

        def full(cf):
            f = [Fraction(0)] * n
            for a, b in zip(cf, basis):
                for y, c in b.items():
                    f[y] += a * c
            return f
        orth = [[sum(w[x] * c * ((head[x] == v) - (tail[x] == v)) for x, c in b.items()) for b in basis] for v in verts]
        dims[e] = len(nullspace(orth, k))

        def opcols(M, lam):
            cols = []
            for b in basis:
                f = [0] * n
                for y, c in b.items():
                    f[y] = c
                u = apply(M, f)
                cols.append([u[r] - lam * f[r] for r in reps])
            return [[cols[j][i] for j in range(k)] for i in range(k)]
        for t in TRIPLES:
            rows = [r[:] for r in orth]
            for name, lam in zip(("B7", "B11", "T61"), t):
                rows += opcols(X[name], lam)
            ns = nullspace(rows, k)
            ok1 &= len(ns) == 1
            lines[(t, e)] = full(ns[0]) if ns else None
    check("R1_level5_new_3_3_lines", ok1 and dims == {1: 3, -1: 3}, {"dims": [dims[1], dims[-1]]})
    want = {13: [64, 9, 0], 19: [64, 144, 64], 41: [16, 36, 0], 47: [4, 9, 16]}
    got, ok2 = {}, True
    for p in want:
        for i, t in enumerate(TRIPLES):
            for e in (1, -1):
                f = lines[(t, e)]
                c = scalar_of(apply(PHI[p], apply(PHI[p], f)), f) if f else None
                got[f"{p} {t} {e:+d}"] = str(c)
                ok2 &= c == want[p][i]
    check("R2_level5_c_values", ok2, got)
    t3 = TRIPLES[2]
    check("R3_zero_cases", all(lines[(t3, e)] and not any(apply(PHI[p], lines[(t3, e)])) for p in (13, 41)
                               for e in (1, -1)))
    all_pass = bool(CHECKS) and all(CHECKS.values())
    out.write_text(json.dumps({"program": "old5_values", "all_pass": all_pass, "checks": CHECKS, "values": VALUES},
                              indent=1, sort_keys=True) + "\n", encoding="utf-8", newline="\n")
    print(("PASS" if all_pass else "FAIL") + f" old5_values ({len(CHECKS)} checks)")
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
