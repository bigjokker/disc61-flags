"""Quick offline check of the finite theorem (standard library only, a few seconds).

usage: python -I -B check/quick.py            (run from anywhere; reads only this package)

1. File integrity of the package (SHA256SUMS) and of data/ (data/PROVENANCE.json).
2. From the flag table alone (data/OPS13.json: ids, Swap, iota): the fixed-point counts of Swap, iota and Swap*iota
   (16, 128, 40), the vertex graph (connected, 76 vertices, 44 fixed by iota), hence dim S = 152 (98 + 54),
   dim E = 75 (59 + 16) and dim N = 77 (39 + 38).
3. Integral coordinates on the quotient S/E (isomorphic to N): the 77 non-tree edges of a spanning tree of the vertex
   graph. Every operator used below commutes with Swap and maps vertex differences to vertex differences (checked),
   so it acts on S/E by an integer 77 x 77 matrix.
4. Rank: for Delta = Phi(13) + 3 Phi(19) + 9 Phi(41) (Phi(p) = T(P) - T(P'), T(P) the operator of label -1 in
   data/PLACE<p>.json), the 76 x 76 minor omitting the second non-tree edge (flag 72) is 6 modulo 13, so rank >= 76;
   Delta anticommutes with iota, so rank <= 38 + 38. Hence both restrictions have rank 38 and L = ker Delta_+ is a line.
5. Commutation on S/E: [T, Delta] = [T, iota] = 0 for T = B7, B11, T61, tau3, tau5, R13, R19, R41, R47 (exact).
6. Values on L without a generator: for such T, trace(iota T | N) = trace(T | L) (Theorem A(3)); for the two rulings
   at p, trace(iota T(P)) = trace(iota T(P')) = trace(iota R_p) / 2, the common value on L (Theorem A(4)).
Exit 0 and "RESULT quick: PASS" when every check holds; 1 when a mathematical check fails; 2 on an integrity failure.
"""
import json
import sys
from pathlib import Path

if not __debug__:
    sys.stderr.write("Assertions are required; run Python without -O.\n")
    raise SystemExit(2)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
from common import integrity  # noqa: E402


class Failure(Exception):
    pass


def need(cond, label):
    if not cond:
        raise Failure(label)


def load(stem):
    return json.loads((ROOT / "data" / (stem + ".json")).read_bytes())


def det_mod(rows, p):
    a = [[x % p for x in r] for r in rows]
    n, d = len(a), 1
    for k in range(n):
        i = next((i for i in range(k, n) if a[i][k]), None)
        if i is None:
            return 0
        if i != k:
            a[i], a[k] = a[k], a[i]
            d = -d
        d = d * a[k][k] % p
        inv = pow(a[k][k], -1, p)
        for i in range(k + 1, n):
            c = a[i][k] * inv % p
            if c:
                a[i] = [(x - c * y) % p for x, y in zip(a[i], a[k])]
    return d % p


def matmul(A, B):
    n, m = len(A), len(B[0])
    Bt = list(zip(*B))
    return [[sum(a * b for a, b in zip(A[i], Bt[k]) if a) for k in range(m)] for i in range(n)]


def main():
    ok, lines = integrity(ROOT)
    for line in lines:
        print(line)
    if not ok:
        print("RESULT quick: FAIL (integrity)")
        return 2
    try:
        f = load("OPS13")
        s, j = f["swap"], f["iota"]
        v = [tuple(t[:2]) for t in f["ids"]]
        n = len(v)
        I = range(n)
        need(n == len(s) == len(j) == 320, "flag count")
        need(all(s[s[i]] == i and j[j[i]] == i and s[j[i]] == j[s[i]] for i in I), "Swap and iota commuting involutions")
        act = {}
        for i in I:
            need(act.setdefault(v[i], v[j[i]]) == v[j[i]], "iota acts on vertices")
        counts = [sum(s[i] == i for i in I), sum(j[i] == i for i in I), sum(s[j[i]] == i for i in I)]
        need(counts == [16, 128, 40], "fixed points")
        verts = sorted(act)
        need(len(verts) == 76 and sum(act[x] == x for x in verts) == 44, "vertex count")
        print("PASS flags 320; fixed points of Swap, iota, Swap*iota: 16, 128, 40")
        # spanning tree by scanning the edges i < Swap(i) in increasing order
        parent = {x: x for x in verts}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        tree, chords = [], []
        for i in I:
            if i < s[i]:
                a, b = find(v[i]), find(v[s[i]])
                if a == b:
                    chords.append(i)
                else:
                    parent[b] = a
                    tree.append(i)
        need(len(tree) == 75 and len(chords) == 77 and chords[1] == 72, "spanning tree")
        need(len({find(x) for x in verts}) == 1, "connected")
        print("PASS vertex graph connected: 76 vertices, 44 fixed by iota")
        dim_s = (n - counts[0]) // 2          # Swap-odd functions: one dimension per Swap orbit of size two
        tr_s = (counts[1] - counts[2]) // 2   # trace of iota on them: (fix(iota) - fix(Swap*iota)) / 2
        tr_e = 44 - 1                         # trace of iota on vertex differences: 44 fixed vertices, minus the constants
        dims = {"S": ((152 + tr_s) // 2, (152 - tr_s) // 2), "E": ((75 + tr_e) // 2, (75 - tr_e) // 2)}
        dims["N"] = (dims["S"][0] - dims["E"][0], dims["S"][1] - dims["E"][1])
        need(dim_s == 152 and dims == {"S": (98, 54), "E": (59, 16), "N": (39, 38)}, "dimensions")
        print("PASS dimensions: S 152 (98/54), E 75 (59/16), N 77 (39/38)")

        def reduce(h):
            """h: an odd function (list of 320 values); subtract the vertex difference that vanishes on the tree
            edges and return the values on the 77 non-tree edges."""
            pot = {verts[0]: 0}
            while len(pot) < len(verts):
                before = len(pot)
                for i in tree:
                    a, b = v[i], v[s[i]]
                    if a in pot and b not in pot:
                        pot[b] = pot[a] - h[i]
                    elif b in pot and a not in pot:
                        pot[a] = pot[b] + h[i]
                need(len(pot) > before, "tree traversal")
            return [h[i] - pot[v[i]] + pot[v[s[i]]] for i in chords]

        def quotient(rows):
            """rows: sparse rows [[y, value], ...] of an operator M, (M f)(x) = sum_y M[x, y] f(y).
            Checks that M commutes with Swap and maps vertex differences into vertex differences; returns the
            77 x 77 integer matrix Q with Q[r][c] = coordinate r of M(e_c - e_Swap(c))."""
            M = [dict() for _ in I]
            for x, row in enumerate(rows):
                for y, val in row:
                    M[x][y] = M[x].get(y, 0) + val
            # Swap is an involution, so checking every nonzero entry covers both directions
            need(all(M[s[x]].get(s[y], 0) == val for x in I for y, val in M[x].items()), "commutes with Swap")
            for xv in verts:
                support = [k for k in I if v[k] == xv]
                h = [sum(M[x].get(k, 0) - M[x].get(s[k], 0) for k in support) for x in I]
                need(not any(reduce(h)), "preserves vertex differences")
            cols = []
            for c in chords:
                h = [M[x].get(c, 0) - M[x].get(s[c], 0) for x in I]
                cols.append(reduce(h))
            return [list(r) for r in zip(*cols)]

        def perm_rows(p):
            return [[[p[x], 1]] for x in I]

        def combine(pairs):
            out = [dict() for _ in I]
            for coef, rows in pairs:
                for x, row in enumerate(rows):
                    for y, val in row:
                        out[x][y] = out[x].get(y, 0) + coef * val
            return [[[y, val] for y, val in sorted(r.items()) if val] for r in out]

        Qj = quotient(perm_rows(j))
        need(sum(Qj[i][i] for i in range(77)) == 1, "trace of iota on N")
        rul = {}
        for p in (13, 19, 41, 47):
            ops = load("PLACE" + str(p))["operators"]
            rul[p] = (ops["-1"], ops["1"])
        Phi = {p: quotient(combine([(1, a), (-1, b)])) for p, (a, b) in rul.items()}
        D = [[Phi[13][r][c] + 3 * Phi[19][r][c] + 9 * Phi[41][r][c] for c in range(77)] for r in range(77)]
        jD, Dj = matmul(Qj, D), matmul(D, Qj)
        need(all(jD[r][c] == -Dj[r][c] for r in range(77) for c in range(77)), "Delta anticommutes with iota")
        keep = [k for k in range(77) if k != 1]
        minor = det_mod([[D[r][c] for c in keep] for r in keep], 13)
        need(minor == 6, "rank witness")
        print("PASS rank witness: 76x76 minor of Delta = 6 mod 13; rank Delta = 76 = 38 + 38")
        named = {"B7": f["B7"], "B11": f["B11"], "T61": f["T61"],
                 "tau3": load("PLACE3")["operators"]["0"], "tau5": load("PLACE5")["operators"]["0"]}
        for p, (a, b) in rul.items():
            named["R" + str(p)] = combine([(1, a), (1, b)])
        Q = {k: quotient(rows) for k, rows in named.items()}
        for k, T in Q.items():
            TD, DT = matmul(T, D), matmul(D, T)
            Tj, jT = matmul(T, Qj), matmul(Qj, T)
            need(TD == DT and Tj == jT, "commutation of " + k)
        print("PASS commutation on N: [T, Delta] = [T, iota] = 0 for B7, B11, T61, tau3, tau5, R13, R19, R41, R47")
        val = {}
        for k, T in Q.items():
            jT = matmul(Qj, T)
            val[k] = sum(jT[i][i] for i in range(77))
        got = [val["B7"], val["B11"], val["T61"], val["tau3"], val["tau5"]] + [val["R" + str(p)] // 2 for p in
                                                                                 (13, 19, 41, 47)]
        need(all(val["R" + str(p)] % 2 == 0 for p in (13, 19, 41, 47)), "ruling traces even")
        need(got == [2, -22, -10, -1, -1, 2, -4, -6, 0], "values on L")
        print("PASS values on L (signed traces): B7 2, B11 -22, T61 -10, tau3 -1, tau5 -1; "
              "both rulings 2, -4, -6, 0 at 13, 19, 41, 47")
    except Failure as e:
        print("FAIL", e)
        print("RESULT quick: FAIL")
        return 1
    print("RESULT quick: PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
