"""Proposition 4.1 by block linear algebra, independent of the trace argument, with corruption controls.

usage: python -I -B replay/replay_kernel_lf.py OUT.json

Reads only data/ (FLAGS177, OPS13, OPS19, OPS41_LIGHT, INDEPENDENT47, PLACE13, PLACE19, PLACE41, PLACE47), each
checked against data/PROVENANCE.json. Exact arithmetic; ranks modulo primes are lower bounds only, and every upper
bound comes from exact rational kernel vectors checked with the full 320 x 320 matrices. No assert. Exit 0 when
every check holds (controls included: a control "holds" when it behaves as specified), 1 otherwise, 2 on wrong
usage, an existing OUT, python -O, or an input that differs from PROVENANCE.

K = ker Phi(13) cap ker Phi(19) cap ker Phi(41) on F = Q^320, Phi(p) = T(P) - T(P') (PLACE files: "-1" = T(P)).
Method: Swap and iota commute, Phi(p) commutes with Swap and iota Phi(p) iota = -Phi(p); so K is the sum of its
four (Swap, iota)-blocks, and on each block Psi = (Phi(13), Phi(19), Phi(41)) maps F^{s,i} into (F^{s,-i})^3.
Checks (see TESTDEF_KERNEL.md):
  I0_inputs, I1_involutions_counts (16, 128, 40 fixed points), I2_two_implementations_equal (13, 19, 41, 47),
  I3_identities (Swap commutes, iota T(P) iota = T(P'), w-self-adjoint, at 13, 19, 41, 47),
  K1_block_dims (126, 42, 98, 54), K2_iota_odd_blocks_injective, K3_iota_even_kernels_84_44,
  K4_independent_128, K5_iota_plus_swap_signs, K6_Phi47_kills_K, K7_B7_B11_T61_preserve_K, K8_K_cap_N_is_L,
  K9_images (row rank of Psi 192 = 42 + 42 + 54 + 54; images w-orthogonal to K),
  S1_K_is_not_the_fixed_point_span (dim K cap D reported, D = span of delta_x over iota-fixed x),
  P3_label_flip_at_13_keeps_K, N1_plane_moved_inside_iota_orbit (I3 fails; K unchanged: an invariance),
  N2_orientation_error_at_13_detected (Swap commutation fails; K unchanged), N3_wrong_involution_detected,
  N4_wrong_count_detected, N5_misdirected_plane_changes_dim (dimension corruption: dim < 128),
  N6_chiral_class_read_as_achiral (orientation corruption: fixed-point count != 128),
  N7_two_primes_not_enough (dim ker Phi(13) cap ker Phi(19) > 128). Test definitions: TESTDEF_KERNEL.md and its v2
  addendum (N1 redefined after run v1, where the kernel did not change under a move inside an iota-orbit).
"""
import hashlib
import json
import sys
import time
from fractions import Fraction
from math import gcd
from pathlib import Path

if not __debug__:
    sys.stderr.write("Assertions are required; run Python without -O.\n")
    raise SystemExit(2)

T0 = time.perf_counter()
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
PRIMES = (1000003, 998244353)
CHECKS, VALUES, INPUTS = {}, {}, {}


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


def sparse(rows):
    return [{int(y): int(c) for y, c in r if int(c)} for r in rows]


def lin(a, M1, b, M2):
    out = []
    for r1, r2 in zip(M1, M2):
        o = {y: a * c for y, c in r1.items()}
        for y, c in r2.items():
            o[y] = o.get(y, 0) + b * c
        out.append({y: c for y, c in o.items() if c})
    return out


def apply(M, f):
    return [sum(c * f[y] for y, c in r.items()) for r in M]


def same(M1, M2):
    return len(M1) == len(M2) and all(a == b for a, b in zip(M1, M2))


def conj(M, p):
    """The matrix of p M p for the permutation operator (p f)(x) = f(p x), p an involution."""
    return [{p[y]: c for y, c in M[p[x]].items()} for x in range(len(M))]


def selfadjoint(M, w):
    return all(w[x] * c == w[y] * M[y].get(x, 0) for x, r in enumerate(M) for y, c in r.items())


def rref(rows, ncols):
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
    return A[:r], piv


def nullspace(rows, ncols):
    A, piv = rref(rows, ncols)
    pset = set(piv)
    out = []
    for fc in (c for c in range(ncols) if c not in pset):
        v = [Fraction(0)] * ncols
        v[fc] = Fraction(1)
        for i, pc in enumerate(piv):
            v[pc] = -A[i][fc]
        out.append(v)
    return out


def rank_mod(rows, ncols, p):
    A = [[(Fraction(x).numerator * pow(Fraction(x).denominator, -1, p)) % p for x in r] for r in rows]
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
    den = 1
    for x in v:
        den = den * Fraction(x).denominator // gcd(den, Fraction(x).denominator)
    w = [int(Fraction(x) * den) for x in v]
    g = 0
    for x in w:
        g = gcd(g, x)
    return [x // g for x in w] if g else w


class Blocks:
    """Bases of F^{s,i} = {f : Swap f = s f, iota f = i f}, indexed by representatives of <Swap, iota>-orbits."""

    def __init__(self, swap, iota):
        self.swap, self.iota, self.n = swap, iota, len(swap)
        self.reps, self.basis = {}, {}
        for s in (1, -1):
            for i in (1, -1):
                seen, reps, basis = [False] * self.n, [], []
                for x in range(self.n):
                    if seen[x]:
                        continue
                    vals, ok = {}, True
                    for y, c in ((x, 1), (swap[x], s), (iota[x], i), (swap[iota[x]], s * i)):
                        seen[y] = True
                        if y in vals and vals[y] != c:
                            ok = False
                        vals[y] = c
                    if ok:
                        reps.append(x)
                        basis.append(vals)
                self.reps[(s, i)], self.basis[(s, i)] = reps, basis

    def full(self, coords, key):
        f = [Fraction(0)] * self.n
        for a, b in zip(coords, self.basis[key]):
            if a:
                for y, c in b.items():
                    f[y] += a * c
        return f

    def coords(self, f, key):
        c = [Fraction(f[r]) for r in self.reps[key]]
        return c if self.full(c, key) == [Fraction(x) for x in f] else None

    def op(self, M, src, tgt):
        """Rows: target coordinates; one column per source basis vector. None if M(F^src) is not inside F^tgt."""
        cols = []
        for b in self.basis[src]:
            f = [0] * self.n
            for y, c in b.items():
                f[y] = c
            cc = self.coords(apply(M, f), tgt)
            if cc is None:
                return None
            cols.append(cc)
        return [[cols[j][i] for j in range(len(cols))] for i in range(len(self.reps[tgt]))]


def kernel_block(blocks, phis, key):
    """Exact kernel of (Phi_1, ..., Phi_k) on F^key, as vectors of Q^320; and the mod-p ranks."""
    s, i = key
    tgt = (s, -i)
    rows = []
    for M in phis:
        m = blocks.op(M, key, tgt)
        if m is None:
            return None
        rows += m
    k = len(blocks.reps[key])
    ranks = [rank_mod(rows, k, p) for p in PRIMES]
    ker = [primitive(blocks.full(v, key)) for v in nullspace(rows, k)]
    return {"dim_block": k, "rows": len(rows), "ranks_mod_p": ranks, "kernel": ker}


def main(argv):
    try:
        return run(argv)
    except Integrity as exc:
        sys.stderr.write("INTEGRITY_FAIL " + str(exc) + "\n")
        return 2
    except Exception as exc:  # an inconsistency that breaks the computation is a failure with an output file
        CHECKS["Z_completed_without_exception"] = False
        out = Path(argv[0]).resolve() if len(argv) == 1 else None
        if out is not None and not out.exists():
            out.write_text(json.dumps({"program": "replay_kernel_lf", "all_pass": False, "checks": CHECKS,
                                       "values": VALUES, "inputs_sha256": INPUTS, "exception": repr(exc)},
                                      indent=1, sort_keys=True, default=str) + "\n", encoding="utf-8", newline="\n")
        print("FAIL replay_kernel_lf (exception: " + repr(exc) + ")")
        return 1


def run(argv):
    if len(argv) != 1 or argv[0].startswith("-"):
        sys.stderr.write("usage: python -I -B replay/replay_kernel_lf.py OUT.json\n")
        return 2
    out = Path(argv[0]).resolve()
    if out.exists():
        sys.stderr.write("OUT must not exist\n")
        return 2
    if out == ROOT or ROOT in out.parents:
        sys.stderr.write("OUT must lie outside the package\n")
        return 2
    f177, o13, o19, o41 = load("FLAGS177.json"), load("OPS13.json"), load("OPS19.json"), load("OPS41_LIGHT.json")
    i47 = load("INDEPENDENT47.json")
    place = {p: load(f"PLACE{p}.json") for p in (13, 19, 41, 47)}
    check("I0_inputs", len(f177["ids"]) == 320 and all(len(place[p]["operators"]["-1"]) == 320 for p in place))

    ids = [tuple(x) for x in f177["ids"]]
    swap, iota = list(f177["swap"]), list(f177["iota"])
    n = len(ids)
    w = [Fraction(x) for x in o13["weights"]]
    fix = lambda p: sum(1 for x in range(n) if p[x] == x)
    si = [swap[iota[x]] for x in range(n)]
    inv_ok = all(swap[swap[x]] == x and iota[iota[x]] == x and swap[iota[x]] == iota[swap[x]] for x in range(n))
    counts = [fix(swap), fix(iota), fix(si)]
    check("I1_involutions_counts", inv_ok and counts == [16, 128, 40] and [tuple(x) for x in o13["ids"]] == ids,
          {"fixed_points_swap_iota_swapiota": counts})

    T = {p: (sparse(place[p]["operators"]["-1"]), sparse(place[p]["operators"]["1"])) for p in (13, 19, 41, 47)}
    impl1 = {13: (sparse(o13["TP"]), sparse(o13["TPprime"])), 19: (sparse(o19["TQ"]), sparse(o19["TQprime"])),
             41: (sparse(o41["TQ"]), sparse(o41["TQprime"])), 47: (sparse(i47["TQ"]), sparse(i47["TQprime"]))}
    eq12 = {str(p): same(T[p][0], impl1[p][0]) and same(T[p][1], impl1[p][1]) for p in T}
    check("I2_two_implementations_equal", all(eq12.values()), eq12)
    PHI = {p: lin(1, T[p][0], -1, T[p][1]) for p in T}
    idn = {}
    for p in T:
        idn[str(p)] = {"swap_commutes": same(conj(PHI[p], swap), PHI[p]),
                       "iota_TP_iota_is_TPprime": same(conj(T[p][0], iota), T[p][1]),
                       "selfadjoint_TP_TPprime": selfadjoint(T[p][0], w) and selfadjoint(T[p][1], w)}
    check("I3_identities", all(all(v.values()) for v in idn.values()), idn)

    bl = Blocks(swap, iota)
    bdims = {f"{s:+d}{i:+d}": len(bl.reps[(s, i)]) for s in (1, -1) for i in (1, -1)}
    check("K1_block_dims", bdims == {"+1+1": 126, "+1-1": 42, "-1+1": 98, "-1-1": 54}, bdims)

    P3 = [PHI[13], PHI[19], PHI[41]]
    res = {(s, i): kernel_block(bl, P3, (s, i)) for s in (1, -1) for i in (1, -1)}
    odd_ok = all(res[(s, -1)] is not None and res[(s, -1)]["ranks_mod_p"] == [res[(s, -1)]["dim_block"]] * 2
                 and res[(s, -1)]["kernel"] == [] for s in (1, -1))
    check("K2_iota_odd_blocks_injective", odd_ok,
          {f"{s:+d}": res[(s, -1)]["ranks_mod_p"] if res[(s, -1)] else None for s in (1, -1)})
    even = {s: res[(s, 1)] for s in (1, -1)}
    k3 = all(even[s] is not None for s in (1, -1))
    if k3:
        k3 = (even[1]["ranks_mod_p"] == [42, 42] and even[-1]["ranks_mod_p"] == [54, 54]
              and len(even[1]["kernel"]) == 84 and len(even[-1]["kernel"]) == 44)
    KV = (even[1]["kernel"] if even[1] else []) + (even[-1]["kernel"] if even[-1] else [])
    exact = all(not any(apply(M, v)) for v in KV for M in P3)
    check("K3_iota_even_kernels_84_44", k3 and exact,
          {"ranks": {f"{s:+d}": even[s]["ranks_mod_p"] if even[s] else None for s in (1, -1)},
           "kernel_dims": [len(even[s]["kernel"]) if even[s] else None for s in (1, -1)],
           "verified_with_full_matrices": exact})
    rk128 = [rank_mod(KV, n, p) for p in PRIMES]
    check("K4_independent_128", len(KV) == 128 and rk128 == [128, 128], {"rank_mod_p": rk128})
    perm = lambda p, v: [v[p[x]] for x in range(n)]
    signs_ok = all(perm(iota, v) == v for v in KV) and \
        all(perm(swap, v) == v for v in even[1]["kernel"]) and all(perm(swap, v) == [-x for x in v] for v in even[-1]["kernel"])
    check("K5_iota_plus_swap_signs", signs_ok and len(KV) == 128, {"iota": "+1 on 128", "swap": "+1 on 84, -1 on 44"})
    check("K6_Phi47_kills_K", all(not any(apply(PHI[47], v)) for v in KV))
    B = {k: sparse(o13[k]) for k in ("B7", "B11", "T61")}
    k7 = all(not any(apply(M, apply(B[k], v))) for k in B for v in KV for M in P3)
    check("K7_B7_B11_T61_preserve_K", k7)

    # K cap N: Swap-odd, orthogonal to the vertex differences (head = (j, s), tail = head(Swap x))
    head = [(j, s) for j, s, _ in ids]
    tail = [head[swap[x]] for x in range(n)]
    verts = sorted(set(head))
    key = (-1, 1)
    rows = [r for M in P3 for r in bl.op(M, key, (-1, -1))]
    for v in verts:
        rows.append([sum(w[x] * c * ((head[x] == v) - (tail[x] == v)) for x, c in b.items()) for b in bl.basis[key]])
    kn = nullspace(rows, len(bl.reps[key]))
    ell = [Fraction(0)] * n
    pos = {x: i for i, x in enumerate(ids)}
    for idx, val in f177["line_30a_vector_on_representatives"]:
        x = pos[tuple(idx)]
        ell[x] = Fraction(val)
        ell[swap[x]] = -Fraction(val)
    line_ok = len(kn) == 1 and sum(1 for x in ell if x) == 232
    if line_ok:
        u = bl.full(kn[0], key)
        k0 = next(x for x in range(n) if ell[x])
        line_ok = u[k0] != 0 and all(u[x] * ell[k0] == ell[x] * u[k0] for x in range(n))
    check("K8_K_cap_N_is_L", line_ok, {"dim_K_cap_N": len(kn), "vertex_classes": len(verts)})

    row_rank = sum(res[k]["ranks_mod_p"][0] for k in res if res[k])
    # images: for each column y of Phi, <Phi e_y, k>_w = sum_x w(x) Phi[x, y] k(x) = 0
    cols = []
    for M in P3:
        cm = [dict() for _ in range(n)]
        for x, r in enumerate(M):
            for y, c in r.items():
                cm[y][x] = c
        cols.append(cm)
    worth = all(sum(w[x] * c * v[x] for x, c in cm[y].items()) == 0 for cm in cols for y in range(n) for v in KV)
    check("K9_images", row_rank == 192 and worth, {"row_rank_by_blocks": row_rank, "w_orthogonal": worth})

    # S1: K versus D = span{delta_x : iota x = x}
    fixed = [x for x in range(n) if iota[x] == x]
    supp_ok = []
    dimKD = dimKD_exact = 0
    for s in (1, -1):
        keyb = (s, 1)
        sub = [j for j, b in enumerate(bl.basis[keyb]) if all(iota[y] == y for y in b)]
        m = []
        for M in P3:
            mm = bl.op(M, keyb, (s, -1))
            m += [[r[j] for j in sub] for r in mm]
        dimKD += len(sub) - rank_mod(m, len(sub), PRIMES[0]) if sub else 0
        dimKD_exact += len(nullspace(m, len(sub))) if sub else 0
        supp_ok.append(len(sub))
    check("S1_K_is_not_the_fixed_point_span", len(fixed) == 128 == sum(supp_ok) and dimKD_exact == dimKD < 128,
          {"dim_D": len(fixed), "dim_D_by_blocks": sum(supp_ok), "dim_K_cap_D_upper_bound": dimKD,
           "dim_K_cap_D_exact": dimKD_exact,
           "D_basis_by_swap_block": supp_ok, "dim_F_iota_even": sum(len(bl.reps[(s, 1)]) for s in (1, -1)),
           "note": "dim K = #fixed points = 128 is an equality of numbers; K != D"})

    # ---------------------------------------------------------------- controls
    flip = [lin(-1, PHI[13], 0, PHI[13]), PHI[19], PHI[41]]
    check("P3_label_flip_at_13_keeps_K", all(not any(apply(M, v)) for v in KV for M in flip)
          and all(kernel_block(bl, flip, k)["ranks_mod_p"] == res[k]["ranks_mod_p"] for k in res))

    def kernel_full(phis_ok_blocks, phi_bad):
        """ker of the block-compatible operators (exact, by blocks) intersected with ker phi_bad (exact)."""
        basis = []
        for k in res:
            r = kernel_block(bl, phis_ok_blocks, k)
            basis += r["kernel"]
        if not basis:
            return []
        M = [[sum(c * v[y] for y, c in row.items()) for v in basis] for row in phi_bad]
        ys = nullspace(M, len(basis))
        return [primitive([sum(Fraction(y[j]) * basis[j][x] for j in range(len(basis))) for x in range(n)]) for y in ys]

    chiral = sorted({ids[x][0] for x in range(n) if ids[x][1] == -1})
    j0 = chiral[0]
    x0 = next(x for x in range(n) if ids[x][0] == j0)
    TPa = [dict(r) for r in T[41][0]]
    y0 = next(y for y in sorted(TPa[x0]) if iota[y] != y)
    TPa[x0][y0] -= 1
    TPa[x0][iota[y0]] = TPa[x0].get(iota[y0], 0) + 1
    TPa = [{y: c for y, c in r.items() if c} for r in TPa]
    phi41_bad = lin(1, TPa, -1, T[41][1])
    i3_41 = same(conj(TPa, iota), T[41][1])
    K1 = kernel_full([PHI[13], PHI[19]], phi41_bad)
    n1 = {"iota_relation_at_41_fails": not i3_41, "dim": len(K1),
          "iota_plus_on_it": all(perm(iota, v) == v for v in K1),
          "inside_ker_Phi47": all(not any(apply(PHI[47], v)) for v in K1),
          "row": list(ids[x0]), "moved": [list(ids[y0]), list(ids[iota[y0]])]}
    invisible1 = n1["iota_relation_at_41_fails"] and n1["dim"] == 128 and n1["iota_plus_on_it"] and \
        n1["inside_ker_Phi47"]
    check("N1_plane_moved_inside_iota_orbit", invisible1, n1)

    rows_j = [x for x in range(n) if ids[x][0] == j0]
    TPb = [dict(r) for r in T[13][0]]
    TPpb = [dict(r) for r in T[13][1]]
    for x in rows_j:
        TPb[x] = {iota[y]: c for y, c in T[13][0][x].items()}
        TPpb[x] = {iota[y]: c for y, c in T[13][1][x].items()}
    phi13_bad = lin(1, TPb, -1, TPpb)
    i3_13 = same(conj(TPb, iota), TPpb)
    sw_13 = same(conj(phi13_bad, swap), phi13_bad)
    K2 = kernel_full([PHI[19], PHI[41]], phi13_bad)
    n2 = {"class": j0, "iota_relation_at_13_holds": i3_13, "swap_commutes": sw_13, "dim": len(K2),
          "iota_plus_on_it": all(perm(iota, v) == v for v in K2),
          "inside_ker_Phi47": all(not any(apply(PHI[47], v)) for v in K2)}
    detected2 = (not i3_13) or (not sw_13) or n2["dim"] != 128 or not n2["iota_plus_on_it"] or \
        not n2["inside_ker_Phi47"]
    check("N2_orientation_error_at_13_detected", detected2, n2)

    TPc = [dict(r) for r in T[41][0]]
    yc = sorted(TPc[x0])[0]
    z = next(y for y in range(n) if y not in (yc, iota[yc]) and y not in TPc[x0])
    TPc[x0][yc] -= 1
    TPc[x0][z] = 1
    TPc = [{y: c for y, c in r.items() if c} for r in TPc]
    i3c = same(conj(TPc, iota), T[41][1])
    K5 = kernel_full([PHI[13], PHI[19]], lin(1, TPc, -1, T[41][1]))
    check("N5_misdirected_plane_changes_dim", (not i3c) and len(K5) < 128,
          {"row": list(ids[x0]), "from": list(ids[yc]), "to": list(ids[z]), "iota_relation_holds": i3c,
           "dim": len(K5)})
    iota2 = [x if ids[x][0] == j0 else iota[x] for x in range(n)]
    fix2 = fix(iota2)
    rel2 = same(conj(T[13][0], iota2), T[13][1])
    check("N6_chiral_class_read_as_achiral", fix2 != 128 and fix2 != len(KV),
          {"class": j0, "fixed_points": fix2, "iota_relation_at_13_holds_with_it": rel2})
    d1319 = sum(len(kernel_block(bl, [PHI[13], PHI[19]], k)["kernel"]) for k in res)
    check("N7_two_primes_not_enough", d1319 > 128, {"dim_ker_Phi13_cap_ker_Phi19": d1319})
    minus = sum(1 for v in KV if perm(si, v) == [-x for x in v])
    check("N3_wrong_involution_detected", minus == 44 and counts[2] == 40 != 128,
          {"Swap_iota_is_-1_on": minus, "fixed_points_Swap_iota": counts[2]})
    check("N4_wrong_count_detected", counts[0] == 16 != len(KV))

    all_pass = bool(CHECKS) and all(CHECKS.values())
    doc = {"program": "replay_kernel_lf", "all_pass": all_pass, "checks": CHECKS, "values": VALUES,
           "inputs_sha256": INPUTS, "seconds": round(time.perf_counter() - T0, 1)}
    out.write_text(json.dumps(doc, indent=1, sort_keys=True, default=str) + "\n", encoding="utf-8", newline="\n")
    print(("PASS" if all_pass else "FAIL") + f" replay_kernel_lf ({len(CHECKS)} checks, {doc['seconds']} s)")
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
