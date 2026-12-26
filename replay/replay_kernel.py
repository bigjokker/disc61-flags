#!/usr/bin/env python3
"""The common kernel of the ruling differences on the 320 proper flag classes (standard library only).

Usage (from the repository root):  python -I -B replay/replay_kernel.py OUT.json

Reads data/OPS13.json, data/OPS19.json, data/OPS41_LIGHT.json and data/PLACE47.json. Notation: F is the space of
rational functions on the 320 proper flags, Phi(p) = T(P) - T(P') is the difference of the two labelled ruling operators
at p (for 47 the operator with label -1 minus the operator with label +1), K is the common kernel of Phi(13), Phi(19)
and Phi(41) in F, S the Swap-odd functions, N the part of S orthogonal (for the weights w) to the vertex differences.

Checks (each exact; no floating point):
  K0  inputs: 320 flags, Swap and iota are involutions, ruling row sums p + 1, weights positive.
  K1  dim K = 128. Upper bound: the integer matrix Phi(13)^2 + Phi(19)^2 + Phi(41)^2, whose kernel over Q is K because
      every Phi(p) is w-self-adjoint (also checked), has rank 192 modulo the prime 2^31 - 1, hence rank >= 192 over Q.
      Lower bound: 128 explicit integer vectors, each checked to satisfy Phi(13)v = Phi(19)v = Phi(41)v = 0 exactly, and
      linearly independent (their rank modulo 2^31 - 1 is 128).
  K2  K contains no iota-odd vector: the same matrix has full rank 96 modulo 2^31 - 1 on the 96-dimensional space of
      iota-odd functions. With K1 (the 128 vectors are iota-even by construction) iota = +1 on K.
  K3  iota fixes exactly 128 of the 320 flags (= dim K).
  K4  K cap S has dimension 44 and K cap N has dimension 1 (exact linear algebra on the explicit basis); the spanning
      vector of K cap N is Swap-odd, iota-even, w-orthogonal to all 76 vertex differences and has B7 = 2, B11 = -22, so it
      spans the line L of the intertwiner theorem; K cap (iota-even, Swap-even) has dimension 84.
  K5  Adding Phi(47) changes nothing: Phi(47) kills each of the 128 basis vectors exactly.
Output: {"checks": {name: {"pass": bool, "detail": ...}}, "all_pass": bool}; exit code 0 if and only if all pass.
"""
import json
import sys
from fractions import Fraction
from pathlib import Path

P = 2147483647
DATA = Path(__file__).resolve().parents[1] / 'data'


def load(name):
    with open(DATA / name, encoding='utf-8') as fh:
        return json.load(fh)


def main(out_path):
    checks = {}

    def record(name, ok, detail):
        checks[name] = {'pass': bool(ok), 'detail': detail}

    o13, o19, o41, p47 = load('OPS13.json'), load('OPS19.json'), load('OPS41_LIGHT.json'), load('PLACE47.json')
    n = len(o13['ids'])
    ids = [tuple(t) for t in o13['ids']]
    swap, iota = o13['swap'], o13['iota']
    w = [Fraction(s) for s in o13['weights']]
    pairs = {13: (o13['TP'], o13['TPprime']), 19: (o19['TQ'], o19['TQprime']),
             41: (o41['TQ'], o41['TQprime']), 47: (p47['operators']['-1'], p47['operators']['1'])}

    def sparse(rows):
        out = []
        for row in rows:
            r = {}
            for y, c in row:
                r[y] = r.get(y, 0) + c
            out.append(r)
        return out

    T = {p: (sparse(a), sparse(b)) for p, (a, b) in pairs.items()}
    phi = {}
    for p, (a, b) in T.items():
        rows = []
        for x in range(n):
            r = dict(a[x])
            for y, c in b[x].items():
                r[y] = r.get(y, 0) - c
            rows.append({y: c for y, c in r.items() if c})
        phi[p] = rows
    B7, B11 = sparse(o13['B7']), sparse(o13['B11'])

    def apply(rows, f):
        return [sum(c * f[y] for y, c in rows[x].items()) for x in range(n)]

    # K0 -------------------------------------------------------------------------------------------------------
    rowsum_ok = all(sum(T[p][k][x].values()) == p + 1 for p in T for k in (0, 1) for x in range(n))
    sa_ok = all(w[x] * c == w[y] * phi[p][y].get(x, 0) for p in phi for x in range(n) for y, c in phi[p][x].items())
    k0 = (n == 320 and all(swap[swap[x]] == x and iota[iota[x]] == x for x in range(n)) and rowsum_ok
          and all(v > 0 for v in w) and sa_ok)
    record('K0_inputs', k0, {'flags': n, 'ruling_row_sums_p_plus_1': rowsum_ok, 'Phi_w_self_adjoint': sa_ok})

    # K3 -------------------------------------------------------------------------------------------------------
    fixed = sum(1 for x in range(n) if iota[x] == x)
    record('K3_iota_fixes_128_flags', fixed == 128, {'iota_fixed_flags': fixed})

    # helpers: M = Phi13^2 + Phi19^2 + Phi41^2 applied to a vector; ranks and kernels
    def M(f):
        acc = [0] * n
        for p in (13, 19, 41):
            g = apply(phi[p], apply(phi[p], f))
            acc = [a + b for a, b in zip(acc, g)]
        return acc

    def rank_mod(rows, ncols):
        rows = [[v % P for v in r] for r in rows]
        r = 0
        for c in range(ncols):
            piv = next((i for i in range(r, len(rows)) if rows[i][c]), None)
            if piv is None:
                continue
            rows[r], rows[piv] = rows[piv], rows[r]
            inv = pow(rows[r][c], P - 2, P)
            rows[r] = [(v * inv) % P for v in rows[r]]
            for i in range(len(rows)):
                if i != r and rows[i][c]:
                    fct = rows[i][c]
                    rows[i] = [(a - fct * b) % P for a, b in zip(rows[i], rows[r])]
            r += 1
            if r == len(rows):
                break
        return r

    def unit(x):
        v = [0] * n
        v[x] = 1
        return v

    # K1 upper bound: rank of M on all functions (rows = images of the unit vectors)
    M_rows = [M(unit(x)) for x in range(n)]
    rank_all = rank_mod(M_rows, n)
    upper = n - rank_all

    # K2: iota-odd basis 1_x - 1_{iota x}; M preserves iota-parity; coordinates = values at x
    odd_reps = [x for x in range(n) if iota[x] > x]
    odd_rows = []
    for x in odd_reps:
        v = unit(x)
        v[iota[x]] -= 1
        img = M(v)
        odd_rows.append([img[y] for y in odd_reps])
    rank_odd = rank_mod(odd_rows, len(odd_reps))
    record('K2_no_iota_odd_vector_in_K', rank_odd == len(odd_reps) == 96,
           {'dim_iota_odd': len(odd_reps), 'rank_mod_p_of_M_on_iota_odd': rank_odd})

    # explicit kernel bases on W(eps) = {Swap f = eps f, iota f = f}
    def orbit_basis(eps):
        seen, basis = set(), []
        for x in range(n):
            if x in seen:
                continue
            orb = {x: 1}
            stack = [x]
            ok = True
            while stack:
                y = stack.pop()
                for z, s in ((swap[y], eps * orb[y]), (iota[y], orb[y])):
                    if z in orb:
                        if orb[z] != s:
                            ok = False
                    else:
                        orb[z] = s
                        stack.append(z)
            seen.update(orb)
            if ok:
                v = [0] * n
                for y, s in orb.items():
                    v[y] = s
                basis.append((x, v))
        return basis

    def kernel_on(eps):
        basis = orbit_basis(eps)
        reps = [x for x, _ in basis]
        k = len(basis)
        # matrix of M on W(eps): column j = coordinates of M(b_j) (value at representative, b_i(rep_i) = 1)
        cols = [M(v) for _, v in basis]
        mat = [[cols[j][reps[i]] for j in range(k)] for i in range(k)]
        vecs = kernel_exact(mat, k)
        full = []
        for c in vecs:
            f = [Fraction(0)] * n
            for coeff, (_, v) in zip(c, basis):
                if coeff:
                    for y in range(n):
                        if v[y]:
                            f[y] += coeff * v[y]
            full.append(primitive(f))
        return k, full

    def primitive(f):
        den = 1
        for v in f:
            den = den * v.denominator // gcd(den, v.denominator)
        ints = [int(v * den) for v in f]
        g = 0
        for v in ints:
            g = gcd(g, abs(v))
        return [v // g for v in ints] if g else ints

    def gcd(a, b):
        while b:
            a, b = b, a % b
        return abs(a)

    def kernel_exact(mat, k):
        """Rational kernel basis of a k x k integer matrix: modular RREF with rational reconstruction, every
        candidate verified exactly; falls back to exact Fraction elimination if a candidate fails."""
        rows = [[v % P for v in r] for r in mat]
        piv_cols, r = [], 0
        for c in range(k):
            piv = next((i for i in range(r, k) if rows[i][c]), None)
            if piv is None:
                continue
            rows[r], rows[piv] = rows[piv], rows[r]
            inv = pow(rows[r][c], P - 2, P)
            rows[r] = [(v * inv) % P for v in rows[r]]
            for i in range(k):
                if i != r and rows[i][c]:
                    fct = rows[i][c]
                    rows[i] = [(a - fct * b) % P for a, b in zip(rows[i], rows[r])]
            piv_cols.append(c)
            r += 1
        free = [c for c in range(k) if c not in set(piv_cols)]
        cand = []
        for fc in free:
            v = [Fraction(0)] * k
            v[fc] = Fraction(1)
            good = True
            for i, pc in enumerate(piv_cols):
                q = ratrec((-rows[i][fc]) % P)
                if q is None:
                    good = False
                    break
                v[pc] = q
            if not good:
                return kernel_fraction(mat, k)
            cand.append(v)
        for v in cand:
            if any(sum(Fraction(mat[i][j]) * v[j] for j in range(k)) != 0 for i in range(k)):
                return kernel_fraction(mat, k)
        return cand

    def ratrec(a):
        bound = 46340  # floor(sqrt(P / 2))
        r0, r1, s0, s1 = P, a, 0, 1
        while r1 > bound:
            qt = r0 // r1
            r0, r1, s0, s1 = r1, r0 - qt * r1, s1, s0 - qt * s1
        if s1 == 0 or abs(s1) > bound:
            return None
        return Fraction(r1, s1)

    def kernel_fraction(mat, k):
        rows = [[Fraction(v) for v in r] for r in mat]
        piv_cols, r = [], 0
        for c in range(k):
            piv = next((i for i in range(r, k) if rows[i][c] != 0), None)
            if piv is None:
                continue
            rows[r], rows[piv] = rows[piv], rows[r]
            inv = 1 / rows[r][c]
            rows[r] = [v * inv for v in rows[r]]
            for i in range(k):
                if i != r and rows[i][c] != 0:
                    fct = rows[i][c]
                    rows[i] = [a - fct * b for a, b in zip(rows[i], rows[r])]
            piv_cols.append(c)
            r += 1
        out = []
        for fc in [c for c in range(k) if c not in set(piv_cols)]:
            v = [Fraction(0)] * k
            v[fc] = Fraction(1)
            for i, pc in enumerate(piv_cols):
                v[pc] = -rows[i][fc]
            out.append(v)
        return out

    dim_even_space, K_even = kernel_on(1)
    dim_odd_space, K_odd = kernel_on(-1)
    basis = K_even + K_odd
    killed = all(not any(apply(phi[p], v)) for p in (13, 19, 41) for v in basis)
    rank_basis = rank_mod(basis, n)
    lower = rank_basis if killed else 0
    record('K1_dim_K_equals_128', upper == 128 and lower == 128,
           {'rank_mod_p_of_Phi13sq_plus_Phi19sq_plus_Phi41sq': rank_all, 'upper_bound_dim_K': upper,
            'explicit_kernel_vectors': len(basis), 'all_killed_exactly_by_Phi13_19_41': killed,
            'rank_mod_p_of_explicit_vectors': rank_basis, 'lower_bound_dim_K': lower,
            'from_iota_even_Swap_even_space': [dim_even_space, len(K_even)],
            'from_iota_even_Swap_odd_space': [dim_odd_space, len(K_odd)]})

    # K4: K cap S = span(K_odd) (dim 44 since dim K = 128 = 84 + 44); K cap N inside it
    verts = sorted(set((t[0], t[1]) for t in ids))
    vert = [(t[0], t[1]) for t in ids]
    eqs = []
    for v in verts:
        dv = [(x, (1 if vert[x] == v else 0) - (1 if vert[swap[x]] == v else 0)) for x in range(n)]
        dv = [(x, d) for x, d in dv if d]
        eqs.append([sum(w[x] * b[x] * d for x, d in dv) for b in K_odd])
    comb = kernel_fraction_rect(eqs, len(K_odd))
    kn = None
    if len(comb) == 1:
        kn = primitive([sum(c * Fraction(b[x]) for c, b in zip(comb[0], K_odd)) for x in range(n)])
    kn_ok = False
    detail4 = {'dim_K_cap_S': len(K_odd), 'dim_K_cap_iota_even_Swap_even': len(K_even), 'dim_K_cap_N': len(comb)}
    if kn is not None:
        b7, b11 = apply(B7, kn), apply(B11, kn)
        kn_ok = (all(kn[swap[x]] == -kn[x] and kn[iota[x]] == kn[x] for x in range(n))
                 and all(b7[x] == 2 * kn[x] and b11[x] == -22 * kn[x] for x in range(n))
                 and not any(apply(phi[47], kn)))
        detail4.update({'spanning_vector_support': sum(1 for v in kn if v),
                        'Swap_odd_iota_even_B7_2_B11_minus22_Phi47_0': kn_ok})
    record('K4_K_cap_N_is_the_line_L', len(K_odd) == 44 and len(K_even) == 84 and len(comb) == 1 and kn_ok, detail4)

    # K5 -------------------------------------------------------------------------------------------------------
    k5 = all(not any(apply(phi[47], v)) for v in basis)
    record('K5_Phi47_kills_K', k5 and len(basis) == 128, {'basis_vectors_killed_by_Phi47': k5})

    result = {'checks': checks, 'all_pass': all(c['pass'] for c in checks.values())}
    with open(out_path, 'w', encoding='utf-8', newline='\n') as fh:
        json.dump(result, fh, indent=1, sort_keys=True)
        fh.write('\n')
    print('all_pass', result['all_pass'], {k: v['pass'] for k, v in checks.items()})
    return 0 if result['all_pass'] else 1


def kernel_fraction_rect(eqs, k):
    """Rational kernel of a rectangular system (rows of Fractions, k unknowns)."""
    rows = [list(r) for r in eqs]
    piv_cols, r = [], 0
    for c in range(k):
        piv = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = 1 / rows[r][c]
        rows[r] = [v * inv for v in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] != 0:
                fct = rows[i][c]
                rows[i] = [a - fct * b for a, b in zip(rows[i], rows[r])]
        piv_cols.append(c)
        r += 1
        if r == len(rows):
            break
    out = []
    for fc in [c for c in range(k) if c not in set(piv_cols)]:
        v = [Fraction(0)] * k
        v[fc] = Fraction(1)
        for i, pc in enumerate(piv_cols):
            v[pc] = -rows[i][fc]
        out.append(v)
    return out


if __name__ == '__main__':
    if len(sys.argv) != 2:
        print('usage: python -I -B replay/replay_kernel.py OUT.json')
        sys.exit(2)
    sys.exit(main(sys.argv[1]))
