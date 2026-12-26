"""native.py -- the native flag construction in the standard library.

From a list of Gram matrices (one per class up to improper isometry) this module builds the class data (marks,
automorphism groups, chirality, orbits), the proper flag classes (j, s, r), and the local lattices of every operator
of the article (Section 2): Swap (2-neighbours), Kneser p-neighbours, the 62 sublattices at 61, the rulings at a
split prime with their labels lambda(W), the partial duals tau_l, and the maps alpha, beta at 3.  Conventions: see
README.md, section Conventions.

Each local lattice is returned as (H, A, scale, extra): H = integer basis rows (in the coordinates of the source
lattice, possibly scaled), A = its Gram in the form used for classification, scale = the factor by which a mark v
of the source is multiplied before it is written in the new basis (the carried vector is scale * v * H^-1).
"""
from fractions import Fraction
from itertools import product

import lat4
from lat4 import require


def qhalf(G, v):
    """q(v) = v^T G v / 2 (an integer for an even lattice)."""
    t = sum(v[a] * G[a][b] * v[b] for a in range(4) for b in range(4))
    require(t % 2 == 0, 'failed: t % 2 == 0')
    return t // 2


def gv(G, v):
    return [sum(G[a][b] * v[b] for b in range(4)) for a in range(4)]


# ------------------------------------------------------------------------------------------------ class data
def class_data(G):
    """Marks, O(L) with its action on the marks, SO-orbit representatives and sizes (README, Conventions)."""
    pts = sorted(v for v in product(range(2), repeat=4) if any(v) and qhalf(G, v) % 2 == 0)
    if len(pts) != 5:
        raise RuntimeError('expected five isotropic points mod 2')
    index = {v: i for i, v in enumerate(pts)}
    aut = lat4.automorphisms(G)
    acts = []
    for X in aut:
        perm = tuple(index[tuple(sum(X[r][c] * v[c] for c in range(4)) % 2 for r in range(4))] for v in pts)
        acts.append((perm, lat4.det(X)))
    so = [p for p, d in acts if d == 1]
    improper = sorted(p for p, d in acts if d == -1)
    rep, size = [], []
    for i in range(5):
        orb = {p[i] for p in so}
        rep.append(min(orb))
        size.append(len(orb))
    chiral = not improper
    return {'pts': pts, 'index': index, 'rep': rep, 'size': size, 'chiral': chiral,
            'tau': None if chiral else improper[0], 'o_order': len(aut), 'so_order': len(so),
            'aut': aut}


def flag_ids(cd):
    ids = []
    for j, c in enumerate(cd):
        for s in ((1, -1) if c['chiral'] else (1,)):
            for r in sorted(set(c['rep'])):
                ids.append((j, s, r))
    return ids


def make_flag_id(cd):
    def flag_id(j, s, a):
        if (not cd[j]['chiral']) and s == -1:
            a = cd[j]['tau'][a]
            s = 1
        return (j, s, cd[j]['rep'][a])
    return flag_id


def weights(cd, ids):
    return [Fraction(cd[j]['size'][r], cd[j]['so_order']) for (j, s, r) in ids]


# ------------------------------------------------------------------------------------------------ mod p helpers
def proj_points(p, dim=4):
    for lead in range(dim):
        for tail in product(range(p), repeat=dim - 1 - lead):
            yield (0,) * lead + (1,) + tail


def kernel_mod(M, p):
    """Basis (rows) of the right kernel of the matrix M (rows) over F_p."""
    rows = [[x % p for x in r] for r in M]
    n = len(rows[0])
    piv = []
    r = 0
    for c in range(n):
        q = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if q is None:
            continue
        rows[r], rows[q] = rows[q], rows[r]
        inv = pow(rows[r][c], -1, p)
        rows[r] = [x * inv % p for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                f = rows[i][c]
                rows[i] = [(x - f * y) % p for x, y in zip(rows[i], rows[r])]
        piv.append(c)
        r += 1
    free = [c for c in range(n) if c not in piv]
    basis = []
    for fc in free:
        v = [0] * n
        v[fc] = 1
        for i, c in enumerate(piv):
            v[c] = (-rows[i][fc]) % p
        basis.append(v)
    return basis


def det_mod(M, p):
    return lat4.det(M) % p


def echelon_key(rows, p):
    """Reduced row echelon form mod p of a set of rows, as a hashable key (identifies the subspace)."""
    R = [[x % p for x in r] for r in rows]
    n = len(R[0])
    out = []
    r = 0
    for c in range(n):
        q = next((i for i in range(r, len(R)) if R[i][c]), None)
        if q is None:
            continue
        R[r], R[q] = R[q], R[r]
        inv = pow(R[r][c], -1, p)
        R[r] = [x * inv % p for x in R[r]]
        for i in range(len(R)):
            if i != r and R[i][c]:
                f = R[i][c]
                R[i] = [(x - f * y) % p for x, y in zip(R[i], R[r])]
        r += 1
    return tuple(tuple(row) for row in R[:r])


def sqrt_mod(a, p):
    a %= p
    return sorted(x for x in range(p) if x * x % p == a)


# ------------------------------------------------------------------------------------------------ local lattices
def two_neighbour(G, v):
    """Swap: the 2-neighbour M' of L along the mark v; basis rows H/2, Gram H G H^T / 4; the back vector 2 e_k."""
    c = [x % 2 for x in gv(G, v)]
    k = next(a for a in range(4) if c[a])
    t = (qhalf(G, v) // 2) % 2
    vv = list(v)
    vv[k] += 2 * t
    require(qhalf(G, vv) % 4 == 0, 'failed: qhalf(G, vv) % 4 == 0')
    gens = [[4 if a == k else 0 for a in range(4)]]
    for m in range(4):
        if m != k:
            gens.append([2 if a == m else (-2 * c[m] if a == k else 0) for a in range(4)])
    gens.append(vv)
    H = lat4.hnf_rows(gens)
    require(len(H) == 4 and lat4.det(H) == 16, 'failed: len(H) == 4 and lat4.det(H) == 16')
    A = lat4.scaled_gram(H, G, 4)
    return H, A, k


def kneser_neighbours(G, p):
    """The Kneser p-neighbours (p odd, p not dividing det): basis rows H/p, Gram H G H^T / p^2; marks scale p^2."""
    out = []
    for v in proj_points(p):
        if qhalf(G, v) % p:
            continue
        c = [x % p for x in gv(G, v)]
        k = next(a for a in range(4) if c[a])
        t = (-(qhalf(G, v) // p) * pow(c[k], -1, p)) % p
        vv = list(v)
        vv[k] += p * t
        require(qhalf(G, vv) % (p * p) == 0, 'failed: qhalf(G, vv) % (p * p) == 0')
        ck = pow(c[k], -1, p)
        gens = [[p * p if a == k else 0 for a in range(4)]]
        for m in range(4):
            if m != k:
                cm = (c[m] * ck) % p
                gens.append([p if a == m else (-p * cm if a == k else 0) for a in range(4)])
        gens.append(vv)
        H = lat4.hnf_rows(gens)
        require(len(H) == 4 and lat4.det(H) == p ** 4, 'failed: len(H) == 4 and lat4.det(H) == p ** 4')
        out.append((H, lat4.scaled_gram(H, G, p * p), p * p, {'point': list(v)}))
    return out


def sublattices_ramified(G, p):
    """At p = 61: the p + 1 lattices pL + Z r + Z v (r the radical, v isotropic in the quotient), form q/p."""
    K = kernel_mod(G, p)
    require(len(K) == 1, 'failed: len(K) == 1')
    r = K[0]
    k = next(a for a in range(4) if r[a])
    idx = [a for a in range(4) if a != k]
    out = []
    for pt in proj_points(p, 3):
        v = [0, 0, 0, 0]
        for a, x in zip(idx, pt):
            v[a] = x
        if qhalf(G, v) % p:
            continue
        H = lat4.hnf_rows([[p if a == b else 0 for b in range(4)] for a in range(4)] + [r, v])
        require(len(H) == 4 and lat4.det(H) == p * p, 'failed: len(H) == 4 and lat4.det(H) == p * p')
        out.append((H, lat4.scaled_gram(H, G, p), p, {'point': v}))
    require(len(out) == p + 1, 'failed: len(out) == p + 1')
    return out


def partial_dual(G, l):
    """tau_l: lL + rad~ (rad = the radical of G mod l, of dimension 2), form q/l; marks scale l."""
    K = kernel_mod(G, l)
    require(len(K) == 2, 'failed: len(K) == 2')
    H = lat4.hnf_rows([[l if a == b else 0 for b in range(4)] for a in range(4)] + K)
    require(len(H) == 4 and lat4.det(H) == l * l, 'failed: len(H) == 4 and lat4.det(H) == l * l')
    return [(H, lat4.scaled_gram(H, G, l), l, {'radical': K})]


def split_planes(G, p):
    """The 2(p+1) maximal isotropic planes of L/pL (p odd, nondegenerate split quaternary space), each as a pair of
    basis rows, with its family (0/1).  Own route: one isotropic vector e, the two planes through it, then the
    planes of the opposite family through the points of each."""
    def B(x, y):
        return sum(x[a] * G[a][b] * y[b] for a in range(4) for b in range(4)) % p

    e = next(list(v) for v in proj_points(p) if qhalf(G, v) % p == 0)

    def planes_through(x):
        """The two maximal isotropic planes containing the isotropic point x."""
        perp = kernel_mod([gv(G, x)], p)              # x^perp, dimension 3, contains x
        comp = []
        for w in perp:                                 # complete x to a basis of x^perp
            if len(echelon_key([x] + comp + [w], p)) == len(comp) + 2:
                comp.append(w)
            if len(comp) == 2:
                break
        a, b = comp
        al, be, ga = B(a, a), B(a, b), B(b, b)
        res = []
        for s, t in [(1, u) for u in range(p)] + [(0, 1)]:
            y = [(s * a[i] + t * b[i]) % p for i in range(4)]
            if (al * s * s + 2 * be * s * t + ga * t * t) % p == 0:
                res.append([list(x), y])
        keys = {echelon_key(P, p): P for P in res}
        require(len(keys) == 2, 'expected two planes through an isotropic point')
        return list(keys.values())

    W1, W2 = planes_through(e)
    k1, k2 = echelon_key(W1, p), echelon_key(W2, p)
    fam = {k1: 0, k2: 1}
    planes = {k1: W1, k2: W2}
    for W, f_own in ((W1, 0), (W2, 1)):
        a, b = W
        for s, t in [(1, u) for u in range(p)] + [(0, 1)]:
            x = [(s * a[i] + t * b[i]) % p for i in range(4)]
            for P in planes_through(x):
                key = echelon_key(P, p)
                if key == echelon_key(W, p):
                    continue
                if key in fam and fam[key] != 1 - f_own:
                    raise RuntimeError('families inconsistent')
                fam[key] = 1 - f_own
                planes[key] = P
    require(len(planes) == 2 * (p + 1), 'failed: len(planes) == 2 * (p + 1)')
    require(sum(fam.values()) == p + 1, 'failed: sum(fam.values()) == p + 1')
    out = []
    for key in sorted(planes):
        P = planes[key]
        require(all(B(u, w) == 0 for u in P for w in P), 'failed: all(B(u, w) == 0 for u in P for w in P)')
        out.append((P, fam[key]))
    return out


def plane_label(G, P, p, root_det, s):
    """lambda(W) = det(e1, e2, f1, f2) * root_det * s mod p, for any f with B(e_i, f_j) = delta_ij."""
    E = [[x % p for x in r] for r in P]
    M = [gv(G, e) for e in E]                          # rows (G e_i)^T, so B(e_i, f) = M_i . f
    # solve M f_j = delta_j mod p: particular solutions via the reduced echelon form of [M | I]
    aug = [[x % p for x in M[i]] + [1 if i == j else 0 for j in range(2)] for i in range(2)]
    piv = []
    r = 0
    for c in range(4):
        q = next((i for i in range(r, 2) if aug[i][c]), None)
        if q is None:
            continue
        aug[r], aug[q] = aug[q], aug[r]
        inv = pow(aug[r][c], -1, p)
        aug[r] = [x * inv % p for x in aug[r]]
        for i in range(2):
            if i != r and aug[i][c]:
                fct = aug[i][c]
                aug[i] = [(x - fct * y) % p for x, y in zip(aug[i], aug[r])]
        piv.append(c)
        r += 1
    require(r == 2, 'failed: r == 2')
    F = []
    for j in range(2):
        f = [0, 0, 0, 0]
        for i, c in enumerate(piv):
            f[c] = aug[i][4 + j]
        F.append(f)
    for i in range(2):
        for j in range(2):
            require(sum(M[i][a] * F[j][a] for a in range(4)) % p == (1 if i == j else 0), 'failed: sum(M[i][a] * F[j][a] for a in range(4)) % p == (1 if i == j else 0)')
    d = det_mod(E + F, p) * root_det * s % p
    if d not in (1, p - 1):
        raise RuntimeError('label is not +-1')
    return 1 if d == 1 else -1


def rulings(G, p, root_det, s):
    """The 2(p+1) ruling lattices N = pL + W~ with form q/p and their labels; marks scale p."""
    out = []
    for P, fam in split_planes(G, p):
        lab = plane_label(G, P, p, root_det, s)
        H = lat4.hnf_rows([[p if a == b else 0 for b in range(4)] for a in range(4)] + [list(r) for r in P])
        require(len(H) == 4 and lat4.det(H) == p * p, 'failed: len(H) == 4 and lat4.det(H) == p * p')
        out.append((H, lat4.scaled_gram(H, G, p), p, {'plane': [list(r) for r in P], 'family': fam,
                                                       'lambda': lab}))
    labs = {}
    for _, _, _, x in out:
        labs.setdefault(x['family'], set()).add(x['lambda'])
    if not (len(labs[0]) == 1 and len(labs[1]) == 1 and labs[0] != labs[1]):
        raise RuntimeError('label not constant on a family or equal on both')
    return out


def overlattices3(G):
    """alpha: the two overlattices L = (1/3)(3M + Z x), x in the radical mod 3 with x^T G x = 0 mod 9 (form q).
    Basis rows H/3, Gram H G H^T / 9; the mark v stays v (written as 3 v H^-1)."""
    K = kernel_mod(G, 3)
    require(len(K) == 2, 'failed: len(K) == 2')
    found = {}
    for s, t in [(1, u) for u in range(3)] + [(0, 1)]:
        x = [(s * K[0][i] + t * K[1][i]) % 3 for i in range(4)]
        # lift inside the radical class: add 3*y to make x^T G x = 0 mod 9 if possible
        best = None
        for y in product(range(3), repeat=4):
            z = [x[i] + 3 * y[i] for i in range(4)]
            if sum(z[a] * G[a][b] * z[b] for a in range(4) for b in range(4)) % 9 == 0:
                best = z
                break
        if best is None:
            continue
        H = lat4.hnf_rows([[3 if a == b else 0 for b in range(4)] for a in range(4)] + [best])
        if lat4.det(H) != 27:
            continue
        A = lat4.mat_mul(lat4.mat_mul(H, G), lat4.transpose(H))
        if any(v % 9 for row in A for v in row):
            continue
        A9 = [[v // 9 for v in row] for row in A]
        if any(A9[a][a] % 2 for a in range(4)):
            continue
        found[tuple(map(tuple, H))] = (H, A9, 3, {'x': best})
    out = list(found.values())
    require(len(out) == 2, 'expected two overlattices of index 3')
    return out


def sublattices3(G):
    """beta: the two sublattices K = 3M + rad~ + Z u (u isotropic mod 3 outside the radical), form q/3;
    the mark v is carried as 3v."""
    K = kernel_mod(G, 3)
    require(len(K) == 2, 'failed: len(K) == 2')
    found = {}
    for u in proj_points(3):
        u = list(u)
        if len(echelon_key(K + [u], 3)) != 3:
            continue
        if sum(u[a] * G[a][b] * u[b] for a in range(4) for b in range(4)) % 3:
            continue
        H = lat4.hnf_rows([[3 if a == b else 0 for b in range(4)] for a in range(4)] + K + [u])
        if lat4.det(H) != 3:
            continue
        found[tuple(map(tuple, H))] = (H, lat4.scaled_gram(H, G, 3), 3, {'u': u})
    out = list(found.values())
    require(len(out) == 2, 'expected two sublattices of index 3')
    return out


# ------------------------------------------------------------------------------------------------ transport
def place(cl, cd_src, cd_tgt, i, H, A, scale):
    """Classify the local lattice (Gram A, basis rows H) and carry the five marks of class i.
    Returns (j, detT, marks, C) with C = scale * T * H^-T (so C v = T (scale v H^-1)^T)."""
    j, T = cl.classify(A)
    Hinv = lat4.inverse(H)
    marks = []
    for v in cd_src[i]['pts']:
        c = [sum(Fraction(scale * v[a]) * Hinv[a][b] for a in range(4)) for b in range(4)]
        if any(x.denominator != 1 for x in c):
            raise RuntimeError('carried mark not in the new lattice')
        w = [sum(T[r][b] * int(c[b]) for b in range(4)) for r in range(4)]
        marks.append(cd_tgt[j]['index'][tuple(x % 2 for x in w)])
    HinvT = lat4.transpose(Hinv)
    C = lat4.to_int([[scale * x for x in row] for row in lat4.mat_mul(T, HinvT)])
    return j, lat4.det(T), marks, C
